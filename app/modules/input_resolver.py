"""Resolve chemical identifiers (names, formulas, CAS, CID, ...) to SMILES.

The toolkit helpers in :mod:`app.modules.toolkits.helpers` already detect and
convert the machine-readable structure formats (SMILES, InChI, SELFIES,
molblock, XYZ) and systematic IUPAC names via OPSIN.  This module adds the last
mile: trade names, common names, molecular formulas, CAS numbers, PubChem CIDs
and InChIKeys, which are resolved through the PubChem PUG REST API.

Resolution is opt-in per request (``resolve_names=false`` by default), so the
behaviour of every existing endpoint is unchanged unless the caller asks for it.
"""

from __future__ import annotations

import logging
from contextvars import ContextVar
from contextvars import Token
from dataclasses import dataclass
from functools import lru_cache
from time import monotonic
from typing import Any
from typing import Dict
from typing import Optional
from typing import Tuple
from urllib.parse import quote

from requests.exceptions import HTTPError
from requests.exceptions import RequestException

from app.exception_handlers import AmbiguousIdentifierException
from app.exception_handlers import IdentifierResolutionException
from app.exception_handlers import ResolverUnavailableException
from app.modules.pubchem_retrieve import PubChemClient

logger = logging.getLogger(__name__)

# One PubChem request may not take longer than this.  The resolver sits behind
# a button in the UI, so a long retry chain is worse than a clean failure.
RESOLVER_TIMEOUT = 5
RESOLVER_MAX_RETRIES = 1
# Successful resolutions are stable, so cache them: an endpoint that resolves
# the same identifier twice in one request (e.g. /convert/inchi) then makes a
# single network call, and repeated user queries make none.
RESOLVER_CACHE_SIZE = 1024
# Candidates shown when an identifier matches more than one compound.
MAX_CANDIDATES = 5

# Limits for endpoints that take a list. Each entry needing PubChem costs one
# request of up to RESOLVER_TIMEOUT seconds, so an unbounded list could hold a
# worker for minutes and put a long run of requests on NCBI. A batch therefore
# resolves at most MAX_BATCH_LOOKUPS entries over the network, within
# BATCH_LOOKUP_BUDGET seconds in total; entries beyond either limit are reported
# per entry instead of failing the batch.
MAX_BATCH_LOOKUPS = 25
BATCH_LOOKUP_BUDGET = 20.0

PUBCHEM_COMPOUND_URL = "https://pubchem.ncbi.nlm.nih.gov/compound"

# Identifier types that PubChem resolves and that are not structure formats.
_PUBCHEM_TYPE_NAMES = {
    "CID": "cid",
    "InChI": "inchi",
    "InChIKey": "inchikey",
    "CAS": "cas",
    "formula": "formula",
    "SMILES": "smiles",
    "name": "name",
}

# Identifier types whose match is inherently ambiguous: one molecular formula
# describes thousands of different molecules.
_AMBIGUOUS_TYPES = frozenset({"formula"})

# Types a chemical name can be mistaken for: "PANADOL" in capitals reads as a
# molecular formula. Such a lookup falls back to a name search when it finds
# nothing.
_FORMULA_LOOKALIKES = frozenset({"formula"})

_resolver_client = PubChemClient(
    timeout=RESOLVER_TIMEOUT,
    max_retries=RESOLVER_MAX_RETRIES,
    cache_size=RESOLVER_CACHE_SIZE,
    # PubChem answers an overloaded or throttled request with "Retry-After: 30".
    # Waiting that long would hang the caller, so fail fast instead and let the
    # client retry: the worst case stays at roughly two timeouts.
    respect_retry_after=False,
)


@dataclass(frozen=True)
class ResolvedIdentifier:
    """The outcome of resolving one chemical identifier.

    Properties:
    - input (str): The identifier as supplied by the caller.
    - smiles (str): The SMILES string the identifier resolved to.
    - input_type (str): Detected identifier type, e.g. ``smiles``, ``inchi``,
      ``iupac``, ``name``, ``formula``, ``cas``, ``cid``, ``inchikey``.
    - resolved_from (str): Which stage produced the SMILES: ``input`` (the
      input already was a structure format), ``opsin`` or ``pubchem``.
    - cid (str | None): PubChem CID when the structure came from PubChem.
    """

    input: str
    smiles: str
    input_type: str
    resolved_from: str
    cid: Optional[str] = None

    @property
    def pubchem_link(self) -> Optional[str]:
        """Return the PubChem compound page for this result, when known."""
        return f"{PUBCHEM_COMPOUND_URL}/{self.cid}" if self.cid else None


# --------------------------------------------------------------------------- #
# Per-request resolution record, used to expose X-Resolved-* response headers.
#
# Sync endpoints run in a worker thread, which gets a *copy* of the request's
# context, so the thread cannot rebind the ContextVar for the middleware.  The
# ContextVar therefore holds a mutable dict that both sides share.
# --------------------------------------------------------------------------- #
_RESOLUTION_RECORD: ContextVar[Optional[Dict[str, str]]] = ContextVar(
    "cm_resolution_record",
    default=None,
)


def begin_resolution_record() -> Token:
    """Start recording identifier resolutions for the current request."""
    return _RESOLUTION_RECORD.set({})


def reset_resolution_record(token: Token) -> None:
    """Stop recording identifier resolutions for the current request."""
    _RESOLUTION_RECORD.reset(token)


def current_resolution_headers() -> Dict[str, str]:
    """Return the ``X-Resolved-*`` headers for the current request.

    Returns an empty mapping when nothing was resolved, i.e. when the caller
    sent a structure directly or did not ask for resolution.
    """
    record = _RESOLUTION_RECORD.get()
    return dict(record) if record else {}


def _record_resolution(result: ResolvedIdentifier) -> None:
    """Record *result* so the response can report what was resolved.

    Header values must be latin-1 encodable, so the free-text input is
    percent-encoded.
    """
    record = _RESOLUTION_RECORD.get()
    if record is None or result.resolved_from == "input":
        return
    record["X-Resolved-Input"] = quote(result.input, safe="")
    record["X-Resolved-Smiles"] = quote(result.smiles, safe="")
    record["X-Resolved-Type"] = result.input_type
    record["X-Resolved-From"] = result.resolved_from
    if result.cid:
        record["X-Resolved-CID"] = result.cid


def _request_failure(value: str, input_type: str, exc: RequestException) -> Exception:
    """Return the exception that fits a failed PubChem request.

    PubChem reports an unknown identifier with HTTP 404 (PUGREST.NotFound) and a
    malformed one with HTTP 400, both of which ``raise_for_status`` turns into an
    HTTPError. Those say something about the input, not about the service, so
    they must not be reported as "PubChem is unavailable".
    """
    status = getattr(getattr(exc, "response", None), "status_code", None)
    if isinstance(exc, HTTPError) and status in (400, 404):
        reason = (
            f"PubChem has no compound for this {input_type}"
            if status == 404
            else f"PubChem could not read this {input_type}"
        )
        return IdentifierResolutionException(identifier=value, reason=reason)
    logger.warning("PubChem unreachable while resolving %r: %s", value, exc)
    return ResolverUnavailableException(identifier=value)


def _is_not_found(exc: RequestException) -> bool:
    """Return True when PubChem answered "no such compound" (404)."""
    status = getattr(getattr(exc, "response", None), "status_code", None)
    return isinstance(exc, HTTPError) and status == 404


def _parses_as_molecule(smiles: str) -> bool:
    """Return True when RDKit can read *smiles*."""
    from rdkit import Chem

    try:
        return Chem.MolFromSmiles(smiles) is not None
    except Exception:  # pragma: no cover - RDKit raises only on odd input
        return False


def _candidates_for(cids: Tuple[str, ...]) -> list:
    """Return display candidates (CID, SMILES, name, link) for *cids*."""
    shown = list(cids)[:MAX_CANDIDATES]
    try:
        properties = _resolver_client.get_properties_by_cids(
            shown,
            ["SMILES", "Title"],
            raise_on_error=True,
        )
    except RequestException:
        # The candidate list is a convenience; a failure here must not replace
        # the ambiguity error with a network error.
        properties = []

    by_cid = {str(entry.get("CID")): entry for entry in properties}
    candidates = []
    for cid in shown:
        entry = by_cid.get(str(cid), {})
        candidates.append(
            {
                "cid": str(cid),
                "smiles": entry.get("SMILES"),
                "name": entry.get("Title"),
                "pubchem_link": f"{PUBCHEM_COMPOUND_URL}/{cid}",
            }
        )
    return candidates


def _resolve_via_pubchem(value: str) -> ResolvedIdentifier:
    """Resolve *value* through PubChem.

    Raises:
        AmbiguousIdentifierException: The identifier matches several compounds.
        IdentifierResolutionException: PubChem knows no such compound.
        ResolverUnavailableException: PubChem could not be reached.
    """
    detected = _resolver_client.detect_input_type(value)
    input_type = _PUBCHEM_TYPE_NAMES.get(detected, "name")

    try:
        cids = _resolver_client.get_cids(value, detected, raise_on_error=True)
    except RequestException as exc:
        if not _is_not_found(exc) or input_type not in _FORMULA_LOOKALIKES:
            raise _request_failure(value, input_type, exc) from exc
        cids = None

    # A name written in capitals ("PANADOL", "ASPIRIN") matches the molecular
    # formula pattern, so the formula search runs and finds nothing. Try it as
    # a name before giving up, which costs one request and only in the case
    # that would otherwise have failed.
    if not cids and input_type in _FORMULA_LOOKALIKES:
        try:
            cids = _resolver_client.get_cids(value, "name", raise_on_error=True)
        except RequestException as exc:
            if not _is_not_found(exc):
                raise _request_failure(value, input_type, exc) from exc
            cids = None
        if cids:
            input_type = "name"

    if not cids:
        raise IdentifierResolutionException(
            identifier=value,
            reason=f"PubChem has no compound for this {input_type}",
        )

    if input_type in _AMBIGUOUS_TYPES and len(cids) > 1:
        raise AmbiguousIdentifierException(
            identifier=value,
            input_type=input_type,
            candidates=_candidates_for(tuple(cids)),
            total_matches=len(cids),
        )

    cid = str(cids[0])
    try:
        smiles = _resolver_client.get_smiles_by_cid(cid, raise_on_error=True)
    except RequestException as exc:
        raise _request_failure(value, input_type, exc) from exc

    if not smiles or not _parses_as_molecule(smiles):
        raise IdentifierResolutionException(
            identifier=value,
            reason=f"PubChem returned no usable structure for CID {cid}",
        )

    return ResolvedIdentifier(
        input=value,
        smiles=smiles,
        input_type=input_type,
        resolved_from="pubchem",
        cid=cid,
    )


@lru_cache(maxsize=RESOLVER_CACHE_SIZE)
def _resolve_cached(value: str, use_pubchem: bool) -> ResolvedIdentifier:
    """Resolve *value* to a structure. Cached; failures are not cached."""
    # Imported here because helpers.py pulls in this module lazily as well.
    from app.modules.toolkits.helpers import detect_input_format_with_confidence
    from app.modules.toolkits.helpers import input_to_smiles

    identifier = value.strip()
    if not identifier:
        raise IdentifierResolutionException(
            identifier=value,
            reason="the input is empty",
        )

    input_format, confidence = detect_input_format_with_confidence(identifier)

    # Already a SMILES string: detection has parsed it with RDKit or CDK, so it
    # is returned untouched (CDK accepts structures RDKit rejects, e.g. R groups).
    if input_format == "smiles":
        return ResolvedIdentifier(
            input=identifier,
            smiles=identifier,
            input_type="smiles",
            resolved_from="input",
        )

    # A recognised structure format: convert locally, no network call.
    if confidence != "low":
        try:
            smiles = input_to_smiles(identifier, input_format)
            if smiles and _parses_as_molecule(smiles):
                return ResolvedIdentifier(
                    input=identifier,
                    smiles=smiles,
                    input_type=input_format,
                    resolved_from="input",
                )
        except (ValueError, RuntimeError) as exc:
            logger.info(
                "Local parsing of %r as %s failed: %s", value, input_format, exc
            )
        if not use_pubchem:
            raise IdentifierResolutionException(
                identifier=identifier,
                reason=f"it could not be read as {input_format}",
            )
        return _resolve_via_pubchem(identifier)

    # Low confidence: a systematic IUPAC name, a trade/common name, a formula,
    # a CAS number, a CID or an InChIKey. Try OPSIN first, it needs no network.
    try:
        smiles = input_to_smiles(identifier, "iupac")
    except ValueError as exc:
        logger.info("OPSIN could not parse %r: %s", identifier, exc)
    else:
        if smiles and _parses_as_molecule(smiles):
            return ResolvedIdentifier(
                input=identifier,
                smiles=smiles,
                input_type="iupac",
                resolved_from="opsin",
            )

    if not use_pubchem:
        raise IdentifierResolutionException(
            identifier=identifier,
            reason="it is not a valid structure or systematic IUPAC name",
        )

    return _resolve_via_pubchem(identifier)


def resolve_identifier(value: str, use_pubchem: bool = True) -> ResolvedIdentifier:
    """Resolve a chemical identifier to a structure.

    The resolution order is: structure formats (SMILES, InChI, SELFIES,
    molblock, XYZ) -> OPSIN for systematic IUPAC names -> PubChem for trade and
    common names, molecular formulas, CAS numbers, CIDs and InChIKeys.

    Args:
        value (str): The identifier to resolve.
        use_pubchem (bool): Whether the PubChem fallback may be used. When
            False the resolution stays entirely offline.

    Returns:
        ResolvedIdentifier: The resolved structure and its provenance.

    Raises:
        AmbiguousIdentifierException: The identifier matches several compounds.
        IdentifierResolutionException: The identifier could not be resolved.
        ResolverUnavailableException: PubChem could not be reached.
    """
    if not isinstance(value, str):
        raise IdentifierResolutionException(
            identifier=str(value),
            reason="the input is not a string",
        )
    result = _resolve_cached(value, use_pubchem)
    _record_resolution(result)
    return result


def resolve_identifier_to_smiles(value: str, use_pubchem: bool = True) -> str:
    """Return only the SMILES string for *value*. See :func:`resolve_identifier`."""
    return resolve_identifier(value, use_pubchem).smiles


class BatchResolutionBudget:
    """Bounds the external lookups one request with a list of inputs may make.

    Structure formats and systematic IUPAC names resolve locally and are never
    limited; only the entries that need PubChem are counted and timed. Once a
    limit is reached the remaining entries are still resolved offline, so a list
    of names and SMILES keeps working for its structures, and each name that
    could not be looked up gets its own error.
    """

    def __init__(
        self,
        max_lookups: int = MAX_BATCH_LOOKUPS,
        budget: float = BATCH_LOOKUP_BUDGET,
    ) -> None:
        self.max_lookups = max_lookups
        self.budget = budget
        self.lookups = 0
        self.limited = False
        self._deadline: Optional[float] = None

    @property
    def exhausted(self) -> bool:
        """Whether no further external lookup may be made."""
        if self.lookups >= self.max_lookups:
            return True
        return self._deadline is not None and monotonic() >= self._deadline

    def resolve(self, value: str, use_pubchem: bool = True) -> ResolvedIdentifier:
        """Resolve one entry of the batch.

        Raises the same exceptions as :func:`resolve_identifier`, so the caller
        decides whether one bad entry is reported or skipped.
        """
        if not isinstance(value, str):
            raise IdentifierResolutionException(
                identifier=str(value),
                reason="the input is not a string",
            )
        allow_pubchem = use_pubchem and not self.exhausted
        if allow_pubchem and self._deadline is None:
            # The clock starts at the first entry, not when the request arrives:
            # the time spent computing the earlier entries is not resolution.
            self._deadline = monotonic() + self.budget
        try:
            # Resolved without recording the X-Resolved-* headers: they describe
            # one resolution, and a list has as many as it has entries. Each
            # entry's provenance is reported in the body instead.
            result = _resolve_cached(value, allow_pubchem)
        except IdentifierResolutionException:
            if use_pubchem and not allow_pubchem:
                self.limited = True
                raise IdentifierResolutionException(
                    identifier=value,
                    reason=(
                        f"the batch had already used its {self.max_lookups} "
                        f"lookups or its {self.budget:g} second budget for "
                        "external lookups; send this entry on its own, or send "
                        "its SMILES"
                    ),
                ) from None
            raise
        if result.resolved_from == "pubchem":
            # A repeated name answered from the cache is counted too: the limit
            # caps the work a request may ask for, and staying strict keeps it
            # predictable for the caller.
            self.lookups += 1
        return result


def resolution_error_message(exc: Exception) -> str:
    """Return a readable message for a resolution that failed inside a batch.

    The resolver exceptions carry their fields rather than a message, because a
    single-molecule endpoint renders them into its own 422 body. An endpoint
    that takes a list reports the failure next to the entry instead, and needs
    one sentence for it.
    """
    if isinstance(exc, AmbiguousIdentifierException):
        shown = ", ".join(
            str(candidate.get("name") or candidate.get("cid"))
            for candidate in exc.candidates
        )
        return (
            f"'{exc.identifier}' matches at least {exc.total_matches} compounds "
            f"in PubChem ({shown}); send the SMILES of the one you mean"
        )
    if isinstance(exc, ResolverUnavailableException):
        return (
            f"{exc.service} could not be reached to resolve '{exc.identifier}'; "
            "try again shortly"
        )
    if isinstance(exc, IdentifierResolutionException):
        return f"'{exc.identifier}' could not be resolved: {exc.reason}"
    return str(exc)


def describe_resolution(result: ResolvedIdentifier) -> Dict[str, Any]:
    """Return a JSON-serialisable description of *result*."""
    return {
        "input": result.input,
        "input_type": result.input_type,
        "resolved_from": result.resolved_from,
        "smiles": result.smiles,
        "cid": result.cid,
        "pubchem_link": result.pubchem_link,
        "ambiguous": False,
        "total_matches": 1,
        "candidates": [],
    }
