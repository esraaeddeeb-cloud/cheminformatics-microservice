from __future__ import annotations

import logging
from typing import Any
from typing import Dict
from typing import List

from fastapi import Request
from fastapi.responses import JSONResponse

logger = logging.getLogger(__name__)


class InvalidInputException(Exception):
    def __init__(self, name: str, value: str):
        self.name = name
        self.value = value


class IdentifierResolutionException(Exception):
    """Raised when a chemical identifier cannot be resolved to a structure.

    Args:
        identifier (str): The identifier supplied by the caller.
        reason (str): Human readable reason the resolution failed.
    """

    def __init__(self, identifier: str, reason: str):
        self.identifier = identifier
        self.reason = reason


class AmbiguousIdentifierException(Exception):
    """Raised when an identifier matches more than one compound.

    A molecular formula such as ``C9H8O4`` matches thousands of compounds, so
    picking the first match silently would return descriptors for the wrong
    molecule.  The caller gets the candidate list instead and has to choose.

    Args:
        identifier (str): The identifier supplied by the caller.
        input_type (str): The detected identifier type (e.g. ``formula``).
        candidates (list): Candidate compounds, each a dict with the keys
            ``cid``, ``smiles``, ``name`` and ``pubchem_link``.
        total_matches (int): Number of matches reported by PubChem.
    """

    def __init__(
        self,
        identifier: str,
        input_type: str,
        candidates: List[Dict[str, Any]],
        total_matches: int,
    ):
        self.identifier = identifier
        self.input_type = input_type
        self.candidates = candidates
        self.total_matches = total_matches


class ResolverUnavailableException(Exception):
    """Raised when the external resolution service cannot be reached.

    Args:
        identifier (str): The identifier supplied by the caller.
        service (str): The unreachable service (e.g. ``PubChem``).
    """

    def __init__(self, identifier: str, service: str = "PubChem"):
        self.identifier = identifier
        self.service = service


async def input_exception_handler(request: Request, exc: InvalidInputException):
    """Custom exception handler for InvalidInputException.

    Args:
        request (Request): The FastAPI Request object.
        exc (InvalidInputException): The InvalidInputException instance.

    Returns:
        JSONResponse: A JSON response containing error details.
    """
    logger.warning("Invalid input for %s: %s", exc.name, exc.value)
    return JSONResponse(
        status_code=422,
        content={"detail": f"Invalid input for '{exc.name}'"},
    )


async def identifier_resolution_exception_handler(
    request: Request,
    exc: IdentifierResolutionException,
):
    """Custom exception handler for IdentifierResolutionException.

    Args:
        request (Request): The FastAPI Request object.
        exc (IdentifierResolutionException): The exception instance.

    Returns:
        JSONResponse: A JSON response containing error details.
    """
    logger.warning("Could not resolve identifier %r: %s", exc.identifier, exc.reason)
    return JSONResponse(
        status_code=422,
        content={
            "detail": f"Could not resolve '{exc.identifier}' to a chemical structure: {exc.reason}",
        },
    )


async def ambiguous_identifier_exception_handler(
    request: Request,
    exc: AmbiguousIdentifierException,
):
    """Custom exception handler for AmbiguousIdentifierException.

    Args:
        request (Request): The FastAPI Request object.
        exc (AmbiguousIdentifierException): The exception instance.

    Returns:
        JSONResponse: A JSON response listing the candidate compounds.
    """
    logger.info(
        "Ambiguous identifier %r (%s) matched %s compounds",
        exc.identifier,
        exc.input_type,
        exc.total_matches,
    )
    return JSONResponse(
        status_code=422,
        content={
            "detail": (
                f"'{exc.identifier}' matches at least {exc.total_matches} compounds "
                f"in PubChem (showing the first {len(exc.candidates)}). Pick one of "
                "the candidates below and send its SMILES instead."
            ),
            "input": exc.identifier,
            "input_type": exc.input_type,
            "total_matches": exc.total_matches,
            "candidates": exc.candidates,
        },
    )


async def resolver_unavailable_exception_handler(
    request: Request,
    exc: ResolverUnavailableException,
):
    """Custom exception handler for ResolverUnavailableException.

    Args:
        request (Request): The FastAPI Request object.
        exc (ResolverUnavailableException): The exception instance.

    Returns:
        JSONResponse: A JSON response containing error details.
    """
    logger.warning(
        "%s unreachable while resolving %r",
        exc.service,
        exc.identifier,
    )
    return JSONResponse(
        status_code=503,
        content={
            "detail": (
                f"{exc.service} is unavailable, so '{exc.identifier}' could not be "
                "resolved. Retry later or send a SMILES string instead."
            ),
        },
        headers={"Retry-After": "30"},
    )
