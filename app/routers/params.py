from __future__ import annotations

from fastapi import Query

AUTO_DETECT_PARAM = Query(
    default=False,
    description=(
        "When true, auto-detect input format (SMILES, InChI, molblock, etc.) "
        "instead of assuming SMILES."
    ),
)

RESOLVE_NAMES_PARAM = Query(
    default=False,
    description=(
        "When true, also accept a trade or common name, a molecular formula, a "
        "CAS number, a PubChem CID or an InChIKey and resolve it to a structure "
        "via PubChem (implies auto_detect). Adds one external request of up to "
        "5 seconds; a molecular formula matching several compounds returns 422 "
        "with the candidate list instead of silently picking one. Resolution "
        "details are reported in the X-Resolved-* response headers."
    ),
)

RESOLVE_NAMES_BATCH_PARAM = Query(
    default=False,
    description=(
        "When true, each entry of the list may also be a trade or common name, "
        "a molecular formula, a CAS number, a PubChem CID or an InChIKey. "
        "Entries that are already a structure (SMILES, InChI, SELFIES, "
        "molblock, XYZ) or a systematic IUPAC name are resolved locally and "
        "cost nothing. The rest need PubChem: a batch makes at most 25 such "
        "lookups, within a 20 second budget in total, and an entry beyond "
        "either limit is reported with that reason instead of failing the "
        "whole batch. An entry that cannot be resolved, including a molecular "
        "formula matching several compounds, is reported next to that entry."
    ),
)
