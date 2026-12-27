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
        "6 seconds; a molecular formula matching several compounds returns 422 "
        "with the candidate list instead of silently picking one. Resolution "
        "details are reported in the X-Resolved-* response headers."
    ),
)
