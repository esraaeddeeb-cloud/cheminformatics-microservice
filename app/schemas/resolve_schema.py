from __future__ import annotations

from typing import List
from typing import Optional

from pydantic import BaseModel
from pydantic import ConfigDict
from pydantic import Field


class IdentifierCandidate(BaseModel):
    """One candidate compound for an ambiguous identifier."""

    cid: str = Field(..., title="CID", description="The PubChem Compound ID.")
    smiles: Optional[str] = Field(
        None,
        title="SMILES",
        description="Canonical SMILES of the candidate compound.",
    )
    name: Optional[str] = Field(
        None,
        title="Name",
        description="PubChem title (preferred name) of the candidate compound.",
    )
    pubchem_link: str = Field(
        ...,
        title="PubChem link",
        description="URL of the candidate's PubChem compound page.",
    )


class ResolveIdentifierResponse(BaseModel):
    """Response model for the identifier resolution endpoint."""

    input: str = Field(..., title="Input", description="The identifier as supplied.")
    input_type: Optional[str] = Field(
        None,
        title="Input type",
        description=(
            "Detected identifier type: smiles, inchi, selfies, molblock, xyz, "
            "iupac, name, formula, cas, cid or inchikey."
        ),
    )
    resolved_from: Optional[str] = Field(
        None,
        title="Resolved from",
        description=(
            "Which stage produced the structure: input (already a structure "
            "format), opsin (systematic IUPAC name) or pubchem."
        ),
    )
    smiles: Optional[str] = Field(
        None,
        title="SMILES",
        description="The resolved SMILES string, or null when ambiguous.",
    )
    cid: Optional[str] = Field(
        None,
        title="CID",
        description="PubChem Compound ID, when the structure came from PubChem.",
    )
    pubchem_link: Optional[str] = Field(
        None,
        title="PubChem link",
        description="URL of the resolved compound's PubChem page.",
    )
    ambiguous: bool = Field(
        False,
        title="Ambiguous",
        description=(
            "True when the identifier matches several compounds. The structure "
            "is then not resolved and the candidates have to be chosen from."
        ),
    )
    total_matches: int = Field(
        1,
        title="Total matches",
        description="Number of matching compounds found (capped at ten).",
    )
    candidates: List[IdentifierCandidate] = Field(
        default_factory=list,
        title="Candidates",
        description="Candidate compounds, only filled in for an ambiguous identifier.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "aspirin",
                    "input_type": "name",
                    "resolved_from": "pubchem",
                    "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
                    "cid": "2244",
                    "pubchem_link": "https://pubchem.ncbi.nlm.nih.gov/compound/2244",
                    "ambiguous": False,
                    "total_matches": 1,
                    "candidates": [],
                },
            ],
        }
    )
