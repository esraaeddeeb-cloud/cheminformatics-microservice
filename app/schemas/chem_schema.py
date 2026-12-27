from __future__ import annotations

from typing import Any

from pydantic import BaseModel, ConfigDict, Field


class GenerateStereoisomersResponse(BaseModel):
    """Represents a response containing enumerated stereo isomers for a molecule.

    Properties:
    - stereoisomers (list[str]): A list of stereoisomer SMILES strings.
    """

    stereoisomers: list[str] = Field(
        ...,
        title="Stereoisomers",
        description="A list of stereoisomer SMILES strings.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                    "message": "Success",
                    "output": '["Cn1c(=O)c2c(ncn2C)n(C)c1=O"]',
                },
            ],
        }
    )


class GenerateDescriptorsResponse(BaseModel):
    """Represents a successful response containing descriptors for a molecule.

    Properties:
    - descriptors (dict): A dictionary of descriptors and their values.
    """

    descriptors: dict[str, Any] = Field(
        ...,
        title="Descriptors",
        description="A dictionary of descriptors and their values.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                    "message": "Success",
                    "output": "a defined set of moleculare descriptors calculated",
                },
            ],
        }
    )


class GenerateMultipleDescriptorsResponse(BaseModel):
    """Represents a response containing multiple descriptors for a list of SMILES strings.

    Properties:
    - descriptors (dict): A dictionary with each SMILES as the key and the corresponding descriptors as the value.
    """

    descriptors: dict[str, Any] = Field(
        ...,
        title="Descriptors",
        description="A dictionary with each SMILES as the key and the corresponding descriptors as the value.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C, CC1(C)OC2COC3(COS(N)(=O)=O)OC(C)(C)OC3C2O1",
                    "message": "Success",
                    "output": '{"CN1C=NC2=C1C(=O)N(C(=O)N2C)C": {"A set of calculated molecular descriptors"},"CC1(C)OC2COC3(COS(N)(=O)=O)OC(C)(C)OC3C2O1": {"A set of calculated molecular descriptors"}}',
                },
            ],
        }
    )


class GenerateHOSECodeResponse(BaseModel):
    """Represents a response containing HOSE codes for a molecule.

    Properties:
    - hose_codes (list[str]): A list of HOSE codes for each atom in the molecule.
    """

    hose_codes: list[str] = Field(
        ...,
        title="HOSE Codes",
        description="A list of HOSE codes for each atom in the molecule.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                    "message": "Success",
                    "output": '[  "C-4;N(//)",  "N-3;*C*CC(//)",  "C-3;*N*N(//)",  "N-2;*C*C(//)",  "C-3;*C*N*N(//)",  "C-3;*C*C*N(//)",  "C-3;=O*C*N(//)",  "O-1;=C(//)",  "N-3;*C*CC(//)",  "C-3;=O*N*N(//)",  "O-1;=C(//)",  "N-3;*C*CC(//)",  "C-4;N(//)"]',
                },
            ],
        }
    )


class GenerateStandardizeResponse(BaseModel):
    """Represents a response containing standardized molecule information.

    Properties:
    - standardized_mol (str): The standardized molblock of the molecule.
    - canonical_smiles (str): The canonical SMILES representation of the molecule.
    - inchi (str): The InChI representation of the molecule.
    - inchikey (str): The InChI-Key of the molecule.
    """

    standardized_mol: str = Field(
        ...,
        title="Standardized Molblock",
        description="The standardized molblock of the molecule.",
    )
    canonical_smiles: str = Field(
        ...,
        title="Canonical SMILES",
        description="The canonical SMILES representation of the molecule.",
    )
    inchi: str = Field(
        ...,
        title="InChI",
        description="The InChI representation of the molecule.",
    )
    inchikey: str = Field(
        ...,
        title="InChI-Key",
        description="The InChI-Key of the molecule.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": """
          CDK     09012310592D

          1  0  0  0  0  0  0  0  0  0999 V2000
            0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        M  END""",
                    "message": "Success",
                    "output": "Standardized Molblock, Canonical SMILES, InChI, InChI-Key",
                },
            ],
        }
    )


class NPlikelinessScoreResponse(BaseModel):
    """Represents a response containing the natural product likeness score.

    Properties:
    - np_score (float): The calculated natural product likeness score.
    """

    np_score: float = Field(
        ...,
        title="Natural Product Likeness Score",
        description="The calculated natural product likeness score.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                    "message": "Success",
                    "output": "-1.09",
                },
            ],
        }
    )


class TanimotoSimilarityResponse(BaseModel):
    """Represents the Tanimoto similarity index for a pair of SMILES strings.

    Properties:
    - similarity (float): The Tanimoto similarity index.
    """

    similarity: float = Field(
        ...,
        title="Tanimoto Similarity",
        description="The Tanimoto similarity index as a floating-point value.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CC1(C)OC2COC3(COS(N)(=O)=O)OC(C)(C)OC3C2O1,CC",
                    "message": "Success",
                    "output": "0.024390243902439025",
                },
            ],
        }
    )


class SimilarityResponse(BaseModel):
    """Similarity of a pair of molecules under a chosen fingerprint and metric.

    Properties:
    - similarity (float): The similarity coefficient.
    - metric (str): The coefficient that was applied.
    - fingerprinter (str): The fingerprint the score was derived from.
    - toolkit (str): The toolkit that generated the fingerprint.
    - molecules (list[str]): The SMILES actually compared, after any resolution.
    - warning (str | None): Set when the score is technically valid but not
      meaningful, e.g. a fingerprint that matched no feature at all.
    """

    similarity: float = Field(
        ...,
        title="Similarity",
        description=(
            "The similarity coefficient. Bounded to [0, 1] for every metric "
            "except mcconnaughey, which runs from -1 to 1."
        ),
    )
    metric: str = Field(..., title="Metric", description="The coefficient applied.")
    fingerprinter: str = Field(
        ...,
        title="Fingerprinter",
        description="The fingerprint the score was derived from.",
    )
    toolkit: str = Field(
        ...,
        title="Toolkit",
        description="The toolkit that generated the fingerprint.",
    )
    molecules: list[str] = Field(
        ...,
        title="Molecules",
        description="The SMILES strings compared, after any name resolution.",
    )
    warning: str | None = Field(
        default=None,
        title="Warning",
        description="Present when the score is valid but not meaningful.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C,CC(=O)Oc1ccccc1C(=O)O",
                    "message": "Success",
                    "output": {
                        "similarity": 0.16327,
                        "metric": "dice",
                        "fingerprinter": "ECFP",
                        "toolkit": "rdkit",
                        "molecules": [
                            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                            "CC(=O)Oc1ccccc1C(=O)O",
                        ],
                        "warning": None,
                    },
                },
            ],
        }
    )


class SimilarityMatrixResponse(BaseModel):
    """All-against-all similarity matrix for three or more molecules.

    Properties:
    - similarity_matrix (list[list[float]]): The square matrix of scores.
    - metric (str): The coefficient that was applied.
    - fingerprinter (str): The fingerprint the scores were derived from.
    - toolkit (str): The toolkit that generated the fingerprints.
    - molecules (list[str]): The SMILES compared, in matrix row order.
    - warning (str | None): Set when a score is valid but not meaningful.
    """

    similarity_matrix: list[list[float]] = Field(
        ...,
        title="Similarity Matrix",
        description=(
            "The square matrix of similarity scores. Row and column order "
            "follows the molecules field."
        ),
    )
    metric: str = Field(..., title="Metric", description="The coefficient applied.")
    fingerprinter: str = Field(
        ...,
        title="Fingerprinter",
        description="The fingerprint the scores were derived from.",
    )
    toolkit: str = Field(
        ...,
        title="Toolkit",
        description="The toolkit that generated the fingerprints.",
    )
    molecules: list[str] = Field(
        ...,
        title="Molecules",
        description="The SMILES strings compared, in matrix row order.",
    )
    warning: str | None = Field(
        default=None,
        title="Warning",
        description="Present when a score is valid but not meaningful.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CCC,CC,CCC",
                    "message": "Success",
                    "output": {
                        "similarity_matrix": [
                            [1.0, 0.2, 1.0],
                            [0.2, 1.0, 0.2],
                            [1.0, 0.2, 1.0],
                        ],
                        "metric": "tanimoto",
                        "fingerprinter": "ECFP",
                        "toolkit": "rdkit",
                        "molecules": ["CCC", "CC", "CCC"],
                        "warning": None,
                    },
                },
            ],
        }
    )


class MCSMoleculeMatch(BaseModel):
    """Where the maximum common substructure sits inside one input molecule.

    Properties:
    - smiles (str): Canonical SMILES of the molecule.
    - num_atoms (int): Heavy atom count of the molecule.
    - num_bonds (int): Bond count of the molecule.
    - atom_indices (list[int]): 0-based atom indices of the shared core, ready
      to pass to the depiction endpoints as atomIds.
    - bond_indices (list[int]): 0-based bond indices of the shared core.
    """

    smiles: str = Field(..., title="SMILES", description="Canonical SMILES.")
    num_atoms: int = Field(..., title="Atoms", description="Heavy atom count.")
    num_bonds: int = Field(..., title="Bonds", description="Bond count.")
    atom_indices: list[int] = Field(
        ...,
        title="Atom Indices",
        description="0-based atom indices of the shared core.",
    )
    bond_indices: list[int] = Field(
        ...,
        title="Bond Indices",
        description="0-based bond indices of the shared core.",
    )


class MCSResponse(BaseModel):
    """The maximum common substructure shared by two or more molecules.

    Properties:
    - smarts (str): SMARTS pattern of the shared core, empty when there is none.
    - num_atoms (int): Atom count of the shared core.
    - num_bonds (int): Bond count of the shared core.
    - canceled (bool): True when the search hit its timeout and the core
      returned is the best one found so far rather than the proven maximum.
    - atom_similarity (float): MCS-based Tanimoto over atom counts.
    - bond_similarity (float): MCS-based Tanimoto over bond counts.
    - molecules (list[MCSMoleculeMatch]): Per-input match, in input order.
    """

    smarts: str = Field(
        ...,
        title="SMARTS",
        description="SMARTS pattern of the shared core, empty when there is none.",
    )
    num_atoms: int = Field(
        ..., title="Atoms", description="Atom count of the shared core."
    )
    num_bonds: int = Field(
        ..., title="Bonds", description="Bond count of the shared core."
    )
    canceled: bool = Field(
        ...,
        title="Canceled",
        description=(
            "True when the search hit its timeout, so the core returned is the "
            "best found so far rather than the proven maximum."
        ),
    )
    atom_similarity: float = Field(
        ...,
        title="Atom Similarity",
        description=(
            "MCS-based Tanimoto over atom counts: |MCS| / (sum of atom counts "
            "- (n - 1) * |MCS|), which for a pair is |MCS| / (|A| + |B| - |MCS|)."
        ),
    )
    bond_similarity: float = Field(
        ...,
        title="Bond Similarity",
        description="The same coefficient computed over bond counts.",
    )
    molecules: list[MCSMoleculeMatch] = Field(
        ...,
        title="Molecules",
        description="Per-input match of the shared core, in input order.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C,CN1C(=O)N(C)c2nc[nH]c2C1=O",
                    "message": "Success",
                    "output": {
                        "smarts": "[#6&!R]-&!@[#7]1:&@[#6](=&!@[#8&!R])...",
                        "num_atoms": 13,
                        "num_bonds": 14,
                        "canceled": False,
                        "atom_similarity": 0.92857,
                        "bond_similarity": 0.93333,
                        "molecules": [
                            {
                                "smiles": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
                                "num_atoms": 14,
                                "num_bonds": 15,
                                "atom_indices": [13, 8, 9, 10, 11, 12, 4, 5, 6, 7],
                                "bond_indices": [12, 8, 9, 10, 11, 13, 4, 5, 6],
                            },
                        ],
                    },
                },
            ],
        }
    )


class TanimotoMatrixResponse(BaseModel):
    """Response model for Tanimoto similarity matrix.

    Attributes:
    - similarity_matrix (list[list[float]]): A 2D list representing the Tanimoto similarity matrix.
      Each inner list corresponds to a row in the matrix, and each value inside the inner list
      represents the similarity score between two molecules.
    """

    similarity_matrix: list[list[float]] = Field(
        ...,
        title="Tanimoto Similarities",
        description="The Tanimoto similarities as a 2D list representing the Tanimoto similarity matrix.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CCC,CC,CCC",
                    "message": "Success",
                    "output": "[[1.0, 0.2, 1.0], [0.2, 1.0, 0.2], [1.0, 0.2, 1.0]]",
                },
            ],
        }
    )


class FilteredMoleculesResponse(BaseModel):
    """Represents a response containing standardized molecule information.

    Properties:
    - filtered_smiles (str): The canonical SMILES representation of the molecule.
    - filters (str): Set of filtered values with True/False flag
    """

    filtered_smiles: str = Field(
        ...,
        title="Filtered SMILES",
        description="The SMILES representation of the molecule.",
    )
    filters: str = Field(
        ...,
        title="filters",
        description="Set of filtered values with True/False flag",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": """CCCCCCC""",
                    "message": "Success",
                    "output": "Filtered SMILES, filters",
                },
            ],
        }
    )


class GenerateFunctionalGroupResponse(BaseModel):
    """Represents a response containing a list of identified functional groups in the molecule.

    Properties:
    - functional_groups (list[str]): a list of identified functional groups in the molecule
    """

    functional_groups: list[str] = Field(
        ...,
        title="FunctionalGroups",
        description="A list of identified functional groups.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                    "message": "Success",
                    "output": """[IFG(atomIds=(1,), atoms='n', type='cn(c)C'),
 IFG(atomIds=(3,), atoms='n', type='cnc'),
 IFG(atomIds=(7,), atoms='O', type='c=O'),
 IFG(atomIds=(8,), atoms='n', type='cn(c)C'),
 IFG(atomIds=(10,), atoms='O', type='c=O'),
 IFG(atomIds=(11,), atoms='n', type='cn(c)C')]""",
                },
            ],
        }
    )


class StandarizedTautomerResponse(BaseModel):
    """Represents a response containing standardized tautomer for a molecule.

    Properties:
    - tautomer (str): Standardized Tautomer SMILES string
    """

    tautomer: str = Field(
        ...,
        title="Tautomer",
        description="Standardized Tautomer SMILES string.",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
                    "message": "Success",
                    "output": "CN1C(=O)C2=C(N=CN2C)N(C)C1=O",
                },
            ],
        }
    )


class FixRadicalsResponse(BaseModel):
    """Represents a response containing fixed radical molecule.

    Properties:
    - fixed_smiles (str): Canonical SMILES string with radicals fixed
    - radicals_detected (int): Number of radicals detected in the molecule
    - radicals_fixed (int): Number of radicals successfully fixed
    """

    fixed_smiles: str = Field(
        ...,
        title="Fixed SMILES",
        description="Canonical SMILES string with radicals fixed.",
    )
    radicals_detected: int = Field(
        ...,
        title="Radicals Detected",
        description="Number of single electron radicals detected in the molecule.",
    )
    radicals_fixed: int = Field(
        ...,
        title="Radicals Fixed",
        description="Number of radicals successfully fixed (C, N, O only).",
    )

    model_config = ConfigDict(
        json_schema_extra={
            "examples": [
                {
                    "input": "[CH3]",
                    "message": "Success",
                    "output": {
                        "fixed_smiles": "C",
                        "radicals_detected": 1,
                        "radicals_fixed": 1,
                    },
                },
                {
                    "input": "CC[CH2]",
                    "message": "Success",
                    "output": {
                        "fixed_smiles": "CCC",
                        "radicals_detected": 1,
                        "radicals_fixed": 1,
                    },
                },
            ],
        }
    )
