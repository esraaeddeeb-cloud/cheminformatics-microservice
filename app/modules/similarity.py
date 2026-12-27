from __future__ import annotations

import logging
from typing import Any
from typing import Dict
from typing import List
from typing import Optional
from typing import Sequence
from typing import Tuple

from rdkit import Chem
from rdkit import DataStructs
from rdkit.Chem import rdFMCS

from app.modules.toolkits.cdk_wrapper import get_cdk_fingerprint_bits
from app.modules.toolkits.rdkit_wrapper import get_rdkit_fingerprint

logger = logging.getLogger(__name__)

#: Similarity coefficients RDKit ships, keyed by the name the API accepts.
#: Every one of them takes two bit vectors and returns a single number, so the
#: endpoints can swap the coefficient without touching the fingerprint code.
#: ``OnBitProjSimilarity`` is deliberately left out: it returns a pair of
#: projections rather than one score.
SIMILARITY_METRIC_FUNCTIONS = {
    "tanimoto": DataStructs.TanimotoSimilarity,
    "dice": DataStructs.DiceSimilarity,
    "cosine": DataStructs.CosineSimilarity,
    "sokal": DataStructs.SokalSimilarity,
    "russel": DataStructs.RusselSimilarity,
    "kulczynski": DataStructs.KulczynskiSimilarity,
    "mcconnaughey": DataStructs.McConnaugheySimilarity,
    "braunblanquet": DataStructs.BraunBlanquetSimilarity,
    "rogotgoldberg": DataStructs.RogotGoldbergSimilarity,
    "asymmetric": DataStructs.AsymmetricSimilarity,
    "allbit": DataStructs.AllBitSimilarity,
    # Tversky is parameterised, so it is dispatched separately below.
    "tversky": None,
}

#: Metric names in the order the OpenAPI schema should list them.
SIMILARITY_METRICS: Tuple[str, ...] = tuple(SIMILARITY_METRIC_FUNCTIONS)

#: Fingerprints available per toolkit. CDK offers its own two fingerprinters;
#: every RDKit fingerprint comes from :func:`get_rdkit_fingerprint`, except
#: MAPC, which is a MinHash sketch rather than a bit vector.
RDKIT_FINGERPRINTERS: Tuple[str, ...] = (
    "ECFP",
    "RDKit",
    "Atompairs",
    "MACCS",
    "FeatMorgan",
    "Pharm2D",
    "MAPC",
)
CDK_FINGERPRINTERS: Tuple[str, ...] = ("ECFP", "PubChem")

#: MAPC comes from ``mapchiral``, which only implements the Jaccard (Tanimoto)
#: coefficient over its MinHash sketch, so no other metric can be applied.
MAPC_ONLY_METRIC = "tanimoto"


class SimilarityError(ValueError):
    """Raised for an unusable combination of toolkit, fingerprint and metric."""


def calculate_similarity(
    fp1: Any,
    fp2: Any,
    metric: str = "tanimoto",
    alpha: float = 0.5,
    beta: float = 0.5,
) -> float:
    """Apply a similarity coefficient to a pair of fingerprints.

    Args:
        fp1: First fingerprint (ExplicitBitVect or SparseBitVect).
        fp2: Second fingerprint, of the same type and length as *fp1*.
        metric (str, optional): A key of :data:`SIMILARITY_METRIC_FUNCTIONS`.
            Defaults to "tanimoto".
        alpha (float, optional): Tversky weight on the features of the first
            molecule. Ignored by every other metric. Defaults to 0.5.
        beta (float, optional): Tversky weight on the features of the second
            molecule. Ignored by every other metric. Defaults to 0.5.

    Returns:
        float: The similarity. Every metric is bounded to [0, 1] except
        "mcconnaughey", which runs from -1 to 1. With alpha = beta = 0.5
        Tversky reduces to Dice, and with alpha = beta = 1 to Tanimoto.

    Raises:
        SimilarityError: If *metric* is not supported.
    """
    if metric == "tversky":
        return float(DataStructs.TverskySimilarity(fp1, fp2, alpha, beta))
    try:
        metric_function = SIMILARITY_METRIC_FUNCTIONS[metric]
    except KeyError:
        raise SimilarityError(f"Unsupported similarity metric: {metric}")
    return float(metric_function(fp1, fp2))


def _bits_to_explicit_vector(bits: Sequence[int], length: int):
    """Build an RDKit ExplicitBitVect from a list of set bit indices.

    Used to carry a CDK fingerprint over to RDKit's similarity coefficients.

    Args:
        bits (Sequence[int]): Indices of the bits that are set.
        length (int): Total length of the fingerprint.

    Returns:
        DataStructs.ExplicitBitVect: The equivalent RDKit bit vector.
    """
    vector = DataStructs.ExplicitBitVect(length)
    if bits:
        vector.SetBitsFromList(list(bits))
    return vector


def _mapc_sketch(molecule: Any, radius: int, nBits: int):
    """Return the MAPC MinHash sketch for a molecule.

    Imported lazily so that the dependency is only touched when MAPC is asked
    for.
    """
    from mapchiral.mapchiral import encode

    return encode(molecule, max_radius=radius, n_permutations=nBits, mapping=False)


def get_fingerprint(
    molecule: Any,
    toolkit: str = "rdkit",
    fingerprinter: str = "ECFP",
    radius: int = 2,
    nBits: int = 2048,
):
    """Return a fingerprint that RDKit's similarity coefficients can consume.

    Args:
        molecule: An RDKit Mol when *toolkit* is "rdkit", a CDK IAtomContainer
            when it is "cdk".
        toolkit (str, optional): "rdkit" or "cdk". Defaults to "rdkit".
        fingerprinter (str, optional): A member of :data:`RDKIT_FINGERPRINTERS`
            or :data:`CDK_FINGERPRINTERS`. Defaults to "ECFP".
        radius (int, optional): Atom-environment radius. For CDK this selects
            the ECFP variant and must be 2, 4 or 6. Defaults to 2.
        nBits (int, optional): Fingerprint length. Defaults to 2048.

    Returns:
        The fingerprint. MAPC returns a numpy MinHash sketch; everything else
        returns an RDKit bit vector.

    Raises:
        SimilarityError: If the fingerprinter is unknown to the toolkit.
    """
    if molecule is None:
        raise SimilarityError("Error reading SMILES string, please check again.")

    if toolkit == "cdk":
        if fingerprinter not in CDK_FINGERPRINTERS:
            raise SimilarityError(
                f"CDK does not offer the {fingerprinter} fingerprint. "
                f"Available: {', '.join(CDK_FINGERPRINTERS)}."
            )
        bits, length = get_cdk_fingerprint_bits(molecule, fingerprinter, radius, nBits)
        return _bits_to_explicit_vector(bits, length)

    if fingerprinter == "MAPC":
        return _mapc_sketch(molecule, radius, nBits)
    if fingerprinter not in RDKIT_FINGERPRINTERS:
        raise SimilarityError(
            f"RDKit does not offer the {fingerprinter} fingerprint. "
            f"Available: {', '.join(RDKIT_FINGERPRINTERS)}."
        )
    try:
        return get_rdkit_fingerprint(molecule, fingerprinter, radius, nBits)
    except ValueError as error:
        raise SimilarityError(str(error))


def _validate_combination(toolkit: str, fingerprinter: str, metric: str) -> None:
    """Reject a toolkit/fingerprint/metric combination that cannot be computed.

    Raises:
        SimilarityError: With a message naming what is not supported.
    """
    if metric not in SIMILARITY_METRIC_FUNCTIONS:
        raise SimilarityError(f"Unsupported similarity metric: {metric}")
    if fingerprinter == "MAPC" and metric != MAPC_ONLY_METRIC:
        raise SimilarityError(
            "The MAPC fingerprint is a MinHash sketch, for which mapchiral only "
            f"implements the Jaccard coefficient. Use metric={MAPC_ONLY_METRIC} "
            "or pick another fingerprint."
        )
    if toolkit == "cdk" and fingerprinter not in CDK_FINGERPRINTERS:
        raise SimilarityError(
            f"CDK does not offer the {fingerprinter} fingerprint. "
            f"Available: {', '.join(CDK_FINGERPRINTERS)}."
        )


def _empty_fingerprint_warning(
    fingerprints: Sequence[Any], fingerprinter: str
) -> Optional[str]:
    """Warn when a fingerprint set no bits at all.

    A molecule with no matching features yields an empty vector, and every
    coefficient then returns 0 — including for a molecule compared with itself.
    Reporting that is more useful than handing back a silent zero.
    """
    if fingerprinter == "MAPC":
        return None
    try:
        if any(fp.GetNumOnBits() == 0 for fp in fingerprints):
            return (
                f"The {fingerprinter} fingerprint set no bits for at least one "
                "molecule, so the score is 0 regardless of the molecules. "
                "Pharm2D needs pharmacophore features and MACCS needs matching "
                "keys; try ECFP or FeatMorgan for small or featureless inputs."
            )
    except AttributeError:  # pragma: no cover - defensive, all bit vectors have it
        return None
    return None


def get_similarity_pair(
    mol1: Any,
    mol2: Any,
    toolkit: str = "rdkit",
    fingerprinter: str = "ECFP",
    metric: str = "tanimoto",
    radius: int = 2,
    nBits: int = 2048,
    alpha: float = 0.5,
    beta: float = 0.5,
) -> Tuple[float, Optional[str]]:
    """Score one pair of molecules with the chosen fingerprint and metric.

    Args:
        mol1: First molecule object, parsed for *toolkit*.
        mol2: Second molecule object, parsed for *toolkit*.
        toolkit (str, optional): "rdkit" or "cdk". Defaults to "rdkit".
        fingerprinter (str, optional): Fingerprint to use. Defaults to "ECFP".
        metric (str, optional): Similarity coefficient. Defaults to "tanimoto".
        radius (int, optional): Atom-environment radius. Defaults to 2.
        nBits (int, optional): Fingerprint length. Defaults to 2048.
        alpha (float, optional): Tversky alpha. Defaults to 0.5.
        beta (float, optional): Tversky beta. Defaults to 0.5.

    Returns:
        tuple[float, str | None]: The similarity and a warning, if any.

    Raises:
        SimilarityError: For an unsupported combination or an unreadable input.
    """
    _validate_combination(toolkit, fingerprinter, metric)

    if fingerprinter == "MAPC":
        from mapchiral.mapchiral import jaccard_similarity

        sketch1 = get_fingerprint(mol1, toolkit, fingerprinter, radius, nBits)
        sketch2 = get_fingerprint(mol2, toolkit, fingerprinter, radius, nBits)
        return float(jaccard_similarity(sketch1, sketch2)), None

    fp1 = get_fingerprint(mol1, toolkit, fingerprinter, radius, nBits)
    fp2 = get_fingerprint(mol2, toolkit, fingerprinter, radius, nBits)
    warning = _empty_fingerprint_warning((fp1, fp2), fingerprinter)
    return calculate_similarity(fp1, fp2, metric, alpha, beta), warning


def get_similarity_matrix(
    molecules: Sequence[Any],
    toolkit: str = "rdkit",
    fingerprinter: str = "ECFP",
    metric: str = "tanimoto",
    radius: int = 2,
    nBits: int = 2048,
    alpha: float = 0.5,
    beta: float = 0.5,
) -> Tuple[List[List[float]], Optional[str]]:
    """Build the all-against-all similarity matrix for a list of molecules.

    Each fingerprint is generated once and each pair is scored once, so the
    cost is n fingerprints and n·(n-1)/2 comparisons. The older
    :func:`app.modules.all_descriptors.get_tanimoto_similarity` re-parses and
    re-fingerprints both molecules inside every cell, which for twenty inputs
    means 800 fingerprints instead of 20. That matters most for Pharm2D, whose
    fingerprint is the expensive part.

    Args:
        molecules (Sequence): Molecule objects parsed for *toolkit*.
        toolkit (str, optional): "rdkit" or "cdk". Defaults to "rdkit".
        fingerprinter (str, optional): Fingerprint to use. Defaults to "ECFP".
        metric (str, optional): Similarity coefficient. Defaults to "tanimoto".
        radius (int, optional): Atom-environment radius. Defaults to 2.
        nBits (int, optional): Fingerprint length. Defaults to 2048.
        alpha (float, optional): Tversky alpha. Defaults to 0.5.
        beta (float, optional): Tversky beta. Defaults to 0.5.

    Returns:
        tuple[list[list[float]], str | None]: The square matrix and a warning,
        if any.

    Raises:
        SimilarityError: For an unsupported combination or an unreadable input.
    """
    _validate_combination(toolkit, fingerprinter, metric)
    size = len(molecules)

    if fingerprinter == "MAPC":
        from mapchiral.mapchiral import jaccard_similarity

        sketches = [
            get_fingerprint(molecule, toolkit, fingerprinter, radius, nBits)
            for molecule in molecules
        ]
        matrix = [[0.0] * size for _ in range(size)]
        for i in range(size):
            matrix[i][i] = float(jaccard_similarity(sketches[i], sketches[i]))
            for j in range(i + 1, size):
                value = float(jaccard_similarity(sketches[i], sketches[j]))
                matrix[i][j] = matrix[j][i] = value
        return matrix, None

    fingerprints = [
        get_fingerprint(molecule, toolkit, fingerprinter, radius, nBits)
        for molecule in molecules
    ]
    matrix = [[0.0] * size for _ in range(size)]
    for i in range(size):
        # The diagonal is computed rather than assumed: Russel and Asymmetric
        # do not return 1.0 for a molecule compared with itself.
        matrix[i][i] = calculate_similarity(
            fingerprints[i], fingerprints[i], metric, alpha, beta
        )
        for j in range(i + 1, size):
            value = calculate_similarity(
                fingerprints[i], fingerprints[j], metric, alpha, beta
            )
            # Every supported coefficient except Tversky with alpha != beta is
            # symmetric, so the lower triangle is filled explicitly below.
            matrix[i][j] = value
            matrix[j][i] = (
                value
                if metric != "tversky" or alpha == beta
                else calculate_similarity(
                    fingerprints[j], fingerprints[i], metric, alpha, beta
                )
            )
    warning = _empty_fingerprint_warning(fingerprints, fingerprinter)
    return matrix, warning


def get_maximum_common_substructure(
    molecules: Sequence[Any],
    ring_matches_ring_only: bool = True,
    complete_rings_only: bool = True,
    timeout: int = 10,
) -> Dict[str, Any]:
    """Find the maximum common substructure (MCS) shared by two or more molecules.

    Unlike a fingerprint score, the MCS is the shared core itself: it comes back
    as a SMARTS pattern plus the atom and bond indices it matches in each input,
    which the depiction endpoints can highlight.

    Args:
        molecules (Sequence[Chem.Mol]): Two or more RDKit molecules.
        ring_matches_ring_only (bool, optional): Only match a ring atom to
            another ring atom. Defaults to True.
        complete_rings_only (bool, optional): Never return a partial ring, which
            keeps the result chemically meaningful. Implies
            *ring_matches_ring_only*. Defaults to True.
        timeout (int, optional): Seconds before the search gives up and returns
            the best core found so far, with ``canceled`` set. Defaults to 10.

    Returns:
        dict: ``smarts``, ``num_atoms``, ``num_bonds``, ``canceled``,
        ``atom_similarity``, ``bond_similarity`` and a ``molecules`` list with
        the per-input atom and bond indices of the match.

    Raises:
        SimilarityError: If fewer than two readable molecules are given.

    Note:
        ``atom_similarity`` generalises the MCS-based Tanimoto coefficient to n
        molecules as ``|MCS| / (Σ|Mᵢ| − (n−1)·|MCS|)``, which for a pair is the
        usual ``|MCS| / (|A| + |B| − |MCS|)``. ``bond_similarity`` is the same
        formula over bond counts. Both are 0.0 when the molecules share nothing.
    """
    if len(molecules) < 2:
        raise SimilarityError("At least two molecules are required.")
    if any(molecule is None for molecule in molecules):
        raise SimilarityError("Error reading SMILES string, please check again.")

    result = rdFMCS.FindMCS(
        list(molecules),
        timeout=timeout,
        ringMatchesRingOnly=ring_matches_ring_only,
        completeRingsOnly=complete_rings_only,
    )

    count = len(molecules)
    total_atoms = sum(molecule.GetNumAtoms() for molecule in molecules)
    total_bonds = sum(molecule.GetNumBonds() for molecule in molecules)
    atom_union = total_atoms - (count - 1) * result.numAtoms
    bond_union = total_bonds - (count - 1) * result.numBonds

    per_molecule: List[Dict[str, Any]] = []
    query = Chem.MolFromSmarts(result.smartsString) if result.smartsString else None
    for molecule in molecules:
        atom_indices: List[int] = []
        bond_indices: List[int] = []
        if query is not None:
            match = molecule.GetSubstructMatch(query)
            atom_indices = [int(index) for index in match]
            # Map the bonds of the MCS query itself, rather than every bond
            # between two matched atoms: a ring-closure bond can join two atoms
            # of the core without being part of the core.
            for bond in query.GetBonds():
                molecule_bond = molecule.GetBondBetweenAtoms(
                    match[bond.GetBeginAtomIdx()],
                    match[bond.GetEndAtomIdx()],
                )
                if molecule_bond is not None:
                    bond_indices.append(int(molecule_bond.GetIdx()))
        per_molecule.append(
            {
                "smiles": Chem.MolToSmiles(molecule),
                "num_atoms": molecule.GetNumAtoms(),
                "num_bonds": molecule.GetNumBonds(),
                "atom_indices": atom_indices,
                "bond_indices": bond_indices,
            }
        )

    return {
        "smarts": result.smartsString,
        "num_atoms": int(result.numAtoms),
        "num_bonds": int(result.numBonds),
        "canceled": bool(result.canceled),
        "atom_similarity": (
            round(result.numAtoms / atom_union, 5) if atom_union > 0 else 0.0
        ),
        "bond_similarity": (
            round(result.numBonds / bond_union, 5) if bond_union > 0 else 0.0
        ),
        "molecules": per_molecule,
    }
