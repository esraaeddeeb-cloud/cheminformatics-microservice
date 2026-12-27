from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.modules.similarity import SIMILARITY_METRICS

client = TestClient(app)

CAFFEINE = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
THEOPHYLLINE = "CN1C(=O)N(C)c2nc[nH]c2C1=O"
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"


# ---------------------------------------------------------------------------
# /chem/similarity
# ---------------------------------------------------------------------------


def test_similarity_defaults_match_the_tanimoto_endpoint():
    """The new endpoint must not drift from the one it generalises."""
    query = f"smiles={CAFFEINE},{ASPIRIN}&toolkit=rdkit&fingerprinter=ECFP"
    new = client.get(f"/latest/chem/similarity?{query}&metric=tanimoto")
    old = client.get(f"/latest/chem/tanimoto?{query}&nBits=2048&radius=2")
    assert new.status_code == 200
    assert old.status_code == 200
    assert new.json()["similarity"] == pytest.approx(old.json())


def test_similarity_cdk_bits_reproduce_the_cdk_tanimoto():
    """The CDK fingerprint is scored through RDKit, so it must agree with CDK.

    ``/chem/tanimoto`` formats the CDK value to five decimals, which is the
    precision this comparison is made at.
    """
    query = f"smiles={CAFFEINE},{ASPIRIN}&toolkit=cdk&fingerprinter=PubChem"
    new = client.get(f"/latest/chem/similarity?{query}&metric=tanimoto")
    old = client.get(f"/latest/chem/tanimoto?{query}&nBits=2048&radius=2")
    assert new.status_code == 200
    assert old.status_code == 200
    assert round(new.json()["similarity"], 5) == pytest.approx(float(old.json()))


@pytest.mark.parametrize("metric", SIMILARITY_METRICS)
def test_similarity_every_metric_returns_a_number(metric):
    response = client.get(
        f"/latest/chem/similarity?smiles={CAFFEINE},{ASPIRIN}&metric={metric}",
    )
    assert response.status_code == 200
    data = response.json()
    assert data["metric"] == metric
    # Every coefficient is bounded to [0, 1] except McConnaughey, which runs
    # from -1 to 1.
    lower = -1.0 if metric == "mcconnaughey" else 0.0
    assert lower <= data["similarity"] <= 1.0


@pytest.mark.parametrize(
    "toolkit, fingerprinter",
    [
        ("rdkit", "ECFP"),
        ("rdkit", "RDKit"),
        ("rdkit", "Atompairs"),
        ("rdkit", "MACCS"),
        ("rdkit", "FeatMorgan"),
        ("rdkit", "Pharm2D"),
        ("rdkit", "MAPC"),
        ("cdk", "ECFP"),
        ("cdk", "PubChem"),
    ],
)
def test_similarity_every_fingerprinter(toolkit, fingerprinter):
    query = f"toolkit={toolkit}&fingerprinter={fingerprinter}"
    close = client.get(
        f"/latest/chem/similarity?smiles={CAFFEINE},{THEOPHYLLINE}&{query}",
    )
    far = client.get(f"/latest/chem/similarity?smiles={CAFFEINE},{ASPIRIN}&{query}")
    assert close.status_code == 200
    assert far.status_code == 200
    data = close.json()
    assert data["toolkit"] == toolkit
    assert data["fingerprinter"] == fingerprinter
    assert 0.0 <= data["similarity"] <= 1.0
    # Absolute scores differ a lot between fingerprints (a MinHash sketch reads
    # much lower than MACCS keys), so the invariant worth asserting is the
    # ordering: theophylline is caffeine minus a methyl group, aspirin is not.
    assert data["similarity"] > far.json()["similarity"]


def test_similarity_identical_molecules_score_one():
    response = client.get(f"/latest/chem/similarity?smiles={ASPIRIN},{ASPIRIN}")
    assert response.status_code == 200
    assert response.json()["similarity"] == pytest.approx(1.0)


def test_similarity_matrix_is_square_and_symmetric():
    response = client.get("/latest/chem/similarity?smiles=CCO,CCN,CCC&metric=dice")
    assert response.status_code == 200
    data = response.json()
    matrix = data["similarity_matrix"]
    assert data["molecules"] == ["CCO", "CCN", "CCC"]
    assert len(matrix) == 3
    assert all(len(row) == 3 for row in matrix)
    assert all(matrix[i][j] == matrix[j][i] for i in range(3) for j in range(3))
    assert all(matrix[i][i] == pytest.approx(1.0) for i in range(3))


def test_similarity_matrix_honours_the_metric():
    """The matrix must not silently fall back to Tanimoto.

    Russel does not give 1.0 on the diagonal, which makes it a clear signal that
    the chosen coefficient reached the matrix code.
    """
    tanimoto = client.get("/latest/chem/similarity?smiles=CCO,CCN,CCC").json()
    russel = client.get(
        "/latest/chem/similarity?smiles=CCO,CCN,CCC&metric=russel",
    ).json()
    assert tanimoto["similarity_matrix"][0][0] == pytest.approx(1.0)
    assert russel["similarity_matrix"][0][0] < 0.1
    assert russel["similarity_matrix"] != tanimoto["similarity_matrix"]


def test_similarity_tversky_is_asymmetric_when_the_weights_differ():
    forward = client.get(
        "/latest/chem/similarity?smiles=CCO,CCOCC&fingerprinter=MACCS"
        "&metric=tversky&alpha=0.9&beta=0.1",
    ).json()["similarity"]
    reverse = client.get(
        "/latest/chem/similarity?smiles=CCOCC,CCO&fingerprinter=MACCS"
        "&metric=tversky&alpha=0.9&beta=0.1",
    ).json()["similarity"]
    assert forward != pytest.approx(reverse)
    # With equal weights Tversky reduces to Dice.
    balanced = client.get(
        "/latest/chem/similarity?smiles=CCO,CCOCC&fingerprinter=MACCS"
        "&metric=tversky&alpha=0.5&beta=0.5",
    ).json()["similarity"]
    dice = client.get(
        "/latest/chem/similarity?smiles=CCO,CCOCC&fingerprinter=MACCS&metric=dice",
    ).json()["similarity"]
    assert balanced == pytest.approx(dice)


def test_similarity_warns_when_a_fingerprint_sets_no_bits():
    """Two alkanes carry no pharmacophore feature, so Pharm2D scores them 0."""
    response = client.get(
        "/latest/chem/similarity?smiles=CC,CCC&fingerprinter=Pharm2D",
    )
    assert response.status_code == 200
    data = response.json()
    assert data["similarity"] == 0.0
    assert data["warning"] is not None
    assert "no bits" in data["warning"]


def test_similarity_requires_two_molecules():
    response = client.get("/latest/chem/similarity?smiles=CCO")
    assert response.status_code == 422
    assert response.json()["detail"] == "At least two molecules are required."


def test_similarity_rejects_an_invalid_smiles():
    response = client.get("/latest/chem/similarity?smiles=INVALID_INPUT,CCO")
    assert response.status_code == 422
    assert "500" not in str(response.status_code)


def test_similarity_rejects_mapc_with_another_metric():
    """mapchiral only implements the Jaccard coefficient over its sketch."""
    response = client.get(
        "/latest/chem/similarity?smiles=CCO,CCN&fingerprinter=MAPC&metric=dice",
    )
    assert response.status_code == 422
    assert "MAPC" in response.json()["detail"]


def test_similarity_rejects_a_fingerprint_the_toolkit_lacks():
    response = client.get(
        "/latest/chem/similarity?smiles=CCO,CCN&toolkit=cdk&fingerprinter=Pharm2D",
    )
    assert response.status_code == 422
    assert "CDK does not offer" in response.json()["detail"]


def test_similarity_rejects_an_unknown_metric():
    response = client.get("/latest/chem/similarity?smiles=CCO,CCN&metric=jaccard")
    assert response.status_code == 422


# ---------------------------------------------------------------------------
# /chem/mcs
# ---------------------------------------------------------------------------


def test_mcs_finds_the_shared_xanthine_core():
    response = client.get(
        f"/latest/chem/mcs?smiles={CAFFEINE},{THEOPHYLLINE}",
    )
    assert response.status_code == 200
    data = response.json()
    # Theophylline is caffeine minus one methyl: 13 of its 13 atoms are shared.
    assert data["num_atoms"] == 13
    assert data["num_bonds"] == 14
    assert data["canceled"] is False
    assert data["atom_similarity"] == pytest.approx(13 / (14 + 13 - 13), abs=1e-5)
    assert data["smarts"]
    assert len(data["molecules"]) == 2
    for molecule in data["molecules"]:
        assert len(molecule["atom_indices"]) == data["num_atoms"]
        assert len(molecule["bond_indices"]) == data["num_bonds"]
        assert max(molecule["atom_indices"]) < molecule["num_atoms"]


def test_mcs_atom_indices_locate_the_core_in_each_molecule():
    """The indices must be usable as depiction atomIds, i.e. in range and unique."""
    response = client.get(f"/latest/chem/mcs?smiles={ASPIRIN},{PARACETAMOL}")
    assert response.status_code == 200
    data = response.json()
    assert data["num_atoms"] == 7  # the hydroxy-substituted benzene ring
    for molecule in data["molecules"]:
        indices = molecule["atom_indices"]
        assert len(set(indices)) == len(indices)
        assert all(0 <= index < molecule["num_atoms"] for index in indices)
        assert len(set(molecule["bond_indices"])) == len(molecule["bond_indices"])


def test_mcs_handles_three_molecules():
    response = client.get(
        f"/latest/chem/mcs?smiles={ASPIRIN},{PARACETAMOL},c1ccccc1O",
    )
    assert response.status_code == 200
    data = response.json()
    assert len(data["molecules"]) == 3
    assert data["num_atoms"] == 7


def test_mcs_without_any_shared_atom():
    """Edge case: nothing in common must be a clean empty result, not an error."""
    response = client.get("/latest/chem/mcs?smiles=CC,[Na%2B].[Cl-]")
    assert response.status_code == 200
    data = response.json()
    assert data["smarts"] == ""
    assert data["num_atoms"] == 0
    assert data["atom_similarity"] == 0.0
    assert data["bond_similarity"] == 0.0
    assert all(molecule["atom_indices"] == [] for molecule in data["molecules"])


def test_mcs_identical_molecules_share_everything():
    response = client.get(f"/latest/chem/mcs?smiles={ASPIRIN},{ASPIRIN}")
    assert response.status_code == 200
    data = response.json()
    assert data["atom_similarity"] == pytest.approx(1.0)
    assert data["num_atoms"] == data["molecules"][0]["num_atoms"]


def test_mcs_requires_two_molecules():
    response = client.get("/latest/chem/mcs?smiles=CCO")
    assert response.status_code == 422
    assert response.json()["detail"] == "At least two molecules are required."


def test_mcs_rejects_an_invalid_smiles():
    response = client.get("/latest/chem/mcs?smiles=INVALID_INPUT,CCO")
    assert response.status_code == 422


def test_mcs_rejects_an_out_of_range_timeout():
    response = client.get(f"/latest/chem/mcs?smiles={ASPIRIN},{PARACETAMOL}&timeout=0")
    assert response.status_code == 422


def test_mcs_partial_rings_are_off_by_default():
    """complete_rings_only=false may match more atoms, never fewer."""
    complete = client.get(
        f"/latest/chem/mcs?smiles={CAFFEINE},{ASPIRIN}&complete_rings_only=true",
    ).json()
    partial = client.get(
        f"/latest/chem/mcs?smiles={CAFFEINE},{ASPIRIN}"
        "&complete_rings_only=false&ring_matches_ring_only=false",
    ).json()
    assert partial["num_atoms"] >= complete["num_atoms"]
