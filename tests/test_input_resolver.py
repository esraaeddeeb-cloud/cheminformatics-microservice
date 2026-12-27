from __future__ import annotations

from unittest.mock import MagicMock
from unittest.mock import patch

import pytest
from fastapi.testclient import TestClient
from requests.exceptions import ConnectTimeout
from requests.exceptions import HTTPError
from rdkit import Chem

from app.exception_handlers import AmbiguousIdentifierException
from app.exception_handlers import IdentifierResolutionException
from app.exception_handlers import ResolverUnavailableException
from app.main import app
from app.modules import input_resolver
from app.modules.input_resolver import BatchResolutionBudget
from app.modules.input_resolver import _resolve_cached
from app.modules.input_resolver import resolve_identifier
from app.modules.toolkits.helpers import resolve_input_smiles

client = TestClient(app)

ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"
CAFFEINE_SMILES = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
# A stereocentre that has to survive the resolution round trip.
L_ALANINE_SMILES = "C[C@@H](C(=O)O)N"


@pytest.fixture(autouse=True)
def clear_resolver_cache():
    """Keep resolutions from leaking between tests."""
    _resolve_cached.cache_clear()
    yield
    _resolve_cached.cache_clear()


@pytest.fixture
def pubchem():
    """Patch the resolver's PubChem client with a mock."""
    with patch.object(input_resolver, "_resolver_client") as mock_client:
        mock_client.detect_input_type.side_effect = (
            input_resolver.PubChemClient.detect_input_type.__get__(mock_client)
        )
        yield mock_client


class TestLocalResolution:
    """Inputs that resolve without any network call."""

    def test_smiles_passes_through_untouched(self, pubchem):
        result = resolve_identifier(CAFFEINE_SMILES)
        assert result.smiles == CAFFEINE_SMILES
        assert result.input_type == "smiles"
        assert result.resolved_from == "input"
        assert result.cid is None
        pubchem.get_cids.assert_not_called()

    def test_stereochemistry_is_preserved(self, pubchem):
        result = resolve_identifier(L_ALANINE_SMILES)
        assert result.smiles == L_ALANINE_SMILES
        assert Chem.FindMolChiralCenters(
            Chem.MolFromSmiles(result.smiles),
            useLegacyImplementation=False,
        ) == [(1, "S")]
        pubchem.get_cids.assert_not_called()

    def test_inchi_is_converted_locally(self, pubchem):
        inchi = Chem.MolToInchi(Chem.MolFromSmiles(CAFFEINE_SMILES))
        result = resolve_identifier(inchi)
        assert result.input_type == "inchi"
        assert result.resolved_from == "input"
        assert Chem.MolToSmiles(Chem.MolFromSmiles(result.smiles)) == Chem.MolToSmiles(
            Chem.MolFromSmiles(CAFFEINE_SMILES)
        )
        pubchem.get_cids.assert_not_called()

    def test_systematic_iupac_name_uses_opsin(self, pubchem):
        result = resolve_identifier("ethanol")
        assert result.input_type == "iupac"
        assert result.resolved_from == "opsin"
        assert Chem.MolToSmiles(Chem.MolFromSmiles(result.smiles)) == "CCO"
        pubchem.get_cids.assert_not_called()

    def test_empty_input_raises(self, pubchem):
        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("   ")
        pubchem.get_cids.assert_not_called()

    def test_offline_mode_refuses_trade_name(self, pubchem):
        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("Panadol", use_pubchem=False)
        pubchem.get_cids.assert_not_called()


class TestPubChemResolution:
    """Inputs that need the PubChem fallback."""

    def test_trade_name_resolves(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        result = resolve_identifier("Panadol")

        assert result.smiles == ASPIRIN_SMILES
        assert result.input_type == "name"
        assert result.resolved_from == "pubchem"
        assert result.cid == "2244"
        assert result.pubchem_link.endswith("/compound/2244")

    def test_cas_number_resolves(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        result = resolve_identifier("50-78-2")

        assert result.input_type == "cas"
        assert result.smiles == ASPIRIN_SMILES

    def test_resolution_is_cached(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        resolve_identifier("Panadol")
        resolve_identifier("Panadol")

        assert pubchem.get_cids.call_count == 1

    def test_stereochemistry_survives_pubchem_resolution(self, pubchem):
        pubchem.get_cids.return_value = ["5950"]
        pubchem.get_smiles_by_cid.return_value = L_ALANINE_SMILES

        result = resolve_identifier("L-alanine")

        mol = Chem.MolFromSmiles(result.smiles)
        assert mol is not None
        assert Chem.FindMolChiralCenters(mol, useLegacyImplementation=False) == [
            (1, "S"),
        ]

    def test_unknown_name_raises_resolution_error(self, pubchem):
        pubchem.get_cids.return_value = None

        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("Notacompoundname")

    def test_unusable_structure_raises_resolution_error(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = "not-a-smiles"

        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("Panadol")

    def test_unknown_name_404_is_not_reported_as_unavailable(self, pubchem):
        """PubChem answers an unknown identifier with 404 (PUGREST.NotFound).

        raise_for_status turns that into an HTTPError, which is a
        RequestException, so it must not be mistaken for an outage.
        """
        pubchem.get_cids.side_effect = HTTPError(
            "404 Client Error: PUGREST.NotFound",
            response=MagicMock(status_code=404),
        )

        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("Notacompoundname")

    def test_malformed_identifier_400_is_not_reported_as_unavailable(self, pubchem):
        pubchem.get_cids.side_effect = HTTPError(
            "400 Client Error: PUGREST.BadRequest",
            response=MagicMock(status_code=400),
        )

        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("Notacompoundname")

    def test_server_error_is_reported_as_unavailable(self, pubchem):
        pubchem.get_cids.side_effect = HTTPError(
            "500 Server Error",
            response=MagicMock(status_code=500),
        )

        with pytest.raises(ResolverUnavailableException):
            resolve_identifier("Panadol")

    def test_cid_lookup_404_is_not_reported_as_unavailable(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.side_effect = HTTPError(
            "404 Client Error: PUGREST.NotFound",
            response=MagicMock(status_code=404),
        )

        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("Panadol")

    def test_network_failure_raises_unavailable(self, pubchem):
        pubchem.get_cids.side_effect = ConnectTimeout("timed out")

        with pytest.raises(ResolverUnavailableException):
            resolve_identifier("Panadol")

    def test_network_failure_is_not_cached(self, pubchem):
        pubchem.get_cids.side_effect = ConnectTimeout("timed out")

        with pytest.raises(ResolverUnavailableException):
            resolve_identifier("Panadol")
        with pytest.raises(ResolverUnavailableException):
            resolve_identifier("Panadol")

        assert pubchem.get_cids.call_count == 2


class TestNamesThatLookLikeFormulas:
    """A name in capitals ("PANADOL") matches PubChem's formula pattern."""

    @staticmethod
    def _by_type(answers):
        """Answer get_cids differently depending on the type it is asked for."""

        def _get_cids(value, input_type=None, raise_on_error=False):
            answer = answers.get(input_type)
            if isinstance(answer, Exception):
                raise answer
            return answer

        return _get_cids

    def test_uppercase_name_falls_back_to_a_name_search(self, pubchem):
        pubchem.get_cids.side_effect = self._by_type(
            {"formula": None, "name": ["1983"]}
        )
        pubchem.get_smiles_by_cid.return_value = "CC(=O)NC1=CC=C(C=C1)O"

        result = resolve_identifier("PANADOL")

        assert result.smiles == "CC(=O)NC1=CC=C(C=C1)O"
        assert result.input_type == "name"
        assert result.cid == "1983"
        assert [call.args[1] for call in pubchem.get_cids.call_args_list] == [
            "formula",
            "name",
        ]

    def test_uppercase_name_falls_back_after_a_404(self, pubchem):
        pubchem.get_cids.side_effect = self._by_type(
            {
                "formula": HTTPError(
                    "404 Client Error: PUGREST.NotFound",
                    response=MagicMock(status_code=404),
                ),
                "name": ["2244"],
            }
        )
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        result = resolve_identifier("ASPIRIN")

        assert result.smiles == ASPIRIN_SMILES
        assert result.input_type == "name"

    def test_lowercase_spelling_resolves_the_same_way(self, pubchem):
        pubchem.get_cids.side_effect = self._by_type(
            {"formula": None, "name": ["1983"]}
        )
        pubchem.get_smiles_by_cid.return_value = "CC(=O)NC1=CC=C(C=C1)O"

        assert (
            resolve_identifier("PANADOL").smiles == resolve_identifier("Panadol").smiles
        )

    def test_an_outage_is_not_retried_as_a_name(self, pubchem):
        pubchem.get_cids.side_effect = self._by_type(
            {
                "formula": HTTPError(
                    "500 Server Error",
                    response=MagicMock(status_code=500),
                ),
            }
        )

        with pytest.raises(ResolverUnavailableException):
            resolve_identifier("PANADOL")

        assert pubchem.get_cids.call_count == 1

    def test_a_real_formula_is_still_ambiguous(self, pubchem):
        pubchem.get_cids.side_effect = self._by_type(
            {"formula": ["2244", "962", "5793"]}
        )

        with pytest.raises(AmbiguousIdentifierException):
            resolve_identifier("C9H8O4")

        assert pubchem.get_cids.call_count == 1

    def test_unknown_in_both_searches_raises_resolution_error(self, pubchem):
        pubchem.get_cids.side_effect = self._by_type({"formula": None, "name": None})

        with pytest.raises(IdentifierResolutionException):
            resolve_identifier("PANADOX")

        assert pubchem.get_cids.call_count == 2


class TestAmbiguousIdentifiers:
    """A molecular formula matches many compounds and must not be guessed."""

    def test_formula_with_several_matches_raises(self, pubchem):
        pubchem.get_cids.return_value = ["2244", "3715", "5161"]
        pubchem.get_properties_by_cids.return_value = [
            {"CID": 2244, "SMILES": ASPIRIN_SMILES, "Title": "Aspirin"},
            {"CID": 3715, "SMILES": "CC(=O)OC1=CC=CC=C1C(=O)O", "Title": "Other"},
        ]

        with pytest.raises(AmbiguousIdentifierException) as excinfo:
            resolve_identifier("C9H8O4")

        exc = excinfo.value
        assert exc.input_type == "formula"
        assert exc.total_matches == 3
        assert len(exc.candidates) == 3
        assert exc.candidates[0]["cid"] == "2244"
        assert exc.candidates[0]["name"] == "Aspirin"
        assert exc.candidates[0]["smiles"] == ASPIRIN_SMILES
        assert exc.candidates[2]["smiles"] is None
        pubchem.get_smiles_by_cid.assert_not_called()

    def test_formula_with_one_match_resolves(self, pubchem):
        pubchem.get_cids.return_value = ["962"]
        pubchem.get_smiles_by_cid.return_value = "O"

        result = resolve_identifier("H2O")

        assert result.smiles == "O"
        assert result.input_type == "formula"

    def test_candidate_lookup_failure_still_reports_ambiguity(self, pubchem):
        pubchem.get_cids.return_value = ["2244", "3715"]
        pubchem.get_properties_by_cids.side_effect = ConnectTimeout("timed out")

        with pytest.raises(AmbiguousIdentifierException) as excinfo:
            resolve_identifier("C9H8O4")

        assert [c["smiles"] for c in excinfo.value.candidates] == [None, None]


class TestHelperCompatibility:
    """The existing helper behaviour must not change."""

    def test_resolve_input_smiles_default_is_unchanged(self):
        assert resolve_input_smiles("Panadol") == "Panadol"
        assert resolve_input_smiles(CAFFEINE_SMILES) == CAFFEINE_SMILES

    def test_resolve_input_smiles_auto_detect_is_unchanged(self):
        assert resolve_input_smiles(CAFFEINE_SMILES, True) == CAFFEINE_SMILES

    def test_resolve_names_resolves(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        assert resolve_input_smiles("Panadol", False, True) == ASPIRIN_SMILES

    def test_opsin_failure_message_is_not_returned_as_smiles(self):
        """OPSIN reports failure by returning its message; it must not leak."""
        from app.modules.toolkits.helpers import input_to_smiles

        with pytest.raises(ValueError):
            input_to_smiles("Panadol", "iupac")


class TestResolveEndpoint:
    """GET /chem/resolve."""

    def test_smiles_input(self):
        response = client.get("/latest/chem/resolve", params={"identifier": "CCO"})
        assert response.status_code == 200
        body = response.json()
        assert body["smiles"] == "CCO"
        assert body["input_type"] == "smiles"
        assert body["resolved_from"] == "input"
        assert body["ambiguous"] is False

    def test_trade_name_input(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        response = client.get("/latest/chem/resolve", params={"identifier": "Panadol"})

        assert response.status_code == 200
        body = response.json()
        assert body["smiles"] == ASPIRIN_SMILES
        assert body["cid"] == "2244"
        assert body["resolved_from"] == "pubchem"

    def test_ambiguous_formula_returns_candidates(self, pubchem):
        pubchem.get_cids.return_value = ["2244", "3715"]
        pubchem.get_properties_by_cids.return_value = [
            {"CID": 2244, "SMILES": ASPIRIN_SMILES, "Title": "Aspirin"},
        ]

        response = client.get("/latest/chem/resolve", params={"identifier": "C9H8O4"})

        assert response.status_code == 200
        body = response.json()
        assert body["ambiguous"] is True
        assert body["smiles"] is None
        assert body["total_matches"] == 2
        assert body["candidates"][0]["cid"] == "2244"

    def test_unknown_identifier_returns_422(self, pubchem):
        pubchem.get_cids.return_value = None

        response = client.get(
            "/latest/chem/resolve",
            params={"identifier": "Notacompoundname"},
        )

        assert response.status_code == 422
        assert "Could not resolve" in response.json()["detail"]

    def test_unknown_identifier_404_returns_422(self, pubchem):
        pubchem.get_cids.side_effect = HTTPError(
            "404 Client Error: PUGREST.NotFound",
            response=MagicMock(status_code=404),
        )

        response = client.get(
            "/latest/chem/resolve",
            params={"identifier": "Notacompoundname"},
        )

        assert response.status_code == 422
        assert "no compound" in response.json()["detail"]

    def test_pubchem_down_returns_503(self, pubchem):
        pubchem.get_cids.side_effect = ConnectTimeout("timed out")

        response = client.get("/latest/chem/resolve", params={"identifier": "Panadol"})

        assert response.status_code == 503
        assert response.headers["Retry-After"] == "30"
        assert "unavailable" in response.json()["detail"]

    def test_blank_identifier_returns_422(self):
        response = client.get("/latest/chem/resolve", params={"identifier": " "})
        assert response.status_code == 422

    def test_offline_mode_refuses_trade_name(self, pubchem):
        response = client.get(
            "/latest/chem/resolve",
            params={"identifier": "Panadol", "use_pubchem": False},
        )
        assert response.status_code == 422
        pubchem.get_cids.assert_not_called()


class TestEndpointsWithResolveNames:
    """The resolve_names parameter on the existing endpoints."""

    def test_default_behaviour_is_unchanged(self):
        """Without the parameter a name stays an invalid SMILES."""
        response = client.get("/latest/chem/descriptors", params={"smiles": "Panadol"})
        assert response.status_code == 422

    def test_descriptors_accept_a_trade_name(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        response = client.get(
            "/latest/chem/descriptors",
            params={"smiles": "Panadol", "resolve_names": True},
        )

        assert response.status_code == 200
        assert response.json()["molecular_weight"] == pytest.approx(180.16, abs=0.05)
        assert response.headers["X-Resolved-From"] == "pubchem"
        assert response.headers["X-Resolved-CID"] == "2244"
        assert response.headers["X-Resolved-Input"] == "Panadol"

    def test_converter_accepts_a_trade_name(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        response = client.get(
            "/latest/convert/inchikey",
            params={"smiles": "Panadol", "resolve_names": True, "toolkit": "rdkit"},
        )

        assert response.status_code == 200
        assert response.text.strip('"') == Chem.MolToInchiKey(
            Chem.MolFromSmiles(ASPIRIN_SMILES)
        )

    def test_depiction_accepts_a_trade_name(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        response = client.get(
            "/latest/depict/2D",
            params={"smiles": "Panadol", "resolve_names": True},
        )

        assert response.status_code == 200
        assert response.headers["content-type"].startswith("image/svg+xml")
        assert response.headers["X-Resolved-CID"] == "2244"

    def test_tanimoto_accepts_names_for_both_molecules(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES

        response = client.get(
            "/latest/chem/tanimoto",
            params={"smiles": "Panadol,aspirin", "resolve_names": True},
        )

        assert response.status_code == 200
        assert response.json() == pytest.approx(1.0)

    def test_ambiguous_formula_returns_422_with_candidates(self, pubchem):
        pubchem.get_cids.return_value = ["2244", "3715"]
        pubchem.get_properties_by_cids.return_value = [
            {"CID": 2244, "SMILES": ASPIRIN_SMILES, "Title": "Aspirin"},
        ]

        response = client.get(
            "/latest/chem/descriptors",
            params={"smiles": "C9H8O4", "resolve_names": True},
        )

        assert response.status_code == 422
        body = response.json()
        assert body["input_type"] == "formula"
        assert body["total_matches"] == 2
        assert body["candidates"][0]["cid"] == "2244"

    def test_pubchem_down_returns_503_not_500(self, pubchem):
        pubchem.get_cids.side_effect = ConnectTimeout("timed out")

        response = client.get(
            "/latest/chem/descriptors",
            params={"smiles": "Panadol", "resolve_names": True},
        )

        assert response.status_code == 503

    def test_unresolvable_name_returns_422(self, pubchem):
        pubchem.get_cids.return_value = None

        response = client.get(
            "/latest/chem/descriptors",
            params={"smiles": "Notacompoundname", "resolve_names": True},
        )

        assert response.status_code == 422
        assert "Could not resolve" in response.json()["detail"]

    def test_smiles_input_makes_no_network_call(self, pubchem):
        response = client.get(
            "/latest/chem/descriptors",
            params={"smiles": CAFFEINE_SMILES, "resolve_names": True},
        )

        assert response.status_code == 200
        pubchem.get_cids.assert_not_called()
        assert "X-Resolved-From" not in response.headers


class TestPubChemClientAdditions:
    """The public helpers added to PubChemClient."""

    def test_get_properties_by_cids_batches_one_request(self):
        client_obj = input_resolver.PubChemClient()
        response = MagicMock()
        response.json.return_value = {
            "PropertyTable": {
                "Properties": [
                    {"CID": 2244, "SMILES": ASPIRIN_SMILES, "Title": "Aspirin"},
                    {"CID": 962, "SMILES": "O", "Title": "Water"},
                ]
            }
        }
        with patch.object(client_obj.session, "get", return_value=response) as mock_get:
            properties = client_obj.get_properties_by_cids(["2244", "962"])

        assert mock_get.call_count == 1
        assert "cid/2244,962/property/SMILES,Title" in mock_get.call_args[0][0]
        assert [entry["Title"] for entry in properties] == ["Aspirin", "Water"]

    def test_get_properties_by_cids_without_cids(self):
        client_obj = input_resolver.PubChemClient()
        assert client_obj.get_properties_by_cids([]) == []

    def test_network_error_can_be_raised(self):
        client_obj = input_resolver.PubChemClient()
        with patch.object(
            client_obj.session,
            "get",
            side_effect=ConnectTimeout("timed out"),
        ):
            assert client_obj.get_smiles_by_cid("2244") is None
            with pytest.raises(ConnectTimeout):
                client_obj.get_smiles_by_cid("2244", raise_on_error=True)


class TestBatchResolutionBudget:
    """The limits that keep a list of names from holding a worker."""

    def test_local_entries_are_not_counted(self, pubchem):
        budget = BatchResolutionBudget(max_lookups=1)

        assert budget.resolve(CAFFEINE_SMILES).resolved_from == "input"
        assert budget.resolve("ethanol").resolved_from == "opsin"

        assert budget.lookups == 0
        assert budget.exhausted is False
        pubchem.get_cids.assert_not_called()

    def test_external_lookups_are_counted(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES
        budget = BatchResolutionBudget(max_lookups=2)

        budget.resolve("Panadol")

        assert budget.lookups == 1
        assert budget.exhausted is False

    def test_the_lookup_limit_stops_further_names(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES
        budget = BatchResolutionBudget(max_lookups=1)

        budget.resolve("Panadol")
        assert budget.exhausted is True

        with pytest.raises(IdentifierResolutionException) as excinfo:
            budget.resolve("Tylenol")

        assert "lookups" in excinfo.value.reason
        assert budget.limited is True
        # The blocked entry must not have left the server.
        assert pubchem.get_cids.call_count == 1

    def test_the_time_budget_stops_further_names(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES
        budget = BatchResolutionBudget(max_lookups=10, budget=0.0)

        budget.resolve("Panadol")

        with pytest.raises(IdentifierResolutionException):
            budget.resolve("Tylenol")

        assert pubchem.get_cids.call_count == 1

    def test_structures_still_resolve_after_the_limit(self, pubchem):
        pubchem.get_cids.return_value = ["2244"]
        pubchem.get_smiles_by_cid.return_value = ASPIRIN_SMILES
        budget = BatchResolutionBudget(max_lookups=1)

        budget.resolve("Panadol")

        assert budget.resolve(CAFFEINE_SMILES).smiles == CAFFEINE_SMILES
        assert budget.resolve("ethanol").resolved_from == "opsin"


class TestBatchEndpointsWithResolveNames:
    """Endpoints that take a list of inputs."""

    @pytest.fixture
    def named_compounds(self, pubchem):
        """Answer PubChem for Panadol only; anything else is unknown."""
        known = {"panadol": ("1983", "CC(=O)NC1=CC=C(C=C1)O")}

        def get_cids(value, input_type=None, raise_on_error=False):
            entry = known.get(value.strip().lower())
            return [entry[0]] if entry else None

        def get_smiles_by_cid(cid, raise_on_error=False):
            for entry in known.values():
                if entry[0] == cid:
                    return entry[1]
            return None

        pubchem.get_cids.side_effect = get_cids
        pubchem.get_smiles_by_cid.side_effect = get_smiles_by_cid
        return pubchem

    def test_multiple_descriptors_default_is_unchanged(self):
        response = client.get(
            "/latest/chem/descriptors/multiple",
            params={"smiles": "Panadol,CCO"},
        )
        assert response.status_code == 422

    def test_multiple_descriptors_accept_a_name(self, named_compounds):
        response = client.get(
            "/latest/chem/descriptors/multiple",
            params={"smiles": "Panadol,CCO", "resolve_names": True},
        )

        assert response.status_code == 200
        body = response.json()
        # The keys stay the entries as they were sent.
        assert sorted(body) == ["CCO", "Panadol"]
        assert body["Panadol"]["molecular_weight"] == pytest.approx(151.16, abs=0.05)
        assert "error" not in body["Panadol"]

    def test_multiple_descriptors_report_one_unknown_entry(self, named_compounds):
        response = client.get(
            "/latest/chem/descriptors/multiple",
            params={"smiles": "Panadol,Notacompound,CCO", "resolve_names": True},
        )

        assert response.status_code == 200
        body = response.json()
        assert "error" in body["Notacompound"]
        # One unknown entry must not cost the other two.
        assert body["Panadol"]["molecular_weight"] == pytest.approx(151.16, abs=0.05)
        assert body["CCO"]["molecular_weight"] == pytest.approx(46.07, abs=0.05)

    def test_all_filters_accepts_a_name(self, named_compounds):
        response = client.post(
            "/latest/chem/all_filters",
            params={"resolve_names": True},
            content="Panadol\nCCO",
            headers={"Content-Type": "text/plain"},
        )

        assert response.status_code == 200
        assert len(response.json()) == 2

    def test_all_filters_reports_an_unknown_entry(self, named_compounds):
        response = client.post(
            "/latest/chem/all_filters",
            params={"resolve_names": True},
            content="Panadol\nNotacompound",
            headers={"Content-Type": "text/plain"},
        )

        assert response.status_code == 200
        lines = response.json()
        assert any(line.startswith("Notacompound : ERROR: ") for line in lines)
        assert any("could not be resolved" in line for line in lines)

    def test_all_filters_reports_an_ambiguous_formula(self, pubchem):
        pubchem.get_cids.return_value = ["2244", "962", "5793"]
        pubchem.get_properties_by_cids.return_value = [
            {"CID": 2244, "SMILES": ASPIRIN_SMILES, "Title": "Aspirin"},
        ]

        response = client.post(
            "/latest/chem/all_filters",
            params={"resolve_names": True},
            content="C9H8O4",
            headers={"Content-Type": "text/plain"},
        )

        assert response.status_code == 200
        line = response.json()[0]
        assert line.startswith("C9H8O4 : ERROR: ")
        assert "matches at least 3 compounds" in line

    def test_all_filters_detailed_keeps_the_original_input(self, named_compounds):
        response = client.post(
            "/latest/chem/all_filters_detailed",
            params={"resolve_names": True},
            content="Panadol",
            headers={"Content-Type": "text/plain"},
        )

        assert response.status_code == 200
        entry = response.json()["results"][0]
        assert entry["input"] == "Panadol"
        assert entry["smiles"] == "CC(=O)NC1=CC=C(C=C1)O"
        assert entry["valid"] is True

    def test_all_filters_detailed_reports_an_unknown_entry(self, named_compounds):
        response = client.post(
            "/latest/chem/all_filters_detailed",
            params={"resolve_names": True},
            content="Notacompound",
            headers={"Content-Type": "text/plain"},
        )

        assert response.status_code == 200
        entry = response.json()["results"][0]
        assert entry["valid"] is False
        assert "could not be resolved" in entry["error"]

    def test_batch_convert_accepts_a_name(self, named_compounds):
        response = client.post(
            "/latest/convert/batch",
            params={"output_format": "smiles", "resolve_names": True},
            json={"inputs": [{"value": "Panadol"}, {"value": CAFFEINE_SMILES}]},
        )

        assert response.status_code == 200
        body = response.json()
        assert body["summary"] == {"total": 2, "successful": 2, "failed": 0}
        assert body["results"][0]["output"] == "CC(=O)NC1=CC=C(C=C1)O"
        assert body["results"][0]["input"]["input_format"] == "name"

    def test_batch_convert_isolates_a_failing_entry(self, named_compounds):
        response = client.post(
            "/latest/convert/batch",
            params={"output_format": "inchikey", "toolkit": "rdkit"},
            json={
                "inputs": [
                    {"value": "Notacompound"},
                    {"value": CAFFEINE_SMILES},
                ]
            },
            headers={},
        )
        assert response.status_code == 200

        response = client.post(
            "/latest/convert/batch",
            params={
                "output_format": "inchikey",
                "toolkit": "rdkit",
                "resolve_names": True,
            },
            json={
                "inputs": [
                    {"value": "Notacompound"},
                    {"value": CAFFEINE_SMILES},
                ]
            },
        )

        assert response.status_code == 200
        body = response.json()
        assert body["summary"] == {"total": 2, "successful": 1, "failed": 1}
        assert body["results"][0]["success"] is False
        assert "could not be resolved" in body["results"][0]["error"]
        assert body["results"][1]["output"] == Chem.MolToInchiKey(
            Chem.MolFromSmiles(CAFFEINE_SMILES)
        )

    def test_batch_convert_honours_an_explicit_format(self, named_compounds):
        """An entry that names its format is never sent to the resolver."""
        response = client.post(
            "/latest/convert/batch",
            params={"output_format": "smiles", "resolve_names": True},
            json={
                "inputs": [{"value": "ethanol", "input_format": "iupac"}],
            },
        )

        assert response.status_code == 200
        assert response.json()["results"][0]["success"] is True
        named_compounds.get_cids.assert_not_called()

    def test_batch_convert_default_is_unchanged(self, named_compounds):
        response = client.post(
            "/latest/convert/batch",
            params={"output_format": "smiles"},
            json={"inputs": [{"value": "Panadol"}]},
        )

        assert response.status_code == 200
        assert response.json()["summary"]["failed"] == 1
        named_compounds.get_cids.assert_not_called()

    def test_a_batch_does_not_set_the_resolution_headers(self, named_compounds):
        """One header cannot describe a list of resolutions, so none is sent."""
        response = client.get(
            "/latest/chem/descriptors/multiple",
            params={"smiles": "Panadol,CCO", "resolve_names": True},
        )

        assert response.status_code == 200
        assert not [h for h in response.headers if h.lower().startswith("x-resolved")]
