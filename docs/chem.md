---
outline: deep
---

# CHEM Module

Under the CHEM module, CM exposes functions and routines offered by cheminformatics toolkits for structure manipulation (CHEMBL curation pipeline) and insilico calculations such as descriptors, NPLikeness and Tanimoto scores.

<div>
  <iframe id="inlineFrameExample"
      title="Inline Frame Example"
      width="100%"
      height="720"
      style="border:none"
      src="https://dev.api.naturalproducts.net/latest/docs#/chem">
  </iframe>
</div>

## Unified input: names, formulas and other identifiers

Every endpoint that takes a `smiles` query parameter also accepts a trade or
common name, a molecular formula, a CAS number, a PubChem CID or an InChIKey
once `resolve_names=true` is passed. The parameter defaults to `false`, so the
behaviour of existing calls is unchanged and no external request is made unless
it is asked for.

Resolution order: structure formats (SMILES, InChI, SELFIES, molblock, XYZ) →
[OPSIN](https://github.com/dan2097/opsin) for systematic IUPAC names → PubChem
PUG REST for everything else. Only the last step leaves the server, and only
when the earlier steps fail.

Names written in capitals are handled too. `PANADOL` matches the pattern of a
molecular formula, so PubChem is first asked for that formula; when no compound
has it, the identifier is looked up again as a name before the request is
reported as a failure. `panadol`, `Panadol` and `PANADOL` therefore all resolve
to the same compound. Case is never changed inside a SMILES string, where it
carries meaning (aromaticity and element symbols).

```bash
# Descriptors from a trade name
curl "https://dev.api.naturalproducts.net/latest/chem/descriptors?smiles=Panadol&resolve_names=true"

# Resolve once, then reuse the SMILES for further calls
curl "https://dev.api.naturalproducts.net/latest/chem/resolve?identifier=aspirin"
```

The resolution is reported in response headers rather than in the body, so no
existing response shape changes and image or plain text responses carry it too:

| Header              | Meaning                                                              |
| ------------------- | -------------------------------------------------------------------- |
| `X-Resolved-Input`  | The identifier as supplied, percent-encoded                            |
| `X-Resolved-Smiles` | The SMILES it resolved to, percent-encoded                             |
| `X-Resolved-Type`   | `name`, `formula`, `cas`, `cid`, `inchikey`, `iupac`, `inchi`, ...      |
| `X-Resolved-From`   | `opsin` or `pubchem` (absent when the input already was a structure)   |
| `X-Resolved-CID`    | PubChem Compound ID, when the structure came from PubChem              |

### Ambiguity, failure and timeouts

A molecular formula such as `C9H8O4` matches thousands of compounds, so the
first match is never chosen silently. Endpoints that compute something return
`422` with the candidate list:

```json
{
  "detail": "'C9H8O4' matches at least 10 compounds in PubChem. Pick one of the candidates below and send its SMILES instead.",
  "input": "C9H8O4",
  "input_type": "formula",
  "total_matches": 10,
  "candidates": [
    {
      "cid": "2244",
      "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
      "name": "Aspirin",
      "pubchem_link": "https://pubchem.ncbi.nlm.nih.gov/compound/2244"
    }
  ]
}
```

`GET /chem/resolve` instead answers `200` with `ambiguous: true` and the same
candidate list, since its job is to let a client offer the choice to the user.

- An identifier PubChem does not know returns `422` with an explanatory message.
- An unreachable PubChem returns `503` with `Retry-After`, never a `500`.
- Each PubChem request times out after 5 seconds with a single retry, about 11
  seconds in the worst case and typically 200–800 ms, so a request behind a UI
  button fails fast instead of hanging. PubChem answers a throttled request with
  `Retry-After: 30`; the resolver does not wait that long and reports `503`.
- Successful resolutions are cached in process (1024 entries), so repeated
  lookups of the same identifier make no further network calls.

Pass `use_pubchem=false` to `/chem/resolve` to keep the resolution entirely
offline (structure formats and systematic IUPAC names only).

### Endpoints that take a list

`GET /chem/descriptors/multiple`, `POST /chem/all_filters`,
`POST /chem/all_filters_detailed` and `POST /convert/batch` accept the same
`resolve_names=true`, and resolve every entry of the list.

A list needs limits, because each entry that needs PubChem is one request of up
to 5 seconds:

- At most **25 external lookups** per request, within a **20 second budget** in
  total. Entries that are already a structure or a systematic IUPAC name are
  resolved locally, cost nothing and are never counted.
- An entry beyond either limit is reported with that reason; the structures in
  the list still come back normally.
- One entry that cannot be resolved never fails the whole batch. It is reported
  next to that entry: as its `error` value in `descriptors/multiple`, as a
  `"<entry> : ERROR: <reason>"` line in `all_filters`, as
  `"valid": false` with an `error` in `all_filters_detailed`, and as
  `"success": false` with an `error` in `convert/batch`.
- The `X-Resolved-*` headers are **not** sent for these endpoints: one header
  cannot describe a list of resolutions. Each entry's provenance is in the body
  — `descriptors/multiple` keys stay the entries as they were sent,
  `all_filters_detailed` adds the original text as `input`, and `convert/batch`
  reports the type it resolved as `input_format`.
- In `POST /convert/batch`, only an entry **without** an `input_format` goes
  through the resolver. An entry that names its format is read as that format,
  exactly as before.

```bash
curl "https://dev.api.naturalproducts.net/latest/chem/descriptors/multiple?smiles=Panadol,aspirin,CCO&resolve_names=true"

curl -X POST "https://dev.api.naturalproducts.net/latest/convert/batch?output_format=inchikey&resolve_names=true" \
  -H "Content-Type: application/json" \
  -d '{"inputs": [{"value": "Panadol"}, {"value": "CCO"}]}'
```

## Similarity: metrics, functional fingerprints and the shared core

`GET /chem/tanimoto` is fixed to the Tanimoto coefficient and answers with a
bare number for a pair of molecules or an HTML table for three or more. It is
unchanged. Two endpoints sit beside it:

- `GET /chem/similarity` — any of twelve similarity coefficients over any of the
  supported fingerprints, always as JSON.
- `GET /chem/mcs` — the maximum common substructure itself, as a SMARTS pattern
  plus the atom and bond indices it matches in every input.

### Choosing a coefficient

`metric` defaults to `tanimoto`, so the default call reproduces
`/chem/tanimoto` exactly.

| Metric                     | Range   | Notes                                                       |
| -------------------------- | ------- | ----------------------------------------------------------- |
| `tanimoto`                 | 0 to 1  | Jaccard. The field default and the usual choice.             |
| `dice`                     | 0 to 1  | Weighs the shared bits twice; reads higher than Tanimoto.    |
| `cosine`                   | 0 to 1  | Ochiai. Close to Dice in practice.                           |
| `tversky`                  | 0 to 1  | Asymmetric; set `alpha` and `beta`. See below.               |
| `sokal`                    | 0 to 1  | Penalises the shared bits; reads lower than Tanimoto.        |
| `kulczynski`               | 0 to 1  | Mean of the two asymmetric containments.                     |
| `braunblanquet`            | 0 to 1  | Shared bits over the larger fingerprint.                     |
| `rogotgoldberg`            | 0 to 1  | Counts shared absences, so it never reads near 0.            |
| `asymmetric`               | 0 to 1  | Shared bits over the smaller fingerprint: substructure-like. |
| `mcconnaughey`             | -1 to 1 | The only coefficient that can be negative.                   |
| `russel`                   | 0 to 1  | Shared bits over the whole fingerprint length; very small.   |
| `allbit`                   | 0 to 1  | Counts matching off-bits too, so sparse fingerprints read high. |

`russel`, `rogotgoldberg` and `allbit` depend on the fingerprint length rather
than on the molecules alone, so their diagonal is not 1.0 and they are not
comparable across different `nBits`. The matrix mode computes the diagonal
rather than assuming it, for exactly that reason.

Tversky is the asymmetric case: `alpha` weighs the features of the first
molecule and `beta` those of the second, both defaulting to 0.5, where Tversky
reduces to Dice. `alpha=1&beta=1` reduces to Tanimoto, and `alpha=0.9&beta=0.1`
asks "how much of molecule 1 is contained in molecule 2", which is the right
question for substructure screening.

### Functional similarity

Two fingerprints are available for comparing what a molecule does rather than
what it is built from:

- `fingerprinter=FeatMorgan` (FCFP) is the circular fingerprint of ECFP with
  atoms typed by pharmacophoric role — donor, acceptor, aromatic, halogen,
  basic, acidic — instead of element identity. It costs the same as ECFP.
- `fingerprinter=Pharm2D` uses RDKit's Gobbi 2D pharmacophore factory: feature
  triplets and the topological distances between them, in a fixed 39,972-bit
  sparse vector. `nBits` is ignored.

Phenyl acetate against acetanilide, an ester/amide bioisostere pair, scores
0.407 on ECFP and 0.667 on Pharm2D, which is the difference the two views are
there to show.

Pharm2D costs grow steeply with the atom count: about 2 ms for caffeine, 96 ms
for erythromycin (51 heavy atoms) and 233 ms for cyclosporine (85 heavy atoms)
on one core. Keep that in mind for the matrix mode on large natural products.

### Matrix mode

Three or more molecules return a square `similarity_matrix` scored with the
coefficient that was asked for, not silently with Tanimoto. Each fingerprint is
generated once and each pair is scored once, so the cost is n fingerprints,
where the older HTML table re-parses and re-fingerprints both molecules in
every cell and so pays 2n². Measured on five large natural products: 3.3 ms
against 9.8 ms for Tanimoto over ECFP, and 219 ms for Pharm2D, which the older
endpoint cannot compute at all.

```bash
# Dice over FCFP for a pair
curl "https://dev.api.naturalproducts.net/latest/chem/similarity?smiles=CC(=O)Oc1ccccc1,CC(=O)Nc1ccccc1&fingerprinter=FeatMorgan&metric=dice"

# Cosine matrix over three molecules
curl "https://dev.api.naturalproducts.net/latest/chem/similarity?smiles=CCO,CCN,CCC&metric=cosine"
```

A fingerprint that matches nothing — Pharm2D on an alkane, for instance — makes
every coefficient return 0, including for a molecule compared with itself. The
response then carries a `warning` field saying so, rather than a bare zero.

### Maximum common substructure

`GET /chem/mcs` answers with the shared core itself, which is the part of a
similarity answer a reader can check:

```json
{
  "smarts": "[#6]1:&@[#6]:&@[#6]:&@[#6](:&@[#6]:&@[#6]:&@1)-&!@[#8&!R]",
  "num_atoms": 7,
  "num_bonds": 7,
  "canceled": false,
  "atom_similarity": 0.41176,
  "bond_similarity": 0.41176,
  "molecules": [
    {
      "smiles": "CC(=O)Oc1ccccc1C(=O)O",
      "num_atoms": 13,
      "num_bonds": 13,
      "atom_indices": [7, 6, 5, 4, 9, 8, 3],
      "bond_indices": [6, 5, 4, 12, 8, 3, 7]
    }
  ]
}
```

`atom_similarity` is the MCS-based Tanimoto coefficient,
`|MCS| / (Σ|Mᵢ| − (n−1)·|MCS|)`, which for a pair is the familiar
`|MCS| / (|A| + |B| − |MCS|)`. `bond_similarity` applies the same formula to
bond counts.

`atom_indices` can be passed straight to the depiction endpoints to draw the
core:

```bash
curl "https://dev.api.naturalproducts.net/latest/depict/2D?smiles=CC(=O)Oc1ccccc1C(=O)O&atomIds=7,6,5,4,9,8,3"
```

`ring_matches_ring_only` and `complete_rings_only` both default to `true`, so a
partial ring is never returned and the core stays chemically meaningful. Set
them to `false` for the largest possible overlap instead. The search is bounded
by `timeout` (1–60 s, default 10); a pair of drug-sized molecules finishes in
single-digit milliseconds, two large flexible lipids in about 45 ms. When the
limit is reached, `canceled` is `true` and the core returned is the best one
found so far rather than the proven maximum. This endpoint runs on RDKit only.

