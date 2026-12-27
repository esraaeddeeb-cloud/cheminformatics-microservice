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
