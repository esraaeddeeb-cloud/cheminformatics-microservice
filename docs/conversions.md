---
outline: deep
---

# Chemical Format Conversions

CONVERT module offers endpoints for converting molecular representations from one format to another.

<div>
  <iframe id="inlineFrameExample"
      title="Inline Frame Example"
      width="100%"
      height="670"
      style="border:none"
      src="https://dev.api.naturalproducts.net/latest/docs#/convert">
  </iframe>
</div>

## Unified input

Endpoints taking a `smiles` parameter also accept a trade or common name, a
molecular formula, a CAS number, a PubChem CID or an InChIKey when
`resolve_names=true` is passed (default `false`). See
[Unified input](./chem.md#unified-input-names-formulas-and-other-identifiers).

`POST /convert/batch` takes it too: an entry with no `input_format` may be a
name or a formula. A batch makes at most 25 external lookups within 20 seconds
and reports a failed entry next to that entry. See
[Endpoints that take a list](./chem.md#endpoints-that-take-a-list).
