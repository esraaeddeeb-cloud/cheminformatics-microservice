---
outline: deep
---

# DEPICT Module

Depict module exposes endpoints for 2D and 3D molecular rendering using different toolkits.

<div>
  <iframe id="inlineFrameExample"
      title="Inline Frame Example"
      width="100%"
      height="190"
      style="border:none"
      src="https://dev.api.naturalproducts.net/latest/docs#/depict">
  </iframe>
</div>

## Unified input

Endpoints taking a `smiles` parameter also accept a trade or common name, a
molecular formula, a CAS number, a PubChem CID or an InChIKey when
`resolve_names=true` is passed (default `false`). See
[Unified input](./chem.md#unified-input-names-formulas-and-other-identifiers).
