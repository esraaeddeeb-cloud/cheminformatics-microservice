---
outline: deep
---

# TOOLS Module

Tools developed based on cheminformatics toolkits but not packaged with the original distribution are available under this category. Examples include sugar removal utilities based on CDK and structure generators based on SURGE. These implementations preview how easy it is to extend the microservice to implement custom routines and expose them via REST API to be integrated as a part of the existing software or workflows.

<div>
  <iframe id="inlineFrameExample"
      title="Inline Frame Example"
      width="100%"
      height="350"
      style="border:none"
      src="https://dev.api.naturalproducts.net/latest/docs#/tools">
  </iframe>
</div>

## Unified input

Endpoints taking a `smiles` parameter also accept a trade or common name, a
molecular formula, a CAS number, a PubChem CID or an InChIKey when
`resolve_names=true` is passed (default `false`). See
[Unified input](./chem.md#unified-input-names-formulas-and-other-identifiers).
