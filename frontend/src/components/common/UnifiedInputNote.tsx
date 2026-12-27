/**
 * One line for a tool's "About" panel, for tools whose input field accepts more
 * than a structure. Kept in one place so the wording stays the same everywhere.
 */
const UnifiedInputNote = () => (
  <p className="pc-tool-note">
    <strong>Input:</strong> a trade or common name, a molecular formula, a CAS number or a PubChem
    CID works here as well as a SMILES. Type it and press Resolve.
  </p>
);

export default UnifiedInputNote;
