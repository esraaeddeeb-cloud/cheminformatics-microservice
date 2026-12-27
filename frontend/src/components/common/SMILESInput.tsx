// Description: A React component for inputting SMILES notation with example and recent molecule dropdowns.
import { useState, useRef } from "react";
// Import necessary icons
import { useAppContext } from "../../context/AppContext"; // Assuming context provides recentMolecules
import { Clipboard, Clock, ExternalLink, Loader2, Search, X } from "lucide-react";
import { Button } from "@/components/ui/button";
import { Textarea } from "@/components/ui/textarea";
import { Dialog, DialogContent, DialogTitle } from "@/components/ui/dialog";
import { resolveIdentifier } from "@/services/chemService";
import { errorText } from "@/lib/error-messages";
import type { IdentifierCandidate, ResolveIdentifierResult } from "@/types/api";
import type { RecentMolecule } from "@/types/molecule";

// Example molecules data (static, moved outside component)
const EXAMPLE_MOLECULES = [
  {
    name: "Caffeine",
    smiles: "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    description: "Stimulant found in coffee",
  },
  {
    name: "Aspirin",
    smiles: "CC(=O)OC1=CC=CC=C1C(=O)O",
    description: "Analgesic & anti-inflammatory",
  },
  {
    name: "Sucrose",
    smiles: "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O",
    description: "Common sugar",
  },
  {
    name: "Cholesterol",
    smiles: "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    description: "Steroid in cell membranes",
  },
  {
    name: "Paracetamol",
    smiles: "CC(=O)NC1=CC=C(C=C1)O",
    description: "Pain reliever & fever reducer",
  },
  {
    name: "Ibuprofen",
    smiles: "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    description: "Anti-inflammatory drug",
  },
];

// Dropdown List Item Component (for cleaner code)

interface PasteModalProps {
  isOpen: boolean;
  onClose: () => void;
  onPaste: (text: string) => void;
}

// Paste Modal Component
const PasteModal = ({ isOpen, onClose, onPaste }: PasteModalProps) => {
  const [text, setText] = useState("");
  const textareaRef = useRef<HTMLTextAreaElement>(null);

  return (
    <Dialog open={isOpen} onOpenChange={(open) => !open && onClose()}>
      <DialogContent
        showCloseButton={false}
        className="block gap-0 border-0 bg-card p-6 rounded-xl shadow-2xl max-w-lg w-full"
        onOpenAutoFocus={(e) => {
          e.preventDefault();
          textareaRef.current?.focus();
        }}
      >
        <div className="flex justify-between items-center mb-4">
          <DialogTitle className="text-lg font-bold text-foreground flex items-center">
            <Clipboard className="h-5 w-5 mr-2 text-primary " />
            Paste SMILES
          </DialogTitle>
          <Button
            variant="ghost"
            onClick={onClose}

            aria-label="Close"
          >
            <X className="w-5 h-5" />
          </Button>
        </div>
        <p className="mb-4 text-foreground ">Please paste your SMILES string in the area below:</p>
        <div className="mb-4">
          <Textarea
            ref={textareaRef}
            value={text}
            onChange={(e) => setText(e.target.value)}
            className="w-full font-mono text-sm h-24"
            placeholder="Paste SMILES here..."
            aria-label="SMILES string"
          />
        </div>
        <div className="flex justify-end gap-3">
          <Button variant="secondary" onClick={onClose}>
            Cancel
          </Button>
          <Button
            onClick={() => {
              onPaste(text);
              onClose();
            }}

            disabled={!text.trim()}
          >
            Use SMILES
          </Button>
        </div>
      </DialogContent>
    </Dialog>
  );
};

interface CandidatePickerProps {
  result: ResolveIdentifierResult | null;
  onClose: () => void;
  onPick: (candidate: IdentifierCandidate) => void;
}

/** One identifier, several compounds: the user picks, nothing is guessed. */
const CandidatePicker = ({ result, onClose, onPick }: CandidatePickerProps) => {
  if (!result) return null;
  // The API caps the identifiers it fetches at ten, so a full list is a lower bound.
  const matches =
    result.total_matches >= 10 ? `more than 10 compounds` : `${result.total_matches} compounds`;

  return (
    <Dialog open onOpenChange={(open) => !open && onClose()}>
      <DialogContent
        showCloseButton={false}
        className="block gap-0 border-0 bg-card p-6 rounded-xl shadow-2xl max-w-lg w-full"
      >
        <div className="flex justify-between items-center mb-2">
          <DialogTitle className="text-lg font-bold text-foreground flex items-center">
            <Search className="h-5 w-5 mr-2 text-primary" />
            Which compound?
          </DialogTitle>
          <Button variant="ghost" onClick={onClose} aria-label="Close">
            <X className="w-5 h-5" />
          </Button>
        </div>
        <p className="pc-note mb-3">
          “{result.input}” matches {matches}. Pick the one you mean.
        </p>
        <ul className="space-y-2">
          {result.candidates.map((candidate) => (
            <li key={candidate.cid} className="flex items-center justify-between gap-3">
              <button
                type="button"
                className="clay clay-outline flex min-w-0 flex-1 flex-col items-start gap-1 p-3 text-left disabled:opacity-50"
                disabled={!candidate.smiles}
                onClick={() => candidate.smiles && onPick(candidate)}
                title={candidate.smiles ?? "No structure available for this match"}
              >
                <span className="font-semibold">{candidate.name || `CID ${candidate.cid}`}</span>
                <span className="pc-mono w-full truncate text-sm" dir="ltr">
                  {candidate.smiles ?? "structure unavailable"}
                </span>
              </button>
              <a
                href={candidate.pubchem_link}
                target="_blank"
                rel="noreferrer"
                className="text-link"
                aria-label={`CID ${candidate.cid} on PubChem`}
              >
                <ExternalLink className="pc-i" aria-hidden="true" />
              </a>
            </li>
          ))}
        </ul>
      </DialogContent>
    </Dialog>
  );
};

interface SMILESInputProps {
  value: string;
  onChange: (smiles: string) => void;
  placeholder?: string;
  showExamples?: boolean;
  showRecent?: boolean;
  label?: string;
  required?: boolean;
  id?: string;
}

const SMILESInput = ({
  value,
  onChange,
  placeholder = "SMILES, name or formula",
  showExamples = true,
  showRecent = true,
  label = "SMILES",
  required = false,
  id: inputId = "smiles-input",
}: SMILESInputProps) => {
  const [showPasteModal, setShowPasteModal] = useState(false);
  const [resolving, setResolving] = useState(false);
  const [resolveError, setResolveError] = useState<string | null>(null);
  const [resolved, setResolved] = useState<ResolveIdentifierResult | null>(null);
  const [ambiguous, setAmbiguous] = useState<ResolveIdentifierResult | null>(null);
  const { recentMolecules = [], addRecentMolecule } = useAppContext() || {};

  // Paste: the clipboard API first, then the legacy command, then a dialog to paste into by hand.
  const handlePaste = async () => {
    if (navigator.clipboard?.readText) {
      try {
        const text = await navigator.clipboard.readText();
        if (text) return onChange(text.trim());
      } catch {
        // permission refused: try the next way
      }
    }
    try {
      const area = Object.assign(document.createElement("textarea"), {
        style: "position:fixed;top:-999px;left:-999px",
      });
      document.body.appendChild(area);
      area.focus();
      document.execCommand("paste");
      const pasted = area.value;
      area.remove();
      if (pasted) return onChange(pasted.trim());
    } catch {
      // fall through to the dialog
    }
    setShowPasteModal(true);
  };

  const remember = (smiles: string, name: string) =>
    addRecentMolecule?.({ smiles, name, timestamp: new Date().toISOString() });

  // Resolve a name, formula, CAS number, CID or InChIKey to a structure. One
  // lookup here, then the plain SMILES goes to whichever tool the page calls.
  const handleResolve = async () => {
    const identifier = value.trim();
    if (!identifier || resolving) return;
    setResolving(true);
    setResolveError(null);
    setResolved(null);
    setAmbiguous(null);
    try {
      const result = await resolveIdentifier(identifier);
      if (result.ambiguous) {
        setAmbiguous(result);
      } else if (result.smiles) {
        onChange(result.smiles);
        setResolved(result);
        if (result.resolved_from !== "input") remember(result.smiles, identifier);
      }
    } catch (err) {
      setResolveError(errorText(err, "Could not resolve this input to a structure."));
    } finally {
      setResolving(false);
    }
  };

  const pickCandidate = (candidate: IdentifierCandidate) => {
    if (!candidate.smiles) return;
    onChange(candidate.smiles);
    remember(candidate.smiles, candidate.name || `CID ${candidate.cid}`);
    setAmbiguous(null);
  };

  // A molecule chip: an example or a recent molecule.
  const chip = (
    m: Pick<RecentMolecule, "smiles" | "name" | "description">,
    key: string | number
  ) => (
    <button
      key={key}
      type="button"
      className="clay clay-outline pc-chip"
      aria-pressed={value === m.smiles}
      title={m.description || m.smiles}
      onClick={() => onChange(m.smiles)}
    >
      {m.name || (m.smiles.length > 14 ? `${m.smiles.slice(0, 14)}…` : m.smiles)}
    </button>
  );

  return (
    <div className="pc-smiles">
      {label && (
        <label htmlFor={inputId} className="pc-lbl">
          {label} {required && <span className="text-madder-ink">*</span>}
        </label>
      )}
      <div className="pc-smiles-field">
        <input
          id={inputId}
          type="text"
          className="pc-well"
          value={value}
          onChange={(e) => onChange(e.target.value)}
          placeholder={placeholder}
          spellCheck={false}
          autoComplete="off"
          autoCapitalize="off"
          required={required}
          aria-required={required}
        />
        <div className="pc-smiles-actions">
          <Button
            variant="outline"
            type="button"
            onClick={handleResolve}
            disabled={!value.trim() || resolving}
            title="Resolve a name, molecular formula, CAS number, CID or InChIKey to a structure"
          >
            {resolving ? <Loader2 className="animate-spin" /> : <Search />}
            Resolve
          </Button>
          <Button variant="outline" type="button" onClick={handlePaste}>
            <Clipboard />
            Paste
          </Button>
          {value && (
            <Button
              variant="destructive"
              size="icon"
              type="button"
              onClick={() => onChange("")}
              aria-label="Clear input"
            >
              <X />
            </Button>
          )}
        </div>
      </div>
      {showExamples && (
        <div className="pc-smiles-chips">
          <span className="pc-lbl2" id={`${inputId}-ex`}>
            Examples
          </span>
          <div className="pc-row" role="group" aria-labelledby={`${inputId}-ex`}>
            {EXAMPLE_MOLECULES.map((m) => chip(m, m.name))}
          </div>
        </div>
      )}
      {showRecent && recentMolecules.length > 0 && (
        <div className="pc-smiles-chips">
          <span className="pc-lbl2" id={`${inputId}-recent`}>
            <Clock className="pc-i" aria-hidden="true" /> Recent
          </span>
          <div className="pc-row" role="group" aria-labelledby={`${inputId}-recent`}>
            {recentMolecules.slice(0, 4).map((m, i) => chip(m, m.timestamp || i))}
          </div>
        </div>
      )}
      {resolveError && (
        <p className="pc-note text-madder-ink" role="alert">
          {resolveError}
        </p>
      )}
      {resolved?.smiles && resolved.resolved_from !== "input" && (
        <p className="pc-note" role="status">
          Resolved “{resolved.input}” with{" "}
          {resolved.resolved_from === "pubchem" ? "PubChem" : "OPSIN"}
          {resolved.pubchem_link && (
            <>
              {" · "}
              <a
                href={resolved.pubchem_link}
                target="_blank"
                rel="noreferrer"
                className="text-link"
              >
                CID {resolved.cid}
              </a>
            </>
          )}
        </p>
      )}
      <p className="pc-note">
        A name such as Panadol, a molecular formula such as C9H8O4, a CAS number or a CID also
        works: type it and press Resolve. Or find a SMILES in the{" "}
        <a href="/depict/structureexplorer" className="text-link">
          Structure Explorer
        </a>
        .
      </p>
      <PasteModal
        isOpen={showPasteModal}
        onClose={() => setShowPasteModal(false)}
        onPaste={(text) => text?.trim() && onChange(text.trim())}
      />
      <CandidatePicker
        result={ambiguous}
        onClose={() => setAmbiguous(null)}
        onPick={pickCandidate}
      />
    </div>
  );
};
export default SMILESInput;
