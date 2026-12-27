import { useState, type FormEvent } from "react";
import { Calculator, Loader2 } from "lucide-react";
import SMILESInput from "../common/SMILESInput";
import MoleculeCard from "../common/MoleculeCard";
import { useAppContext } from "../../context/AppContext";
import api from "../../services/api";
import { ToolSkeleton } from "@/components/feedback/ToolSkeleton";
import { GlassErrorCard } from "@/components/feedback/GlassErrorCard";
import { getErrorMessage } from "@/lib/error-messages";
import { Button } from "@/components/ui/button";
import { Cell, Seg, Select } from "@/components/common/porcelain-ui";
import { useRevealOnResult } from "@/hooks/useRevealOnResult";
import type { MCSResult, SimilarityResult } from "@/types/api";

type Toolkit = "rdkit" | "cdk";
type Mode = "fingerprint" | "mcs";

const getSimilarityColor = (value: number) => {
  if (isNaN(value)) return "text-muted-foreground";
  if (value >= 0.7) return "text-primary";
  if (value >= 0.4) return "text-saffron-ink";
  return "text-madder-ink";
};

const getGaugeBgColor = (value: number) => {
  if (isNaN(value)) return "bg-accent";
  if (value >= 0.7) return "bg-primary";
  if (value >= 0.4) return "bg-saffron";
  return "bg-destructive";
};

const getSimilarityDescription = (value: number) => {
  if (isNaN(value)) return "Enter SMILES and calculate similarity.";
  if (value >= 0.85) return "High similarity - very close structural match";
  if (value >= 0.7) return "Good similarity - significant structural overlap";
  if (value >= 0.4) return "Moderate similarity - some shared features";
  return "Low similarity - structurally different compounds";
};

/** Fingerprints each toolkit offers. */
const getFingerprinterOptions = (tk: Toolkit): [string, string][] =>
  tk === "rdkit"
    ? [
        ["ECFP", "ECFP (Extended Connectivity)"],
        ["RDKit", "RDKit Topological"],
        ["Atompairs", "Atom Pairs"],
        ["MACCS", "MACCS Keys"],
        ["FeatMorgan", "FCFP (pharmacophoric features)"],
        ["Pharm2D", "Pharm2D (pharmacophore triplets)"],
        ["MAPC", "MAPC (MinHashed Atom-Pair Chiral)"],
      ]
    : [
        ["ECFP", "ECFP (Extended Connectivity)"],
        ["PubChem", "PubChem Fingerprints"],
      ];

/**
 * Similarity coefficients. The MAPC fingerprint is a MinHash sketch, for which
 * mapchiral only implements Jaccard, so it is restricted to Tanimoto.
 */
const METRIC_OPTIONS: [string, string][] = [
  ["tanimoto", "Tanimoto (Jaccard)"],
  ["dice", "Dice"],
  ["cosine", "Cosine"],
  ["tversky", "Tversky (weighted)"],
  ["sokal", "Sokal"],
  ["kulczynski", "Kulczynski"],
  ["braunblanquet", "Braun-Blanquet"],
  ["rogotgoldberg", "Rogot-Goldberg"],
  ["asymmetric", "Asymmetric"],
  ["mcconnaughey", "McConnaughey (-1 to 1)"],
  ["russel", "Russel"],
  ["allbit", "AllBit"],
];

const TVERSKY_WEIGHTS: [string, string][] = [
  ["0.1", "0.1"],
  ["0.3", "0.3"],
  ["0.5", "0.5"],
  ["0.7", "0.7"],
  ["0.9", "0.9"],
  ["1", "1.0"],
];

/** The API host, with the /latest suffix stripped so paths can be appended. */
const API_BASE = (
  import.meta.env.VITE_API_URL || "https://dev.api.naturalproducts.net/latest"
).replace(/\/latest$/, "");

/** A depiction of one molecule with the shared core highlighted. */
const CoreDepiction = ({
  smiles,
  atomIds,
  smarts,
  title,
}: {
  smiles: string;
  atomIds: number[];
  smarts: string;
  title: string;
}) => {
  const params = new URLSearchParams({
    smiles,
    width: "512",
    height: "512",
    toolkit: "rdkit",
  });
  if (atomIds.length > 0) params.set("atomIds", atomIds.join(","));
  if (smarts) params.set("highlight", smarts);
  return (
    <div>
      {/* Depiction on the white stage, same as MoleculeCard */}
      <div className="pc-stage h-64 p-2">
        <img
          src={`${API_BASE}/latest/depict/2D?${params.toString()}`}
          alt={`${title} with the shared core highlighted`}
        />
      </div>
      <p className="pc-note">{title}</p>
    </div>
  );
};

/**
 * Compares two structures, either by fingerprint similarity under a chosen
 * coefficient, or by the maximum common substructure they share.
 */
const SimilarityView = () => {
  const [smiles1, setSmiles1] = useState("");
  const [smiles2, setSmiles2] = useState("");
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [mode, setMode] = useState<Mode>("fingerprint");
  const [result, setResult] = useState<number | null>(null);
  const [warning, setWarning] = useState<string | null>(null);
  const [mcs, setMcs] = useState<MCSResult | null>(null);
  const [fingerprinter, setFingerprinter] = useState("ECFP");
  const [metric, setMetric] = useState("tanimoto");
  const [toolkit, setToolkit] = useState<Toolkit>("rdkit");
  const [nBits, setNBits] = useState(2048);
  const [radius, setRadius] = useState(2);
  const [alpha, setAlpha] = useState(0.5);
  const [beta, setBeta] = useState(0.5);
  const { addRecentMolecule } = useAppContext();

  const calculateSimilarity = async (pair: string) => {
    const response = await api.get<SimilarityResult>(`/chem/similarity`, {
      params: {
        smiles: pair,
        toolkit,
        fingerprinter,
        metric,
        nBits,
        radius,
        alpha,
        beta,
      },
    });
    if (typeof response.data?.similarity !== "number") {
      throw new Error("Received invalid similarity score from API.");
    }
    return response.data;
  };

  const calculateMCS = async (pair: string) => {
    const response = await api.get<MCSResult>(`/chem/mcs`, {
      params: { smiles: pair },
    });
    if (typeof response.data?.num_atoms !== "number") {
      throw new Error("Received an invalid common substructure from API.");
    }
    return response.data;
  };

  const handleCalculate = async (e?: FormEvent) => {
    e?.preventDefault();
    const trimmedSmiles1 = smiles1.trim();
    const trimmedSmiles2 = smiles2.trim();
    if (!trimmedSmiles1 || !trimmedSmiles2) {
      setError("Please provide both SMILES strings");
      setResult(null);
      setMcs(null);
      return;
    }
    setLoading(true);
    setError(null);
    setResult(null);
    setMcs(null);
    setWarning(null);
    try {
      const pair = `${trimmedSmiles1},${trimmedSmiles2}`;
      if (mode === "mcs") {
        setMcs(await calculateMCS(pair));
      } else {
        const data = await calculateSimilarity(pair);
        setResult(data.similarity);
        setWarning(data.warning);
      }
      addRecentMolecule({
        smiles: trimmedSmiles1,
        name: "Molecule 1 (similarity)",
        timestamp: new Date().toISOString(),
      });
      addRecentMolecule({
        smiles: trimmedSmiles2,
        name: "Molecule 2 (similarity)",
        timestamp: new Date().toISOString(),
      });
    } catch (err) {
      console.error("Similarity calculation error:", err);
      setError(getErrorMessage("chem", err));
      setResult(null);
      setMcs(null);
    } finally {
      setLoading(false);
    }
  };

  // A new toolkit may not offer the current fingerprint: fall back to its first one.
  const handleToolkitChange = (newToolkit: Toolkit) => {
    setToolkit(newToolkit);
    const newOptions = getFingerprinterOptions(newToolkit);
    if (!newOptions.some(([value]) => value === fingerprinter)) {
      setFingerprinter(newOptions[0]?.[0] ?? "ECFP");
    }
  };

  // MAPC is a MinHash sketch: only the Jaccard (Tanimoto) coefficient applies.
  const handleFingerprinterChange = (value: string) => {
    setFingerprinter(value);
    if (value === "MAPC") setMetric("tanimoto");
  };

  const usesRadius = fingerprinter === "ECFP" || fingerprinter === "FeatMorgan";
  const usesBits = fingerprinter !== "MACCS" && fingerprinter !== "Pharm2D";
  const isTversky = metric === "tversky";
  const hasResult = typeof result === "number" && !isNaN(result) && !loading;
  const hasMCS = mcs !== null && !loading;

  useRevealOnResult("tc-results", loading, result !== null || mcs !== null, !!error);

  return (
    <div className="pc-bento">
      <Cell id="tc-input" title="Structures to compare" className="pc-t-input">
        <form onSubmit={handleCalculate} className="pc-tool-form">
          <SMILESInput
            value={smiles1}
            onChange={setSmiles1}
            id="smiles-input-1"
            label="Molecule 1 SMILES"
            required={true}
          />
          <SMILESInput
            value={smiles2}
            onChange={setSmiles2}
            id="smiles-input-2"
            label="Molecule 2 SMILES"
            required={true}
          />
          <div className="pc-opt-group">
            <span className="pc-lbl" id="tc-mode">
              Comparison
            </span>
            <Seg
              labelId="tc-mode"
              value={mode}
              onChange={setMode}
              options={[
                { value: "fingerprint", label: "Fingerprint score" },
                { value: "mcs", label: "Common core" },
              ]}
            />
          </div>
          {mode === "fingerprint" && (
            <>
              <div className="pc-opt-group">
                <span className="pc-lbl" id="tc-toolkit">
                  Toolkit
                </span>
                <Seg
                  labelId="tc-toolkit"
                  value={toolkit}
                  onChange={handleToolkitChange}
                  options={[
                    { value: "rdkit", label: "RDKit" },
                    { value: "cdk", label: "CDK" },
                  ]}
                />
              </div>
              <div className="pc-field-row">
                <Select
                  label="Fingerprinter"
                  value={fingerprinter}
                  onChange={handleFingerprinterChange}
                  options={getFingerprinterOptions(toolkit)}
                />
                <Select
                  label="Metric"
                  value={metric}
                  onChange={setMetric}
                  disabled={fingerprinter === "MAPC"}
                  options={METRIC_OPTIONS}
                />
              </div>
              <div className="pc-field-row">
                <Select
                  label="Bits"
                  value={String(nBits)}
                  onChange={(v) => setNBits(Number(v))}
                  disabled={!usesBits}
                  options={[
                    ["1024", "1024"],
                    ["2048", "2048"],
                    ["4096", "4096"],
                  ]}
                />
                <Select
                  label="Radius"
                  value={String(radius)}
                  onChange={(v) => setRadius(Number(v))}
                  disabled={!usesRadius}
                  options={[
                    ["2", "2 (ECFP4)"],
                    ["3", "3 (ECFP6)"],
                    ["4", "4 (ECFP8)"],
                  ]}
                />
              </div>
              {isTversky && (
                <div className="pc-field-row">
                  <Select
                    label="Tversky α (molecule 1)"
                    value={String(alpha)}
                    onChange={(v) => setAlpha(Number(v))}
                    options={TVERSKY_WEIGHTS}
                  />
                  <Select
                    label="Tversky β (molecule 2)"
                    value={String(beta)}
                    onChange={(v) => setBeta(Number(v))}
                    options={TVERSKY_WEIGHTS}
                  />
                </div>
              )}
              {!usesRadius && <p className="pc-note">Radius only applies to ECFP and FCFP.</p>}
              {fingerprinter === "MAPC" && (
                <p className="pc-note">
                  MAPC is a MinHash sketch, so only the Jaccard (Tanimoto) coefficient applies.
                </p>
              )}
            </>
          )}
          {mode === "mcs" && (
            <p className="pc-note">
              Finds the largest substructure both molecules share and highlights it. Whole rings
              only, so the core stays chemically meaningful. RDKit only.
            </p>
          )}
          <div className="pc-row pc-actions">
            <Button type="submit" disabled={loading || !smiles1.trim() || !smiles2.trim()}>
              {loading ? <Loader2 className="animate-spin" /> : <Calculator />}
              {loading
                ? "Calculating…"
                : mode === "mcs"
                  ? "Find common core"
                  : "Calculate similarity"}
            </Button>
          </div>
        </form>
      </Cell>

      <Cell id="tc-about" title="About molecular similarity" className="pc-t-side">
        <p className="pc-tool-note">
          A fingerprint score measures how many structural features two molecules share. Tanimoto is
          the default and runs from 0 (no common features) to 1 (identical fingerprints).
        </p>
        <dl className="pc-defs">
          <div>
            <dt>0.85 and above</dt>
            <dd>High similarity</dd>
          </div>
          <div>
            <dt>0.7 to 0.85</dt>
            <dd>Good similarity</dd>
          </div>
          <div>
            <dt>0.4 to 0.7</dt>
            <dd>Moderate similarity</dd>
          </div>
          <div>
            <dt>Below 0.4</dt>
            <dd>Low similarity</dd>
          </div>
        </dl>
        <p className="pc-tool-note">
          Those thresholds are calibrated for Tanimoto on ECFP. Read any other coefficient or
          fingerprint by comparison, not against them.
        </p>
        <dl className="pc-defs">
          <div>
            <dt>Twelve metrics</dt>
            <dd>
              Tanimoto, Dice, Cosine, Tversky and eight more. One pair can read quite differently
              under each.
            </dd>
          </div>
          <div>
            <dt>Functional similarity</dt>
            <dd>
              FCFP and Pharm2D type atoms by what they do, not which element they are, so a
              bioisostere scores high where ECFP scores low.
            </dd>
          </div>
          <div>
            <dt>Common core</dt>
            <dd>
              The second mode draws the largest substructure both molecules share, instead of only
              scoring it.
            </dd>
          </div>
        </dl>
      </Cell>

      <Cell
        id="tc-results"
        title={
          hasMCS ? "Maximum common substructure" : hasResult ? "Molecular similarity" : "Results"
        }
        className="pc-t-wide"
        meta={
          hasResult && (
            <span className="pc-tag">
              {metric} · {fingerprinter} · {toolkit.toUpperCase()}
              {usesRadius ? ` · radius ${radius}` : ""}
              {usesBits ? ` · ${nBits} bits` : ""}
            </span>
          )
        }
      >
        {loading && <ToolSkeleton variant="general" />}
        {error && !loading && (
          <GlassErrorCard
            message={error}
            onRetry={() => {
              setError(null);
              document.getElementById("smiles-input-1")?.focus();
            }}
          />
        )}
        {result === null && mcs === null && !loading && !error && (
          <p className="pc-empty">Enter two SMILES strings to compare them.</p>
        )}
        {hasResult && result !== null && (
          <div className="pc-tool-form">
            <div className="text-center">
              <div
                className={`mb-2 text-5xl font-bold whitespace-nowrap ${getSimilarityColor(result)}`}
              >
                {result.toFixed(4)}
              </div>
              <p className="text-sm text-muted-foreground">{getSimilarityDescription(result)}</p>
            </div>
            <div>
              <div className="h-3 w-full overflow-hidden rounded-full bg-accent">
                <div
                  className={`h-full rounded-full transition-all duration-500 ease-out ${getGaugeBgColor(result)}`}
                  style={{ width: `${Math.max(1, Math.max(0, result) * 100)}%` }}
                />
              </div>
              <div className="mt-1 flex justify-between px-1 text-xs text-muted-foreground">
                <span>0.0</span>
                <span>0.5</span>
                <span>1.0</span>
              </div>
            </div>
            {warning && <p className="pc-note">{warning}</p>}
            <div className="pc-result-grid">
              <MoleculeCard smiles={smiles1} title="Molecule 1" size="lg" />
              <MoleculeCard smiles={smiles2} title="Molecule 2" size="lg" />
            </div>
          </div>
        )}
        {hasMCS && mcs !== null && (
          <div className="pc-tool-form">
            {mcs.num_atoms === 0 ? (
              <p className="pc-empty">These two molecules share no common substructure.</p>
            ) : (
              <>
                <div className="text-center">
                  <div
                    className={`mb-2 text-5xl font-bold whitespace-nowrap ${getSimilarityColor(mcs.atom_similarity)}`}
                  >
                    {mcs.atom_similarity.toFixed(4)}
                  </div>
                  <p className="text-sm text-muted-foreground">
                    {mcs.num_atoms} atoms and {mcs.num_bonds} bonds in common
                  </p>
                </div>
                {mcs.canceled && (
                  <p className="pc-note">
                    The search hit its time limit, so this is the largest core found so far rather
                    than the proven maximum.
                  </p>
                )}
                <div className="pc-result-grid">
                  <CoreDepiction
                    smiles={smiles1.trim()}
                    atomIds={mcs.molecules[0]?.atom_indices ?? []}
                    smarts={mcs.smarts}
                    title="Molecule 1"
                  />
                  <CoreDepiction
                    smiles={smiles2.trim()}
                    atomIds={mcs.molecules[1]?.atom_indices ?? []}
                    smarts={mcs.smarts}
                    title="Molecule 2"
                  />
                </div>
                <dl className="pc-defs">
                  <div>
                    <dt>Atom similarity</dt>
                    <dd>{mcs.atom_similarity.toFixed(4)}</dd>
                  </div>
                  <div>
                    <dt>Bond similarity</dt>
                    <dd>{mcs.bond_similarity.toFixed(4)}</dd>
                  </div>
                  <div>
                    <dt>SMARTS</dt>
                    <dd className="break-all" dir="ltr">
                      {mcs.smarts}
                    </dd>
                  </div>
                </dl>
              </>
            )}
          </div>
        )}
      </Cell>
    </div>
  );
};

export default SimilarityView;
