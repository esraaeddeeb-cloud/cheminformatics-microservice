import { describe, it, expect, vi, beforeEach } from "vitest";
import { fireEvent, render, screen, within } from "@testing-library/react";
import { AppProvider } from "@/context/AppContext";
import SimilarityView from "@/components/chem/SimilarityView";

const get = vi.fn(async (url: string, ..._args: unknown[]) => {
  if (url === "/chem/mcs") {
    return {
      data: {
        smarts: "[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1",
        num_atoms: 6,
        num_bonds: 6,
        canceled: false,
        atom_similarity: 0.5,
        bond_similarity: 0.5,
        molecules: [
          {
            smiles: "CCO",
            num_atoms: 3,
            num_bonds: 2,
            atom_indices: [0, 1],
            bond_indices: [0],
          },
          {
            smiles: "CCN",
            num_atoms: 3,
            num_bonds: 2,
            atom_indices: [0, 1],
            bond_indices: [0],
          },
        ],
      },
    };
  }
  return {
    data: {
      similarity: 0.75,
      metric: "tanimoto",
      fingerprinter: "ECFP",
      toolkit: "rdkit",
      molecules: ["CCO", "CCN"],
      warning: null,
    },
  };
});
vi.mock("@/services/api", () => ({
  default: { get: (url: string, ...a: unknown[]) => get(url, ...a) },
}));

const renderView = () =>
  render(
    <AppProvider>
      <SimilarityView />
    </AppProvider>
  );

const enterPair = () => {
  fireEvent.change(screen.getByLabelText(/Molecule 1 SMILES/), { target: { value: "CCO" } });
  fireEvent.change(screen.getByLabelText(/Molecule 2 SMILES/), { target: { value: "CCN" } });
};

describe("SimilarityView (bento)", () => {
  beforeEach(() => get.mockClear());

  it("lays out input, about and results panels", () => {
    renderView();
    expect(screen.getByRole("region", { name: "Structures to compare" })).toBeInTheDocument();
    expect(screen.getByRole("region", { name: "About molecular similarity" })).toBeInTheDocument();
    expect(screen.getByRole("region", { name: "Results" })).toHaveTextContent(/Enter two SMILES/);
  });

  it("shows the similarity score in the results panel", async () => {
    renderView();
    enterPair();
    fireEvent.click(screen.getByRole("button", { name: /Calculate similarity/i }));
    const results = await screen.findByRole("region", { name: "Molecular similarity" });
    expect(within(results).getByText("0.7500")).toBeInTheDocument();
    expect(within(results).getByText(/Good similarity/)).toBeInTheDocument();
    expect(get).toHaveBeenCalledWith("/chem/similarity", {
      params: {
        smiles: "CCO,CCN",
        toolkit: "rdkit",
        fingerprinter: "ECFP",
        metric: "tanimoto",
        nBits: 2048,
        radius: 2,
        alpha: 0.5,
        beta: 0.5,
      },
    });
  });

  it("sends the chosen metric", async () => {
    renderView();
    enterPair();
    fireEvent.change(screen.getByLabelText("Metric"), { target: { value: "dice" } });
    fireEvent.click(screen.getByRole("button", { name: /Calculate similarity/i }));
    await screen.findByRole("region", { name: "Molecular similarity" });
    expect(get).toHaveBeenCalledWith(
      "/chem/similarity",
      expect.objectContaining({ params: expect.objectContaining({ metric: "dice" }) })
    );
  });

  it("offers the functional fingerprints on RDKit", () => {
    renderView();
    const options = within(screen.getByLabelText("Fingerprinter")).getAllByRole("option");
    const values = options.map((option) => option.getAttribute("value"));
    expect(values).toContain("FeatMorgan");
    expect(values).toContain("Pharm2D");
  });

  it("locks the metric to Tanimoto for the MAPC sketch", () => {
    renderView();
    fireEvent.change(screen.getByLabelText("Fingerprinter"), { target: { value: "MAPC" } });
    expect(screen.getByLabelText("Metric")).toBeDisabled();
    expect(screen.getByLabelText("Metric")).toHaveValue("tanimoto");
  });

  it("finds the common core in the MCS mode", async () => {
    renderView();
    enterPair();
    fireEvent.click(screen.getByRole("radio", { name: "Common core" }));
    fireEvent.click(screen.getByRole("button", { name: /Find common core/i }));
    const results = await screen.findByRole("region", { name: "Maximum common substructure" });
    // The headline score and both coefficients in the definition list read 0.5000.
    expect(within(results).getAllByText("0.5000")).toHaveLength(3);
    expect(within(results).getByText(/6 atoms and 6 bonds in common/)).toBeInTheDocument();
    expect(within(results).getByText("[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1")).toBeInTheDocument();
    expect(get).toHaveBeenCalledWith("/chem/mcs", { params: { smiles: "CCO,CCN" } });
  });
});
