import { describe, it, expect, vi, beforeEach } from "vitest";
import { fireEvent, render, screen, waitFor, within } from "@testing-library/react";
import { AppProvider } from "@/context/AppContext";
import SMILESInput from "@/components/common/SMILESInput";
import { resolveIdentifier } from "@/services/chemService";
import type { ResolveIdentifierResult } from "@/types/api";

vi.mock("@/services/chemService", () => ({
  resolveIdentifier: vi.fn(),
}));

const mockedResolve = vi.mocked(resolveIdentifier);

const ASPIRIN = "CC(=O)OC1=CC=CC=C1C(=O)O";

const result = (over: Partial<ResolveIdentifierResult> = {}): ResolveIdentifierResult => ({
  input: "Panadol",
  input_type: "name",
  resolved_from: "pubchem",
  smiles: ASPIRIN,
  cid: "2244",
  pubchem_link: "https://pubchem.ncbi.nlm.nih.gov/compound/2244",
  ambiguous: false,
  total_matches: 1,
  candidates: [],
  ...over,
});

function renderInput(value = "", onChange = vi.fn()) {
  render(
    <AppProvider>
      <SMILESInput value={value} onChange={onChange} />
    </AppProvider>
  );
  return onChange;
}

describe("SMILESInput resolution", () => {
  beforeEach(() => {
    mockedResolve.mockReset();
  });

  it("has no Resolve action while the field is empty", () => {
    renderInput();
    expect(screen.getByRole("button", { name: /Resolve/ })).toBeDisabled();
  });

  it("resolves a trade name into the field", async () => {
    mockedResolve.mockResolvedValue(result());
    const onChange = renderInput("Panadol");

    fireEvent.click(screen.getByRole("button", { name: /Resolve/ }));

    await waitFor(() => expect(onChange).toHaveBeenCalledWith(ASPIRIN));
    expect(mockedResolve).toHaveBeenCalledWith("Panadol");
    expect(await screen.findByRole("status")).toHaveTextContent(/Resolved “Panadol” with PubChem/);
    expect(screen.getByRole("link", { name: "CID 2244" })).toHaveAttribute(
      "href",
      "https://pubchem.ncbi.nlm.nih.gov/compound/2244"
    );
  });

  it("says nothing extra when the input already was a structure", async () => {
    mockedResolve.mockResolvedValue(
      result({
        input: "CCO",
        input_type: "smiles",
        resolved_from: "input",
        smiles: "CCO",
        cid: null,
        pubchem_link: null,
      })
    );
    const onChange = renderInput("CCO");

    fireEvent.click(screen.getByRole("button", { name: /Resolve/ }));

    await waitFor(() => expect(onChange).toHaveBeenCalledWith("CCO"));
    expect(screen.queryByRole("status")).not.toBeInTheDocument();
  });

  it("lets the user pick when a formula matches several compounds", async () => {
    mockedResolve.mockResolvedValue(
      result({
        input: "C9H8O4",
        input_type: "formula",
        resolved_from: null,
        smiles: null,
        cid: null,
        pubchem_link: null,
        ambiguous: true,
        total_matches: 10,
        candidates: [
          {
            cid: "2244",
            smiles: ASPIRIN,
            name: "Aspirin",
            pubchem_link: "https://pubchem.ncbi.nlm.nih.gov/compound/2244",
          },
          {
            cid: "3715",
            smiles: null,
            name: null,
            pubchem_link: "https://pubchem.ncbi.nlm.nih.gov/compound/3715",
          },
        ],
      })
    );
    const onChange = renderInput("C9H8O4");

    fireEvent.click(screen.getByRole("button", { name: /Resolve/ }));

    const dialog = await screen.findByRole("dialog");
    // The API caps its candidate lookup at ten, so the count must not be
    // presented as the real number of matching compounds.
    expect(dialog).toHaveTextContent(/matches more than 10 compounds/);
    expect(onChange).not.toHaveBeenCalled();
    expect(within(dialog).getByRole("button", { name: /CID 3715/ })).toBeDisabled();

    fireEvent.click(within(dialog).getByRole("button", { name: /Aspirin/ }));

    expect(onChange).toHaveBeenCalledWith(ASPIRIN);
    await waitFor(() => expect(screen.queryByRole("dialog")).not.toBeInTheDocument());
  });

  it("gives the exact count when there are fewer than ten matches", async () => {
    mockedResolve.mockResolvedValue(
      result({
        input: "C2H6O",
        ambiguous: true,
        smiles: null,
        total_matches: 3,
        candidates: [
          {
            cid: "702",
            smiles: "CCO",
            name: "Ethanol",
            pubchem_link: "https://pubchem.ncbi.nlm.nih.gov/compound/702",
          },
        ],
      })
    );
    renderInput("C2H6O");

    fireEvent.click(screen.getByRole("button", { name: /Resolve/ }));

    expect(await screen.findByRole("dialog")).toHaveTextContent(/matches 3 compounds/);
  });

  it("shows the reason an identifier could not be resolved", async () => {
    mockedResolve.mockRejectedValue(
      new Error("Could not resolve 'notadrug' to a chemical structure: PubChem has no compound")
    );
    const onChange = renderInput("notadrug");

    fireEvent.click(screen.getByRole("button", { name: /Resolve/ }));

    expect(await screen.findByRole("alert")).toHaveTextContent(/PubChem has no compound/);
    expect(onChange).not.toHaveBeenCalled();
  });
});

describe("SMILESInput field hint", () => {
  it("says in the field itself that a name or formula is accepted", () => {
    renderInput();
    const field = screen.getByLabelText(/SMILES/);
    expect(field).toHaveAttribute("placeholder", expect.stringContaining("name"));
    expect(field).toHaveAttribute("placeholder", expect.stringContaining("formula"));
  });
});
