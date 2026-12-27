import { describe, it, expect, vi } from "vitest";
import { fireEvent, render, screen, within } from "@testing-library/react";
import { AppProvider } from "@/context/AppContext";
import AllFiltersView from "@/components/chem/AllFiltersView";
import api from "@/services/api";

vi.mock("@/services/api", () => ({
  default: {
    post: vi.fn(async () => ({
      data: ["CCO : T, T, T, F, T, T, 0.41, 1.98, -0.12"],
    })),
  },
}));

vi.mock("@/services/toolsService", () => ({
  applyChemicalFiltersDetailed: vi.fn(async () => ({
    total_molecules: 1,
    passing_molecules: 1,
    filter_operator: "OR",
    results: [
      {
        smiles: "CCO",
        valid: true,
        overall_pass: true,
        filters: {
          lipinski: { passes: true, details: "0 violations", violations: [] },
        },
      },
    ],
  })),
}));

const renderView = () =>
  render(
    <AppProvider>
      <AllFiltersView />
    </AppProvider>
  );

describe("AllFiltersView (bento)", () => {
  it("lays out input, about, options and results panels", () => {
    renderView();
    expect(screen.getByRole("region", { name: "Structure input" })).toBeInTheDocument();
    expect(screen.getByRole("region", { name: "About chemical filters" })).toBeInTheDocument();
    const options = screen.getByRole("region", { name: "Options" });
    expect(within(options).getByRole("switch", { name: /^PAINS/ })).toBeInTheDocument();
    expect(within(options).getByRole("switch", { name: /Rule of 3/ })).toBeInTheDocument();
    expect(within(options).getByLabelText(/QED/)).toBeInTheDocument();
    expect(
      within(options).getByRole("radiogroup", { name: "Filter match logic" })
    ).toBeInTheDocument();
    expect(screen.getByRole("region", { name: "Results" })).toHaveTextContent(/Enter SMILES/);
  });

  it("tabulates the filter results", async () => {
    renderView();
    fireEvent.change(screen.getByLabelText(/Molecule list/), { target: { value: "CCO" } });
    fireEvent.click(screen.getByRole("button", { name: /Apply filters/i }));
    const results = await screen.findByRole("region", { name: "Filter results" });
    expect(api.post).toHaveBeenCalled();
    expect(within(results).getByText("CCO")).toBeInTheDocument();
    expect(within(results).getByText("0.41")).toBeInTheDocument();
    expect(within(results).getAllByLabelText("Fail")).toHaveLength(1);
    expect(within(results).getByRole("button", { name: /Download/ })).toBeInTheDocument();
  });

  it("sends resolve_names off by default", async () => {
    vi.mocked(api.post).mockClear();
    renderView();
    fireEvent.change(screen.getByLabelText(/Molecule list/), { target: { value: "CCO" } });
    fireEvent.click(screen.getByRole("button", { name: /Apply filters/i }));
    await screen.findByRole("region", { name: "Filter results" });
    const params = vi.mocked(api.post).mock.calls[0]?.[2]?.params as
      Record<string, unknown> | undefined;
    expect(params?.resolve_names).toBe(false);
  });

  it("accepts names and formulas when the input switch is on", async () => {
    vi.mocked(api.post).mockClear();
    renderView();
    const options = screen.getByRole("region", { name: "Options" });
    fireEvent.click(within(options).getByRole("switch", { name: /Accept names and formulas/i }));

    expect(screen.getByLabelText(/Molecule list \(SMILES or names\)/)).toBeInTheDocument();

    fireEvent.change(screen.getByLabelText(/Molecule list/), { target: { value: "Panadol" } });
    fireEvent.click(screen.getByRole("button", { name: /Apply filters/i }));
    await screen.findByRole("region", { name: "Filter results" });

    const calls = vi.mocked(api.post).mock.calls;
    const params = calls[calls.length - 1]?.[2]?.params as Record<string, unknown> | undefined;
    expect(params?.resolve_names).toBe(true);
  });

  it("explains an entry the server could not resolve", async () => {
    vi.mocked(api.post).mockResolvedValueOnce({
      data: [
        "CCO : T, T, T, F, T, T, 0.41, 1.98, -0.12",
        "Notacompound : ERROR: 'Notacompound' could not be resolved: PubChem has no compound for this name",
      ],
    });
    renderView();
    const options = screen.getByRole("region", { name: "Options" });
    fireEvent.click(within(options).getByRole("switch", { name: /Accept names and formulas/i }));
    fireEvent.change(screen.getByLabelText(/Molecule list/), {
      target: { value: "CCO\nNotacompound" },
    });
    fireEvent.click(screen.getByRole("button", { name: /Apply filters/i }));

    const results = await screen.findByRole("region", { name: "Filter results" });
    expect(within(results).getByText(/PubChem has no compound for this name/)).toBeInTheDocument();
    expect(within(results).getByText("Not resolved")).toBeInTheDocument();
    // The failed entry must not read as nine failed filters.
    expect(within(results).getAllByLabelText("Fail")).toHaveLength(1);
  });

  it("explains a formula that matches several compounds", async () => {
    vi.mocked(api.post).mockResolvedValueOnce({
      data: [
        "C9H8O4 : ERROR: 'C9H8O4' matches at least 1252 compounds in PubChem (Aspirin, Oxybenzone); send the SMILES of the one you mean",
      ],
    });
    renderView();
    const options = screen.getByRole("region", { name: "Options" });
    fireEvent.click(within(options).getByRole("switch", { name: /Accept names and formulas/i }));
    fireEvent.change(screen.getByLabelText(/Molecule list/), { target: { value: "C9H8O4" } });
    fireEvent.click(screen.getByRole("button", { name: /Apply filters/i }));

    const results = await screen.findByRole("region", { name: "Filter results" });
    expect(within(results).getByText(/matches at least 1252 compounds/)).toBeInTheDocument();
    expect(within(results).queryAllByLabelText("Fail")).toHaveLength(0);
    expect(within(results).queryAllByLabelText("Pass")).toHaveLength(0);
  });

  it("shows the detailed breakdown when detailed mode is on", async () => {
    renderView();
    fireEvent.click(screen.getByRole("switch", { name: /detailed violation/i }));
    fireEvent.change(screen.getByLabelText(/Molecule list/), { target: { value: "CCO" } });
    fireEvent.click(screen.getByRole("button", { name: /Apply filters/i }));
    const detail = await screen.findByRole("region", { name: "Detailed filter results" });
    expect(within(detail).getByText("0 violations")).toBeInTheDocument();
  });
});
