// This file contains functions to interact with the chemical structure API
import { failed } from "@/lib/error-messages";
import api from "./api";
import type { AxiosError } from "axios";
import type {
  StructureErrorResult,
  DescriptorResult,
  MultipleDescriptorResult,
  FixRadicalsResult,
  StandardizeResult,
  PubChemLookupResult,
  ResolveIdentifierResult,
  CoconutPreprocessingResult,
  SimilarityResult,
  SimilarityMatrixResult,
  MCSResult,
} from "../types/api";

const CHEM_URL = "/chem";

/**
 * Generate all possible stereoisomers for a given SMILES string
 */
const generateStereoisomers = async (smiles: string): Promise<string[]> => {
  try {
    const response = await api.get<string[]>(`${CHEM_URL}/stereoisomers`, {
      params: { smiles },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to generate stereoisomers", error);
  }
};

/**
 * Calculate molecular descriptors for a given SMILES string
 */
const calculateDescriptors = async (
  smiles: string,
  toolkit = "rdkit",
  format = "json"
): Promise<DescriptorResult> => {
  try {
    const response = await api.get<DescriptorResult>(`${CHEM_URL}/descriptors`, {
      params: { smiles, toolkit, format },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to calculate descriptors", error);
  }
};

/**
 * Calculate descriptors for multiple SMILES strings
 */
const calculateMultipleDescriptors = async (
  smilesList: string,
  toolkit = "rdkit"
): Promise<MultipleDescriptorResult> => {
  try {
    const response = await api.get<MultipleDescriptorResult>(`${CHEM_URL}/descriptors/multiple`, {
      params: { smiles: smilesList, toolkit },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to calculate multiple descriptors", error);
  }
};

/**
 * Generate HOSE codes for a given SMILES string
 */
const generateHOSECodes = async (
  smiles: string,
  spheres = 2,
  toolkit = "rdkit",
  ringsize = false
): Promise<string[]> => {
  try {
    const response = await api.get<string[]>(`${CHEM_URL}/HOSEcode`, {
      params: { smiles, spheres, toolkit, ringsize },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to generate HOSE codes", error);
  }
};

/**
 * Check a SMILES string for errors and optionally standardize it
 */
const checkStructureErrors = async (smiles: string, fix = false): Promise<StructureErrorResult> => {
  try {
    const response = await api.get<StructureErrorResult>(`${CHEM_URL}/errors`, {
      params: { smiles, fix },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to check structure errors", error);
  }
};

/**
 * Calculate natural product (NP) likeness score
 */
const calculateNPLikeness = async (smiles: string): Promise<number> => {
  try {
    const response = await api.get<number>(`${CHEM_URL}/nplikeness/score`, {
      params: { smiles },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to calculate NP likeness score", error);
  }
};

/**
 * Calculate Tanimoto similarity between two or more molecules
 */
const calculateTanimotoSimilarity = async (
  smiles: string,
  toolkit = "rdkit",
  fingerprinter = "ECFP",
  nBits = 2048,
  radius = 2
): Promise<number | string> => {
  try {
    const response = await api.get<number | string>(`${CHEM_URL}/tanimoto`, {
      params: { smiles, toolkit, fingerprinter, nBits, radius },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to calculate Tanimoto similarity", error);
  }
};

/**
 * Score similarity under a chosen fingerprint and coefficient. Generalises
 * calculateTanimotoSimilarity: three or more molecules come back as a matrix.
 */
const calculateSimilarity = async (
  smiles: string,
  options: {
    toolkit?: string;
    fingerprinter?: string;
    metric?: string;
    nBits?: number;
    radius?: number;
    alpha?: number;
    beta?: number;
  } = {}
): Promise<SimilarityResult | SimilarityMatrixResult> => {
  const {
    toolkit = "rdkit",
    fingerprinter = "ECFP",
    metric = "tanimoto",
    nBits = 2048,
    radius = 2,
    alpha = 0.5,
    beta = 0.5,
  } = options;
  try {
    const response = await api.get<SimilarityResult | SimilarityMatrixResult>(
      `${CHEM_URL}/similarity`,
      { params: { smiles, toolkit, fingerprinter, metric, nBits, radius, alpha, beta } }
    );
    return response.data;
  } catch (error) {
    throw failed("Failed to calculate similarity", error);
  }
};

/**
 * Find the maximum common substructure shared by two or more molecules.
 */
const calculateMaximumCommonSubstructure = async (
  smiles: string,
  options: {
    ringMatchesRingOnly?: boolean;
    completeRingsOnly?: boolean;
    timeout?: number;
  } = {}
): Promise<MCSResult> => {
  const { ringMatchesRingOnly = true, completeRingsOnly = true, timeout = 10 } = options;
  try {
    const response = await api.get<MCSResult>(`${CHEM_URL}/mcs`, {
      params: {
        smiles,
        ring_matches_ring_only: ringMatchesRingOnly,
        complete_rings_only: completeRingsOnly,
        timeout,
      },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to find the maximum common substructure", error);
  }
};

/**
 * Preprocess a molecule for COCONUT database submissions
 */
const coconutPreprocessing = async (
  smiles: string,
  _3d_mol = false,
  descriptors = false
): Promise<CoconutPreprocessingResult> => {
  try {
    const response = await api.get<CoconutPreprocessingResult>(
      `${CHEM_URL}/coconut/pre-processing`,
      {
        params: { smiles, _3d_mol, descriptors },
      }
    );
    return response.data;
  } catch (error) {
    throw failed("Failed to preprocess for COCONUT", error);
  }
};

/**
 * Generate functional groups for a molecule using Ertl's algorithm
 */
const generateFunctionalGroups = async (smiles: string): Promise<unknown[]> => {
  try {
    const response = await api.get<unknown[]>(`${CHEM_URL}/ertlfunctionalgroup`, {
      params: { smiles },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to generate functional groups", error);
  }
};

/**
 * Generate standardized tautomer for a molecule
 */
const generateStandardizedTautomer = async (smiles: string): Promise<string> => {
  try {
    const response = await api.get<string>(`${CHEM_URL}/standarizedTautomer`, {
      params: { smiles },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to generate standardized tautomer", error);
  }
};

/**
 * Fix radicals (single electrons) in molecules
 */
const fixRadicals = async (smiles: string): Promise<FixRadicalsResult> => {
  try {
    const response = await api.get<FixRadicalsResult>(`${CHEM_URL}/fixRadicals`, {
      params: { smiles },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to fix radicals", error);
  }
};

/**
 * Standardize a molblock using the ChEMBL curation pipeline
 */
const standardizeMolblock = async (molblock: string): Promise<StandardizeResult> => {
  try {
    const response = await api.post<StandardizeResult>(`${CHEM_URL}/standardize`, molblock, {
      headers: {
        "Content-Type": "text/plain",
      },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to standardize molblock", error);
  }
};

/**
 * Find chemical structure by name, formula, or identifier using the PubChem database
 */
const lookupPubChem = async (identifier: string): Promise<PubChemLookupResult> => {
  try {
    const response = await api.get<PubChemLookupResult>(`${CHEM_URL}/pubchem/smiles`, {
      params: { identifier },
    });
    return response.data;
  } catch (error) {
    throw failed("Failed to look up structure in PubChem", error);
  }
};

/**
 * Resolve a chemical identifier (SMILES, InChI, SELFIES, IUPAC name, trade or
 * common name, molecular formula, CAS number, PubChem CID or InChIKey) to a
 * structure. Resolve once here and reuse the SMILES for the other endpoints.
 */
const resolveIdentifier = async (
  identifier: string,
  usePubchem = true
): Promise<ResolveIdentifierResult> => {
  try {
    const response = await api.get<ResolveIdentifierResult>(`${CHEM_URL}/resolve`, {
      params: { identifier, use_pubchem: usePubchem },
    });
    return response.data;
  } catch (error) {
    // The API explains why an identifier could not be resolved; keep that
    // message rather than replacing it with a generic one.
    const detail = (error as AxiosError<{ detail?: string }>)?.response?.data?.detail;
    throw detail ? new Error(detail) : failed("Failed to resolve the identifier", error);
  }
};

// Create an alias for calculateDescriptors as getDescriptors for backward compatibility
const getDescriptors = calculateDescriptors;

// Export individual functions
export {
  generateStereoisomers,
  resolveIdentifier,
  calculateDescriptors,
  calculateMultipleDescriptors,
  generateHOSECodes,
  checkStructureErrors,
  calculateNPLikeness,
  calculateTanimotoSimilarity,
  calculateSimilarity,
  calculateMaximumCommonSubstructure,
  coconutPreprocessing,
  generateFunctionalGroups,
  generateStandardizedTautomer,
  fixRadicals,
  getDescriptors,
  lookupPubChem,
  standardizeMolblock,
};

// Assemble all functions into a service object
const chemService = {
  generateStereoisomers,
  resolveIdentifier,
  calculateDescriptors,
  getDescriptors, // Include the alias
  calculateMultipleDescriptors,
  generateHOSECodes,
  checkStructureErrors,
  calculateNPLikeness,
  calculateTanimotoSimilarity,
  calculateSimilarity,
  calculateMaximumCommonSubstructure,
  coconutPreprocessing,
  generateFunctionalGroups,
  generateStandardizedTautomer,
  fixRadicals,
  lookupPubChem,
  standardizeMolblock,
};

export default chemService;
