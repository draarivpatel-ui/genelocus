/**
 * GeneLocus Educational Presets
 * Four curated demo sequences for the GenomeX hackathon.
 * All sequences are deterministic and educational.
 */

// ---------------------------------------------------------------------------
// Preset 1: Beta-Globin Sickle-Cell (Glu6Val)
// HBB gene coding sequence fragment showing the sickle-cell mutation
// Reference: GAG (Glu) at codon 6 -> GTG (Val) in sickle cell disease
// ---------------------------------------------------------------------------

const HBB_REFERENCE = {
  id: 'hbb-reference',
  name: 'Beta-Globin (HBB) Reference',
  description: 'Normal beta-globin coding sequence fragment. The 6th codon GAG codes for glutamate (Glu6).',
  sequence: 'ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA',
  mutation: null,
};

const HBB_SICKLE = {
  id: 'hbb-sickle',
  name: 'Beta-Globin Sickle-Cell (Glu6Val)',
  description: 'Sickle-cell variant: codon 6 changes from GAG (Glu) to GTG (Val). A single A->T substitution at position 19 causes glutamate to be replaced by valine, leading to hemoglobin polymerization and sickle-shaped red blood cells. (Note: Glu6 refers to mature protein numbering after initiator Met cleavage; it is codon 7 of the CDS.)',
  sequence: 'ATGGTGCATCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA',
  mutation: { position: 19, ref: 'A', alt: 'T', codon: 7, refAA: 'Glu', altAA: 'Val' },
  reference: HBB_REFERENCE.sequence,
};

// ---------------------------------------------------------------------------
// Preset 2: GFP Coding Sequence & EcoRI/BamHI Plasmid Digest
// Green fluorescent protein with flanking restriction sites
// ---------------------------------------------------------------------------

const GFP_PLASMID = {
  id: 'gfp-plasmid',
  name: 'GFP Coding Sequence & Plasmid Digest',
  description: 'Green fluorescent protein (GFP) coding sequence cloned into a plasmid with EcoRI and BamHI sites. Try the Restriction Digest tab to see virtual gel bands.',
  sequence: 'GAATTCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTAAGGATCC',
  circular: true,
  enzymes: ['EcoRI', 'BamHI'],
  notes: 'EcoRI site at the 5\' end (GAATTC), BamHI site at the 3\' end (GGATCC). GFP is 238 amino acids (~26.9 kDa).',
};

// ---------------------------------------------------------------------------
// Preset 3: BRCA1 N-terminal Frameshift Demo
// A 1-bp deletion causing a frameshift in an illustrative BRCA1 N-terminal
// coding region excerpt (not a specific annotated exon)
// ---------------------------------------------------------------------------

const BRCA1_REFERENCE = {
  id: 'brca1-reference',
  name: 'BRCA1 N-terminal Coding Region Excerpt (illustrative)',
  description: 'An illustrative excerpt of the BRCA1 N-terminal coding region (starts at the ATG initiation codon). BRCA1 is a tumor suppressor gene; mutations increase breast and ovarian cancer risk. This is a synthetic teaching fragment, not a full annotated exon.',
  sequence: 'ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAAATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGACCACATATTTTGCAAATTTTGCATGCTGAAACTTCTCAACCAGAAGAAAGGGCCTTCACAGTGTCCTTTATGTAAGAATGATATAACCAAAAGGAGCCTACAAGAAAGTACGAGATTTAGTCCGACTGCTAAACAGTTTAAATCCTGGAATTGATTCTTGTGGATGTTTACATTTGGGAGCAAATCACAAATTGCTTCCAGTTCGTAAACAGTTTGTCTAATTGTTGGCAGGAGCCTGTTCGTAAGTTATTAAAGAAGGCTGATGCTTTAGATAAATTCAGATGTCATCTTACTAGTTTTATGAAACAGAAACAAATGAAAGTACAGTTTGCAGAAATGAAACAGAAACAAATGAAAGTACAGTTTGCAGAAATG',
  mutation: null,
};

const BRCA1_FRAMESHIFT = {
  id: 'brca1-frameshift',
  name: 'BRCA1 N-terminal Frameshift (1-bp Deletion, illustrative)',
  description: 'A single nucleotide deletion (del) at position 40 in an illustrative BRCA1 N-terminal coding excerpt causes a frameshift. Every codon after the deletion is changed, typically creating a premature stop codon. This is how many pathogenic BRCA1 variants work.',
  sequence: 'ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAAATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGACCACATATTTTGCAAATTTTGCATGCTGAAACTTCTCAACCAGAAGAAAGGGCCTTCACAGTGTCCTTTATGTAAGAATGATATAACCAAAAGGAGCCTACAAGAAAGTACGAGATTTAGTCCGACTGCTAAACAGTTTAAATCCTGGAATTGATTCTTGTGGATGTTTACATTTGGGAGCAAATCACAAATTGCTTCCAGTTCGTAAACAGTTTGTCTAATTGTTGGCAGGAGCCTGTTCGTAAGTTATTAAAGAAGGCTGATGCTTTAGATAAATTCAGATGTCATCTTACTAGTTTTATGAAACAGAAACAAATGAAAGTACAGTTTGCAGAAATGAAACAGAAACAAATGAAAGTACAGTTTGCAGAAATG',
  mutation: { type: 'deletion', position: 40, length: 1 },
  reference: BRCA1_REFERENCE.sequence,
};

// Compute the frameshift sequence by deleting 1 bp at position 40 from the reference
BRCA1_FRAMESHIFT.sequence = BRCA1_REFERENCE.sequence.slice(0, 40) + BRCA1_REFERENCE.sequence.slice(41);

// ---------------------------------------------------------------------------
// Preset 4: Lactase Persistence & Hardy-Weinberg
// LCT gene variant associated with lactase persistence in European populations
// ---------------------------------------------------------------------------

const LACTASE_PRESET = {
  id: 'lactase-hwe',
  name: 'Lactase Persistence & Hardy-Weinberg',
  description: 'The LCT -13910C>T variant (rs4988235) is associated with lactase persistence in European populations. The T allele allows adults to digest lactose. Use the Inheritance & HWE tab to analyze population genotype counts.',
  sequence: 'CCTTCCCTTGGCTTCAGGCCTCAGCCTTGCTGCCATTCTCCAGTTCCTAACTCATGCCAGCCTTCTCTTTCAGCCAGATTCTGAGCTCCTTGGATTCAGCCTCGGTGCCTGGAAGAATGCAGCCTTCCTCTCATCGCCAGGCAGTCCTTCTGTCTCAACATGGCCTAACTTCTCCCTCTCAGCTCCAGCCTTTCTCTCTAATCTCAGGCTTCAACTGCTGCTAATCTCAACTCCTGGTTCAGGCCAAGTGCTCTACCCTCATTTCTGAGCAAATAACTCTGTCTCCAACGGTTTCTTTCACTTCTGAGCCACAGTTATTTTTCAGCTCTTAAGGGATGCTTCAAGTCTCTGATATTTAAATGCTTCAGGGTCAAGATTTTATTAAATGACATATTTATGACTTATTAATTTTCAAGTGCATTTTTATTTTAAATAAATTTCAGGCCGGGCGTGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGATCACGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAAAAATACAAAAAATTAGCCGGGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCGGGAGGCTGAGGCAGGAGAA',
  variant: { name: 'LCT -13910C>T', rsId: 'rs4988235', ref: 'C', alt: 'T' },
  hweExample: {
    description: 'Example: A population of 1000 individuals genotyped at the LCT -13910 locus.',
    observed: { CC: 490, CT: 420, TT: 90 },
    note: 'CC = lactose intolerant, CT/TT = lactase persistent. Calculate p, q, expected counts, and run chi-square.',
  },
};

// ---------------------------------------------------------------------------
// Export all presets
// ---------------------------------------------------------------------------

export const PRESETS = {
  hbb_reference: HBB_REFERENCE,
  hbb_sickle: HBB_SICKLE,
  gfp_plasmid: GFP_PLASMID,
  brca1_reference: BRCA1_REFERENCE,
  brca1_frameshift: BRCA1_FRAMESHIFT,
  lactase_hwe: LACTASE_PRESET,
};

export const PRESET_LIST = [
  { id: 'hbb_sickle', name: 'Beta-Globin Sickle-Cell (Glu6Val)', tab: 'variants', description: HBB_SICKLE.description },
  { id: 'gfp_plasmid', name: 'GFP Plasmid & Restriction Digest', tab: 'restriction', description: GFP_PLASMID.description },
  { id: 'brca1_frameshift', name: 'BRCA1 Frameshift Demo (illustrative)', tab: 'variants', description: BRCA1_FRAMESHIFT.description },
  { id: 'lactase_hwe', name: 'Lactase Persistence & Hardy-Weinberg', tab: 'genetics', description: LACTASE_PRESET.description },
];

/** Get a preset by ID. */
export function getPreset(id) {
  return PRESETS[id] || null;
}

/** Get the guided demo sequence (cycles through all 4 presets). */
export function getGuidedDemo() {
  return PRESET_LIST;
}
