/**
 * GeneLocus Educational Presets
 * Curated demo sequences for the GenomeX hackathon.
 * All sequences are deterministic and educational.
 */

// Deterministic synthetic pUC-like vector backbone (zero EcoRI/BamHI sites)
function buildSyntheticBackbone(length) {
  const bases = ['A', 'C', 'G', 'T'];
  let s = 268619;
  const chars = [];
  while (chars.length < length) {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    const base = bases[(s >>> 24) & 3];
    chars.push(base);
    if (chars.length >= 6) {
      const tail = chars.slice(-6).join('');
      if (tail === 'GAATTC' || tail === 'GGATCC') {
        chars[chars.length - 1] = base === 'C' ? 'G' : 'A';
      }
    }
  }
  return chars.join('');
}

// ---------------------------------------------------------------------------
// Preset 1: Beta-Globin Sickle-Cell (Glu6Val)
// HBB gene coding sequence showing the sickle-cell mutation
// Reference: GAG (Glu) at codon 7 of the CDS (Glu6 in mature beta-globin)
// ---------------------------------------------------------------------------

const HBB_REFERENCE = {
  id: 'hbb-reference',
  name: 'Beta-Globin (HBB) Reference',
  description: 'Normal beta-globin coding sequence. The sickle-cell site is GAG (Glu) at codon 7 of the CDS (Glu6 in mature beta-globin after initiator Met cleavage).',
  sequence: 'ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA',
  mutation: null,
};

const HBB_SICKLE = {
  id: 'hbb-sickle',
  name: 'Beta-Globin Sickle-Cell (Glu6Val)',
  description: 'Sickle-cell variant: codon 7 of the CDS (Glu6 in mature beta-globin) changes from GAG (Glu) to GTG (Val). A single A->T substitution at c.20 (0-based index 19) replaces glutamate with valine, leading to hemoglobin polymerization and sickle-shaped red blood cells.',
  sequence: 'ATGGTGCATCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA',
  mutation: { position: 19, cdsPosition: 20, ref: 'A', alt: 'T', codon: 7, refAA: 'Glu', altAA: 'Val' },
  reference: HBB_REFERENCE.sequence,
};

// ---------------------------------------------------------------------------
// Preset 2: EGFP Coding Sequence & EcoRI/BamHI Plasmid Digest
// 720 bp EGFP CDS (239 aa + stop) flanked by EcoRI and BamHI in a 2,700 bp
// synthetic pUC-like vector backbone (3,432 bp circular plasmid)
// ---------------------------------------------------------------------------

const GFP_INSERT = 'GAATTCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTAAGGATCC';
const GFP_BACKBONE = buildSyntheticBackbone(2700);

const GFP_PLASMID = {
  id: 'gfp-plasmid',
  name: 'GFP Coding Sequence & Plasmid Digest',
  description: 'Enhanced green fluorescent protein (EGFP, 239 aa) coding sequence cloned between EcoRI and BamHI in a 2,700 bp synthetic pUC-like plasmid backbone (3,432 bp total). Circular EcoRI+BamHI digest yields 2,706 bp vector and 726 bp insert bands.',
  sequence: GFP_INSERT + GFP_BACKBONE,
  circular: true,
  enzymes: ['EcoRI', 'BamHI'],
  notes: "EcoRI site at 5' end of insert (GAATTC, pos 0), BamHI site at 3' end of insert (GGATCC, pos 726), followed by a 2,700 bp synthetic vector backbone. 239 aa (EGFP, ~26.9 kDa).",
};

// ---------------------------------------------------------------------------
// Preset 3: BRCA1 N-terminal Frameshift Demo
// Clean 480 bp (160 codons) N-terminal CDS excerpt from NCBI NM_007294.4
// (zero internal stop codons) with an illustrative 1-bp deletion at pos 40
// ---------------------------------------------------------------------------

const BRCA1_REFERENCE = {
  id: 'brca1-reference',
  name: 'BRCA1 N-terminal CDS Excerpt (NM_007294.4)',
  description: 'Clean 480 bp (160 codons) N-terminal coding sequence excerpt of human BRCA1 (NCBI RefSeq NM_007294.4, starting at the ATG initiation codon, zero internal stops). Used as the reference for an illustrative frameshift deletion demo.',
  sequence:
    'ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAAATCTTAGAGT' +
    'GTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGACCACATATTTTGCAAATTTTG' +
    'CATGCTGAAACTTCTCAACCAGAAGAAAGGGCCTTCACAGTGTCCTTTATGTAAGAATGATATAACCAAA' +
    'AGGAGCCTACAAGAAAGTACGAGATTTAGTCAACTTGTTGAAGAGCTATTGAAAATCATTTGTGCTTTTC' +
    'AGCTTGACACAGGTTTGGAGTATGCAAACAGCTATAATTTTGCAAAAAAGGAAAATAACTCTCCTGAACA' +
    'TCTAAAAGATGAAGTTTCTATCATCCAAAGTATGGGCTACAGAAACCGTGCCAAAAGACTTCTACAGAGT' +
    'GAACCCGAAAATCCTTCCTTGCAGGAAACCAGTCTCAGTGTCCAACTCTCTAACCTTGGA',
  mutation: null,
};

const BRCA1_FRAMESHIFT = {
  id: 'brca1-frameshift',
  name: 'BRCA1 N-terminal Frameshift (1-bp Deletion, illustrative)',
  description: 'An illustrative 1-bp deletion (c.41delT, 0-based index 40) in the 480 bp NCBI NM_007294.4 BRCA1 N-terminal CDS excerpt causes a reading-frame shift and premature stop codon.',
  sequence: BRCA1_REFERENCE.sequence.slice(0, 40) + BRCA1_REFERENCE.sequence.slice(41),
  mutation: { type: 'deletion', position: 40, length: 1 },
  reference: BRCA1_REFERENCE.sequence,
};

// ---------------------------------------------------------------------------
// Preset 4: Lactase Persistence & Hardy-Weinberg
// Verified GRCh38 MCM6 intron 13 flanking sequence (chr2:135850976-135851176,
// minus strand) centered at 0-based index 100 on rs4988235 (LCT -13910C>T)
// ---------------------------------------------------------------------------

const LACTASE_PRESET = {
  id: 'lactase-hwe',
  name: 'Lactase Persistence & Hardy-Weinberg',
  description: 'Verified GRCh38 MCM6 intron 13 flanking sequence (chr2:135850976-135851176, minus strand, 201 bp) centered on rs4988235 (LCT -13910C>T at 1-based position 101). The T allele confers adult lactase persistence. Use the Inheritance & HWE tab to analyze population genotype counts.',
  sequence: 'GTAAGTTACCATTTAATACCTTTCATTCAGGAAAAATGTACTTAGACCCTACAATGTACTAGTAGGCCTCTGCGCTGGCAATACAGATAAGATAATGTAGCCCCTGGCCTCAAAGGAACTCTCCTCCTTAGGTTGCATTTGTATAATGTTTGATTTTTAGATTGTTCTTTGAGCCCTGCATTCCACGAGGATAGGTCAGTG',
  variant: { name: 'LCT -13910C>T', rsId: 'rs4988235', locus: 'GRCh38 chr2:135851076 (-)', position: 100, ref: 'C', alt: 'T' },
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
  { id: 'hbb_reference', name: 'Beta-Globin (HBB) Sequence & ORFs', tab: 'sequence', description: HBB_REFERENCE.description },
  { id: 'hbb_sickle', name: 'Beta-Globin Sickle-Cell (Glu6Val)', tab: 'variants', description: HBB_SICKLE.description },
  { id: 'gfp_plasmid', name: 'GFP Plasmid & Restriction Digest', tab: 'restriction', description: GFP_PLASMID.description },
  { id: 'brca1_frameshift', name: 'BRCA1 Frameshift Demo (illustrative)', tab: 'variants', description: BRCA1_FRAMESHIFT.description },
  { id: 'lactase_hwe', name: 'Lactase Persistence & Hardy-Weinberg', tab: 'genetics', description: LACTASE_PRESET.description },
];

/** Get a preset by ID. */
export function getPreset(id) {
  return PRESETS[id] || null;
}

/** Get the guided demo sequence (cycles through all presets across all 4 tabs). */
export function getGuidedDemo() {
  return PRESET_LIST;
}
