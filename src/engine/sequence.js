/**
 * GeneLocus Sequence Engine
 * DNA/RNA sequence analysis: FASTA parsing, complement, reverse-complement,
 * GC content, melting temperature, 6-frame translation, ORF finding, codon usage.
 * Zero external dependencies. Fully deterministic.
 */

// ---------------------------------------------------------------------------
// Standard genetic code (NCBI translation table 1)
// ---------------------------------------------------------------------------

export const CODON_TABLE = {
  TTT: 'F', TTC: 'F', TTA: 'L', TTG: 'L',
  CTT: 'L', CTC: 'L', CTA: 'L', CTG: 'L',
  ATT: 'I', ATC: 'I', ATA: 'I', ATG: 'M',
  GTT: 'V', GTC: 'V', GTA: 'V', GTG: 'V',
  TCT: 'S', TCC: 'S', TCA: 'S', TCG: 'S',
  CCT: 'P', CCC: 'P', CCA: 'P', CCG: 'P',
  ACT: 'T', ACC: 'T', ACA: 'T', ACG: 'T',
  GCT: 'A', GCC: 'A', GCA: 'A', GCG: 'A',
  TAT: 'Y', TAC: 'Y', TAA: '*', TAG: '*',
  CAT: 'H', CAC: 'H', CAA: 'Q', CAG: 'Q',
  AAT: 'N', AAC: 'N', AAA: 'K', AAG: 'K',
  GAT: 'D', GAC: 'D', GAA: 'E', GAG: 'E',
  TGT: 'C', TGC: 'C', TGA: '*', TGG: 'W',
  CGT: 'R', CGC: 'R', CGA: 'R', CGG: 'R',
  AGT: 'S', AGC: 'S', AGA: 'R', AGG: 'R',
  GGT: 'G', GGC: 'G', GGA: 'G', GGG: 'G',
};

export const STOP_CODONS = new Set(['TAA', 'TAG', 'TGA']);
export const START_CODON = 'ATG';

export const AMINO_ACID_NAMES = {
  A: 'Alanine', R: 'Arginine', N: 'Asparagine', D: 'Aspartate',
  C: 'Cysteine', Q: 'Glutamine', E: 'Glutamate', G: 'Glycine',
  H: 'Histidine', I: 'Isoleucine', L: 'Leucine', K: 'Lysine',
  M: 'Methionine', F: 'Phenylalanine', P: 'Proline', S: 'Serine',
  T: 'Threonine', W: 'Tryptophan', Y: 'Tyrosine', V: 'Valine',
  '*': 'Stop',
};

export const AMINO_ACID_3TO1 = {
  Ala: 'A', Arg: 'R', Asn: 'N', Asp: 'D', Cys: 'C', Gln: 'Q', Glu: 'E',
  Gly: 'G', His: 'H', Ile: 'I', Leu: 'L', Lys: 'K', Met: 'M', Phe: 'F',
  Pro: 'P', Ser: 'S', Thr: 'T', Trp: 'W', Tyr: 'Y', Val: 'V', Stop: '*',
};

// Average residue molecular weights (Da) for protein MW estimation
export const AA_MOLECULAR_WEIGHT = {
  A: 89.09, R: 174.20, N: 132.12, D: 133.10, C: 121.16, Q: 146.15,
  E: 147.13, G: 75.07, H: 155.16, I: 131.17, L: 131.17, K: 146.19,
  M: 149.21, F: 165.19, P: 115.13, S: 105.09, T: 119.12, W: 204.23,
  Y: 181.19, V: 117.15,
};

const WATER_MW = 18.015;

// ---------------------------------------------------------------------------
// SantaLucia 1998 nearest-neighbor thermodynamic parameters
// dH (kcal/mol) and dS (cal/mol/K) for DNA duplex formation
// ---------------------------------------------------------------------------

const NN_PARAMS = {
  AA: { dH: -7.9, dS: -22.2 }, TT: { dH: -7.9, dS: -22.2 },
  AT: { dH: -7.2, dS: -20.4 },
  TA: { dH: -7.2, dS: -21.3 },
  CA: { dH: -8.5, dS: -22.7 }, TG: { dH: -8.5, dS: -22.7 },
  GT: { dH: -8.4, dS: -22.4 }, AC: { dH: -8.4, dS: -22.4 },
  CT: { dH: -7.8, dS: -21.0 }, AG: { dH: -7.8, dS: -21.0 },
  GA: { dH: -8.2, dS: -22.2 }, TC: { dH: -8.2, dS: -22.2 },
  CG: { dH: -10.6, dS: -27.2 },
  GC: { dH: -9.8, dS: -24.4 },
  GG: { dH: -8.0, dS: -19.9 }, CC: { dH: -8.0, dS: -19.9 },
};

const INIT_TERMINAL_AT = { dH: 2.3, dS: 4.1 };
const INIT_TERMINAL_GC = { dH: 0.1, dS: -2.8 };
const R_GAS = 1.987; // cal/(mol*K)

// ---------------------------------------------------------------------------
// Basic sequence utilities
// ---------------------------------------------------------------------------

/** Validate that a string contains only valid DNA bases. */
export function isValidDNA(seq) {
  return /^[ACGTacgt]*$/.test(seq);
}

/** Validate that a string contains only valid RNA bases. */
export function isValidRNA(seq) {
  return /^[ACGUacgu]*$/.test(seq);
}

/** Normalize a sequence to uppercase DNA (U replaced with T). */
export function normalizeDNA(seq) {
  return seq.toUpperCase().replace(/U/g, 'T').replace(/\s+/g, '');
}

/** Normalize a sequence to uppercase RNA (T replaced with U). */
export function normalizeRNA(seq) {
  return seq.toUpperCase().replace(/T/g, 'U').replace(/\s+/g, '');
}

/** Return the complement of a DNA sequence (not reversed). */
export function complement(seq) {
  const map = { A: 'T', T: 'A', G: 'C', C: 'G', U: 'A' };
  return seq.toUpperCase().split('').map((b) => map[b] || 'N').join('');
}

/** Return the reverse complement of a DNA sequence. */
export function reverseComplement(seq) {
  return complement(seq).split('').reverse().join('');
}

/** Transcribe DNA to RNA (T -> U). */
export function transcribe(seq) {
  return seq.toUpperCase().replace(/T/g, 'U');
}

// ---------------------------------------------------------------------------
// FASTA parser
// ---------------------------------------------------------------------------

/**
 * Parse FASTA format text into an array of { header, sequence } records.
 * Handles multi-line sequences and multiple records.
 */
export function parseFASTA(text) {
  const records = [];
  let currentHeader = null;
  let currentSeq = [];

  const lines = text.split(/\r?\n/);
  for (const line of lines) {
    if (line.startsWith('>')) {
      if (currentHeader !== null) {
        records.push({ header: currentHeader, sequence: currentSeq.join('') });
      }
      currentHeader = line.slice(1).trim();
      currentSeq = [];
    } else if (line.trim().length > 0) {
      currentSeq.push(line.trim());
    }
  }
  if (currentHeader !== null) {
    records.push({ header: currentHeader, sequence: currentSeq.join('') });
  }
  return records;
}

/** Serialize records back to FASTA format. */
export function toFASTA(records, lineWidth = 70) {
  const parts = [];
  for (const rec of records) {
    parts.push('>' + rec.header);
    const seq = rec.sequence;
    for (let i = 0; i < seq.length; i += lineWidth) {
      parts.push(seq.slice(i, i + lineWidth));
    }
  }
  return parts.join('\n') + '\n';
}

// ---------------------------------------------------------------------------
// GC content
// ---------------------------------------------------------------------------

/** Calculate GC content as a fraction (0-1). */
export function gcContent(seq) {
  const s = seq.toUpperCase();
  if (s.length === 0) return 0;
  let gc = 0;
  for (const b of s) {
    if (b === 'G' || b === 'C') gc++;
  }
  return gc / s.length;
}

/** Calculate GC content as a percentage (0-100). */
export function gcPercent(seq) {
  return gcContent(seq) * 100;
}

/**
 * Sliding-window GC% profile.
 * Returns array of { position, gc } where position is the window center.
 */
export function gcSlidingWindow(seq, windowSize = 50, step = 10) {
  const s = seq.toUpperCase();
  const result = [];
  if (s.length < windowSize) {
    result.push({ position: Math.floor(s.length / 2), gc: gcPercent(s) });
    return result;
  }
  for (let i = 0; i <= s.length - windowSize; i += step) {
    const window = s.slice(i, i + windowSize);
    result.push({
      position: i + Math.floor(windowSize / 2),
      gc: gcPercent(window),
    });
  }
  return result;
}

// ---------------------------------------------------------------------------
// Melting temperature
// ---------------------------------------------------------------------------

/**
 * Calculate melting temperature (Tm) in Celsius.
 * - For sequences < 14 nt: Wallace rule (2*(A+T) + 4*(G+C))
 * - For sequences >= 14 nt: nearest-neighbor SantaLucia 1998 with salt correction
 */
export function meltingTemperature(seq, saltConc = 50) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const len = s.length;
  if (len === 0) return 0;

  // Reject sequences with ambiguous or invalid bases: Tm is undefined for
  // non-ACGT bases because nearest-neighbor parameters do not exist for them.
  for (const b of s) {
    if (b !== 'A' && b !== 'C' && b !== 'G' && b !== 'T') return null;
  }

  if (len < 14) {
    // Wallace rule
    let at = 0, gc = 0;
    for (const b of s) {
      if (b === 'A' || b === 'T') at++;
      else if (b === 'G' || b === 'C') gc++;
    }
    return 2 * at + 4 * gc;
  }

  // Nearest-neighbor SantaLucia 1998
  let dH = 0; // kcal/mol
  let dS = 0; // cal/(mol*K)

  // Initiation terms: explicit GC check, never fall through on ambiguous bases
  const first = s[0];
  const last = s[len - 1];
  const firstIsAT = first === 'A' || first === 'T';
  const firstIsGC = first === 'G' || first === 'C';
  const lastIsAT = last === 'A' || last === 'T';
  const lastIsGC = last === 'G' || last === 'C';
  if (!firstIsAT && !firstIsGC) return null;
  if (!lastIsAT && !lastIsGC) return null;
  const initFirst = firstIsAT ? INIT_TERMINAL_AT : INIT_TERMINAL_GC;
  const initLast = lastIsAT ? INIT_TERMINAL_AT : INIT_TERMINAL_GC;
  dH += initFirst.dH + initLast.dH;
  dS += initFirst.dS + initLast.dS;

  // Nearest-neighbor stacking: every dinucleotide must have valid parameters
  for (let i = 0; i < len - 1; i++) {
    const dinuc = s.slice(i, i + 2);
    const params = NN_PARAMS[dinuc];
    if (!params) return null;
    dH += params.dH;
    dS += params.dS;
  }

  // Salt correction (SantaLucia 1998)
  // [Na+] in mM, converted to M
  const naMol = saltConc / 1000;
  const saltCorrection = 16.6 * Math.log10(naMol);

  // Tm = dH*1000 / (dS + R*ln(Ct/4)) - 273.15 + saltCorrection
  // Ct = total strand concentration, assume 0.25 uM = 0.25e-6 M
  const ct = 0.25e-6;
  const tmKelvin = (dH * 1000) / (dS + R_GAS * Math.log(ct / 4));
  const tmCelsius = tmKelvin - 273.15 + saltCorrection;

  return Math.round(tmCelsius * 100) / 100;
}

// ---------------------------------------------------------------------------
// Translation
// ---------------------------------------------------------------------------

/** Translate a DNA sequence to protein using the standard genetic code. */
export function translate(seq, frame = 0, stopAtFirstStop = true) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const protein = [];
  for (let i = frame; i + 2 < s.length; i += 3) {
    const codon = s.slice(i, i + 3);
    const aa = CODON_TABLE[codon];
    if (aa === undefined) {
      protein.push('X');
    } else {
      protein.push(aa);
      if (aa === '*' && stopAtFirstStop) break;
    }
  }
  return protein.join('');
}

/** Translate all 6 reading frames across stops. Returns array of { frame, direction, offset, protein }. */
export function translateSixFrames(seq) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const rc = reverseComplement(s);
  const results = [];

  for (let f = 0; f < 3; f++) {
    results.push({
      frame: `+${f + 1}`,
      direction: 'forward',
      offset: f,
      protein: translate(s, f, false),
    });
  }
  for (let f = 0; f < 3; f++) {
    results.push({
      frame: `-${f + 1}`,
      direction: 'reverse',
      offset: f,
      protein: translate(rc, f, false),
    });
  }
  return results;
}

// ---------------------------------------------------------------------------
// ORF Finder
// ---------------------------------------------------------------------------

/**
 * Find all Open Reading Frames (ATG to stop codon) in a sequence.
 * Searches all 6 frames. Returns array of ORF objects.
 */
export function findORFs(seq, minLengthAA = 30) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const rc = reverseComplement(s);
  const orfs = [];

  // Search forward strand
  for (let frame = 0; frame < 3; frame++) {
    let i = frame;
    while (i + 2 < s.length) {
      const codon = s.slice(i, i + 3);
      if (codon === START_CODON) {
        // Found start, look for stop
        let j = i + 3;
        while (j + 2 < s.length) {
          const stopCodon = s.slice(j, j + 3);
          if (STOP_CODONS.has(stopCodon)) {
            const protein = translate(s.slice(i, j + 3));
            const aaLen = protein.length - 1; // exclude stop
            if (aaLen >= minLengthAA) {
              orfs.push({
                strand: '+',
                frame: frame + 1,
                start: i,
                end: j + 3, // exclusive
                lengthNT: j + 3 - i,
                lengthAA: aaLen,
                protein: protein.slice(0, -1), // remove trailing *
                startCodon: codon,
                stopCodon: stopCodon,
              });
            }
            i = j + 3;
            break;
          }
          j += 3;
        }
        if (j + 2 >= s.length) {
          i += 3;
        }
      } else {
        i += 3;
      }
    }
  }

  // Search reverse strand
  for (let frame = 0; frame < 3; frame++) {
    let i = frame;
    while (i + 2 < rc.length) {
      const codon = rc.slice(i, i + 3);
      if (codon === START_CODON) {
        let j = i + 3;
        while (j + 2 < rc.length) {
          const stopCodon = rc.slice(j, j + 3);
          if (STOP_CODONS.has(stopCodon)) {
            const protein = translate(rc.slice(i, j + 3));
            const aaLen = protein.length - 1;
            if (aaLen >= minLengthAA) {
              // Convert coordinates back to forward strand
              const fwdEnd = s.length - i;
              const fwdStart = s.length - (j + 3);
              orfs.push({
                strand: '-',
                frame: frame + 1,
                start: fwdStart,
                end: fwdEnd,
                lengthNT: j + 3 - i,
                lengthAA: aaLen,
                protein: protein.slice(0, -1),
                startCodon: codon,
                stopCodon: stopCodon,
              });
            }
            i = j + 3;
            break;
          }
          j += 3;
        }
        if (j + 2 >= rc.length) {
          i += 3;
        }
      } else {
        i += 3;
      }
    }
  }

  return orfs;
}

// ---------------------------------------------------------------------------
// Protein molecular weight
// ---------------------------------------------------------------------------

/** Calculate molecular weight of a protein sequence (Da). */
export function proteinMolecularWeight(protein) {
  let mw = WATER_MW; // add water for termini
  for (const aa of protein) {
    if (AA_MOLECULAR_WEIGHT[aa]) {
      mw += AA_MOLECULAR_WEIGHT[aa] - WATER_MW;
    }
  }
  return Math.round(mw * 100) / 100;
}

// ---------------------------------------------------------------------------
// Codon usage
// ---------------------------------------------------------------------------

/**
 * Calculate codon usage frequencies from a coding sequence.
 * Returns object mapping codon -> { count, frequency, aa }.
 */
export function codonUsage(seq) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const counts = {};
  let total = 0;

  for (let i = 0; i + 2 < s.length; i += 3) {
    const codon = s.slice(i, i + 3);
    if (CODON_TABLE[codon]) {
      counts[codon] = (counts[codon] || 0) + 1;
      total++;
    }
  }

  const usage = {};
  for (const [codon, count] of Object.entries(counts)) {
    usage[codon] = {
      count,
      frequency: total > 0 ? count / total : 0,
      aa: CODON_TABLE[codon],
      aaName: AMINO_ACID_NAMES[CODON_TABLE[codon]] || 'Unknown',
    };
  }
  return usage;
}

/**
 * Relative Synonymous Codon Usage (RSCU) for each codon.
 * RSCU = observed / expected (if all synonymous codons used equally).
 * Expected count = (total aa count) / (number of synonymous codons for that aa).
 */
export function relativeSynonymousCodonUsage(seq) {
  const usage = codonUsage(seq);

  // Precompute: how many synonymous codons does each amino acid have?
  // Stop codons are excluded: RSCU is defined only for sense codons (Sharp & Li 1987).
  const aaSynonymousCount = {};
  for (const codon of Object.keys(CODON_TABLE)) {
    const aa = CODON_TABLE[codon];
    if (aa === '*') continue;
    aaSynonymousCount[aa] = (aaSynonymousCount[aa] || 0) + 1;
  }

  // Count total occurrences per amino acid (sense codons only)
  const aaTotal = {};
  for (const [codon, data] of Object.entries(usage)) {
    const aa = data.aa;
    if (aa === '*') continue;
    aaTotal[aa] = (aaTotal[aa] || 0) + data.count;
  }

  const rscu = {};
  for (const [codon, data] of Object.entries(usage)) {
    const aa = data.aa;
    if (aa === '*') continue; // stop codons get no RSCU
    const numSynonymous = aaSynonymousCount[aa] || 1;
    const total = aaTotal[aa] || 0;
    const expected = total / numSynonymous;
    rscu[codon] = expected > 0 ? data.count / expected : 0;
  }
  return rscu;
}

// ---------------------------------------------------------------------------
// Sequence statistics summary
// ---------------------------------------------------------------------------

/** Get a summary of sequence statistics. */
export function sequenceSummary(seq) {
  const s = normalizeDNA(seq);
  const counts = { A: 0, T: 0, G: 0, C: 0, other: 0 };
  for (const b of s) {
    if (counts.hasOwnProperty(b)) counts[b]++;
    else counts.other++;
  }
  const len = s.length;
  const gc = counts.G + counts.C;
  const at = counts.A + counts.T;
  return {
    length: len,
    counts,
    gcPercent: len > 0 ? Math.round((gc / len) * 10000) / 100 : 0,
    atPercent: len > 0 ? Math.round((at / len) * 10000) / 100 : 0,
    ambiguousPercent: len > 0 ? Math.round((counts.other / len) * 10000) / 100 : 0,
    tm: meltingTemperature(s),
  };
}
