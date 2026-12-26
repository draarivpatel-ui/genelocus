/**
 * GeneLocus Variant Effect Predictor
 * Classifies SNPs and indels by their effect on protein sequence.
 * Includes Grantham distance for missense severity assessment.
 * Zero external dependencies. Fully deterministic.
 */

import { CODON_TABLE, AMINO_ACID_NAMES, translate, normalizeDNA } from './sequence.js';

// ---------------------------------------------------------------------------
// Grantham distance matrix (1974)
// Measures physicochemical distance between amino acids.
// Range: 5 (very similar) to 215 (very different)
// ---------------------------------------------------------------------------

const AA_ORDER = ['A', 'R', 'N', 'D', 'C', 'Q', 'E', 'G', 'H', 'I', 'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V'];

const GRANTHAM_MATRIX = [
  // A    R    N    D    C    Q    E    G    H    I    L    K    M    F    P    S    T    W    Y    V
  [  0, 112, 111, 126, 195,  91, 107,  60,  86,  94,  96, 106,  84, 113,  27,  99,  58, 148, 112,  64], // A
  [112,   0,  86,  96, 180,  43,  54, 125,  29,  97, 102,  26,  91,  97, 103, 110,  71, 101,  77,  96], // R
  [111,  86,   0,  23, 139,  46,  42,  80,  68, 149, 153,  94, 142, 158,  91,  46,  65, 174, 143, 133], // N
  [126,  96,  23,   0, 154,  61,  45,  94,  81, 168, 172, 101, 160, 177, 108,  65,  85, 181, 160, 152], // D
  [195, 180, 139, 154,   0, 154, 170, 159, 174, 198, 198, 202, 196, 205, 169, 112, 149, 215, 194, 192], // C
  [ 91,  43,  46,  61, 154,   0,  29,  87,  24, 109, 113,  53, 101, 116,  76,  68,  42, 130,  99,  96], // Q
  [107,  54,  42,  45, 170,  29,   0,  98,  40, 134, 138,  56, 126, 140,  93,  80,  65, 152, 122, 121], // E
  [ 60, 125,  80,  94, 159,  87,  98,   0,  98, 135, 138, 127, 127, 153,  42,  56,  59, 184, 147, 109], // G
  [ 86,  29,  68,  81, 174,  24,  40,  98,   0,  94,  99,  32,  87, 100,  77,  89,  47, 115,  83,  84], // H
  [ 94,  97, 149, 168, 198, 109, 134, 135,  94,   0,   5, 102,  10,  21,  95, 142,  89,  61,  33,  29], // I
  [ 96, 102, 153, 172, 198, 113, 138, 138,  99,   5,   0, 107,  15,  22,  98, 144,  92,  61,  36,  32], // L
  [106,  26,  94, 101, 202,  53,  56, 127,  32, 102, 107,   0,  95, 102, 103, 121,  78, 110,  85,  97], // K
  [ 84,  91, 142, 160, 196, 101, 126, 127,  87,  10,  15,  95,   0,  28,  87, 135,  81,  67,  36,  21], // M
  [113,  97, 158, 177, 205, 116, 140, 153, 100,  21,  22, 102,  28,   0, 114, 155, 103,  40,  22,  50], // F
  [ 27, 103,  91, 108, 169,  76,  93,  42,  77,  95,  98, 103,  87, 114,   0,  74,  38, 147, 110,  68], // P
  [ 99, 110,  46,  65, 112,  68,  80,  56,  89, 142, 144, 121, 135, 155,  74,   0,  58, 177, 144, 124], // S
  [ 58,  71,  65,  85, 149,  42,  65,  59,  47,  89,  92,  78,  81, 103,  38,  58,   0, 128,  92,  69], // T
  [148, 101, 174, 181, 215, 130, 152, 184, 115,  61,  61, 110,  67,  40, 147, 177, 128,   0,  37,  88], // W
  [112,  77, 143, 160, 194,  99, 122, 147,  83,  33,  36,  85,  36,  22, 110, 144,  92,  37,   0,  55], // Y
  [ 64,  96, 133, 152, 192,  96, 121, 109,  84,  29,  32,  97,  21,  50,  68, 124,  69,  88,  55,   0], // V
];

/** Look up Grantham distance between two amino acids (1-letter codes). */
export function granthamDistance(aa1, aa2) {
  const i = AA_ORDER.indexOf(aa1);
  const j = AA_ORDER.indexOf(aa2);
  if (i === -1 || j === -1) return null;
  return GRANTHAM_MATRIX[i][j];
}

/** Classify Grantham distance into severity categories. */
export function granthamCategory(distance) {
  if (distance === null) return 'unknown';
  if (distance <= 50) return 'conservative';
  if (distance <= 100) return 'moderately_conservative';
  if (distance <= 150) return 'moderately_radical';
  return 'radical';
}

// ---------------------------------------------------------------------------
// Variant classification
// ---------------------------------------------------------------------------

/**
 * Classify a single nucleotide variant (SNV) in a coding sequence.
 *
 * @param {string} refCodon - 3-letter reference codon (e.g. 'GAG')
 * @param {string} altCodon - 3-letter alternate codon (e.g. 'GTG')
 * @param {number} position - 0-based position of the variant in the CDS
 * @returns {object} classification result
 */
export function classifySNV(refCodon, altCodon, position = 0) {
  const ref = refCodon.toUpperCase().replace(/U/g, 'T');
  const alt = altCodon.toUpperCase().replace(/U/g, 'T');

  const refAA = CODON_TABLE[ref];
  const altAA = CODON_TABLE[alt];

  if (refAA === undefined || altAA === undefined) {
    return {
      type: 'unknown',
      refCodon: ref,
      altCodon: alt,
      refAA,
      altAA,
      position,
      explanation: 'Unable to classify: invalid codon sequence.',
    };
  }

  const refName = AMINO_ACID_NAMES[refAA] || refAA;
  const altName = AMINO_ACID_NAMES[altAA] || altAA;
  const codonNumber = Math.floor(position / 3) + 1;

  // Compute 1-based nucleotide mismatch details (e.g., c.20A>T)
  const diffs = [];
  for (let k = 0; k < 3; k++) {
    if (ref[k] !== alt[k]) {
      diffs.push({
        cdsPosition: position + k + 1,
        refBase: ref[k],
        altBase: alt[k],
      });
    }
  }
  const cdsPosition = diffs.length > 0 ? diffs[0].cdsPosition : position + 1;
  const hgvsC = diffs.length > 0
    ? diffs.map((d) => `c.${d.cdsPosition}${d.refBase}>${d.altBase}`).join(', ')
    : null;

  // Synonymous (silent)
  if (refAA === altAA) {
    return {
      type: 'synonymous',
      category: 'silent',
      refCodon: ref,
      altCodon: alt,
      refAA,
      altAA,
      refName,
      altName,
      position,
      cdsPosition,
      codonNumber,
      hgvsC,
      grantham: 0,
      severity: 'none',
      explanation: `This DNA change does not alter the protein. The codon ${ref} and ${alt} both code for ${refName} (${refAA}). The protein is completely unchanged. This is called a "silent" or "synonymous" mutation because the amino acid sequence stays the same.`,
    };
  }

  // Nonsense (premature stop)
  if (altAA === '*' && refAA !== '*') {
    return {
      type: 'nonsense',
      category: 'premature_stop',
      refCodon: ref,
      altCodon: alt,
      refAA,
      altAA,
      refName,
      altName: 'Stop',
      position,
      cdsPosition,
      codonNumber,
      hgvsC,
      grantham: null,
      severity: 'severe',
      explanation: `This change creates a premature stop signal. The codon ${ref} normally codes for ${refName} (${refAA}), but the mutated codon ${alt} is a STOP codon. Protein synthesis halts early, producing a truncated (shortened) protein that usually cannot function properly. This is called a "nonsense" mutation.`,
    };
  }

  // Stop-loss (stop codon changed to amino acid)
  if (refAA === '*' && altAA !== '*') {
    return {
      type: 'stop_loss',
      category: 'stop_lost',
      refCodon: ref,
      altCodon: alt,
      refAA,
      altAA,
      refName: 'Stop',
      altName,
      position,
      cdsPosition,
      codonNumber,
      hgvsC,
      grantham: null,
      severity: 'severe',
      explanation: `This change destroys a stop signal. The codon ${ref} was supposed to stop protein synthesis, but the mutated codon ${alt} codes for ${altName} (${altAA}) instead. The ribosome reads through the normal stop point, producing an abnormally long protein that may not fold or function correctly. This is called a "stop-loss" mutation.`,
    };
  }

  // Missense
  const grantham = granthamDistance(refAA, altAA);
  const category = granthamCategory(grantham);
  const isConservative = grantham !== null && grantham <= 100;

  const tierText = {
    conservative: {
      label: 'conservative',
      effect: 'very similar chemical properties, so the protein often retains most of its normal function',
    },
    moderately_conservative: {
      label: 'moderately conservative',
      effect: 'somewhat similar chemical properties, so the protein may retain partial function',
    },
    moderately_radical: {
      label: 'moderately radical',
      effect: 'substantially different chemical properties, which can significantly alter protein folding or function',
    },
    radical: {
      label: 'radical',
      effect: 'very different chemical properties, which will likely disrupt normal protein function',
    },
  };
  const tier = tierText[category] || {
    label: category.replace(/_/g, ' '),
    effect: 'different chemical properties',
  };

  return {
    type: 'missense',
    category: isConservative ? 'conservative' : 'radical',
    refCodon: ref,
    altCodon: alt,
    refAA,
    altAA,
    refName,
    altName,
    position,
    cdsPosition,
    codonNumber,
    hgvsC,
    grantham,
    granthamCategory: category,
    severity: isConservative ? 'moderate' : 'severe',
    explanation: `This change alters one amino acid in the protein. The codon ${ref} codes for ${refName} (${refAA}), but the mutated codon ${alt} codes for ${altName} (${altAA}). This is called a "missense" mutation. The Grantham distance of ${grantham} indicates this is a ${tier.label} substitution - the new amino acid has ${tier.effect}.`,
  };
}

/**
 * Compare reference and mutant coding sequences and classify all variants.
 *
 * @param {string} refSeq - reference coding sequence (CDS)
 * @param {string} altSeq - mutant/alternate coding sequence
 * @returns {object} full comparison result
 */
export function compareSequences(refSeq, altSeq) {
  const ref = normalizeDNA(refSeq);
  const alt = normalizeDNA(altSeq);

  const refProtein = translate(ref);
  const altProtein = translate(alt);

  // Identical sequences
  if (ref === alt) {
    return {
      hasVariant: false,
      variants: [],
      refLength: ref.length,
      altLength: alt.length,
      refProtein,
      altProtein,
      summary: 'Sequences are identical. No variants detected.',
    };
  }

  const variants = [];
  const lenDiff = alt.length - ref.length;

  if (lenDiff === 0) {
    // Same length: substitution(s). Compare codon by codon.
    const numCodons = Math.ceil(ref.length / 3);
    for (let c = 0; c < numCodons; c++) {
      const i = c * 3;
      const refCodon = ref.slice(i, i + 3).padEnd(3, 'N');
      const altCodon = alt.slice(i, i + 3).padEnd(3, 'N');
      if (refCodon !== altCodon) {
        variants.push(classifySNV(refCodon, altCodon, i));
      }
    }
  } else {
    // Different lengths: indel. Find common prefix and suffix.
    let prefixLen = 0;
    const minLen = Math.min(ref.length, alt.length);
    while (prefixLen < minLen && ref[prefixLen] === alt[prefixLen]) {
      prefixLen++;
    }

    let suffixLen = 0;
    while (
      suffixLen < minLen - prefixLen &&
      ref[ref.length - 1 - suffixLen] === alt[alt.length - 1 - suffixLen]
    ) {
      suffixLen++;
    }

    const isInFrame = lenDiff % 3 === 0;
    const indelPos = prefixLen;
    const cdsPosition = indelPos + 1;
    const codonNumber = Math.floor(indelPos / 3) + 1;
    const refIndelLen = ref.length - prefixLen - suffixLen;
    const altIndelLen = alt.length - prefixLen - suffixLen;
    const isDelins = refIndelLen > 0 && altIndelLen > 0;

    let hgvsC;
    if (isDelins) {
      const refSeg = ref.slice(indelPos, indelPos + refIndelLen);
      const altSeg = alt.slice(indelPos, indelPos + altIndelLen);
      if (refIndelLen === 1) {
        hgvsC = `c.${cdsPosition}delins${altSeg}`;
      } else {
        hgvsC = `c.${cdsPosition}_${cdsPosition + refIndelLen - 1}delins${altSeg}`;
      }
    } else if (lenDiff < 0) {
      // Pure deletion
      hgvsC = Math.abs(lenDiff) === 1
        ? `c.${cdsPosition}del${ref[indelPos] || ''}`
        : `c.${cdsPosition}_${cdsPosition + Math.abs(lenDiff) - 1}del`;
    } else {
      // Pure insertion: at index 0 use c.-1_1ins (HGVS 3' rule), not c.0_1ins
      const insSeq = alt.slice(indelPos, indelPos + lenDiff);
      if (indelPos === 0) {
        hgvsC = `c.-1_1ins${insSeq}`;
      } else {
        hgvsC = `c.${indelPos}_${indelPos + 1}ins${insSeq}`;
      }
    }

    const indelLabel = isDelins ? 'delins' : (lenDiff > 0 ? 'insertion' : 'deletion');

    if (isInFrame) {
      const aaChanged = Math.abs(lenDiff) / 3;
      variants.push({
        type: 'inframe_indel',
        category: indelLabel,
        position: indelPos,
        cdsPosition,
        codonNumber,
        hgvsC,
        refLength: refIndelLen,
        altLength: altIndelLen,
        lengthChange: lenDiff,
        aminoAcidsAffected: aaChanged,
        severity: aaChanged <= 2 ? 'moderate' : 'severe',
        explanation: `This is an in-frame ${indelLabel} of ${Math.abs(lenDiff)} nucleotides (${aaChanged} amino acid${aaChanged !== 1 ? 's' : ''}). Because the change is a multiple of 3, the reading frame is preserved. The protein will have ${lenDiff > 0 ? 'extra' : 'missing'} amino acid${aaChanged !== 1 ? 's' : ''} but the rest of the protein is unaffected. This may or may not disrupt protein function depending on where it occurs.`,
      });
    } else {
      variants.push({
        type: 'frameshift',
        category: indelLabel,
        position: indelPos,
        cdsPosition,
        codonNumber,
        hgvsC,
        refLength: refIndelLen,
        altLength: altIndelLen,
        lengthChange: lenDiff,
        severity: 'severe',
        explanation: `This is a frameshift ${indelLabel} of ${Math.abs(lenDiff)} nucleotide${Math.abs(lenDiff) !== 1 ? 's' : ''}. Because ${Math.abs(lenDiff)} is not a multiple of 3, the reading frame shifts for every codon after this point. All downstream amino acids are changed, and a premature stop codon is usually encountered. The resulting protein is almost always non-functional. This is one of the most damaging types of mutation.`,
      });
    }
  }

  // Generate summary
  let summary;
  if (variants.length === 0) {
    summary = 'No protein-altering variants detected.';
  } else if (variants.length === 1) {
    summary = `1 variant detected: ${variants[0].type.replace(/_/g, ' ')}.`;
  } else {
    summary = `${variants.length} variants detected: ${variants.map((v) => v.type.replace(/_/g, ' ')).join(', ')}.`;
  }

  return {
    hasVariant: variants.length > 0,
    variants,
    refLength: ref.length,
    altLength: alt.length,
    refProtein,
    altProtein,
    summary,
  };
}

/**
 * Classify a specific known variant by HGVS-like notation.
 * Useful for educational examples like sickle cell (GAG -> GTG at codon 6).
 */
export function classifyKnownVariant(refCDS, position, refBase, altBase) {
  const ref = normalizeDNA(refCDS);
  const codonStart = Math.floor(position / 3) * 3;
  const refCodon = ref.slice(codonStart, codonStart + 3);
  
  // Build alt codon
  const posInCodon = position - codonStart;
  const altCodon = refCodon.slice(0, posInCodon) + altBase.toUpperCase() + refCodon.slice(posInCodon + 1);
  
  const result = classifySNV(refCodon, altCodon, codonStart);
  result.genePosition = position;
  result.codonNumber = Math.floor(position / 3) + 1;
  return result;
}
