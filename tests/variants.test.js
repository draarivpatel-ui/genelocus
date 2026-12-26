/**
 * GeneLocus Test Suite - Variant Effect Predictor
 * Deterministic tests for variants.js
 */

import { test, describe } from 'node:test';
import assert from 'node:assert/strict';
import {
  granthamDistance, granthamCategory,
  classifySNV, compareSequences, classifyKnownVariant,
} from '../src/engine/variants.js';

// ---------------------------------------------------------------------------
// Grantham Distance Tests
// ---------------------------------------------------------------------------

describe('Grantham distance', () => {
  test('distance from AA to itself is 0', () => {
    const aas = ['A', 'R', 'N', 'D', 'C', 'Q', 'E', 'G', 'H', 'I', 'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V'];
    for (const aa of aas) {
      assert.equal(granthamDistance(aa, aa), 0);
    }
  });

  test('matrix is symmetric', () => {
    const aas = ['A', 'R', 'N', 'D', 'C', 'Q', 'E', 'G', 'H', 'I', 'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V'];
    for (const a of aas) {
      for (const b of aas) {
        assert.equal(granthamDistance(a, b), granthamDistance(b, a), `asymmetric: ${a}-${b}`);
      }
    }
  });

  test('Glu to Val (sickle cell) distance is 121', () => {
    // E -> V: Grantham distance = 121 (moderately radical: acidic to hydrophobic)
    assert.equal(granthamDistance('E', 'V'), 121);
  });

  test('Cys to Trp distance is 215 (maximum)', () => {
    assert.equal(granthamDistance('C', 'W'), 215);
  });

  test('invalid AA returns null', () => {
    assert.equal(granthamDistance('X', 'A'), null);
    assert.equal(granthamDistance('A', 'X'), null);
  });

  test('Grantham category: <=50 is conservative', () => {
    assert.equal(granthamCategory(0), 'conservative');
    assert.equal(granthamCategory(50), 'conservative');
  });

  test('Grantham category: 51-100 is moderately conservative', () => {
    assert.equal(granthamCategory(51), 'moderately_conservative');
    assert.equal(granthamCategory(100), 'moderately_conservative');
  });

  test('Grantham category: 101-150 is moderately radical', () => {
    assert.equal(granthamCategory(101), 'moderately_radical');
    assert.equal(granthamCategory(150), 'moderately_radical');
  });

  test('Grantham category: >150 is radical', () => {
    assert.equal(granthamCategory(151), 'radical');
    assert.equal(granthamCategory(215), 'radical');
  });

  test('Grantham category: null is unknown', () => {
    assert.equal(granthamCategory(null), 'unknown');
  });

  test('Leu to Ile distance is 5 (very similar)', () => {
    assert.equal(granthamDistance('L', 'I'), 5);
  });

  test('Arg to Lys distance is 26 (conservative)', () => {
    assert.equal(granthamDistance('R', 'K'), 26);
  });

  test('Asp to Glu distance is 45 (conservative)', () => {
    assert.equal(granthamDistance('D', 'E'), 45);
  });

  // Grantham (1974) Table 2 regression values
  test('Grantham Table 2: G-K is 127 (symmetric)', () => {
    assert.equal(granthamDistance('G', 'K'), 127);
    assert.equal(granthamDistance('K', 'G'), 127);
  });

  test('Grantham Table 2: F-Y is 22 (symmetric)', () => {
    assert.equal(granthamDistance('F', 'Y'), 22);
    assert.equal(granthamDistance('Y', 'F'), 22);
  });

  test('Grantham Table 2: Y-M is 36 (symmetric)', () => {
    assert.equal(granthamDistance('Y', 'M'), 36);
    assert.equal(granthamDistance('M', 'Y'), 36);
  });

  test('Grantham Table 2: T-H is 47 (symmetric)', () => {
    assert.equal(granthamDistance('T', 'H'), 47);
    assert.equal(granthamDistance('H', 'T'), 47);
  });

  test('Grantham Table 2: I-Y is 33 (symmetric)', () => {
    assert.equal(granthamDistance('I', 'Y'), 33);
    assert.equal(granthamDistance('Y', 'I'), 33);
  });
});

// ---------------------------------------------------------------------------
// SNV Classification Tests
// ---------------------------------------------------------------------------

describe('SNV classification', () => {
  // --- Synonymous ---
  test('GAG -> GAA is synonymous (both Glu)', () => {
    const r = classifySNV('GAG', 'GAA');
    assert.equal(r.type, 'synonymous');
    assert.equal(r.refAA, 'E');
    assert.equal(r.altAA, 'E');
    assert.equal(r.severity, 'none');
  });

  test('CTG -> TTA is NOT synonymous (Leu -> Leu, actually synonymous)', () => {
    const r = classifySNV('CTG', 'TTA');
    assert.equal(r.type, 'synonymous');
    assert.equal(r.refAA, 'L');
    assert.equal(r.altAA, 'L');
  });

  test('AAA -> AAG is synonymous (both Lys)', () => {
    const r = classifySNV('AAA', 'AAG');
    assert.equal(r.type, 'synonymous');
  });

  test('GGT -> GGC is synonymous (both Gly)', () => {
    const r = classifySNV('GGT', 'GGC');
    assert.equal(r.type, 'synonymous');
  });

  test('synonymous has explanation', () => {
    const r = classifySNV('GAG', 'GAA');
    assert.ok(r.explanation.length > 20);
    assert.ok(r.explanation.toLowerCase().includes('silent') || r.explanation.toLowerCase().includes('synonymous'));
  });

  // --- Missense: Sickle cell ---
  test('GAG -> GTG is missense (Glu -> Val, sickle cell)', () => {
    const r = classifySNV('GAG', 'GTG');
    assert.equal(r.type, 'missense');
    assert.equal(r.refAA, 'E');
    assert.equal(r.altAA, 'V');
    assert.equal(r.refName, 'Glutamate');
    assert.equal(r.altName, 'Valine');
  });

  test('sickle cell Grantham distance is 121', () => {
    const r = classifySNV('GAG', 'GTG');
    assert.equal(r.grantham, 121);
  });

  test('sickle cell is radical (Grantham > 100)', () => {
    const r = classifySNV('GAG', 'GTG');
    assert.equal(r.category, 'radical');
  });

  test('ATG -> GTG is missense (Met -> Val)', () => {
    const r = classifySNV('ATG', 'GTG');
    assert.equal(r.type, 'missense');
    assert.equal(r.refAA, 'M');
    assert.equal(r.altAA, 'V');
  });

  test('TGG -> TAG is nonsense (Trp -> Stop)', () => {
    const r = classifySNV('TGG', 'TAG');
    assert.equal(r.type, 'nonsense');
    assert.equal(r.refAA, 'W');
    assert.equal(r.altAA, '*');
    assert.equal(r.severity, 'severe');
  });

  test('CGA -> TGA is nonsense (Arg -> Stop)', () => {
    const r = classifySNV('CGA', 'TGA');
    assert.equal(r.type, 'nonsense');
  });

  test('radical missense: TGT -> TGG (Cys -> Trp, Grantham 215)', () => {
    const r = classifySNV('TGT', 'TGG');
    assert.equal(r.type, 'missense');
    assert.equal(r.grantham, 215);
    assert.equal(r.category, 'radical');
    assert.equal(r.severity, 'severe');
  });

  test('conservative missense: GAG -> GGG (Glu -> Gly, Grantham 98)', () => {
    const r = classifySNV('GAG', 'GGG');
    assert.equal(r.type, 'missense');
    assert.equal(r.refAA, 'E');
    assert.equal(r.altAA, 'G');
    assert.equal(r.grantham, 98);
    assert.equal(r.category, 'conservative');
  });

  // --- Stop-loss ---
  test('TAA -> AAA is stop-loss (Stop -> Lys)', () => {
    const r = classifySNV('TAA', 'AAA');
    assert.equal(r.type, 'stop_loss');
    assert.equal(r.refAA, '*');
    assert.equal(r.altAA, 'K');
    assert.equal(r.severity, 'severe');
  });

  test('TGA -> GGA is stop-loss (Stop -> Gly)', () => {
    const r = classifySNV('TGA', 'GGA');
    assert.equal(r.type, 'stop_loss');
  });

  test('TAG -> CAG is stop-loss (Stop -> Gln)', () => {
    const r = classifySNV('TAG', 'CAG');
    assert.equal(r.type, 'stop_loss');
  });

  // --- Invalid ---
  test('invalid codon returns unknown', () => {
    const r = classifySNV('NNN', 'AAA');
    assert.equal(r.type, 'unknown');
  });

  // --- Position tracking ---
  test('position is recorded', () => {
    const r = classifySNV('GAG', 'GTG', 15);
    assert.equal(r.position, 15);
  });

  // --- Explanation quality ---
  test('missense explanation mentions amino acid names', () => {
    const r = classifySNV('GAG', 'GTG');
    assert.ok(r.explanation.includes('Glutamate') || r.explanation.includes('glutamate'));
    assert.ok(r.explanation.includes('Valine') || r.explanation.includes('valine'));
  });

  test('nonsense explanation mentions stop', () => {
    const r = classifySNV('TGG', 'TAG');
    assert.ok(r.explanation.toLowerCase().includes('stop'));
  });

  test('frameshift-like explanation is educational', () => {
    const r = classifySNV('GAG', 'GTG');
    assert.ok(r.explanation.length > 50);
  });

  test('classification is deterministic', () => {
    const a = classifySNV('GAG', 'GTG');
    const b = classifySNV('GAG', 'GTG');
    assert.deepEqual(a, b);
  });

  test('lowercase input handled', () => {
    const r = classifySNV('gag', 'gtg');
    assert.equal(r.type, 'missense');
    assert.equal(r.refAA, 'E');
    assert.equal(r.altAA, 'V');
  });

  test('RNA input handled (U->T)', () => {
    const r = classifySNV('GAG', 'GUG');
    assert.equal(r.type, 'missense');
    assert.equal(r.altAA, 'V');
  });

  test('missense explanation matches 4-tier granthamCategory', () => {
    // Sickle cell: Glu->Val, Grantham 121 -> moderately radical
    const mr = classifySNV('GAG', 'GTG', 18);
    assert.equal(mr.granthamCategory, 'moderately_radical');
    assert.ok(mr.explanation.includes('moderately radical'));
    // Glu->Gly, Grantham 98 -> moderately conservative
    const mc = classifySNV('GAG', 'GGG', 18);
    assert.equal(mc.granthamCategory, 'moderately_conservative');
    assert.ok(mc.explanation.includes('moderately conservative'));
    // Asp->Glu, Grantham 45 -> conservative
    const c = classifySNV('GAT', 'GAA', 0);
    assert.equal(c.granthamCategory, 'conservative');
    assert.ok(c.explanation.includes('conservative substitution'));
    // Cys->Trp, Grantham 215 -> radical
    const rad = classifySNV('TGT', 'TGG', 0);
    assert.equal(rad.granthamCategory, 'radical');
    assert.ok(rad.explanation.includes('radical substitution'));
  });

  test('reports 1-based nucleotide mismatch c.20A>T and codon 7 for sickle cell', () => {
    const ref = 'ATGGTGCATCTGACTCCTGAGGAGAAG';
    const alt = 'ATGGTGCATCTGACTCCTGTGGAGAAG';
    const r = compareSequences(ref, alt);
    const v = r.variants[0];
    assert.equal(v.cdsPosition, 20);
    assert.equal(v.codonNumber, 7);
    assert.equal(v.hgvsC, 'c.20A>T');
  });
});

// ---------------------------------------------------------------------------
// Sequence Comparison Tests
// ---------------------------------------------------------------------------

describe('Sequence comparison', () => {
  test('identical sequences: no variant', () => {
    const r = compareSequences('ATGAAATAG', 'ATGAAATAG');
    assert.ok(!r.hasVariant);
    assert.equal(r.variants.length, 0);
  });

  test('single SNV detected', () => {
    const r = compareSequences('ATGGAGTAG', 'ATGGTGTAG');
    assert.ok(r.hasVariant);
    assert.equal(r.variants.length, 1);
    assert.equal(r.variants[0].type, 'missense');
  });

  test('sickle-cell: GAG->GTG at codon 6', () => {
    // Build a sequence with GAG at codon position 6 (0-indexed codon 5)
    const ref = 'ATGGTGCATCTGACTCCTGAGGAGAAG';
    const alt = 'ATGGTGCATCTGACTCCTGTGGAGAAG';
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    const v = r.variants[0];
    assert.equal(v.type, 'missense');
    assert.equal(v.refAA, 'E');
    assert.equal(v.altAA, 'V');
  });

  test('synonymous variant detected', () => {
    const r = compareSequences('ATGGAGTAG', 'ATGGAATAG');
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'synonymous');
  });

  test('nonsense variant detected', () => {
    const r = compareSequences('ATGTGGCCC', 'ATGTAGCCC');
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'nonsense');
  });

  test('1-bp deletion causes frameshift', () => {
    const ref = 'ATGAAACCCGGGTTT';
    const alt = 'ATGAACCCGGGTTT'; // deleted one A
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'frameshift');
  });

  test('3-bp deletion is in-frame', () => {
    const ref = 'ATGAAACCCGGGTTT';
    const alt = 'ATGGGGTTT'; // deleted AAA CCC (6bp = 2 codons, in-frame)
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'inframe_indel');
  });

  test('3-bp insertion is in-frame', () => {
    const ref = 'ATGGGGTTT';
    const alt = 'ATGAAACCCGGGTTT';
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'inframe_indel');
  });

  test('2-bp deletion causes frameshift', () => {
    const ref = 'ATGAAACCCGGG';
    const alt = 'ATGAACCCGGG';
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'frameshift');
  });

  test('4-bp insertion causes frameshift', () => {
    const ref = 'ATGAAACCC';
    const alt = 'ATGAAAACCCC';
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'frameshift');
  });

  test('refProtein and altProtein are included', () => {
    const r = compareSequences('ATGAAATAG', 'ATGAAATAG');
    assert.equal(r.refProtein, 'MK*');
    assert.equal(r.altProtein, 'MK*');
  });

  test('summary string is present', () => {
    const r = compareSequences('ATGAAATAG', 'ATGAAATAG');
    assert.ok(r.summary.length > 0);
  });

  test('refLength and altLength are correct', () => {
    const r = compareSequences('ATGAAATAG', 'ATGAAATAGCCC');
    assert.equal(r.refLength, 9);
    assert.equal(r.altLength, 12);
  });

  test('comparison is deterministic', () => {
    const a = compareSequences('ATGGAGTAG', 'ATGGTGTAG');
    const b = compareSequences('ATGGAGTAG', 'ATGGTGTAG');
    assert.deepEqual(a, b);
  });

  test('frameshift explanation is educational', () => {
    const r = compareSequences('ATGAAACCCGGGTTT', 'ATGAACCCGGGTTT');
    const v = r.variants[0];
    assert.ok(v.explanation.toLowerCase().includes('frame'));
    assert.ok(v.explanation.length > 50);
  });

  test('in-frame indel explanation mentions amino acids', () => {
    const r = compareSequences('ATGAAACCCGGGTTT', 'ATGGGGTTT');
    const v = r.variants[0];
    assert.ok(v.explanation.toLowerCase().includes('amino acid'));
  });

  // P1-8 regression: HGVS insertion at index 0 uses c.-1_1ins, not c.0_1ins
  test('insertion at index 0 produces c.-1_1ins HGVS notation', () => {
    const ref = 'AAACCCGGG';
    const alt = 'TTTAAACCCGGG'; // 3-bp insertion at the very start
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    const v = r.variants[0];
    assert.ok(v.hgvsC.startsWith('c.-1_1ins'), `expected c.-1_1ins..., got ${v.hgvsC}`);
    assert.ok(!v.hgvsC.includes('c.0_'), 'should not produce invalid c.0_ notation');
  });

  test('delins (ref and alt both have bases in variable region) labeled as delins', () => {
    // ref: AAACCC, alt: AATTTCCC -> prefix=2 (AA), suffix=3 (CCC), refIndelLen=1 (C), altIndelLen=3 (TTT)
    const ref = 'AAACCC';
    const alt = 'AATTTCCC';
    const r = compareSequences(ref, alt);
    assert.ok(r.hasVariant);
    const v = r.variants[0];
    assert.ok(v.hgvsC.includes('delins'), `expected delins in HGVS, got ${v.hgvsC}`);
    assert.equal(v.category, 'delins');
  });
});

// ---------------------------------------------------------------------------
// Known Variant Tests
// ---------------------------------------------------------------------------

describe('Known variant classification', () => {
  test('sickle cell: position 19, A->T in HBB fragment (Glu7Val in CDS, Glu6Val in mature protein)', () => {
    // HBB starts: ATG GTG CAT CTG ACT CCT GAG GAG AAG
    // Codon 7 (0-indexed 6) is GAG at positions 18-20. Position 19 is the A.
    const ref = 'ATGGTGCATCTGACTCCTGAGGAGAAGTCT';
    const r = classifyKnownVariant(ref, 19, 'A', 'T');
    assert.equal(r.type, 'missense');
    assert.equal(r.refAA, 'E');
    assert.equal(r.altAA, 'V');
    assert.equal(r.codonNumber, 7);
  });

  test('codonNumber is 1-indexed', () => {
    const ref = 'ATGAAATAG';
    const r = classifyKnownVariant(ref, 0, 'A', 'G');
    assert.equal(r.codonNumber, 1);
  });

  test('genePosition matches input', () => {
    const ref = 'ATGAAATAG';
    const r = classifyKnownVariant(ref, 5, 'A', 'G');
    assert.equal(r.genePosition, 5);
  });
});
