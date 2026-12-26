/**
 * GeneLocus Test Suite - Genetics Engine
 * Deterministic tests for genetics.js (Punnett squares, Hardy-Weinberg, chi-square)
 */

import { test, describe } from 'node:test';
import assert from 'node:assert/strict';
import {
  getGametes, getPhenotype, punnettSquare,
  hardyWeinberg, estimateAlleleFrequencies,
  chiSquarePValue, chiSquareTest, hardyWeinbergAnalysis,
} from '../src/engine/genetics.js';

// ---------------------------------------------------------------------------
// Gamete Generation Tests
// ---------------------------------------------------------------------------

describe('Gamete generation', () => {
  test('AA produces 2 A gametes (for 2x2 Punnett square)', () => {
    assert.deepEqual(getGametes('AA'), ['A', 'A']);
  });

  test('aa produces 2 a gametes (for 2x2 Punnett square)', () => {
    assert.deepEqual(getGametes('aa'), ['a', 'a']);
  });

  test('Aa produces A and a gametes', () => {
    const g = getGametes('Aa').sort();
    assert.deepEqual(g, ['A', 'a']);
  });

  test('AABB produces 4 AB gametes (for 4x4 Punnett square)', () => {
    assert.deepEqual(getGametes('AABB'), ['AB', 'AB', 'AB', 'AB']);
  });

  test('aabb produces 4 ab gametes (for 4x4 Punnett square)', () => {
    assert.deepEqual(getGametes('aabb'), ['ab', 'ab', 'ab', 'ab']);
  });

  test('AaBb produces 4 gamete types', () => {
    const g = getGametes('AaBb').sort();
    assert.deepEqual(g, ['AB', 'Ab', 'aB', 'ab']);
  });

  test('AABb produces 4 gametes (2 unique types)', () => {
    const g = getGametes('AABb').sort();
    assert.deepEqual(g, ['AB', 'AB', 'Ab', 'Ab']);
  });

  test('AaBB produces 4 gametes (2 unique types)', () => {
    const g = getGametes('AaBB').sort();
    assert.deepEqual(g, ['AB', 'AB', 'aB', 'aB']);
  });

  test('AaBbCc produces 8 gamete types (trihybrid)', () => {
    const g = getGametes('AaBbCc');
    assert.equal(g.length, 8);
  });

  test('X-linked female XAXa produces XA and Xa', () => {
    const g = getGametes('XAXa').sort();
    assert.deepEqual(g, ['XA', 'Xa']);
  });

  test('X-linked male XAY produces XA and Y', () => {
    const g = getGametes('XAY').sort();
    assert.deepEqual(g, ['XA', 'Y']);
  });

  test('X-linked male XaY produces Xa and Y', () => {
    const g = getGametes('XaY').sort();
    assert.deepEqual(g, ['Xa', 'Y']);
  });
});

// ---------------------------------------------------------------------------
// Phenotype Tests
// ---------------------------------------------------------------------------

describe('Phenotype determination', () => {
  const opts = {
    dominance: 'complete',
    dominantAllele: 'A',
    recessiveAllele: 'a',
    dominantPhenotype: 'Dominant',
    recessivePhenotype: 'Recessive',
    intermediatePhenotype: 'Intermediate',
  };

  test('AA -> Dominant (complete dominance)', () => {
    assert.equal(getPhenotype('AA', opts), 'Dominant');
  });

  test('Aa -> Dominant (complete dominance)', () => {
    assert.equal(getPhenotype('Aa', opts), 'Dominant');
  });

  test('aa -> Recessive (complete dominance)', () => {
    assert.equal(getPhenotype('aa', opts), 'Recessive');
  });

  test('AA -> Dominant (incomplete dominance)', () => {
    assert.equal(getPhenotype('AA', { ...opts, dominance: 'incomplete' }), 'Dominant');
  });

  test('Aa -> Intermediate (incomplete dominance)', () => {
    assert.equal(getPhenotype('Aa', { ...opts, dominance: 'incomplete' }), 'Intermediate');
  });

  test('aa -> Recessive (incomplete dominance)', () => {
    assert.equal(getPhenotype('aa', { ...opts, dominance: 'incomplete' }), 'Recessive');
  });

  test('AA -> Dominant (codominance)', () => {
    assert.equal(getPhenotype('AA', { ...opts, dominance: 'codominance' }), 'Dominant');
  });

  test('Aa -> Both (codominance)', () => {
    const p = getPhenotype('Aa', { ...opts, dominance: 'codominance' });
    assert.ok(p.includes('Dominant'));
    assert.ok(p.includes('Recessive'));
  });

  test('aa -> Recessive (codominance)', () => {
    assert.equal(getPhenotype('aa', { ...opts, dominance: 'codominance' }), 'Recessive');
  });

  test('X-linked male XAY -> Dominant', () => {
    assert.equal(getPhenotype('XAY', opts), 'Dominant');
  });

  test('X-linked male XaY -> Recessive', () => {
    assert.equal(getPhenotype('XaY', opts), 'Recessive');
  });

  test('X-linked female XAXA -> Dominant', () => {
    assert.equal(getPhenotype('XAXA', opts), 'Dominant');
  });

  test('X-linked female XAXa -> Dominant (carrier)', () => {
    assert.equal(getPhenotype('XAXa', opts), 'Dominant');
  });

  test('X-linked female XaXa -> Recessive', () => {
    assert.equal(getPhenotype('XaXa', opts), 'Recessive');
  });
});

// ---------------------------------------------------------------------------
// Punnett Square Tests
// ---------------------------------------------------------------------------

describe('Punnett square', () => {
  const opts = {
    dominance: 'complete',
    dominantAllele: 'A',
    recessiveAllele: 'a',
    dominantPhenotype: 'Dominant',
    recessivePhenotype: 'Recessive',
  };

  test('Aa x Aa gives 4 cells', () => {
    const r = punnettSquare('Aa', 'Aa', opts);
    assert.equal(r.totalCells, 4);
  });

  test('Aa x Aa gives 3:1 phenotypic ratio', () => {
    const r = punnettSquare('Aa', 'Aa', opts);
    assert.equal(r.phenotypeCounts['Dominant'], 3);
    assert.equal(r.phenotypeCounts['Recessive'], 1);
  });

  test('Aa x Aa gives 1:2:1 genotypic ratio', () => {
    const r = punnettSquare('Aa', 'Aa', opts);
    assert.equal(r.genotypeCounts['AA'], 1);
    assert.equal(r.genotypeCounts['Aa'], 2);
    assert.equal(r.genotypeCounts['aa'], 1);
  });

  test('AA x aa gives all Aa', () => {
    const r = punnettSquare('AA', 'aa', opts);
    assert.equal(r.genotypeCounts['Aa'], 4);
    assert.equal(r.phenotypeCounts['Dominant'], 4);
  });

  test('AA x AA gives all AA', () => {
    const r = punnettSquare('AA', 'AA', opts);
    assert.equal(r.genotypeCounts['AA'], 4);
  });

  test('aa x aa gives all aa', () => {
    const r = punnettSquare('aa', 'aa', opts);
    assert.equal(r.genotypeCounts['aa'], 4);
    assert.equal(r.phenotypeCounts['Recessive'], 4);
  });

  test('Aa x aa gives 1:1 ratio', () => {
    const r = punnettSquare('Aa', 'aa', opts);
    assert.equal(r.phenotypeCounts['Dominant'], 2);
    assert.equal(r.phenotypeCounts['Recessive'], 2);
  });

  test('AA x Aa gives all dominant phenotype', () => {
    const r = punnettSquare('AA', 'Aa', opts);
    assert.equal(r.phenotypeCounts['Dominant'], 4);
    assert.equal(r.phenotypeCounts['Recessive'] || 0, 0);
  });

  // Dihybrid
  test('AaBb x AaBb gives 16 cells', () => {
    const diOpts = {
      ...opts,
      geneNames: [
        { dominant: 'A', recessive: 'a', dominantPhenotype: 'A_Trait', recessivePhenotype: 'a_trait' },
        { dominant: 'B', recessive: 'b', dominantPhenotype: 'B_Trait', recessivePhenotype: 'b_trait' },
      ],
    };
    const r = punnettSquare('AaBb', 'AaBb', diOpts);
    assert.equal(r.totalCells, 16);
  });

  test('AaBb x AaBb gives 9:3:3:1 phenotypic ratio', () => {
    const diOpts = {
      dominance: 'complete',
      geneNames: [
        { dominant: 'A', recessive: 'a', dominantPhenotype: 'A', recessivePhenotype: 'a' },
        { dominant: 'B', recessive: 'b', dominantPhenotype: 'B', recessivePhenotype: 'b' },
      ],
    };
    const r = punnettSquare('AaBb', 'AaBb', diOpts);
    // Both dominant: A_B_ = 9
    // A dominant, b recessive: A_bb = 3
    // a recessive, B dominant: aaB_ = 3
    // Both recessive: aabb = 1
    const counts = r.phenotypeCounts;
    const values = Object.values(counts).sort((a, b) => b - a);
    assert.deepEqual(values, [9, 3, 3, 1]);
  });

  test('AABB x aabb gives all AaBb', () => {
    const diOpts = {
      dominance: 'complete',
      geneNames: [
        { dominant: 'A', recessive: 'a', dominantPhenotype: 'A', recessivePhenotype: 'a' },
        { dominant: 'B', recessive: 'b', dominantPhenotype: 'B', recessivePhenotype: 'b' },
      ],
    };
    const r = punnettSquare('AABB', 'aabb', diOpts);
    assert.equal(r.genotypeCounts['AaBb'], 16);
  });

  // Incomplete dominance
  test('incomplete dominance: Aa x Aa gives 1:2:1 phenotypic', () => {
    const incOpts = { ...opts, dominance: 'incomplete', intermediatePhenotype: 'Intermediate' };
    const r = punnettSquare('Aa', 'Aa', incOpts);
    assert.equal(r.phenotypeCounts['Dominant'], 1);
    assert.equal(r.phenotypeCounts['Intermediate'], 2);
    assert.equal(r.phenotypeCounts['Recessive'], 1);
  });

  // X-linked
  test('X-linked: XAXa x XAY gives 2 dominant females, 1 dominant male, 1 recessive male', () => {
    const r = punnettSquare('XAXa', 'XAY', opts);
    // Daughters: XAXA (dom), XAXa (dom carrier)
    // Sons: XAY (dom), XaY (rec)
    assert.equal(r.phenotypeCounts['Dominant'], 3);
    assert.equal(r.phenotypeCounts['Recessive'], 1);
  });

  test('X-linked: XaXa x XAY gives 1:1 ratio', () => {
    const r = punnettSquare('XaXa', 'XAY', opts);
    // Daughters: XAXa (dom carrier) x2
    // Sons: XaY (rec) x2
    assert.equal(r.phenotypeCounts['Dominant'], 2);
    assert.equal(r.phenotypeCounts['Recessive'], 2);
  });

  test('punnett square is deterministic', () => {
    const a = punnettSquare('Aa', 'Aa', opts);
    const b = punnettSquare('Aa', 'Aa', opts);
    assert.deepEqual(a, b);
  });

  test('phenotypeRatios percentages sum to 100', () => {
    const r = punnettSquare('Aa', 'Aa', opts);
    const total = r.phenotypeRatios.reduce((s, p) => s + p.percentage, 0);
    assert.ok(Math.abs(total - 100) < 0.01);
  });

  test('grid dimensions match gamete counts', () => {
    const r = punnettSquare('AaBb', 'AaBb', opts);
    assert.equal(r.grid.length, 4); // 4 gametes from AaBb
    assert.equal(r.grid[0].length, 4); // 4 gametes from AaBb
  });

  // Regression tests: dynamic allele inference, locus validation, X-linked
  test('Tt x Tt computes exact 3:1 phenotypic ratio (dynamic alleles, not hardcoded A/a)', () => {
    const r = punnettSquare('Tt', 'Tt', {
      dominance: 'complete',
      dominantPhenotype: 'Dominant',
      recessivePhenotype: 'Recessive',
    });
    assert.equal(r.totalCells, 4);
    assert.equal(r.genotypeCounts['TT'], 1);
    assert.equal(r.genotypeCounts['Tt'], 2);
    assert.equal(r.genotypeCounts['tt'], 1);
    assert.equal(r.phenotypeCounts['Dominant'], 3);
    assert.equal(r.phenotypeCounts['Recessive'], 1);
  });

  test('Bb x Bb computes exact 3:1 ratio even when legacy dominantAllele A is passed', () => {
    const r = punnettSquare('Bb', 'Bb', opts);
    assert.equal(r.phenotypeCounts['Dominant'], 3);
    assert.equal(r.phenotypeCounts['Recessive'], 1);
  });

  test('RrYy x RrYy dihybrid without explicit geneNames computes 9:3:3:1 ratio', () => {
    const r = punnettSquare('RrYy', 'RrYy', { dominance: 'complete' });
    assert.equal(r.totalCells, 16);
    const values = Object.values(r.phenotypeCounts).sort((a, b) => b - a);
    assert.deepEqual(values, [9, 3, 3, 1]);
  });

  test('mismatched locus counts (AaBb x Aa) throws clean error instead of emitting undefined', () => {
    assert.throws(() => punnettSquare('AaBb', 'Aa', opts), /matching locus/i);
  });

  test('crossing X-linked with autosomal genotype throws clean error', () => {
    assert.throws(() => punnettSquare('XAXa', 'Aa', opts), /X-linked/i);
  });

  test('X-linked cross with dynamic non-A allele (XHXh x XhY) computes 1:1 ratio', () => {
    const r = punnettSquare('XHXh', 'XhY', {
      dominance: 'complete',
      dominantPhenotype: 'Dominant',
      recessivePhenotype: 'Recessive',
    });
    assert.equal(r.totalCells, 4);
    assert.equal(r.phenotypeCounts['Dominant'], 2);
    assert.equal(r.phenotypeCounts['Recessive'], 2);
  });

  test('X-linked cross XAXa x XAY without dominantAllele option computes 3:1 ratio', () => {
    const r = punnettSquare('XAXa', 'XAY', {
      dominance: 'complete',
      dominantPhenotype: 'Dominant',
      recessivePhenotype: 'Recessive',
    });
    assert.equal(r.phenotypeCounts['Dominant'], 3);
    assert.equal(r.phenotypeCounts['Recessive'], 1);
  });

  // P0-5 regression: reject biologically invalid crosses
  test('two Y-bearing males (XAY x XaY) throws clean error', () => {
    assert.throws(() => punnettSquare('XAY', 'XaY', opts), /two males|YY|non-viable/i);
  });

  test('two XX females (XAXa x XAXA) throws clean error', () => {
    assert.throws(() => punnettSquare('XAXa', 'XAXA', opts), /two females/i);
  });

  test('mismatched autosomal gene letters (Aa x Bb) throws clean error', () => {
    assert.throws(() => punnettSquare('Aa', 'Bb', opts), /mismatched gene letters|same gene/i);
  });

  test('mismatched gene letters at second locus (AaBb x AaCc) throws clean error', () => {
    assert.throws(() => punnettSquare('AaBb', 'AaCc', opts), /mismatched gene letters|same gene/i);
  });

  test('matching gene letters across parents (Aa x Aa) still works', () => {
    const r = punnettSquare('Aa', 'Aa', opts);
    assert.equal(r.totalCells, 4);
  });

  test('matching dihybrid gene letters (AaBb x AaBb) still works', () => {
    const r = punnettSquare('AaBb', 'AaBb', opts);
    assert.equal(r.totalCells, 16);
  });
});

// ---------------------------------------------------------------------------
// Hardy-Weinberg Tests
// ---------------------------------------------------------------------------

describe('Hardy-Weinberg equilibrium', () => {
  test('p=0.5, q=0.5: p^2=0.25, 2pq=0.5, q^2=0.25', () => {
    const hwe = hardyWeinberg(0.5);
    assert.equal(hwe.p2, 0.25);
    assert.equal(hwe.twoPQ, 0.5);
    assert.equal(hwe.q2, 0.25);
  });

  test('p^2 + 2pq + q^2 = 1', () => {
    const testPs = [0.1, 0.3, 0.5, 0.7, 0.9, 0.01, 0.99];
    for (const p of testPs) {
      const hwe = hardyWeinberg(p);
      assert.ok(Math.abs(hwe.sum - 1.0) < 0.00001, `p=${p}: sum=${hwe.sum}`);
    }
  });

  test('p + q = 1', () => {
    const hwe = hardyWeinberg(0.3);
    assert.ok(Math.abs(hwe.p + hwe.q - 1.0) < 0.00001);
  });

  test('p=0: all recessive', () => {
    const hwe = hardyWeinberg(0);
    assert.equal(hwe.p2, 0);
    assert.equal(hwe.twoPQ, 0);
    assert.equal(hwe.q2, 1);
  });

  test('p=1: all dominant', () => {
    const hwe = hardyWeinberg(1);
    assert.equal(hwe.p2, 1);
    assert.equal(hwe.twoPQ, 0);
    assert.equal(hwe.q2, 0);
  });

  test('p=0.6: p^2=0.36, 2pq=0.48, q^2=0.16', () => {
    const hwe = hardyWeinberg(0.6);
    assert.ok(Math.abs(hwe.p2 - 0.36) < 0.00001);
    assert.ok(Math.abs(hwe.twoPQ - 0.48) < 0.00001);
    assert.ok(Math.abs(hwe.q2 - 0.16) < 0.00001);
  });

  test('carrier frequency equals 2pq', () => {
    const hwe = hardyWeinberg(0.7);
    assert.equal(hwe.carrierFrequency, hwe.twoPQ);
  });

  test('affected frequency equals q^2', () => {
    const hwe = hardyWeinberg(0.7);
    assert.equal(hwe.affectedFrequency, hwe.q2);
  });

  test('expectedPer1000 sums to 1000', () => {
    const hwe = hardyWeinberg(0.4);
    const e = hwe.expectedPer1000;
    assert.equal(e.homozygousDominant + e.heterozygous + e.homozygousRecessive, 1000);
  });

  test('explicit q parameter works', () => {
    const hwe = hardyWeinberg(0.3, 0.7);
    assert.equal(hwe.p, 0.3);
    assert.equal(hwe.q, 0.7);
    assert.ok(Math.abs(hwe.sum - 1.0) < 0.00001);
  });

  test('hardyWeinberg is deterministic', () => {
    const a = hardyWeinberg(0.42);
    const b = hardyWeinberg(0.42);
    assert.deepEqual(a, b);
  });
});

// ---------------------------------------------------------------------------
// Allele Frequency Estimation Tests
// ---------------------------------------------------------------------------

describe('Allele frequency estimation', () => {
  test('all homozygous dominant: p=1, q=0', () => {
    const r = estimateAlleleFrequencies(100, 0, 0);
    assert.equal(r.estimatedP, 1);
    assert.equal(r.estimatedQ, 0);
  });

  test('all homozygous recessive: p=0, q=1', () => {
    const r = estimateAlleleFrequencies(0, 0, 100);
    assert.equal(r.estimatedP, 0);
    assert.equal(r.estimatedQ, 1);
  });

  test('all heterozygous: p=0.5, q=0.5', () => {
    const r = estimateAlleleFrequencies(0, 100, 0);
    assert.equal(r.estimatedP, 0.5);
    assert.equal(r.estimatedQ, 0.5);
  });

  test('HWE population: observed matches expected', () => {
    // p=0.5: expected ratio 1:2:1 -> 25:50:25 in 100
    const r = estimateAlleleFrequencies(25, 50, 25);
    assert.equal(r.estimatedP, 0.5);
    assert.equal(r.estimatedQ, 0.5);
  });

  test('known population: 490 CC, 420 CT, 90 TT (lactase example)', () => {
    const r = estimateAlleleFrequencies(490, 420, 90);
    // p = (2*490 + 420) / 2000 = 1400/2000 = 0.7
    // q = (2*90 + 420) / 2000 = 600/2000 = 0.3
    assert.ok(Math.abs(r.estimatedP - 0.7) < 0.00001);
    assert.ok(Math.abs(r.estimatedQ - 0.3) < 0.00001);
  });

  test('expected counts sum to total', () => {
    const r = estimateAlleleFrequencies(50, 30, 20);
    const sum = r.expected.homoDom + r.expected.hetero + r.expected.homoRec;
    assert.ok(Math.abs(sum - 100) < 0.001);
  });

  test('zero population throws', () => {
    assert.throws(() => estimateAlleleFrequencies(0, 0, 0));
  });

  test('negative homoDom throws', () => {
    assert.throws(() => estimateAlleleFrequencies(-1, 50, 50), /negative/);
  });

  test('negative hetero throws', () => {
    assert.throws(() => estimateAlleleFrequencies(50, -1, 50), /negative/);
  });

  test('negative homoRec throws', () => {
    assert.throws(() => estimateAlleleFrequencies(50, 50, -1), /negative/);
  });

  test('non-finite counts throw', () => {
    assert.throws(() => estimateAlleleFrequencies(NaN, 50, 50), /finite/);
    assert.throws(() => estimateAlleleFrequencies(50, Infinity, 50), /finite/);
    assert.throws(() => estimateAlleleFrequencies(50, 50, -Infinity), /finite/);
  });

  // P1-9 regression: expected counts computed from unrounded p, not rounded hwe.p2
  test('expected counts use unrounded p*p*total (not rounded hwe.p2)', () => {
    // p = (2*1 + 1) / (2*3) = 3/6 = 0.5 exactly, so this is a simple check
    const r = estimateAlleleFrequencies(1, 1, 1);
    // p = 0.5, q = 0.5, total = 3
    // expected.homoDom = 0.25 * 3 = 0.75
    assert.ok(Math.abs(r.expected.homoDom - 0.75) < 0.000001);
    assert.ok(Math.abs(r.expected.hetero - 1.5) < 0.000001);
    assert.ok(Math.abs(r.expected.homoRec - 0.75) < 0.000001);
  });

  test('expected counts with non-trivial p use full precision', () => {
    // 490/420/90: p = 0.7, q = 0.3, total = 1000
    const r = estimateAlleleFrequencies(490, 420, 90);
    // p^2 * 1000 = 0.49 * 1000 = 490
    assert.ok(Math.abs(r.expected.homoDom - 490) < 0.001);
    assert.ok(Math.abs(r.expected.hetero - 420) < 0.001);
    assert.ok(Math.abs(r.expected.homoRec - 90) < 0.001);
  });
});

// ---------------------------------------------------------------------------
// Chi-Square Tests
// ---------------------------------------------------------------------------

describe('Chi-square test', () => {
  test('perfect fit gives chi-square = 0', () => {
    const r = chiSquareTest([25, 50, 25], [25, 50, 25]);
    assert.equal(r.chiSquare, 0);
  });

  test('perfect fit gives p-value near 1', () => {
    const r = chiSquareTest([25, 50, 25], [25, 50, 25]);
    assert.ok(r.pValue > 0.05);
    assert.ok(!r.significant);
  });

  test('known chi-square value: obs=[50,30,20], exp=[25,50,25]', () => {
    // chi^2 = (50-25)^2/25 + (30-50)^2/50 + (20-25)^2/25
    // = 625/25 + 400/50 + 25/25 = 25 + 8 + 1 = 34
    const r = chiSquareTest([50, 30, 20], [25, 50, 25]);
    assert.equal(r.chiSquare, 34);
  });

  test('df = categories - 2 for HWE', () => {
    const r = chiSquareTest([50, 30, 20], [25, 50, 25]);
    assert.equal(r.degreesOfFreedom, 1);
  });

  test('large deviation is significant', () => {
    const r = chiSquareTest([90, 10, 0], [25, 50, 25]);
    assert.ok(r.significant);
    assert.ok(r.pValue < 0.05);
  });

  test('small deviation is not significant', () => {
    const r = chiSquareTest([26, 48, 26], [25, 50, 25]);
    assert.ok(!r.significant);
  });

  test('contributions array has correct length', () => {
    const r = chiSquareTest([50, 30, 20], [25, 50, 25]);
    assert.equal(r.contributions.length, 3);
  });

  test('contribution values are correct', () => {
    const r = chiSquareTest([50, 30, 20], [25, 50, 25]);
    assert.equal(r.contributions[0].contribution, 25);
    assert.equal(r.contributions[1].contribution, 8);
    assert.equal(r.contributions[2].contribution, 1);
  });

  test('conclusion string is present', () => {
    const r = chiSquareTest([50, 30, 20], [25, 50, 25]);
    assert.ok(r.conclusion.length > 20);
  });

  test('significant conclusion mentions not in equilibrium', () => {
    const r = chiSquareTest([90, 10, 0], [25, 50, 25]);
    assert.ok(r.conclusion.toLowerCase().includes('not in hardy-weinberg') || r.conclusion.toLowerCase().includes('reject'));
  });

  test('non-significant conclusion mentions equilibrium', () => {
    const r = chiSquareTest([25, 50, 25], [25, 50, 25]);
    assert.ok(r.conclusion.toLowerCase().includes('equilibrium'));
  });

  test('chi-square is deterministic', () => {
    const a = chiSquareTest([50, 30, 20], [25, 50, 25]);
    const b = chiSquareTest([50, 30, 20], [25, 50, 25]);
    assert.deepEqual(a, b);
  });

  test('zero expected handled gracefully', () => {
    const r = chiSquareTest([10, 0, 0], [10, 0, 0]);
    assert.equal(r.chiSquare, 0);
  });

  // P1-9 regression: extreme small p-values display as '< 0.0001', not literal 0
  test('pValueDisplay shows < 0.0001 for extreme chi-square', () => {
    const r = chiSquareTest([1000, 0, 0], [250, 500, 250]);
    assert.equal(r.pValueDisplay, '< 0.0001');
  });

  test('pValueDisplay shows < 0.0001 for extreme HWE analysis', () => {
    const r = hardyWeinbergAnalysis(1000, 0, 1000);
    assert.equal(r.chiSquare.pValueDisplay, '< 0.0001');
  });

  test('pValueDisplay shows numeric string for normal p-values', () => {
    const r = chiSquareTest([25, 50, 25], [25, 50, 25]);
    assert.ok(r.pValueDisplay !== '< 0.0001');
    assert.ok(parseFloat(r.pValueDisplay) > 0.05);
  });

  test('pValueDisplay field exists on all chi-square results', () => {
    const r = chiSquareTest([50, 30, 20], [25, 50, 25]);
    assert.ok('pValueDisplay' in r);
    assert.equal(typeof r.pValueDisplay, 'string');
  });
});

// ---------------------------------------------------------------------------
// Chi-square P-value Tests
// ---------------------------------------------------------------------------

describe('Chi-square p-value (accurate incomplete gamma)', () => {
  test('chiSq=0 gives p=1', () => {
    assert.equal(chiSquarePValue(0, 1), 1.0);
  });

  test('chiSq=0.01, df=1 gives p≈0.9203 (regression: was 0.499 with old table)', () => {
    const p = chiSquarePValue(0.01, 1);
    assert.ok(Math.abs(p - 0.9203) < 0.001, `expected ~0.9203, got ${p}`);
  });

  test('chiSq=3.841, df=1 gives p≈0.050 (critical value)', () => {
    const p = chiSquarePValue(3.841, 1);
    assert.ok(Math.abs(p - 0.050) < 0.001, `expected ~0.050, got ${p}`);
  });

  test('chiSq=6.635, df=1 gives p≈0.010 (critical value)', () => {
    const p = chiSquarePValue(6.635, 1);
    assert.ok(Math.abs(p - 0.010) < 0.001, `expected ~0.010, got ${p}`);
  });

  test('chiSq=10.828, df=1 gives p≈0.001 (critical value)', () => {
    const p = chiSquarePValue(10.828, 1);
    assert.ok(Math.abs(p - 0.001) < 0.0005, `expected ~0.001, got ${p}`);
  });

  test('chiSq very large gives p near 0 (not clamped to 0.001)', () => {
    const p = chiSquarePValue(100, 1);
    assert.ok(p < 0.0001, `expected p < 0.0001, got ${p}`);
  });

  test('chiSq below critical gives p>0.05', () => {
    const p = chiSquarePValue(1.0, 1);
    assert.ok(p > 0.05);
  });

  test('df=2: chiSq=5.991 gives p≈0.05', () => {
    const p = chiSquarePValue(5.991, 2);
    assert.ok(Math.abs(p - 0.05) < 0.001, `expected ~0.05, got ${p}`);
  });

  test('df=2: chiSq=9.210 gives p≈0.01', () => {
    const p = chiSquarePValue(9.210, 2);
    assert.ok(Math.abs(p - 0.01) < 0.001, `expected ~0.01, got ${p}`);
  });

  test('p-value is monotonically decreasing in chiSq', () => {
    const p1 = chiSquarePValue(1.0, 1);
    const p2 = chiSquarePValue(2.0, 1);
    const p3 = chiSquarePValue(3.0, 1);
    assert.ok(p1 > p2 && p2 > p3);
  });

  test('p-value is always in [0, 1]', () => {
    for (const chiSq of [0, 0.01, 1, 3.841, 6.635, 10.828, 100]) {
      for (const df of [1, 2, 3, 5]) {
        const p = chiSquarePValue(chiSq, df);
        assert.ok(p >= 0 && p <= 1, `chiSq=${chiSq}, df=${df}: p=${p} out of range`);
      }
    }
  });
});

// ---------------------------------------------------------------------------
// Full HWE Analysis Tests
// ---------------------------------------------------------------------------

describe('Hardy-Weinberg full analysis', () => {
  test('population in HWE: not significant', () => {
    // Perfect HWE population with p=0.5: 25 AA, 50 Aa, 25 aa
    const r = hardyWeinbergAnalysis(25, 50, 25);
    assert.ok(r.inEquilibrium);
    assert.ok(!r.chiSquare.significant);
  });

  test('population not in HWE: significant', () => {
    // All homozygotes, no heterozygotes: 50 AA, 0 Aa, 50 aa
    // p = 0.5, expected under HWE: 25 AA, 50 Aa, 25 aa
    // chi^2 = (50-25)^2/25 + (0-50)^2/50 + (50-25)^2/25 = 25 + 50 + 25 = 100
    const r = hardyWeinbergAnalysis(50, 0, 50);
    assert.ok(!r.inEquilibrium);
    assert.ok(r.chiSquare.significant);
  });

  test('lactase persistence example: 490 CC, 420 CT, 90 TT', () => {
    const r = hardyWeinbergAnalysis(490, 420, 90);
    assert.ok(Math.abs(r.estimatedP - 0.7) < 0.00001);
    assert.ok(Math.abs(r.estimatedQ - 0.3) < 0.00001);
    // Expected under HWE: p^2=0.49, 2pq=0.42, q^2=0.09
    // Expected counts: 490, 420, 90 -> perfect fit!
    assert.equal(r.chiSquare.chiSquare, 0);
    assert.ok(r.inEquilibrium);
  });

  test('analysis includes all required fields', () => {
    const r = hardyWeinbergAnalysis(50, 30, 20);
    assert.ok(r.observed);
    assert.ok(r.estimatedP !== undefined);
    assert.ok(r.estimatedQ !== undefined);
    assert.ok(r.expected);
    assert.ok(r.hwe);
    assert.ok(r.chiSquare);
    assert.equal(typeof r.inEquilibrium, 'boolean');
  });

  test('analysis is deterministic', () => {
    const a = hardyWeinbergAnalysis(50, 30, 20);
    const b = hardyWeinbergAnalysis(50, 30, 20);
    assert.deepEqual(a, b);
  });

  test('negative counts throw', () => {
    assert.throws(() => hardyWeinbergAnalysis(-1, 50, 50), /negative/);
    assert.throws(() => hardyWeinbergAnalysis(50, -1, 50), /negative/);
    assert.throws(() => hardyWeinbergAnalysis(50, 50, -1), /negative/);
  });
});
