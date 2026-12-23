/**
 * GeneLocus Genetics Engine
 * Mendelian genetics: Punnett squares (monohybrid, dihybrid, incomplete
 * dominance, codominance, X-linked) and Hardy-Weinberg population genetics
 * with chi-square goodness-of-fit testing.
 * Zero external dependencies. Fully deterministic.
 */

// ---------------------------------------------------------------------------
// Punnett Square Generator
// ---------------------------------------------------------------------------

/**
 * Generate all possible gametes from a genotype.
 * @param {string} genotype - e.g. 'Aa', 'AA', 'aa', 'AaBb', 'XAXa'
 * @returns {string[]} array of gamete allele combinations
 */
export function getGametes(genotype) {
  // Handle X-linked genotypes
  if (genotype.includes('X') || genotype.includes('Y')) {
    return getXLinkedGametes(genotype);
  }

  // Split into gene pairs (each pair is 2 characters)
  const genes = [];
  for (let i = 0; i < genotype.length; i += 2) {
    genes.push(genotype.slice(i, i + 2));
  }

  // Generate all combinations (Mendel's law of independent assortment)
  // Each gene contributes 2 alleles (with multiplicity for Punnett square dimensions)
  let gametes = [''];
  for (const gene of genes) {
    const alleles = gene.split('');
    const newGametes = [];
    for (const g of gametes) {
      for (const a of alleles) {
        newGametes.push(g + a);
      }
    }
    gametes = newGametes;
  }

  return gametes;
}

function getXLinkedGametes(genotype) {
  // e.g., 'XAXa' -> ['XA', 'Xa'], 'XAXA' -> ['XA', 'XA'], 'XAY' -> ['XA', 'Y'], 'XaY' -> ['Xa', 'Y']
  const gametes = [];
  if (genotype.includes('Y')) {
    // Male: contributes either X allele or Y
    const xPart = genotype.replace('Y', '');
    gametes.push(xPart);
    gametes.push('Y');
  } else {
    // Female: two X chromosomes, each contributes one gamete
    const alleles = genotype.replace(/X/g, '').split('');
    for (const a of alleles) {
      gametes.push('X' + a);
    }
  }
  return gametes;
}

/**
 * Combine two gametes into a zygote genotype.
 */
function combineGametes(g1, g2) {
  // Handle X-linked
  if (g1.includes('X') || g1.includes('Y') || g2.includes('X') || g2.includes('Y')) {
    return combineXLinked(g1, g2);
  }

  // For autosomal: interleave alleles by gene
  // g1 and g2 have alleles for each gene in order
  const nGenes = g1.length;
  const result = [];
  for (let i = 0; i < nGenes; i++) {
    // Sort alleles: dominant (uppercase) first
    const a1 = g1[i];
    const a2 = g2[i];
    if (a1 === a2) {
      result.push(a1 + a2);
    } else if (a1 === a1.toUpperCase()) {
      result.push(a1 + a2);
    } else {
      result.push(a2 + a1);
    }
  }
  return result.join('');
}

function combineXLinked(g1, g2) {
  // One gamete has X, the other has X or Y
  if (g1 === 'Y') return g2 + 'Y';
  if (g2 === 'Y') return g1 + 'Y';
  // Both X: combine alleles
  const a1 = g1.replace('X', '');
  const a2 = g2.replace('X', '');
  if (a1 === a2) return 'X' + a1 + 'X' + a2;
  if (a1 === a1.toUpperCase()) return 'X' + a1 + 'X' + a2;
  return 'X' + a2 + 'X' + a1;
}

/**
 * Determine phenotype from genotype based on inheritance pattern.
 */
export function getPhenotype(genotype, options = {}) {
  const {
    dominance = 'complete', // 'complete', 'incomplete', 'codominance'
    dominantAllele = 'A',
    recessiveAllele = 'a',
    dominantPhenotype = 'Dominant trait',
    recessivePhenotype = 'Recessive trait',
    intermediatePhenotype = 'Intermediate trait',
    geneNames = null,
  } = options;

  // X-linked
  if (genotype.includes('X') || genotype.includes('Y')) {
    return getXLinkedPhenotype(genotype, options);
  }

  // Split into gene pairs
  const genes = [];
  for (let i = 0; i < genotype.length; i += 2) {
    genes.push(genotype.slice(i, i + 2));
  }

  const phenotypes = [];

  for (let gi = 0; gi < genes.length; gi++) {
    const gene = genes[gi];
    const dom = geneNames ? geneNames[gi]?.dominant || dominantAllele : dominantAllele;
    const rec = geneNames ? geneNames[gi]?.recessive || recessiveAllele : recessiveAllele;
    const domPick = geneNames ? geneNames[gi]?.dominantPhenotype || dominantPhenotype : dominantPhenotype;
    const recPick = geneNames ? geneNames[gi]?.recessivePhenotype || recessivePhenotype : recessivePhenotype;
    const intPick = geneNames ? geneNames[gi]?.intermediatePhenotype || intermediatePhenotype : intermediatePhenotype;

    const hasDom = gene.includes(dom);
    const hasRec = gene.includes(rec);
    const homoDom = gene === dom + dom;
    const homoRec = gene === rec + rec;

    if (dominance === 'complete') {
      phenotypes.push(hasDom ? domPick : recPick);
    } else if (dominance === 'incomplete') {
      if (homoDom) phenotypes.push(domPick);
      else if (homoRec) phenotypes.push(recPick);
      else phenotypes.push(intPick);
    } else if (dominance === 'codominance') {
      if (homoDom) phenotypes.push(domPick);
      else if (homoRec) phenotypes.push(recPick);
      else phenotypes.push(domPick + ' + ' + recPick);
    }
  }

  return phenotypes.join('; ');
}

function getXLinkedPhenotype(genotype, options) {
  const {
    dominantPhenotype = 'Dominant trait',
    recessivePhenotype = 'Recessive trait',
    dominantAllele = 'A',
  } = options;

  if (genotype.includes('Y')) {
    // Male: only one X, so whatever allele is on it is expressed
    const allele = genotype.replace('X', '').replace('Y', '');
    return allele === dominantAllele ? dominantPhenotype : recessivePhenotype;
  }

  // Female: two X chromosomes
  const alleles = genotype.replace(/X/g, '');
  if (alleles.includes(dominantAllele)) {
    return dominantPhenotype;
  }
  return recessivePhenotype;
}

/**
 * Generate a complete Punnett square.
 *
 * @param {string} parent1 - genotype of parent 1 (e.g. 'Aa' or 'AaBb')
 * @param {string} parent2 - genotype of parent 2
 * @param {object} options - dominance pattern and phenotype labels
 * @returns {object} Punnett square result
 */
export function punnettSquare(parent1, parent2, options = {}) {
  const gametes1 = getGametes(parent1);
  const gametes2 = getGametes(parent2);

  const cells = [];
  const phenotypeCounts = {};
  const genotypeCounts = {};

  for (const g1 of gametes1) {
    const row = [];
    for (const g2 of gametes2) {
      const zygote = combineGametes(g1, g2);
      const phenotype = getPhenotype(zygote, options);
      row.push({ genotype: zygote, phenotype });

      genotypeCounts[zygote] = (genotypeCounts[zygote] || 0) + 1;
      phenotypeCounts[phenotype] = (phenotypeCounts[phenotype] || 0) + 1;
    }
    cells.push(row);
  }

  const total = gametes1.length * gametes2.length;

  // Calculate ratios
  const phenotypeRatios = Object.entries(phenotypeCounts).map(([pheno, count]) => ({
    phenotype: pheno,
    count,
    fraction: count / total,
    percentage: Math.round((count / total) * 10000) / 100,
  }));

  const genotypeRatios = Object.entries(genotypeCounts).map(([geno, count]) => ({
    genotype: geno,
    count,
    fraction: count / total,
    percentage: Math.round((count / total) * 10000) / 100,
  }));

  return {
    parent1,
    parent2,
    gametes1,
    gametes2,
    grid: cells,
    totalCells: total,
    phenotypeCounts,
    genotypeCounts,
    phenotypeRatios,
    genotypeRatios,
  };
}

// ---------------------------------------------------------------------------
// Hardy-Weinberg Equilibrium
// ---------------------------------------------------------------------------

/**
 * Calculate Hardy-Weinberg equilibrium values from allele frequencies.
 * p = frequency of dominant allele, q = frequency of recessive allele
 *
 * @param {number} p - frequency of dominant allele (0-1)
 * @param {number} q - frequency of recessive allele (0-1), if not provided computed as 1-p
 * @returns {object} HWE genotype frequencies
 */
export function hardyWeinberg(p, q = null) {
  if (q === null) q = 1 - p;

  const p2 = p * p;
  const twoPQ = 2 * p * q;
  const q2 = q * q;
  const sum = p2 + twoPQ + q2;

  return {
    p,
    q,
    p2: Math.round(p2 * 100000) / 100000,
    twoPQ: Math.round(twoPQ * 100000) / 100000,
    q2: Math.round(q2 * 100000) / 100000,
    sum: Math.round(sum * 100000) / 100000,
    // Expected genotype counts per 1000 individuals
    expectedPer1000: {
      homozygousDominant: Math.round(p2 * 1000),
      heterozygous: Math.round(twoPQ * 1000),
      homozygousRecessive: Math.round(q2 * 1000),
    },
    // Carrier frequency (heterozygotes)
    carrierFrequency: Math.round(twoPQ * 100000) / 100000,
    // Affected frequency (homozygous recessive)
    affectedFrequency: Math.round(q2 * 100000) / 100000,
  };
}

/**
 * Estimate allele frequencies from observed genotype counts.
 *
 * @param {number} homoDom - count of homozygous dominant individuals
 * @param {number} hetero - count of heterozygous individuals
 * @param {number} homoRec - count of homozygous recessive individuals
 * @returns {object} estimated p, q and expected counts
 */
export function estimateAlleleFrequencies(homoDom, hetero, homoRec) {
  const total = homoDom + hetero + homoRec;
  if (total === 0) throw new Error('Total population cannot be zero');

  const p = (2 * homoDom + hetero) / (2 * total);
  const q = (2 * homoRec + hetero) / (2 * total);

  const hwe = hardyWeinberg(p, q);

  return {
    observed: { homoDom, hetero, homoRec, total },
    estimatedP: Math.round(p * 100000) / 100000,
    estimatedQ: Math.round(q * 100000) / 100000,
    expected: {
      homoDom: hwe.p2 * total,
      hetero: hwe.twoPQ * total,
      homoRec: hwe.q2 * total,
    },
    hwe,
  };
}

// ---------------------------------------------------------------------------
// Chi-square goodness-of-fit test
// ---------------------------------------------------------------------------

/**
 * Natural log of the Gamma function via the Lanczos approximation.
 * Accurate to ~15 significant digits for x > 0.
 */
function logGamma(x) {
  const cof = [
    76.18009172947146, -86.50532032941677, 24.01409824083091,
    -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5,
  ];
  let y = x;
  let tmp = x + 5.5;
  tmp -= (x + 0.5) * Math.log(tmp);
  let ser = 1.000000000190015;
  for (let j = 0; j < 6; j++) {
    y += 1;
    ser += cof[j] / y;
  }
  return -tmp + Math.log((2.5066282746310005 * ser) / x);
}

/**
 * Upper regularized incomplete gamma function Q(a, x) = Gamma(a, x) / Gamma(a).
 * Uses series expansion for x < a+1 and continued fraction otherwise
 * (Numerical Recipes, 3rd ed., section 6.2).
 *
 * For df=1 chi-square: Q(1/2, chi2/2) = erfc(sqrt(chi2/2)).
 */
function gammaincUpper(a, x) {
  if (x < 0 || a <= 0) return NaN;
  if (x === 0) return 1.0;

  const gln = logGamma(a);
  const EPS = 1e-15;
  const FPMIN = 1e-300;
  const MAX_ITER = 10000;

  if (x < a + 1) {
    // Series representation for P(a, x); Q = 1 - P
    let ap = a;
    let sum = 1.0 / a;
    let del = sum;
    for (let n = 1; n <= MAX_ITER; n++) {
      ap += 1;
      del *= x / ap;
      sum += del;
      if (Math.abs(del) < Math.abs(sum) * EPS) break;
    }
    const P = sum * Math.exp(-x + a * Math.log(x) - gln);
    return 1.0 - P;
  }

  // Continued fraction representation for Q(a, x)
  let b = x + 1 - a;
  let c = 1 / FPMIN;
  let d = 1 / b;
  let h = d;
  for (let i = 1; i <= MAX_ITER; i++) {
    const an = -i * (i - a);
    b += 2;
    d = an * d + b;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = b + an / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return Math.exp(-x + a * Math.log(x) - gln) * h;
}

/**
 * Accurate p-value from chi-square statistic and degrees of freedom.
 * p = Q(df/2, chiSq/2), the upper regularized incomplete gamma function.
 * For df=1 this equals erfc(sqrt(chiSq/2)).
 *
 * Examples (df=1):
 *   chiSq=0.01  -> p ~= 0.9203
 *   chiSq=3.841 -> p ~= 0.0500
 *   chiSq=6.635 -> p ~= 0.0100
 */
export function chiSquarePValue(chiSq, df) {
  if (chiSq <= 0) return 1.0;
  if (df <= 0) return 1.0;
  const p = gammaincUpper(df / 2, chiSq / 2);
  // Clamp to [0, 1] to guard against floating-point drift
  return Math.min(1, Math.max(0, p));
}

/**
 * Perform chi-square goodness-of-fit test for Hardy-Weinberg equilibrium.
 *
 * @param {number[]} observed - observed counts [homoDom, hetero, homoRec]
 * @param {number[]} expected - expected counts under HWE
 * @returns {object} chi-square test result
 */
export function chiSquareTest(observed, expected) {
  let chiSq = 0;
  const contributions = [];

  for (let i = 0; i < observed.length; i++) {
    const o = observed[i];
    const e = expected[i];
    if (e === 0) {
      contributions.push({ observed: o, expected: e, contribution: 0 });
      continue;
    }
    const contrib = ((o - e) * (o - e)) / e;
    chiSq += contrib;
    contributions.push({
      observed: o,
      expected: Math.round(e * 100) / 100,
      contribution: Math.round(contrib * 10000) / 10000,
    });
  }

  // df = number of categories - 1 - number of estimated parameters
  // For HWE: 3 genotypes - 1 - 1 (p estimated from data) = 1
  const df = observed.length - 2;
  const pValue = chiSquarePValue(chiSq, df);

  return {
    chiSquare: Math.round(chiSq * 10000) / 10000,
    degreesOfFreedom: df,
    pValue: Math.round(pValue * 10000) / 10000,
    contributions,
    significant: pValue < 0.05,
    conclusion: pValue < 0.05
      ? 'Reject null hypothesis: population is NOT in Hardy-Weinberg equilibrium. Evolutionary forces (selection, drift, migration, or non-random mating) may be acting on this population.'
      : 'Fail to reject null hypothesis: population appears to be in Hardy-Weinberg equilibrium. Allele frequencies are stable across generations.',
  };
}

/**
 * Full Hardy-Weinberg analysis from observed genotype counts.
 * Combines allele frequency estimation with chi-square test.
 */
export function hardyWeinbergAnalysis(homoDom, hetero, homoRec) {
  const freq = estimateAlleleFrequencies(homoDom, hetero, homoRec);
  const observed = [homoDom, hetero, homoRec];
  const expected = [freq.expected.homoDom, freq.expected.hetero, freq.expected.homoRec];
  const chiSq = chiSquareTest(observed, expected);

  return {
    ...freq,
    chiSquare: chiSq,
    inEquilibrium: !chiSq.significant,
  };
}
