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

const XLINKED_GENOTYPE_RE = /^X[A-Za-z](?:X[A-Za-z]|Y)$/;
const XLINKED_GAMETE_RE = /^(?:X[A-Za-z]|Y)$/;

function isXLinkedGenotype(genotype) {
  return XLINKED_GENOTYPE_RE.test(genotype);
}

function isXLinkedGamete(gamete) {
  return XLINKED_GAMETE_RE.test(gamete);
}

/**
 * Generate all possible gametes from a genotype.
 * @param {string} genotype - e.g. 'Aa', 'AA', 'aa', 'AaBb', 'XAXa'
 * @returns {string[]} array of gamete allele combinations
 */
export function getGametes(genotype) {
  const clean = String(genotype || '').trim();
  if (!clean) {
    throw new Error('Genotype cannot be empty.');
  }

  // Handle X-linked genotypes first (before checking autosomal length)
  if (isXLinkedGenotype(clean)) {
    return getXLinkedGametes(clean);
  }

  if (!/^[A-Za-z]+$/.test(clean) || clean.length < 2 || clean.length % 2 !== 0) {
    throw new Error(`Invalid genotype "${clean}". Use diploid allele pairs (e.g. Aa, Tt, AaBb) or X-linked notation (e.g. XAXa, XAY).`);
  }

  // Split into gene pairs (each pair is 2 characters)
  const genes = [];
  for (let i = 0; i < clean.length; i += 2) {
    genes.push(clean.slice(i, i + 2));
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
  if (isXLinkedGamete(g1) || isXLinkedGamete(g2)) {
    return combineXLinked(g1, g2);
  }

  if (g1.length !== g2.length) {
    throw new Error(`Cannot combine gametes with mismatched locus counts (${g1} vs ${g2}).`);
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
  const a1 = g1.slice(1);
  const a2 = g2.slice(1);
  if (a1 === a2) return 'X' + a1 + 'X' + a2;
  if (a1 === a1.toUpperCase()) return 'X' + a1 + 'X' + a2;
  return 'X' + a2 + 'X' + a1;
}

/**
 * Determine phenotype from genotype based on inheritance pattern.
 * Dynamically infers each locus's dominant/recessive letter from the genotype
 * characters (letter.toUpperCase() / letter.toLowerCase()) when not explicitly
 * matched by options.
 */
export function getPhenotype(genotype, options = {}) {
  const {
    dominance = 'complete', // 'complete', 'incomplete', 'codominance'
    dominantAllele = null,
    recessiveAllele = null,
    dominantPhenotype = 'Dominant trait',
    recessivePhenotype = 'Recessive trait',
    intermediatePhenotype = 'Intermediate trait',
    geneNames = null,
  } = options;

  // X-linked (route before autosomal locus splitting)
  if (isXLinkedGenotype(genotype)) {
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
    const letter = gene[0];
    const inferredDom = letter.toUpperCase();
    const inferredRec = letter.toLowerCase();

    const explicitDom = geneNames ? geneNames[gi]?.dominant : dominantAllele;
    const explicitRec = geneNames ? geneNames[gi]?.recessive : recessiveAllele;
    const dom = (explicitDom && gene.toUpperCase().includes(explicitDom.toUpperCase()))
      ? explicitDom
      : inferredDom;
    const rec = (explicitRec && gene.toUpperCase().includes(explicitRec.toUpperCase()))
      ? explicitRec
      : inferredRec;

    const defaultDomLabel = genes.length > 1 ? `Trait ${dom}` : dominantPhenotype;
    const defaultRecLabel = genes.length > 1 ? `trait ${rec}` : recessivePhenotype;
    const defaultIntLabel = genes.length > 1 ? `Intermediate ${dom}` : intermediatePhenotype;

    const domPick = geneNames ? (geneNames[gi]?.dominantPhenotype || defaultDomLabel) : defaultDomLabel;
    const recPick = geneNames ? (geneNames[gi]?.recessivePhenotype || defaultRecLabel) : defaultRecLabel;
    const intPick = geneNames ? (geneNames[gi]?.intermediatePhenotype || defaultIntLabel) : defaultIntLabel;

    const hasDom = gene.includes(dom);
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

function getXLinkedPhenotype(genotype, options = {}) {
  const {
    dominance = 'complete',
    dominantPhenotype = 'Dominant trait',
    recessivePhenotype = 'Recessive trait',
    intermediatePhenotype = 'Intermediate trait',
    dominantAllele = null,
  } = options;

  if (genotype.endsWith('Y')) {
    // Male: hemizygous for X, expresses the single X allele
    const allele = genotype[1];
    const dom = (dominantAllele && allele.toUpperCase() === dominantAllele.toUpperCase())
      ? dominantAllele
      : allele.toUpperCase();
    return allele === dom ? dominantPhenotype : recessivePhenotype;
  }

  // Female: two X chromosomes (e.g. XAXa -> alleles [genotype[1], genotype[3]])
  const a1 = genotype[1];
  const a2 = genotype[3];
  const alleles = a1 + a2;
  const dom = (dominantAllele && alleles.toUpperCase().includes(dominantAllele.toUpperCase()))
    ? dominantAllele
    : a1.toUpperCase();
  const rec = dom.toLowerCase();

  if (dominance === 'incomplete') {
    if (alleles === dom + dom) return dominantPhenotype;
    if (alleles === rec + rec) return recessivePhenotype;
    return intermediatePhenotype;
  }
  if (dominance === 'codominance') {
    if (alleles === dom + dom) return dominantPhenotype;
    if (alleles === rec + rec) return recessivePhenotype;
    return dominantPhenotype + ' + ' + recessivePhenotype;
  }

  if (alleles.includes(dom)) {
    return dominantPhenotype;
  }
  return recessivePhenotype;
}

/**
 * Generate a complete Punnett square.
 *
 * @param {string} parent1 - genotype of parent 1 (e.g. 'Aa', 'Tt', 'AaBb', 'XAXa')
 * @param {string} parent2 - genotype of parent 2
 * @param {object} options - dominance pattern and phenotype labels
 * @returns {object} Punnett square result
 */
export function punnettSquare(parent1, parent2, options = {}) {
  const p1 = String(parent1 || '').trim();
  const p2 = String(parent2 || '').trim();

  if (!p1 || !p2) {
    throw new Error('Both parent genotypes are required.');
  }

  const p1IsX = isXLinkedGenotype(p1);
  const p2IsX = isXLinkedGenotype(p2);

  if (p1IsX !== p2IsX) {
    throw new Error(`Cannot cross X-linked genotype with autosomal genotype ("${p1}" x "${p2}").`);
  }

  if (p1IsX) {
    // Reject same-sex X-linked crosses: male x male produces non-viable YY
    // zygotes; female x female is not a valid Mendelian cross for this tool.
    const p1Male = p1.endsWith('Y');
    const p2Male = p2.endsWith('Y');
    if (p1Male && p2Male) {
      throw new Error(`Cannot cross two males ("${p1}" x "${p2}"): Y-bearing sperm from both parents would produce non-viable YY zygotes. Use a female (XX) x male (XY) cross.`);
    }
    if (!p1Male && !p2Male) {
      throw new Error(`Cannot cross two females ("${p1}" x "${p2}"): both parents contribute only X chromosomes. Use a female (XX) x male (XY) cross.`);
    }
  } else {
    if (p1.length !== p2.length) {
      throw new Error(`Parent genotypes must have matching locus counts ("${p1}" has ${p1.length / 2}, "${p2}" has ${p2.length / 2}).`);
    }
    // Validate that each locus uses the same gene letter in both parents.
    for (let i = 0; i < p1.length; i += 2) {
      const letter1 = p1[i].toUpperCase();
      const letter2 = p2[i].toUpperCase();
      if (letter1 !== letter2) {
        throw new Error(`Mismatched gene letters at locus ${i / 2 + 1}: "${p1}" uses "${p1[i]}" but "${p2}" uses "${p2[i]}". Both parents must carry alleles of the same gene (e.g. Aa x Aa, not Aa x Bb).`);
      }
    }
  }

  const gametes1 = getGametes(p1);
  const gametes2 = getGametes(p2);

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
  if (!Number.isFinite(homoDom) || !Number.isFinite(hetero) || !Number.isFinite(homoRec)) {
    throw new Error('Genotype counts must be finite numbers');
  }
  if (homoDom < 0 || hetero < 0 || homoRec < 0) {
    throw new Error('Genotype counts cannot be negative');
  }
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
      homoDom: p * p * total,
      hetero: 2 * p * q * total,
      homoRec: q * q * total,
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
  const roundedP = Math.round(pValue * 10000) / 10000;
  const pValueDisplay = chiSq > 0 && pValue < 0.0001 ? '< 0.0001' : String(roundedP);

  return {
    chiSquare: Math.round(chiSq * 10000) / 10000,
    degreesOfFreedom: df,
    pValue: roundedP,
    pValueDisplay,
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
