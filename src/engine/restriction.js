/**
 * GeneLocus Restriction Engine
 * Restriction enzyme cut-site finding, linear/circular digest fragment
 * calculation, and virtual agarose gel electrophoresis simulation.
 * Zero external dependencies. Fully deterministic.
 */

// ---------------------------------------------------------------------------
// Restriction enzyme library (16 canonical Type II enzymes)
// ---------------------------------------------------------------------------

export const ENZYMES = {
  EcoRI: {
    name: 'EcoRI', recognition: 'GAATTC', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'AATT', source: 'Escherichia coli',
  },
  BamHI: {
    name: 'BamHI', recognition: 'GGATCC', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'GATC', source: 'Bacillus amyloliquefaciens',
  },
  HindIII: {
    name: 'HindIII', recognition: 'AAGCTT', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'AGCT', source: 'Haemophilus influenzae',
  },
  NotI: {
    name: 'NotI', recognition: 'GCGGCCGC', cutTop: 2, cutBottom: 6,
    overhang: "5'", overhangSeq: 'GGCC', source: 'Nocardia otitidis-caviarum',
  },
  XhoI: {
    name: 'XhoI', recognition: 'CTCGAG', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'TCGA', source: 'Xanthomonas holcicola',
  },
  SalI: {
    name: 'SalI', recognition: 'GTCGAC', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'TCGA', source: 'Streptomyces albus',
  },
  PstI: {
    name: 'PstI', recognition: 'CTGCAG', cutTop: 5, cutBottom: 1,
    overhang: "3'", overhangSeq: 'TGCA', source: 'Providencia stuartii',
  },
  KpnI: {
    name: 'KpnI', recognition: 'GGTACC', cutTop: 5, cutBottom: 1,
    overhang: "3'", overhangSeq: 'GTAC', source: 'Klebsiella pneumoniae',
  },
  SacI: {
    name: 'SacI', recognition: 'GAGCTC', cutTop: 5, cutBottom: 1,
    overhang: "3'", overhangSeq: 'AGCT', source: 'Streptomyces achromogenes',
  },
  SmaI: {
    name: 'SmaI', recognition: 'CCCGGG', cutTop: 3, cutBottom: 3,
    overhang: 'blunt', overhangSeq: '', source: 'Serratia marcescens',
  },
  EcoRV: {
    name: 'EcoRV', recognition: 'GATATC', cutTop: 3, cutBottom: 3,
    overhang: 'blunt', overhangSeq: '', source: 'Escherichia coli',
  },
  NdeI: {
    name: 'NdeI', recognition: 'CATATG', cutTop: 2, cutBottom: 4,
    overhang: "5'", overhangSeq: 'TA', source: 'Neisseria denitrificans',
  },
  NheI: {
    name: 'NheI', recognition: 'GCTAGC', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'CTAG', source: 'Neisseria meningitidis',
  },
  SpeI: {
    name: 'SpeI', recognition: 'ACTAGT', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'CTAG', source: 'Sphaerotilus natans',
  },
  BglII: {
    name: 'BglII', recognition: 'AGATCT', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'GATC', source: 'Bacillus globigii',
  },
  XbaI: {
    name: 'XbaI', recognition: 'TCTAGA', cutTop: 1, cutBottom: 5,
    overhang: "5'", overhangSeq: 'CTAG', source: 'Xanthomonas badrii',
  },
};

export const ENZYME_NAMES = Object.keys(ENZYMES);

// ---------------------------------------------------------------------------
// Cut site finding
// ---------------------------------------------------------------------------

/**
 * Find all recognition sites for an enzyme in a sequence.
 * Returns array of { position, strand } where position is the 0-based
 * index of the first base of the recognition site on the forward strand.
 * When circular is true, also finds origin-spanning sites (position < seq.length).
 */
export function findCutSites(seq, enzymeName, circular = false) {
  const enzyme = ENZYMES[enzymeName];
  if (!enzyme) throw new Error(`Unknown enzyme: ${enzymeName}`);

  const s = seq.toUpperCase().replace(/U/g, 'T');
  const len = s.length;
  const site = enzyme.recognition;
  const sites = [];

  if (len < site.length) return sites;

  const searchSeq = circular ? s + s.slice(0, site.length - 1) : s;

  let idx = searchSeq.indexOf(site);
  while (idx !== -1 && idx < len) {
    sites.push({ position: idx, strand: '+' });
    idx = searchSeq.indexOf(site, idx + 1);
  }

  // Also search reverse complement for non-palindromic sites
  // (most Type II enzymes are palindromic, but we check anyway)
  const rcSite = reverseComplementStr(site);
  if (rcSite !== site) {
    idx = searchSeq.indexOf(rcSite);
    while (idx !== -1 && idx < len) {
      sites.push({ position: idx, strand: '-' });
      idx = searchSeq.indexOf(rcSite, idx + 1);
    }
  }

  return sites.sort((a, b) => a.position - b.position);
}

function reverseComplementStr(s) {
  const map = { A: 'T', T: 'A', G: 'C', C: 'G' };
  return s.split('').reverse().map((b) => map[b] || 'N').join('');
}

/**
 * Get the cut position (phosphodiester bond cleavage) on the top strand.
 * Returns the 0-based index between bases where the cut occurs.
 * For circular DNA, wraps around the origin via modulo sequence length.
 */
export function getCutPosition(seq, enzymeName, sitePosition, circular = false) {
  const enzyme = ENZYMES[enzymeName];
  const pos = sitePosition + enzyme.cutTop;
  if (circular && seq.length > 0) {
    return pos % seq.length;
  }
  return pos;
}

// ---------------------------------------------------------------------------
// Digest fragment calculation
// ---------------------------------------------------------------------------

/**
 * Calculate digest fragments for a linear DNA sequence.
 * Returns array of fragment lengths (in bp), sorted descending.
 */
export function digestLinear(seq, enzymeNames) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const cutPositions = new Set([0, s.length]);

  for (const enzymeName of enzymeNames) {
    const sites = findCutSites(s, enzymeName);
    for (const site of sites) {
      const cutPos = getCutPosition(s, enzymeName, site.position);
      cutPositions.add(cutPos);
    }
  }

  const sorted = Array.from(cutPositions).sort((a, b) => a - b);
  const fragments = [];
  for (let i = 0; i < sorted.length - 1; i++) {
    fragments.push(sorted[i + 1] - sorted[i]);
  }
  return fragments.sort((a, b) => b - a);
}

/**
 * Calculate digest fragments for a circular DNA sequence (plasmid).
 * Deduplicates cut positions so zero-bp fragments never appear.
 * Returns array of fragment lengths (in bp), sorted descending.
 */
export function digestCircular(seq, enzymeNames) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  if (s.length === 0) return [];
  const cutSet = new Set();

  for (const enzymeName of enzymeNames) {
    const sites = findCutSites(s, enzymeName, true);
    for (const site of sites) {
      const cutPos = getCutPosition(s, enzymeName, site.position, true);
      cutSet.add(cutPos);
    }
  }

  const sorted = Array.from(cutSet).sort((a, b) => a - b);

  if (sorted.length === 0) {
    // No cuts: circular DNA stays as one unit (but runs differently on gel)
    return [s.length];
  }

  if (sorted.length === 1) {
    // Single cut in circular DNA linearizes it
    return [s.length];
  }

  // Multiple distinct cuts: compute fragments (wrap-around)
  const fragments = [];
  for (let i = 0; i < sorted.length - 1; i++) {
    fragments.push(sorted[i + 1] - sorted[i]);
  }
  // Wrap-around fragment
  fragments.push(s.length - sorted[sorted.length - 1] + sorted[0]);

  return fragments.sort((a, b) => b - a);
}

/**
 * Full digest result with fragment details.
 */
export function digest(seq, enzymeNames, circular = false) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const fragments = circular
    ? digestCircular(s, enzymeNames)
    : digestLinear(s, enzymeNames);

  const totalBP = fragments.reduce((a, b) => a + b, 0);

  // Find all cut sites for mapping
  const allSites = [];
  for (const enzymeName of enzymeNames) {
    const sites = findCutSites(s, enzymeName, circular);
    for (const site of sites) {
      allSites.push({
        enzyme: enzymeName,
        position: site.position,
        cutPosition: getCutPosition(s, enzymeName, site.position, circular),
        strand: site.strand,
      });
    }
  }

  return {
    sequence: s,
    length: s.length,
    circular,
    enzymes: enzymeNames,
    fragments,
    fragmentCount: fragments.length,
    totalBP,
    cutSites: allSites.sort((a, b) => a.cutPosition - b.cutPosition),
    uncut: allSites.length === 0,
  };
}

// ---------------------------------------------------------------------------
// Virtual gel electrophoresis
// ---------------------------------------------------------------------------

/**
 * Simulate agarose gel electrophoresis migration.
 * Smaller fragments migrate faster (further). Uses log-linear relationship:
 * migration distance is proportional to log10(size).
 *
 * Returns array of { size, migration, lane } sorted by migration (top to bottom).
 * migration is 0-100 where 100 is the bottom of the gel (well at top).
 */
export function virtualGel(fragments, options = {}) {
  const {
    minBP = 100,
    maxBP = 10000,
    gelLength = 100,
  } = options;

  if (fragments.length === 0) return [];

  const logMin = Math.log10(minBP);
  const logMax = Math.log10(maxBP);
  const logRange = logMax - logMin;

  const bands = fragments.map((size) => {
    // Clamp size to range
    const clamped = Math.max(minBP, Math.min(maxBP, size));
    const logSize = Math.log10(clamped);
    // Larger fragments migrate less (stay near top = low migration value)
    // Smaller fragments migrate more (toward bottom = high migration value)
    const migration = gelLength * (1 - (logSize - logMin) / logRange);
    return {
      size,
      migration: Math.round(migration * 100) / 100,
      // Intensity based on fragment size (more DNA = brighter band)
      intensity: Math.min(1, size / 500),
    };
  });

  // Sort by migration (top of gel first = smallest migration value)
  return bands.sort((a, b) => a.migration - b.migration);
}

/**
 * Generate a multi-lane virtual gel with a ladder.
 * lanes: array of { name, fragments }
 */
export function virtualGelMultiLane(lanes, options = {}) {
  const { ladderSizes = [500, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000] } = options;

  const result = {
    ladder: virtualGel(ladderSizes, options),
    lanes: lanes.map((lane) => ({
      name: lane.name,
      bands: virtualGel(lane.fragments, options),
    })),
  };
  return result;
}

// ---------------------------------------------------------------------------
// Restriction map (for SVG rendering)
// ---------------------------------------------------------------------------

/**
 * Generate a restriction map data structure for visualization.
 * Returns positions normalized to 0-1000 scale for SVG rendering.
 */
export function restrictionMap(seq, enzymeNames, circular = false, mapWidth = 1000) {
  const s = seq.toUpperCase().replace(/U/g, 'T');
  const len = s.length;
  if (len === 0) {
    return { length: 0, circular, mapWidth, sites: [] };
  }
  const scale = mapWidth / len;

  const sites = [];
  for (const enzymeName of enzymeNames) {
    const found = findCutSites(s, enzymeName, circular);
    for (const site of found) {
      sites.push({
        enzyme: enzymeName,
        position: site.position,
        cutPosition: getCutPosition(s, enzymeName, site.position, circular),
        strand: site.strand,
        mapPosition: Math.round(site.position * scale * 100) / 100,
        recognition: ENZYMES[enzymeName].recognition,
      });
    }
  }

  return {
    length: len,
    circular,
    mapWidth,
    sites: sites.sort((a, b) => a.mapPosition - b.mapPosition),
  };
}
