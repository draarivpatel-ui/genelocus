/**
 * GeneLocus Test Suite - Restriction Engine
 * Deterministic tests for restriction.js
 */

import { test, describe } from 'node:test';
import assert from 'node:assert/strict';
import {
  ENZYMES, ENZYME_NAMES,
  findCutSites, getCutPosition,
  digestLinear, digestCircular, digest,
  virtualGel, virtualGelMultiLane,
  restrictionMap,
} from '../src/engine/restriction.js';

// ---------------------------------------------------------------------------
// Enzyme Library Tests
// ---------------------------------------------------------------------------

describe('Enzyme library', () => {
  test('has at least 16 enzymes', () => {
    assert.ok(ENZYME_NAMES.length >= 16);
  });

  test('exactly 16 enzymes', () => {
    assert.equal(ENZYME_NAMES.length, 16);
  });

  test('EcoRI recognition is GAATTC', () => {
    assert.equal(ENZYMES.EcoRI.recognition, 'GAATTC');
  });

  test('BamHI recognition is GGATCC', () => {
    assert.equal(ENZYMES.BamHI.recognition, 'GGATCC');
  });

  test('HindIII recognition is AAGCTT', () => {
    assert.equal(ENZYMES.HindIII.recognition, 'AAGCTT');
  });

  test('NotI recognition is GCGGCCGC', () => {
    assert.equal(ENZYMES.NotI.recognition, 'GCGGCCGC');
  });

  test('XhoI recognition is CTCGAG', () => {
    assert.equal(ENZYMES.XhoI.recognition, 'CTCGAG');
  });

  test('SalI recognition is GTCGAC', () => {
    assert.equal(ENZYMES.SalI.recognition, 'GTCGAC');
  });

  test('PstI recognition is CTGCAG', () => {
    assert.equal(ENZYMES.PstI.recognition, 'CTGCAG');
  });

  test('KpnI recognition is GGTACC', () => {
    assert.equal(ENZYMES.KpnI.recognition, 'GGTACC');
  });

  test('SacI recognition is GAGCTC', () => {
    assert.equal(ENZYMES.SacI.recognition, 'GAGCTC');
  });

  test('SmaI recognition is CCCGGG', () => {
    assert.equal(ENZYMES.SmaI.recognition, 'CCCGGG');
  });

  test('EcoRV recognition is GATATC', () => {
    assert.equal(ENZYMES.EcoRV.recognition, 'GATATC');
  });

  test('NdeI recognition is CATATG', () => {
    assert.equal(ENZYMES.NdeI.recognition, 'CATATG');
  });

  test('NheI recognition is GCTAGC', () => {
    assert.equal(ENZYMES.NheI.recognition, 'GCTAGC');
  });

  test('SpeI recognition is ACTAGT', () => {
    assert.equal(ENZYMES.SpeI.recognition, 'ACTAGT');
  });

  test('BglII recognition is AGATCT', () => {
    assert.equal(ENZYMES.BglII.recognition, 'AGATCT');
  });

  test('XbaI recognition is TCTAGA', () => {
    assert.equal(ENZYMES.XbaI.recognition, 'TCTAGA');
  });

  test('EcoRI cuts at offset 1 (G^AATTC)', () => {
    assert.equal(ENZYMES.EcoRI.cutTop, 1);
  });

  test('SmaI is blunt cutter', () => {
    assert.equal(ENZYMES.SmaI.overhang, 'blunt');
    assert.equal(ENZYMES.SmaI.cutTop, 3);
    assert.equal(ENZYMES.SmaI.cutBottom, 3);
  });

  test('EcoRV is blunt cutter', () => {
    assert.equal(ENZYMES.EcoRV.overhang, 'blunt');
  });

  test('PstI produces 3\' overhang', () => {
    assert.equal(ENZYMES.PstI.overhang, "3'");
  });

  test('KpnI produces 3\' overhang', () => {
    assert.equal(ENZYMES.KpnI.overhang, "3'");
  });

  test('EcoRI produces 5\' overhang', () => {
    assert.equal(ENZYMES.EcoRI.overhang, "5'");
  });

  test('BamHI overhang sequence is GATC', () => {
    assert.equal(ENZYMES.BamHI.overhangSeq, 'GATC');
  });

  test('EcoRI overhang sequence is AATT', () => {
    assert.equal(ENZYMES.EcoRI.overhangSeq, 'AATT');
  });

  test('all enzymes have required fields', () => {
    for (const name of ENZYME_NAMES) {
      const e = ENZYMES[name];
      assert.ok(e.name, `${name} missing name`);
      assert.ok(e.recognition, `${name} missing recognition`);
      assert.equal(typeof e.cutTop, 'number', `${name} missing cutTop`);
      assert.equal(typeof e.cutBottom, 'number', `${name} missing cutBottom`);
      assert.ok(e.overhang, `${name} missing overhang`);
      assert.ok(e.source, `${name} missing source`);
    }
  });

  test('all recognition sites are valid DNA', () => {
    for (const name of ENZYME_NAMES) {
      assert.ok(/^[ACGT]+$/.test(ENZYMES[name].recognition), `${name} has invalid recognition site`);
    }
  });

  test('all recognition sites are palindromic', () => {
    const rc = (s) => s.split('').reverse().map((b) => ({ A: 'T', T: 'A', G: 'C', C: 'G' })[b]).join('');
    for (const name of ENZYME_NAMES) {
      const site = ENZYMES[name].recognition;
      assert.equal(rc(site), site, `${name} site ${site} is not palindromic`);
    }
  });
});

// ---------------------------------------------------------------------------
// Cut Site Finding Tests
// ---------------------------------------------------------------------------

describe('Cut site finding', () => {
  test('finds single EcoRI site', () => {
    const seq = 'AAAAGAATTCAAAA';
    const sites = findCutSites(seq, 'EcoRI');
    assert.equal(sites.length, 1);
    assert.equal(sites[0].position, 4);
  });

  test('finds multiple EcoRI sites', () => {
    const seq = 'GAATTCAAAAGAATTC';
    const sites = findCutSites(seq, 'EcoRI');
    assert.equal(sites.length, 2);
    assert.equal(sites[0].position, 0);
    assert.equal(sites[1].position, 10);
  });

  test('finds no sites when absent', () => {
    const sites = findCutSites('AAAAAAAAAA', 'EcoRI');
    assert.equal(sites.length, 0);
  });

  test('finds BamHI site', () => {
    const sites = findCutSites('CCCGGATCCCCC', 'BamHI');
    assert.equal(sites.length, 1);
    assert.equal(sites[0].position, 3);
  });

  test('finds overlapping sites', () => {
    // GAATTC contains GAATTC at position 0 only (6bp site, no overlap possible with itself)
    const sites = findCutSites('GAATTC', 'EcoRI');
    assert.equal(sites.length, 1);
  });

  test('findCutSites is case-insensitive', () => {
    const sites = findCutSites('aaagaattcaaa', 'EcoRI');
    assert.equal(sites.length, 1);
    assert.equal(sites[0].position, 3);
  });

  test('findCutSites handles RNA input', () => {
    const sites = findCutSites('AAAGAAUUCAAA', 'EcoRI');
    assert.equal(sites.length, 1);
  });

  test('unknown enzyme throws', () => {
    assert.throws(() => findCutSites('AAAA', 'FakeEnzyme'));
  });

  test('getCutPosition for EcoRI at position 4', () => {
    // EcoRI cuts at offset 1: G^AATTC, so cut is at position 4+1=5
    const pos = getCutPosition('AAAAGAATTCAAAA', 'EcoRI', 4);
    assert.equal(pos, 5);
  });

  test('getCutPosition for SmaI (blunt, offset 3)', () => {
    const pos = getCutPosition('AAACCCGGGAAA', 'SmaI', 3);
    assert.equal(pos, 6);
  });

  test('getCutPosition for PstI (3\' overhang, cutTop=5)', () => {
    const pos = getCutPosition('AAACTGCAGAAA', 'PstI', 3);
    assert.equal(pos, 8);
  });
});

// ---------------------------------------------------------------------------
// Linear Digest Tests
// ---------------------------------------------------------------------------

describe('Linear digest', () => {
  test('no cuts gives single fragment', () => {
    const fragments = digestLinear('AAAAAAAAAA', ['EcoRI']);
    assert.equal(fragments.length, 1);
    assert.equal(fragments[0], 10);
  });

  test('single cut gives two fragments', () => {
    // EcoRI cuts at position 5 (0-indexed: site at 4, cut at 4+1=5)
    const seq = 'AAAAGAATTCAAAA'; // length 14, cut at 5
    const fragments = digestLinear(seq, ['EcoRI']);
    assert.equal(fragments.length, 2);
    assert.equal(fragments.reduce((a, b) => a + b, 0), 14);
  });

  test('fragment sum equals sequence length', () => {
    const seq = 'AAAAGAATTCAAAAGGATCCAAAA';
    const fragments = digestLinear(seq, ['EcoRI', 'BamHI']);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
  });

  test('fragments sorted descending', () => {
    const seq = 'AAAAGAATTCAAAAGGATCCAAAA';
    const fragments = digestLinear(seq, ['EcoRI', 'BamHI']);
    for (let i = 0; i < fragments.length - 1; i++) {
      assert.ok(fragments[i] >= fragments[i + 1]);
    }
  });

  test('two cuts gives three fragments', () => {
    const seq = 'GAATTCAAAAGAATTC';
    const fragments = digestLinear(seq, ['EcoRI']);
    assert.equal(fragments.length, 3);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
  });

  test('multiple enzymes work together', () => {
    const seq = 'GAATTC' + 'A'.repeat(20) + 'GGATCC' + 'C'.repeat(20) + 'AAGCTT';
    const fragments = digestLinear(seq, ['EcoRI', 'BamHI', 'HindIII']);
    assert.equal(fragments.length, 4);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
  });

  test('empty enzyme list gives single fragment', () => {
    const fragments = digestLinear('ATGCGTACGT', []);
    assert.equal(fragments.length, 1);
    assert.equal(fragments[0], 10);
  });

  test('digest is deterministic', () => {
    const seq = 'GAATTCAAAAGGATCCAAAAGAATTC';
    const a = digestLinear(seq, ['EcoRI', 'BamHI']);
    const b = digestLinear(seq, ['EcoRI', 'BamHI']);
    assert.deepEqual(a, b);
  });
});

// ---------------------------------------------------------------------------
// Circular Digest Tests
// ---------------------------------------------------------------------------

describe('Circular digest', () => {
  test('no cuts gives single fragment (uncut plasmid)', () => {
    const fragments = digestCircular('AAAAAAAAAA', ['EcoRI']);
    assert.equal(fragments.length, 1);
    assert.equal(fragments[0], 10);
  });

  test('single cut linearizes plasmid', () => {
    const seq = 'AAAAGAATTCAAAA';
    const fragments = digestCircular(seq, ['EcoRI']);
    assert.equal(fragments.length, 1);
    assert.equal(fragments[0], seq.length);
  });

  test('two cuts gives two fragments', () => {
    const seq = 'GAATTC' + 'A'.repeat(20) + 'GAATTC' + 'C'.repeat(20);
    const fragments = digestCircular(seq, ['EcoRI']);
    assert.equal(fragments.length, 2);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
  });

  test('three cuts gives three fragments', () => {
    const seq = 'GAATTC' + 'A'.repeat(10) + 'GAATTC' + 'C'.repeat(10) + 'GAATTC' + 'G'.repeat(10);
    const fragments = digestCircular(seq, ['EcoRI']);
    assert.equal(fragments.length, 3);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
  });

  test('circular fragment sum equals sequence length', () => {
    const seq = 'GAATTC' + 'A'.repeat(30) + 'GGATCC' + 'C'.repeat(30) + 'AAGCTT' + 'G'.repeat(30);
    const fragments = digestCircular(seq, ['EcoRI', 'BamHI', 'HindIII']);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
  });

  test('fragments sorted descending', () => {
    const seq = 'GAATTC' + 'A'.repeat(30) + 'GGATCC' + 'C'.repeat(30);
    const fragments = digestCircular(seq, ['EcoRI', 'BamHI']);
    for (let i = 0; i < fragments.length - 1; i++) {
      assert.ok(fragments[i] >= fragments[i + 1]);
    }
  });

  test('circular digest is deterministic', () => {
    const seq = 'GAATTCAAAAGGATCCAAAAGAATTC';
    const a = digestCircular(seq, ['EcoRI', 'BamHI']);
    const b = digestCircular(seq, ['EcoRI', 'BamHI']);
    assert.deepEqual(a, b);
  });

  test('circular findCutSites detects origin-spanning recognition site', () => {
    // GAATTC spans origin: 'GA' at end (pos 24-25), 'ATTC' at start (pos 0-3)
    const seq = 'ATTC' + 'A'.repeat(20) + 'GA';
    assert.equal(findCutSites(seq, 'EcoRI', false).length, 0);
    const circularSites = findCutSites(seq, 'EcoRI', true);
    assert.equal(circularSites.length, 1);
    assert.equal(circularSites[0].position, 24);
    assert.equal(getCutPosition(seq, 'EcoRI', 24, true), 25);
  });

  test('circular getCutPosition wraps around origin modulo length', () => {
    // PstI (CTGCAG, cutTop=5) spans origin: 'CT' at pos 24-25, 'GCAG' at pos 0-3 -> cut at (24+5)%26 = 3
    const seq = 'GCAG' + 'A'.repeat(20) + 'CT';
    const sites = findCutSites(seq, 'PstI', true);
    assert.equal(sites.length, 1);
    assert.equal(sites[0].position, 24);
    assert.equal(getCutPosition(seq, 'PstI', 24, true), 3);
  });

  test('circular digest includes origin-spanning site and sums to sequence length', () => {
    // Origin-spanning EcoRI (cut at 25) + internal BamHI at pos 10 (cut at 11)
    const seq = 'ATTC' + 'A'.repeat(6) + 'GGATCC' + 'C'.repeat(8) + 'GA';
    const fragments = digestCircular(seq, ['EcoRI', 'BamHI']);
    assert.equal(fragments.length, 2);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
    assert.ok(fragments.every((f) => f > 0));
  });

  test('circular digest deduplicates coincident cut positions (never emits 0-bp fragments)', () => {
    const seq = 'GAATTC' + 'A'.repeat(20) + 'GGATCC' + 'C'.repeat(20);
    const fragments = digestCircular(seq, ['EcoRI', 'EcoRI', 'BamHI', 'BamHI']);
    assert.equal(fragments.length, 2);
    assert.ok(fragments.every((f) => f > 0), `unexpected 0-bp fragment in ${fragments}`);
    assert.equal(fragments.reduce((a, b) => a + b, 0), seq.length);
  });
});

// ---------------------------------------------------------------------------
// Full Digest Result Tests
// ---------------------------------------------------------------------------

describe('Digest result object', () => {
  const seq = 'GAATTC' + 'A'.repeat(20) + 'GGATCC' + 'C'.repeat(20);

  test('digest returns correct structure', () => {
    const result = digest(seq, ['EcoRI', 'BamHI'], false);
    assert.ok(result.sequence);
    assert.ok(result.length === seq.length);
    assert.ok(Array.isArray(result.fragments));
    assert.ok(Array.isArray(result.cutSites));
    assert.equal(typeof result.circular, 'boolean');
    assert.equal(typeof result.fragmentCount, 'number');
    assert.equal(typeof result.totalBP, 'number');
    assert.equal(typeof result.uncut, 'boolean');
  });

  test('totalBP equals sum of fragments', () => {
    const result = digest(seq, ['EcoRI', 'BamHI'], false);
    assert.equal(result.totalBP, result.fragments.reduce((a, b) => a + b, 0));
  });

  test('totalBP equals sequence length for linear', () => {
    const result = digest(seq, ['EcoRI', 'BamHI'], false);
    assert.equal(result.totalBP, seq.length);
  });

  test('totalBP equals sequence length for circular', () => {
    const result = digest(seq, ['EcoRI', 'BamHI'], true);
    assert.equal(result.totalBP, seq.length);
  });

  test('uncut is true when no sites', () => {
    const result = digest('AAAAAAAAAA', ['EcoRI'], false);
    assert.ok(result.uncut);
  });

  test('uncut is false when sites found', () => {
    const result = digest(seq, ['EcoRI'], false);
    assert.ok(!result.uncut);
  });

  test('cutSites have correct fields', () => {
    const result = digest(seq, ['EcoRI'], false);
    assert.ok(result.cutSites.length > 0);
    const site = result.cutSites[0];
    assert.ok(site.enzyme);
    assert.equal(typeof site.position, 'number');
    assert.equal(typeof site.cutPosition, 'number');
    assert.ok(site.strand);
  });

  test('fragmentCount matches fragments array length', () => {
    const result = digest(seq, ['EcoRI', 'BamHI'], false);
    assert.equal(result.fragmentCount, result.fragments.length);
  });
});

// ---------------------------------------------------------------------------
// Virtual Gel Tests
// ---------------------------------------------------------------------------

describe('Virtual gel electrophoresis', () => {
  test('smaller fragments migrate further', () => {
    const bands = virtualGel([100, 5000]);
    const small = bands.find((b) => b.size === 100);
    const large = bands.find((b) => b.size === 5000);
    assert.ok(small.migration > large.migration);
  });

  test('bands sorted by migration (top to bottom)', () => {
    const bands = virtualGel([5000, 100, 1000]);
    for (let i = 0; i < bands.length - 1; i++) {
      assert.ok(bands[i].migration <= bands[i + 1].migration);
    }
  });

  test('migration values are 0-100', () => {
    const bands = virtualGel([100, 500, 1000, 5000, 10000]);
    for (const band of bands) {
      assert.ok(band.migration >= 0);
      assert.ok(band.migration <= 100);
    }
  });

  test('empty fragments returns empty array', () => {
    assert.deepEqual(virtualGel([]), []);
  });

  test('single fragment returns single band', () => {
    const bands = virtualGel([1500]);
    assert.equal(bands.length, 1);
    assert.equal(bands[0].size, 1500);
  });

  test('intensity increases with fragment size', () => {
    const bands = virtualGel([200, 2000]);
    const small = bands.find((b) => b.size === 200);
    const large = bands.find((b) => b.size === 2000);
    assert.ok(large.intensity >= small.intensity);
  });

  test('log-linear relationship: equal ratios = equal distances', () => {
    // 100->1000 and 1000->10000 are both 10x, so migration difference should be equal
    const bands = virtualGel([100, 1000, 10000], { minBP: 100, maxBP: 10000 });
    const b100 = bands.find((b) => b.size === 100);
    const b1000 = bands.find((b) => b.size === 1000);
    const b10000 = bands.find((b) => b.size === 10000);
    const diff1 = b1000.migration - b100.migration;
    const diff2 = b10000.migration - b1000.migration;
    assert.ok(Math.abs(diff1 - diff2) < 0.1);
  });

  test('virtualGel is deterministic', () => {
    const a = virtualGel([500, 1000, 2000]);
    const b = virtualGel([500, 1000, 2000]);
    assert.deepEqual(a, b);
  });

  test('multi-lane gel returns ladder and lanes', () => {
    const result = virtualGelMultiLane([
      { name: 'Sample A', fragments: [500, 2000] },
      { name: 'Sample B', fragments: [1000] },
    ]);
    assert.ok(result.ladder);
    assert.equal(result.lanes.length, 2);
    assert.equal(result.lanes[0].name, 'Sample A');
    assert.equal(result.lanes[1].name, 'Sample B');
  });

  test('multi-lane ladder has bands', () => {
    const result = virtualGelMultiLane([{ name: 'S', fragments: [1000] }]);
    assert.ok(result.ladder.length > 0);
  });
});

// ---------------------------------------------------------------------------
// Restriction Map Tests
// ---------------------------------------------------------------------------

describe('Restriction map', () => {
  test('map positions are within 0-mapWidth', () => {
    const seq = 'GAATTC' + 'A'.repeat(94);
    const map = restrictionMap(seq, ['EcoRI'], false, 1000);
    for (const site of map.sites) {
      assert.ok(site.mapPosition >= 0);
      assert.ok(site.mapPosition <= 1000);
    }
  });

  test('map includes enzyme name and recognition', () => {
    const seq = 'GAATTC' + 'A'.repeat(94);
    const map = restrictionMap(seq, ['EcoRI'], false, 1000);
    assert.equal(map.sites[0].enzyme, 'EcoRI');
    assert.equal(map.sites[0].recognition, 'GAATTC');
  });

  test('map length matches sequence length', () => {
    const seq = 'A'.repeat(500);
    const map = restrictionMap(seq, ['EcoRI'], false, 1000);
    assert.equal(map.length, 500);
  });

  test('map circular flag is preserved', () => {
    const map = restrictionMap('AAAA', ['EcoRI'], true, 1000);
    assert.ok(map.circular);
  });

  test('sites sorted by map position', () => {
    const seq = 'GAATTC' + 'A'.repeat(20) + 'GGATCC' + 'C'.repeat(20) + 'AAGCTT';
    const map = restrictionMap(seq, ['EcoRI', 'BamHI', 'HindIII'], false, 1000);
    for (let i = 0; i < map.sites.length - 1; i++) {
      assert.ok(map.sites[i].mapPosition <= map.sites[i + 1].mapPosition);
    }
  });

  test('empty sequence gives empty sites', () => {
    const map = restrictionMap('', ['EcoRI'], false, 1000);
    assert.equal(map.sites.length, 0);
  });

  test('restrictionMap includes cutPosition for every site', () => {
    const seq = 'GAATTC' + 'A'.repeat(20) + 'GGATCC' + 'C'.repeat(20);
    const map = restrictionMap(seq, ['EcoRI', 'BamHI'], true, 1000);
    assert.equal(map.sites.length, 2);
    assert.equal(map.sites[0].enzyme, 'EcoRI');
    assert.equal(map.sites[0].cutPosition, 1);
    assert.equal(map.sites[1].enzyme, 'BamHI');
    assert.equal(map.sites[1].cutPosition, 27);
  });
});
