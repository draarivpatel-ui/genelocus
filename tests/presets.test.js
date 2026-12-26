/**
 * GeneLocus Test Suite - Presets and Export
 * Deterministic tests for presets.js and export.js
 */

import { test, describe } from 'node:test';
import assert from 'node:assert/strict';
import { PRESETS, PRESET_LIST, getPreset, getGuidedDemo } from '../src/engine/presets.js';
import {
  exportFASTA, exportMultiFASTA,
  exportCodonUsageCSV, exportORFCSV, exportDigestCSV,
  exportVariantsCSV, exportHWECSV,
  exportJSON, generateLabReport,
} from '../src/engine/export.js';
import { codonUsage, relativeSynonymousCodonUsage, findORFs, sequenceSummary, translate } from '../src/engine/sequence.js';
import { digest } from '../src/engine/restriction.js';
import { compareSequences } from '../src/engine/variants.js';
import { hardyWeinbergAnalysis } from '../src/engine/genetics.js';

// ---------------------------------------------------------------------------
// Preset Tests
// ---------------------------------------------------------------------------

describe('Presets', () => {
  test('has at least 4 presets in PRESET_LIST', () => {
    assert.ok(PRESET_LIST.length >= 4);
  });

  test('exactly 5 guided demo presets covering all 4 tabs', () => {
    assert.equal(PRESET_LIST.length, 5);
    const tabs = new Set(PRESET_LIST.map((p) => p.tab));
    assert.ok(tabs.has('sequence'));
    assert.ok(tabs.has('restriction'));
    assert.ok(tabs.has('variants'));
    assert.ok(tabs.has('genetics'));
  });

  test('all presets have required fields', () => {
    for (const p of PRESET_LIST) {
      assert.ok(p.id, 'missing id');
      assert.ok(p.name, 'missing name');
      assert.ok(p.tab, 'missing tab');
      assert.ok(p.description, 'missing description');
    }
  });

  test('getPreset returns correct preset', () => {
    const p = getPreset('hbb_sickle');
    assert.ok(p);
    assert.equal(p.id, 'hbb-sickle');
  });

  test('getPreset returns null for unknown id', () => {
    assert.equal(getPreset('nonexistent'), null);
  });

  test('getGuidedDemo returns PRESET_LIST', () => {
    const demo = getGuidedDemo();
    assert.equal(demo.length, 5);
  });

  test('HBB reference description reconciles codon 7 CDS and Glu6 mature numbering', () => {
    const ref = getPreset('hbb_reference');
    assert.ok(ref.description.includes('codon 7 of the CDS'));
    assert.ok(ref.description.includes('Glu6 in mature beta-globin'));
  });

  // HBB Sickle Cell
  test('HBB sickle preset has valid DNA sequence', () => {
    const p = getPreset('hbb_sickle');
    assert.ok(/^[ACGT]+$/.test(p.sequence));
  });

  test('HBB sickle sequence starts with ATG', () => {
    const p = getPreset('hbb_sickle');
    assert.ok(p.sequence.startsWith('ATG'));
  });

  test('HBB sickle has reference sequence', () => {
    const p = getPreset('hbb_sickle');
    assert.ok(p.reference);
    assert.ok(/^[ACGT]+$/.test(p.reference));
  });

  test('HBB sickle and reference differ at position 19', () => {
    const p = getPreset('hbb_sickle');
    assert.notEqual(p.sequence[19], p.reference[19]);
    assert.equal(p.reference[19], 'A');
    assert.equal(p.sequence[19], 'T');
  });

  test('HBB reference and sickle have same length', () => {
    const p = getPreset('hbb_sickle');
    assert.equal(p.sequence.length, p.reference.length);
  });

  test('HBB variant comparison detects missense Glu6Val', () => {
    const p = getPreset('hbb_sickle');
    const r = compareSequences(p.reference, p.sequence);
    assert.ok(r.hasVariant);
    const v = r.variants[0];
    assert.equal(v.type, 'missense');
    assert.equal(v.refAA, 'E');
    assert.equal(v.altAA, 'V');
  });

  // GFP Plasmid
  test('GFP plasmid has valid DNA sequence', () => {
    const p = getPreset('gfp_plasmid');
    assert.ok(/^[ACGT]+$/.test(p.sequence));
  });

  test('GFP plasmid starts with EcoRI site', () => {
    const p = getPreset('gfp_plasmid');
    assert.ok(p.sequence.startsWith('GAATTC'));
  });

  test('GFP plasmid contains BamHI site flanking EGFP insert with synthetic vector backbone', () => {
    const p = getPreset('gfp_plasmid');
    assert.equal(p.sequence.indexOf('GGATCC'), 726);
    assert.equal(p.sequence.length, 3432);
    assert.ok(p.notes.includes('239 aa (EGFP'));
  });

  test('GFP plasmid is marked circular', () => {
    const p = getPreset('gfp_plasmid');
    assert.ok(p.circular);
  });

  test('GFP plasmid lists EcoRI and BamHI enzymes', () => {
    const p = getPreset('gfp_plasmid');
    assert.ok(p.enzymes.includes('EcoRI'));
    assert.ok(p.enzymes.includes('BamHI'));
  });

  test('GFP plasmid circular EcoRI+BamHI digest yields 2706 bp vector + 726 bp insert', () => {
    const p = getPreset('gfp_plasmid');
    const result = digest(p.sequence, p.enzymes, true);
    assert.equal(result.totalBP, p.sequence.length);
    assert.deepEqual(result.fragments, [2706, 726]);
  });

  test('GFP plasmid has ATG start codon after EcoRI', () => {
    const p = getPreset('gfp_plasmid');
    // GAATTC ATG ...
    assert.equal(p.sequence.slice(6, 9), 'ATG');
  });

  // BRCA1 Frameshift
  test('BRCA1 frameshift has valid DNA sequence', () => {
    const p = getPreset('brca1_frameshift');
    assert.ok(/^[ACGT]+$/.test(p.sequence));
  });

  test('BRCA1 frameshift has reference', () => {
    const p = getPreset('brca1_frameshift');
    assert.ok(p.reference);
  });

  test('BRCA1 frameshift is 1bp shorter than reference', () => {
    const p = getPreset('brca1_frameshift');
    assert.equal(p.sequence.length, p.reference.length - 1);
  });

  test('BRCA1 comparison detects frameshift', () => {
    const p = getPreset('brca1_frameshift');
    const r = compareSequences(p.reference, p.sequence);
    assert.ok(r.hasVariant);
    assert.equal(r.variants[0].type, 'frameshift');
  });

  test('BRCA1 label does not claim "exon 11" (regression: was mislabeled)', () => {
    const p = getPreset('brca1_frameshift');
    assert.ok(!p.name.toLowerCase().includes('exon 11'), 'name should not say "exon 11"');
    assert.ok(!p.description.toLowerCase().includes('exon 11'), 'description should not say "exon 11"');
    assert.ok(p.name.toLowerCase().includes('illustrative') || p.description.toLowerCase().includes('illustrative'));
  });

  test('BRCA1 reference label is accurate', () => {
    const ref = PRESETS['brca1_reference'];
    assert.ok(!ref.name.toLowerCase().includes('exon 11'));
    assert.ok(ref.name.toLowerCase().includes('illustrative') || ref.description.toLowerCase().includes('illustrative'));
  });

  test('BRCA1 reference is clean NM_007294 CDS divisible by 3 with zero internal stops', () => {
    const ref = PRESETS['brca1_reference'];
    assert.equal(ref.sequence.length % 3, 0);
    assert.equal(ref.sequence.length, 480);
    const prot = translate(ref.sequence, 0, false);
    assert.ok(!prot.includes('*'), 'BRCA1 reference should have zero internal stop codons');
    assert.equal(prot.length, 160);
  });

  // Lactase HWE
  test('Lactase preset has verified GRCh38 MCM6 intron 13 sequence centered on rs4988235', () => {
    const p = getPreset('lactase_hwe');
    assert.ok(/^[ACGT]+$/.test(p.sequence));
    assert.equal(p.sequence.length, 201);
    assert.equal(p.sequence[100], 'C');
    assert.ok(p.sequence.includes('GATAATGTAGCCCCTGGCCTC'));
  });

  test('Lactase preset has HWE example data', () => {
    const p = getPreset('lactase_hwe');
    assert.ok(p.hweExample);
    assert.ok(p.hweExample.observed);
    assert.equal(typeof p.hweExample.observed.CC, 'number');
    assert.equal(typeof p.hweExample.observed.CT, 'number');
    assert.equal(typeof p.hweExample.observed.TT, 'number');
  });

  test('Lactase HWE example sums to 1000', () => {
    const p = getPreset('lactase_hwe');
    const o = p.hweExample.observed;
    assert.equal(o.CC + o.CT + o.TT, 1000);
  });

  test('Lactase HWE analysis runs correctly', () => {
    const p = getPreset('lactase_hwe');
    const o = p.hweExample.observed;
    const r = hardyWeinbergAnalysis(o.CC, o.CT, o.TT);
    assert.ok(r.estimatedP > 0);
    assert.ok(r.estimatedQ > 0);
    assert.ok(Math.abs(r.estimatedP + r.estimatedQ - 1) < 0.0001);
  });

  test('all preset sequences are deterministic (same every load)', () => {
    const ids = ['hbb_sickle', 'gfp_plasmid', 'brca1_frameshift', 'lactase_hwe'];
    for (const id of ids) {
      const a = getPreset(id);
      const b = getPreset(id);
      assert.equal(a.sequence, b.sequence);
    }
  });
});

// ---------------------------------------------------------------------------
// Export Tests
// ---------------------------------------------------------------------------

describe('FASTA export', () => {
  test('exportFASTA produces valid FASTA', () => {
    const fasta = exportFASTA('test-seq', 'ATGCGTACGT');
    assert.ok(fasta.startsWith('>test-seq'));
    assert.ok(fasta.includes('ATGCGTACGT'));
  });

  test('exportFASTA ends with newline', () => {
    const fasta = exportFASTA('test', 'ATGC');
    assert.ok(fasta.endsWith('\n'));
  });

  test('exportMultiFASTA handles multiple records', () => {
    const fasta = exportMultiFASTA([
      { header: 'seq1', sequence: 'ATGC' },
      { header: 'seq2', sequence: 'GTAC' },
    ]);
    assert.ok(fasta.includes('>seq1'));
    assert.ok(fasta.includes('>seq2'));
  });
});

describe('CSV export', () => {
  test('exportCodonUsageCSV has header row', () => {
    const usage = codonUsage('ATGAAATAG');
    const csv = exportCodonUsageCSV(usage);
    const lines = csv.trim().split('\n');
    assert.ok(lines[0].includes('Codon'));
    assert.ok(lines[0].includes('Amino Acid'));
  });

  test('exportCodonUsageCSV has correct number of rows', () => {
    const usage = codonUsage('ATGAAATAG');
    const csv = exportCodonUsageCSV(usage);
    const lines = csv.trim().split('\n');
    // header + 3 codons
    assert.equal(lines.length, 4);
  });

  // P1-6 regression: RSCU column included when rscu argument is provided
  test('exportCodonUsageCSV includes RSCU column when rscu provided', () => {
    const usage = codonUsage('ATGAAATAG');
    const rscu = relativeSynonymousCodonUsage('ATGAAATAG');
    const csv = exportCodonUsageCSV(usage, rscu);
    const lines = csv.trim().split('\n');
    assert.ok(lines[0].includes('RSCU'), 'header should include RSCU');
  });

  test('exportCodonUsageCSV outputs - for stop codons in RSCU column', () => {
    const usage = codonUsage('ATGAAATAG');
    const rscu = relativeSynonymousCodonUsage('ATGAAATAG');
    const csv = exportCodonUsageCSV(usage, rscu);
    const lines = csv.trim().split('\n');
    // Find the TAG row (stop codon)
    const tagRow = lines.find((l) => l.startsWith('TAG,'));
    assert.ok(tagRow, 'TAG row should exist');
    assert.ok(tagRow.endsWith(',-'), 'stop codon RSCU should be -');
  });

  test('exportCodonUsageCSV without rscu argument omits RSCU column', () => {
    const usage = codonUsage('ATGAAATAG');
    const csv = exportCodonUsageCSV(usage);
    const lines = csv.trim().split('\n');
    assert.ok(!lines[0].includes('RSCU'), 'header should not include RSCU when not provided');
  });

  test('exportORFCSV has header row', () => {
    const orfs = findORFs('ATG' + 'AAA'.repeat(30) + 'TAA', 10);
    const csv = exportORFCSV(orfs);
    const lines = csv.trim().split('\n');
    assert.ok(lines[0].includes('Strand'));
    assert.ok(lines[0].includes('Frame'));
  });

  test('exportDigestCSV has fragment data and populated recognition sites', () => {
    const result = digest('GAATTC' + 'A'.repeat(20) + 'GGATCC', ['EcoRI', 'BamHI'], false);
    const csv = exportDigestCSV(result);
    assert.ok(csv.includes('Fragment'));
    assert.ok(csv.includes('Length'));
    assert.ok(csv.includes('GAATTC'));
    assert.ok(csv.includes('GGATCC'));
  });

  test('exportVariantsCSV has header row', () => {
    const r = compareSequences('ATGGAGTAG', 'ATGGTGTAG');
    const csv = exportVariantsCSV(r);
    const lines = csv.trim().split('\n');
    assert.ok(lines[0].includes('Type'));
  });

  // P1-7 regression: variant CSV includes HGVS and CDS Position columns, 4-tier category
  test('exportVariantsCSV includes HGVS and CDS Position columns', () => {
    const r = compareSequences('ATGGAGTAG', 'ATGGTGTAG');
    const csv = exportVariantsCSV(r);
    const lines = csv.trim().split('\n');
    assert.ok(lines[0].includes('HGVS'), 'header should include HGVS');
    assert.ok(lines[0].includes('CDS Position'), 'header should include CDS Position');
  });

  test('exportVariantsCSV uses 4-tier granthamCategory for missense', () => {
    // Sickle cell: Glu->Val, Grantham 121 -> moderately_radical
    const ref = 'ATGGTGCATCTGACTCCTGAGGAGAAG';
    const alt = 'ATGGTGCATCTGACTCCTGTGGAGAAG';
    const r = compareSequences(ref, alt);
    const csv = exportVariantsCSV(r);
    const lines = csv.trim().split('\n');
    const dataRow = lines[1];
    assert.ok(dataRow.includes('moderately_radical'), `expected moderately_radical, got: ${dataRow}`);
  });

  test('exportVariantsCSV includes HGVS notation in data rows', () => {
    const ref = 'ATGGTGCATCTGACTCCTGAGGAGAAG';
    const alt = 'ATGGTGCATCTGACTCCTGTGGAGAAG';
    const r = compareSequences(ref, alt);
    const csv = exportVariantsCSV(r);
    assert.ok(csv.includes('c.20A>T'), 'CSV should include HGVS c.20A>T');
  });

  test('exportHWECSV has HWE data', () => {
    const r = hardyWeinbergAnalysis(490, 420, 90);
    const csv = exportHWECSV(r);
    assert.ok(csv.includes('p'));
    assert.ok(csv.includes('q'));
  });

  test('CSV escapes commas in values', () => {
    const usage = { 'ATG': { count: 1, frequency: 1.0, aa: 'M', aaName: 'Methionine, start' } };
    const csv = exportCodonUsageCSV(usage);
    assert.ok(csv.includes('"Methionine, start"'));
  });
});

describe('JSON export', () => {
  test('exportJSON produces valid JSON', () => {
    const json = exportJSON({ test: 'data' });
    const parsed = JSON.parse(json);
    assert.equal(parsed.tool, 'GeneLocus');
    assert.equal(parsed.data.test, 'data');
  });

  test('exportJSON includes version', () => {
    const json = exportJSON({});
    const parsed = JSON.parse(json);
    assert.equal(parsed.version, '1.0.0');
  });

  test('exportJSON includes exportDate', () => {
    const json = exportJSON({});
    const parsed = JSON.parse(json);
    assert.ok(parsed.exportDate);
  });
});

describe('Lab report generation', () => {
  test('generates valid HTML', () => {
    const html = generateLabReport({ title: 'Test Report' });
    assert.ok(html.includes('<!DOCTYPE html>'));
    assert.ok(html.includes('<html'));
    assert.ok(html.includes('</html>'));
  });

  test('includes title', () => {
    const html = generateLabReport({ title: 'My Lab Report' });
    assert.ok(html.includes('My Lab Report'));
  });

  test('includes sequence analysis section', () => {
    const summary = sequenceSummary('ATGCGTACGT');
    const html = generateLabReport({
      title: 'Test',
      sequenceAnalysis: { ...summary, sequence: 'ATGCGTACGT' },
    });
    assert.ok(html.includes('Sequence Analysis'));
    assert.ok(html.includes('GC Content'));
  });

  test('includes ORF section', () => {
    const orfs = findORFs('ATG' + 'AAA'.repeat(30) + 'TAA', 10);
    const html = generateLabReport({
      title: 'Test',
      orfResults: orfs,
    });
    assert.ok(html.includes('Open Reading Frames'));
  });

  test('includes restriction digest section', () => {
    const result = digest('GAATTC' + 'A'.repeat(20) + 'GGATCC', ['EcoRI', 'BamHI'], false);
    const html = generateLabReport({
      title: 'Test',
      restrictionResults: result,
    });
    assert.ok(html.includes('Restriction Digest'));
    assert.ok(html.includes('EcoRI'));
  });

  test('includes variant section', () => {
    const r = compareSequences('ATGGAGTAG', 'ATGGTGTAG');
    const html = generateLabReport({
      title: 'Test',
      variantResults: r,
    });
    assert.ok(html.includes('Variant Effect'));
  });

  test('includes genetics section', () => {
    const r = hardyWeinbergAnalysis(490, 420, 90);
    const html = generateLabReport({
      title: 'Test',
      geneticsResults: r,
    });
    assert.ok(html.includes('Hardy-Weinberg'));
  });

  test('escapes HTML in user content', () => {
    const html = generateLabReport({
      title: '<script>alert("xss")</script>',
    });
    assert.ok(!html.includes('<script>alert'));
    assert.ok(html.includes('&lt;script&gt;'));
  });

  test('includes AI disclosure footer', () => {
    const html = generateLabReport({ title: 'Test' });
    assert.ok(html.includes('GeneLocus'));
  });

  // P0-1 regression: lab report renders N/A for null Tm
  test('lab report renders N/A for null Tm (ambiguous bases)', () => {
    const summary = sequenceSummary('ACGTNNNN');
    const html = generateLabReport({
      title: 'Test',
      sequenceAnalysis: { ...summary, sequence: 'ACGTNNNN' },
    });
    assert.ok(html.includes('N/A'), 'lab report should render N/A for null Tm');
    assert.ok(!html.includes('-299'), 'should not show below-absolute-zero Tm');
  });

  // P1-10 regression: lab report includes ambiguous bases row
  test('lab report includes Ambiguous (N/other) row when counts.other > 0', () => {
    const summary = sequenceSummary('ACGTNNNN');
    const html = generateLabReport({
      title: 'Test',
      sequenceAnalysis: { ...summary, sequence: 'ACGTNNNN' },
    });
    assert.ok(html.includes('Ambiguous'), 'lab report should include Ambiguous row');
  });

  test('lab report omits Ambiguous row when counts.other === 0', () => {
    const summary = sequenceSummary('ATGCGTACGT');
    const html = generateLabReport({
      title: 'Test',
      sequenceAnalysis: { ...summary, sequence: 'ATGCGTACGT' },
    });
    assert.ok(!html.includes('Ambiguous (N/other)'), 'should not include Ambiguous row for clean sequence');
  });

  // P1-10 regression: lab report footer includes concise AI disclosure
  test('lab report footer includes AI disclosure line', () => {
    const html = generateLabReport({ title: 'Test' });
    assert.ok(html.includes('AI-assisted development'), 'footer should mention AI-assisted development');
  });

  test('includes print styles', () => {
    const html = generateLabReport({ title: 'Test' });
    assert.ok(html.includes('@media print'));
  });

  test('report is deterministic (except date)', () => {
    const a = generateLabReport({ title: 'Test', date: '2026-01-01' });
    const b = generateLabReport({ title: 'Test', date: '2026-01-01' });
    assert.equal(a, b);
  });
});

// ---------------------------------------------------------------------------
// No random number generation anywhere in engine
// ---------------------------------------------------------------------------

describe('Determinism constraints', () => {
  const forbidden = 'Math.' + 'random';

  test('engine files contain no forbidden random calls', async () => {
    const { readFileSync } = await import('node:fs');
    const { join, dirname } = await import('node:path');
    const { fileURLToPath } = await import('node:url');
    const __dirname = dirname(fileURLToPath(import.meta.url));
    const engineDir = join(__dirname, '..', 'src', 'engine');
    const files = ['sequence.js', 'restriction.js', 'variants.js', 'genetics.js', 'presets.js', 'export.js'];
    for (const f of files) {
      const content = readFileSync(join(engineDir, f), 'utf-8');
      assert.ok(!content.includes(forbidden), `${f} contains ${forbidden}!`);
    }
  });

  test('test files contain no forbidden random calls', async () => {
    const { readFileSync } = await import('node:fs');
    const { join, dirname } = await import('node:path');
    const { fileURLToPath } = await import('node:url');
    const __dirname = dirname(fileURLToPath(import.meta.url));
    const files = ['sequence.test.js', 'restriction.test.js', 'variants.test.js', 'genetics.test.js', 'presets.test.js'];
    for (const f of files) {
      const content = readFileSync(join(__dirname, f), 'utf-8');
      assert.ok(!content.includes(forbidden), `${f} contains ${forbidden}!`);
    }
  });
});
