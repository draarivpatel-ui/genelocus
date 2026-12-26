/**
 * GeneLocus Test Suite - Sequence Engine
 * Deterministic tests for sequence.js
 */

import { test, describe } from 'node:test';
import assert from 'node:assert/strict';
import {
  CODON_TABLE, STOP_CODONS, START_CODON, AMINO_ACID_NAMES,
  isValidDNA, isValidRNA, normalizeDNA, normalizeRNA,
  complement, reverseComplement, transcribe,
  parseFASTA, toFASTA,
  gcContent, gcPercent, gcSlidingWindow,
  meltingTemperature,
  translate, translateSixFrames,
  findORFs, proteinMolecularWeight,
  codonUsage, relativeSynonymousCodonUsage,
  sequenceSummary,
} from '../src/engine/sequence.js';

// ---------------------------------------------------------------------------
// Codon Table Tests (64 codons)
// ---------------------------------------------------------------------------

describe('CODON_TABLE - all 64 codons', () => {
  const expected = {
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

  for (const [codon, aa] of Object.entries(expected)) {
    test(`codon ${codon} -> ${aa}`, () => {
      assert.equal(CODON_TABLE[codon], aa);
    });
  }

  test('table has exactly 64 entries', () => {
    assert.equal(Object.keys(CODON_TABLE).length, 64);
  });

  test('exactly 3 stop codons', () => {
    const stops = Object.values(CODON_TABLE).filter((aa) => aa === '*');
    assert.equal(stops.length, 3);
  });

  test('STOP_CODONS set has TAA, TAG, TGA', () => {
    assert.equal(STOP_CODONS.size, 3);
    assert.ok(STOP_CODONS.has('TAA'));
    assert.ok(STOP_CODONS.has('TAG'));
    assert.ok(STOP_CODONS.has('TGA'));
  });

  test('START_CODON is ATG', () => {
    assert.equal(START_CODON, 'ATG');
  });

  test('ATG codes for M (Methionine)', () => {
    assert.equal(CODON_TABLE['ATG'], 'M');
  });

  test('TGG codes for W (Tryptophan) - single codon AA', () => {
    assert.equal(CODON_TABLE['TGG'], 'W');
  });

  test('all 20 standard amino acids are present', () => {
    const aas = new Set(Object.values(CODON_TABLE).filter((aa) => aa !== '*'));
    assert.equal(aas.size, 20);
  });
});

// ---------------------------------------------------------------------------
// Validation Tests
// ---------------------------------------------------------------------------

describe('Sequence validation', () => {
  test('isValidDNA accepts ACGT', () => {
    assert.ok(isValidDNA('ACGTACGT'));
  });

  test('isValidDNA accepts lowercase', () => {
    assert.ok(isValidDNA('acgtacgt'));
  });

  test('isValidDNA accepts empty string', () => {
    assert.ok(isValidDNA(''));
  });

  test('isValidDNA rejects invalid bases', () => {
    assert.ok(!isValidDNA('ACGTX'));
  });

  test('isValidDNA rejects RNA base U', () => {
    assert.ok(!isValidDNA('ACGU'));
  });

  test('isValidRNA accepts ACGU', () => {
    assert.ok(isValidRNA('ACGUACGU'));
  });

  test('isValidRNA rejects T', () => {
    assert.ok(!isValidRNA('ACGT'));
  });

  test('normalizeDNA converts to uppercase', () => {
    assert.equal(normalizeDNA('acgt'), 'ACGT');
  });

  test('normalizeDNA replaces U with T', () => {
    assert.equal(normalizeDNA('ACGU'), 'ACGT');
  });

  test('normalizeDNA strips whitespace', () => {
    assert.equal(normalizeDNA('AC GT\nAC GT'), 'ACGTACGT');
  });

  test('normalizeRNA converts to uppercase', () => {
    assert.equal(normalizeRNA('acgu'), 'ACGU');
  });

  test('normalizeRNA replaces T with U', () => {
    assert.equal(normalizeRNA('ACGT'), 'ACGU');
  });
});

// ---------------------------------------------------------------------------
// Complement & Reverse Complement Tests
// ---------------------------------------------------------------------------

describe('Complement and reverse complement', () => {
  test('complement of A is T', () => {
    assert.equal(complement('A'), 'T');
  });

  test('complement of T is A', () => {
    assert.equal(complement('T'), 'A');
  });

  test('complement of G is C', () => {
    assert.equal(complement('G'), 'C');
  });

  test('complement of C is G', () => {
    assert.equal(complement('C'), 'G');
  });

  test('complement of ACGT is TGCA', () => {
    assert.equal(complement('ACGT'), 'TGCA');
  });

  test('complement handles lowercase', () => {
    assert.equal(complement('acgt'), 'TGCA');
  });

  test('reverseComplement of ACGT is ACGT (palindrome)', () => {
    assert.equal(reverseComplement('ACGT'), 'ACGT');
  });

  test('reverseComplement of AAA is TTT', () => {
    assert.equal(reverseComplement('AAA'), 'TTT');
  });

  test('reverseComplement of ATG is CAT', () => {
    assert.equal(reverseComplement('ATG'), 'CAT');
  });

  test('reverseComplement involution: rc(rc(s)) == s', () => {
    const sequences = [
      'ATGCGTACGTA',
      'GGGGCCCCAAAATTTT',
      'ATGAAATAG',
      'GCTAGCTAGCTA',
      'A',
      'AT',
      'ATG',
    ];
    for (const s of sequences) {
      assert.equal(reverseComplement(reverseComplement(s)), s, `rc(rc(${s})) != ${s}`);
    }
  });

  test('reverseComplement of empty string is empty', () => {
    assert.equal(reverseComplement(''), '');
  });

  test('transcribe converts T to U', () => {
    assert.equal(transcribe('ATGC'), 'AUGC');
  });

  test('transcribe leaves already-RNA unchanged', () => {
    assert.equal(transcribe('AUGC'), 'AUGC');
  });
});

// ---------------------------------------------------------------------------
// FASTA Parser Tests
// ---------------------------------------------------------------------------

describe('FASTA parser', () => {
  test('parses single record', () => {
    const fasta = '>seq1\nATGCGTACGT\n';
    const records = parseFASTA(fasta);
    assert.equal(records.length, 1);
    assert.equal(records[0].header, 'seq1');
    assert.equal(records[0].sequence, 'ATGCGTACGT');
  });

  test('parses multi-line sequence', () => {
    const fasta = '>seq1\nATGCG\nTACGT\n';
    const records = parseFASTA(fasta);
    assert.equal(records[0].sequence, 'ATGCGTACGT');
  });

  test('parses multiple records', () => {
    const fasta = '>seq1\nATGC\n>seq2\nGTAC\n';
    const records = parseFASTA(fasta);
    assert.equal(records.length, 2);
    assert.equal(records[0].header, 'seq1');
    assert.equal(records[1].header, 'seq2');
  });

  test('handles header with description', () => {
    const fasta = '>gi|123|ref|NC_001| Homo sapiens gene\nATGC\n';
    const records = parseFASTA(fasta);
    assert.ok(records[0].header.includes('Homo sapiens'));
  });

  test('handles empty input', () => {
    const records = parseFASTA('');
    assert.equal(records.length, 0);
  });

  test('handles CRLF line endings', () => {
    const fasta = '>seq1\r\nATGC\r\n';
    const records = parseFASTA(fasta);
    assert.equal(records[0].sequence, 'ATGC');
  });

  test('toFASTA round-trips', () => {
    const original = [{ header: 'test', sequence: 'ATGCGTACGT' }];
    const fasta = toFASTA(original);
    const parsed = parseFASTA(fasta);
    assert.equal(parsed[0].header, 'test');
    assert.equal(parsed[0].sequence, 'ATGCGTACGT');
  });

  test('toFASTA wraps long sequences', () => {
    const longSeq = 'A'.repeat(150);
    const fasta = toFASTA([{ header: 'long', sequence: longSeq }], 70);
    const lines = fasta.trim().split('\n');
    assert.equal(lines.length, 4); // header + 3 lines (70+70+10)
    assert.equal(lines[1].length, 70);
    assert.equal(lines[2].length, 70);
    assert.equal(lines[3].length, 10);
  });
});

// ---------------------------------------------------------------------------
// GC Content Tests
// ---------------------------------------------------------------------------

describe('GC content', () => {
  test('gcContent of all-GC sequence is 1.0', () => {
    assert.equal(gcContent('GGGGCCCC'), 1.0);
  });

  test('gcContent of all-AT sequence is 0.0', () => {
    assert.equal(gcContent('AAAATTTT'), 0.0);
  });

  test('gcContent of 50% GC sequence is 0.5', () => {
    assert.equal(gcContent('ATGC'), 0.5);
  });

  test('gcContent of empty sequence is 0', () => {
    assert.equal(gcContent(''), 0);
  });

  test('gcPercent returns percentage', () => {
    assert.equal(gcPercent('GGCC'), 100);
    assert.equal(gcPercent('AATT'), 0);
    assert.equal(gcPercent('ATGC'), 50);
  });

  test('gcContent handles lowercase', () => {
    assert.equal(gcContent('ggcc'), 1.0);
  });

  test('gcSlidingWindow returns correct number of windows', () => {
    const seq = 'A'.repeat(100);
    const profile = gcSlidingWindow(seq, 50, 10);
    // positions: 0, 10, 20, 30, 40, 50 -> 6 windows
    assert.equal(profile.length, 6);
  });

  test('gcSlidingWindow GC values are correct', () => {
    const seq = 'G'.repeat(50) + 'A'.repeat(50);
    const profile = gcSlidingWindow(seq, 50, 50);
    assert.equal(profile.length, 2);
    assert.equal(profile[0].gc, 100);
    assert.equal(profile[1].gc, 0);
  });

  test('gcSlidingWindow handles short sequences', () => {
    const profile = gcSlidingWindow('ATGC', 50, 10);
    assert.equal(profile.length, 1);
    assert.equal(profile[0].gc, 50);
  });

  test('gcSlidingWindow position is window center', () => {
    const seq = 'A'.repeat(100);
    const profile = gcSlidingWindow(seq, 50, 10);
    assert.equal(profile[0].position, 25);
  });
});

// ---------------------------------------------------------------------------
// Melting Temperature Tests
// ---------------------------------------------------------------------------

describe('Melting temperature', () => {
  // Wallace rule: Tm = 2*(A+T) + 4*(G+C) for < 14 nt
  test('Wallace rule: ATAT (4nt) = 2*4 = 8', () => {
    assert.equal(meltingTemperature('ATAT'), 8);
  });

  test('Wallace rule: GCGC (4nt) = 4*4 = 16', () => {
    assert.equal(meltingTemperature('GCGC'), 16);
  });

  test('Wallace rule: ATGC (4nt) = 2*2 + 4*2 = 12', () => {
    assert.equal(meltingTemperature('ATGC'), 12);
  });

  test('Wallace rule: AAAAAA (6nt) = 12', () => {
    assert.equal(meltingTemperature('AAAAAA'), 12);
  });

  test('Wallace rule: GGGGGG (6nt) = 24', () => {
    assert.equal(meltingTemperature('GGGGGG'), 24);
  });

  test('Wallace rule: 13nt sequence uses Wallace', () => {
    // 13 A's: 2*13 = 26
    assert.equal(meltingTemperature('AAAAAAAAAAAAA'), 26);
  });

  test('NN method: 14nt sequence returns a number', () => {
    const tm = meltingTemperature('ATGCATGCATGCAT');
    assert.equal(typeof tm, 'number');
    assert.ok(tm > 0);
  });

  test('NN method: GC-rich has higher Tm than AT-rich', () => {
    const gcRich = meltingTemperature('GCGCGCGCGCGCGC');
    const atRich = meltingTemperature('ATATATATATATAT');
    assert.ok(gcRich > atRich);
  });

  test('NN method: longer sequence has higher Tm', () => {
    const short = meltingTemperature('ATGCATGCATGCAT');
    const long = meltingTemperature('ATGCATGCATGCATGCATGCATGC');
    assert.ok(long > short);
  });

  test('Tm of empty sequence is 0', () => {
    assert.equal(meltingTemperature(''), 0);
  });

  test('Tm handles RNA (U->T)', () => {
    const dna = meltingTemperature('ATGCATGCATGCAT');
    const rna = meltingTemperature('AUGCAUGCAUGCAU');
    assert.equal(dna, rna);
  });

  test('Tm salt correction: higher salt = higher Tm', () => {
    const seq = 'ATGCATGCATGCATGCATGC';
    const lowSalt = meltingTemperature(seq, 10);
    const highSalt = meltingTemperature(seq, 500);
    assert.ok(highSalt > lowSalt);
  });

  test('Tm is deterministic', () => {
    const seq = 'ATGCGTACGTAGCTAGCTAGC';
    assert.equal(meltingTemperature(seq), meltingTemperature(seq));
  });

  // P0-1 regression: ambiguous bases must return null, not below-absolute-zero Tm
  test('Tm of all-ambiguous sequence (NNNN) returns null', () => {
    assert.equal(meltingTemperature('NNNN'), null);
  });

  test('Tm of sequence with ambiguous bases (Wallace, <14nt) returns null', () => {
    assert.equal(meltingTemperature('ACGTNNNN'), null);
  });

  test('Tm of sequence with ambiguous bases (NN method, >=14nt) returns null', () => {
    assert.equal(meltingTemperature('ATGCATGCATGCATNN'), null);
  });

  test('Tm of sequence with invalid base (X) returns null', () => {
    assert.equal(meltingTemperature('ATGCATGCATGCATX'), null);
  });

  test('Tm of valid sequence still returns a number', () => {
    const tm = meltingTemperature('ATGCATGCATGCAT');
    assert.equal(typeof tm, 'number');
    assert.ok(tm > -273.15); // above absolute zero
  });
});

// ---------------------------------------------------------------------------
// Translation Tests
// ---------------------------------------------------------------------------

describe('Translation', () => {
  test('translate ATG -> M', () => {
    assert.equal(translate('ATG'), 'M');
  });

  test('translate ATGAAATAG -> MK* (stops at TAG, includes stop char)', () => {
    assert.equal(translate('ATGAAATAG'), 'MK*');
  });

  test('translate handles RNA input', () => {
    assert.equal(translate('AUGAAA'), 'MK');
  });

  test('translate with frame offset 1', () => {
    // XAT GAA ATA G -> frame 1 starts at index 1: ATG AAA TAG -> M K *
    assert.equal(translate('AATGAAATAG', 1), 'MK*');
  });

  test('translate with frame offset 2', () => {
    assert.equal(translate('AAATGAAATAG', 2), 'MK*');
  });

  test('translate empty sequence', () => {
    assert.equal(translate(''), '');
  });

  test('translate incomplete codon at end is ignored', () => {
    assert.equal(translate('ATGAA'), 'M');
  });

  test('translate invalid codon gives X', () => {
    assert.equal(translate('ATGNNN'), 'MX');
  });

  test('translateSixFrames returns 6 frames', () => {
    const frames = translateSixFrames('ATGAAATAGCCG');
    assert.equal(frames.length, 6);
  });

  test('translateSixFrames frame labels are correct', () => {
    const frames = translateSixFrames('ATGAAATAG');
    const labels = frames.map((f) => f.frame);
    assert.deepEqual(labels, ['+1', '+2', '+3', '-1', '-2', '-3']);
  });

  test('translateSixFrames forward frame +1 matches full-frame translate', () => {
    const seq = 'ATGAAATAGCCG';
    const frames = translateSixFrames(seq);
    assert.equal(frames[0].protein, translate(seq, 0, false));
    assert.equal(frames[0].protein, 'MK*P');
  });

  test('translate with stopAtFirstStop=false translates across stops', () => {
    assert.equal(translate('ATGAAATAGCCG', 0, true), 'MK*');
    assert.equal(translate('ATGAAATAGCCG', 0, false), 'MK*P');
  });

  test('translateSixFrames reverse frames use reverse complement across stops', () => {
    const seq = 'ATGAAATAG';
    const rc = reverseComplement(seq);
    const frames = translateSixFrames(seq);
    assert.equal(frames[3].protein, translate(rc, 0, false));
  });
});

// ---------------------------------------------------------------------------
// ORF Finder Tests
// ---------------------------------------------------------------------------

describe('ORF Finder', () => {
  // Simple ORF: ATG (M) + 30 AAA codons (30 K) + TAA = 96 nt, 31 aa
  const simpleORF = 'ATG' + 'AAA'.repeat(30) + 'TAA';

  test('finds simple forward ORF', () => {
    const orfs = findORFs(simpleORF, 10);
    assert.ok(orfs.length >= 1);
    const orf = orfs.find((o) => o.strand === '+');
    assert.ok(orf);
    assert.equal(orf.start, 0);
    assert.equal(orf.lengthAA, 31);
  });

  test('ORF start coordinate is exact', () => {
    const seq = 'CCC' + simpleORF + 'GGG';
    const orfs = findORFs(seq, 10);
    const orf = orfs.find((o) => o.strand === '+' && o.start === 3);
    assert.ok(orf);
    assert.equal(orf.start, 3);
  });

  test('ORF end coordinate is exact (exclusive)', () => {
    const orfs = findORFs(simpleORF, 10);
    const orf = orfs.find((o) => o.strand === '+');
    assert.equal(orf.end, simpleORF.length);
  });

  test('ORF lengthNT = (lengthAA + 1) * 3', () => {
    const orfs = findORFs(simpleORF, 10);
    const orf = orfs.find((o) => o.strand === '+');
    assert.equal(orf.lengthNT, (orf.lengthAA + 1) * 3);
  });

  test('ORF protein does not include stop character', () => {
    const orfs = findORFs(simpleORF, 10);
    const orf = orfs.find((o) => o.strand === '+');
    assert.ok(!orf.protein.includes('*'));
  });

  test('ORF protein starts with M', () => {
    const orfs = findORFs(simpleORF, 10);
    const orf = orfs.find((o) => o.strand === '+');
    assert.equal(orf.protein[0], 'M');
  });

  test('minLengthAA filter works', () => {
    const orfs = findORFs(simpleORF, 50);
    assert.equal(orfs.length, 0);
  });

  test('finds ORF on reverse strand', () => {
    // Reverse complement of simpleORF should have an ORF on the + strand
    // So simpleORF itself should have an ORF on the - strand
    const rc = reverseComplement(simpleORF);
    const orfs = findORFs(rc, 10);
    const reverseORF = orfs.find((o) => o.strand === '-');
    assert.ok(reverseORF);
  });

  test('reverse strand ORF coordinates are on forward strand', () => {
    const seq = 'ATG' + 'AAA'.repeat(30) + 'TAA';
    const rc = reverseComplement(seq);
    const orfs = findORFs(rc, 10);
    const revOrf = orfs.find((o) => o.strand === '-');
    assert.ok(revOrf);
    // Coordinates should be within [0, seq.length]
    assert.ok(revOrf.start >= 0);
    assert.ok(revOrf.end <= rc.length);
    assert.ok(revOrf.start < revOrf.end);
  });

  test('no ORF when no ATG present', () => {
    const orfs = findORFs('AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA', 5);
    assert.equal(orfs.length, 0);
  });

  test('no ORF when ATG has no downstream stop', () => {
    const orfs = findORFs('ATGAAAAAAAAAAAAAAAAAAAAAAAAA', 5);
    assert.equal(orfs.length, 0);
  });

  test('multiple ORFs in sequence', () => {
    const seq = 'ATG' + 'AAA'.repeat(10) + 'TAA' + 'CCC' + 'ATG' + 'GGG'.repeat(10) + 'TGA';
    const orfs = findORFs(seq, 5);
    assert.ok(orfs.length >= 2);
  });

  test('ORF stopCodon field is correct', () => {
    const orfs = findORFs(simpleORF, 10);
    const orf = orfs.find((o) => o.strand === '+');
    assert.equal(orf.stopCodon, 'TAA');
  });

  test('ORF startCodon field is ATG', () => {
    const orfs = findORFs(simpleORF, 10);
    const orf = orfs.find((o) => o.strand === '+');
    assert.equal(orf.startCodon, 'ATG');
  });

  test('findORFs is deterministic', () => {
    const seq = 'ATGAAATAGCCCATGGGGTGACCC';
    const a = findORFs(seq, 1);
    const b = findORFs(seq, 1);
    assert.deepEqual(a, b);
  });

  test('ORF with TAG stop codon', () => {
    const seq = 'ATG' + 'AAA'.repeat(10) + 'TAG';
    const orfs = findORFs(seq, 5);
    const orf = orfs.find((o) => o.strand === '+');
    assert.ok(orf);
    assert.equal(orf.stopCodon, 'TAG');
  });

  test('ORF with TGA stop codon', () => {
    const seq = 'ATG' + 'AAA'.repeat(10) + 'TGA';
    const orfs = findORFs(seq, 5);
    const orf = orfs.find((o) => o.strand === '+');
    assert.ok(orf);
    assert.equal(orf.stopCodon, 'TGA');
  });
});

// ---------------------------------------------------------------------------
// Protein Molecular Weight Tests
// ---------------------------------------------------------------------------

describe('Protein molecular weight', () => {
  test('MW of single A is 89.09 (residue) + water adjustment', () => {
    // Our formula: WATER_MW + sum(aa_mw - WATER_MW) = aa_mw for single AA
    const mw = proteinMolecularWeight('A');
    assert.ok(Math.abs(mw - 89.09) < 0.01);
  });

  test('MW of empty protein is water weight', () => {
    const mw = proteinMolecularWeight('');
    assert.ok(Math.abs(mw - 18.015) < 0.01);
  });

  test('MW increases with protein length', () => {
    const short = proteinMolecularWeight('AAA');
    const long = proteinMolecularWeight('AAAAAA');
    assert.ok(long > short);
  });

  test('MW of poly-K is higher than poly-A (K heavier than A)', () => {
    const polyA = proteinMolecularWeight('AAAAA');
    const polyK = proteinMolecularWeight('KKKKK');
    assert.ok(polyK > polyA);
  });

  test('MW is deterministic', () => {
    const p = 'MKVLWAALLVTFLAGCQAKVEQAVETEPEPELRQQTEWQSGQRWELALGRFWDYLRWVQTLSEQVQEELLSSQVTQELTALMDETMKELKAYKSELEEQLTPVAEETRARLSKELQAAQARLGADVLASHGRVQHRKLDKVSEEVQAMLDQMKLDRYKARLVQAVTEQVKQLSEQVQEELLSSQVTQELTALMDETMKELKAYKSELEEQLTPVAEETRARLSKELQAAQARLGADVLASHGRVQHRKLDKVSEEVQAMLDQMKLDRYKARLVQAVTEQVKQL';
    assert.equal(proteinMolecularWeight(p), proteinMolecularWeight(p));
  });
});

// ---------------------------------------------------------------------------
// Codon Usage Tests
// ---------------------------------------------------------------------------

describe('Codon usage', () => {
  test('codonUsage counts codons correctly', () => {
    const usage = codonUsage('ATGAAATAG');
    assert.equal(usage['ATG'].count, 1);
    assert.equal(usage['AAA'].count, 1);
    assert.equal(usage['TAG'].count, 1);
  });

  test('codonUsage frequency sums to 1', () => {
    const usage = codonUsage('ATGAAATAGCCGTGA');
    const total = Object.values(usage).reduce((s, d) => s + d.frequency, 0);
    assert.ok(Math.abs(total - 1.0) < 0.0001);
  });

  test('codonUsage includes amino acid info', () => {
    const usage = codonUsage('ATG');
    assert.equal(usage['ATG'].aa, 'M');
    assert.equal(usage['ATG'].aaName, 'Methionine');
  });

  test('codonUsage handles empty sequence', () => {
    const usage = codonUsage('');
    assert.equal(Object.keys(usage).length, 0);
  });

  test('codonUsage ignores incomplete trailing codon', () => {
    const usage = codonUsage('ATGAA');
    assert.equal(Object.keys(usage).length, 1);
    assert.equal(usage['ATG'].count, 1);
  });

  test('RSCU of single-codon AA is 1.0', () => {
    // ATG (M) and TGG (W) have only one codon each
    const rscu = relativeSynonymousCodonUsage('ATGTGG');
    assert.equal(rscu['ATG'], 1.0);
    assert.equal(rscu['TGG'], 1.0);
  });

  test('RSCU sums to number of synonymous codons per AA', () => {
    // Leucine has 6 codons; if all used equally, each RSCU = 1.0
    const seq = 'TTA' + 'TTG' + 'CTT' + 'CTC' + 'CTA' + 'CTG';
    const rscu = relativeSynonymousCodonUsage(seq);
    assert.ok(Math.abs(rscu['TTA'] - 1.0) < 0.001);
    assert.ok(Math.abs(rscu['CTG'] - 1.0) < 0.001);
  });

  test('RSCU reflects bias', () => {
    // Use only CTG for leucine. Leu has 6 synonymous codons.
    // 6 observations, all CTG. Expected per codon = 6/6 = 1. RSCU = 6/1 = 6.
    const seq = 'CTG'.repeat(6);
    const rscu = relativeSynonymousCodonUsage(seq);
    assert.ok(Math.abs(rscu['CTG'] - 6.0) < 0.001);
  });

  // P0-2 regression: stop codons are excluded from RSCU (Sharp & Li 1987)
  test('RSCU excludes stop codon TAG', () => {
    const rscu = relativeSynonymousCodonUsage('ATGAAATAG');
    assert.ok(!('TAG' in rscu), 'TAG should not have an RSCU value');
  });

  test('RSCU excludes stop codon TAA', () => {
    const rscu = relativeSynonymousCodonUsage('ATGAAATAA');
    assert.ok(!('TAA' in rscu), 'TAA should not have an RSCU value');
  });

  test('RSCU excludes stop codon TGA', () => {
    const rscu = relativeSynonymousCodonUsage('ATGAAATGA');
    assert.ok(!('TGA' in rscu), 'TGA should not have an RSCU value');
  });

  test('RSCU still includes sense codons when stops present', () => {
    const rscu = relativeSynonymousCodonUsage('ATGAAATAG');
    assert.ok('ATG' in rscu);
    assert.ok('AAA' in rscu);
    assert.equal(rscu['ATG'], 1.0); // M has 1 codon
  });
});

// ---------------------------------------------------------------------------
// Sequence Summary Tests
// ---------------------------------------------------------------------------

describe('Sequence summary', () => {
  test('summary has correct length', () => {
    const s = sequenceSummary('ATGCGTACGT');
    assert.equal(s.length, 10);
  });

  test('summary counts are correct', () => {
    const s = sequenceSummary('AATTGGCC');
    assert.equal(s.counts.A, 2);
    assert.equal(s.counts.T, 2);
    assert.equal(s.counts.G, 2);
    assert.equal(s.counts.C, 2);
  });

  test('summary GC% is correct', () => {
    const s = sequenceSummary('ATGC');
    assert.equal(s.gcPercent, 50);
  });

  test('summary AT% + GC% = 100 for unambiguous sequence', () => {
    const s = sequenceSummary('ATGCGTACGTAGC');
    assert.ok(Math.abs(s.gcPercent + s.atPercent - 100) < 0.01);
  });

  test('ACGTNNNN: atPercent=25, gcPercent=25, ambiguousPercent=50 (regression: was 75% AT)', () => {
    const s = sequenceSummary('ACGTNNNN');
    assert.equal(s.length, 8);
    assert.equal(s.counts.A, 1);
    assert.equal(s.counts.C, 1);
    assert.equal(s.counts.G, 1);
    assert.equal(s.counts.T, 1);
    assert.equal(s.counts.other, 4);
    assert.equal(s.atPercent, 25);
    assert.equal(s.gcPercent, 25);
    assert.equal(s.ambiguousPercent, 50);
  });

  test('all-ambiguous sequence: atPercent=0, gcPercent=0, ambiguousPercent=100', () => {
    const s = sequenceSummary('NNNN');
    assert.equal(s.atPercent, 0);
    assert.equal(s.gcPercent, 0);
    assert.equal(s.ambiguousPercent, 100);
  });

  test('empty sequence: all percentages are 0', () => {
    const s = sequenceSummary('');
    assert.equal(s.atPercent, 0);
    assert.equal(s.gcPercent, 0);
    assert.equal(s.ambiguousPercent, 0);
  });

  test('summary includes Tm', () => {
    const s = sequenceSummary('ATGCGTACGTAGC');
    assert.equal(typeof s.tm, 'number');
  });
});

// ---------------------------------------------------------------------------
// Amino Acid Names Tests
// ---------------------------------------------------------------------------

describe('Amino acid names', () => {
  test('all 20 AA have names', () => {
    const aas = ['A', 'R', 'N', 'D', 'C', 'Q', 'E', 'G', 'H', 'I', 'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V'];
    for (const aa of aas) {
      assert.ok(AMINO_ACID_NAMES[aa], `Missing name for ${aa}`);
    }
  });

  test('stop has name', () => {
    assert.equal(AMINO_ACID_NAMES['*'], 'Stop');
  });

  test('M is Methionine', () => {
    assert.equal(AMINO_ACID_NAMES['M'], 'Methionine');
  });

  test('E is Glutamate', () => {
    assert.equal(AMINO_ACID_NAMES['E'], 'Glutamate');
  });

  test('V is Valine', () => {
    assert.equal(AMINO_ACID_NAMES['V'], 'Valine');
  });
});
