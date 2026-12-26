/**
 * GeneLocus Export Module
 * FASTA, CSV, JSON export and printable lab report generation.
 * Zero external dependencies. Fully deterministic.
 */

import { toFASTA } from './sequence.js';
import { ENZYMES } from './restriction.js';

// ---------------------------------------------------------------------------
// FASTA Export
// ---------------------------------------------------------------------------

/** Export a sequence as FASTA format string. */
export function exportFASTA(header, sequence) {
  return toFASTA([{ header, sequence }]);
}

/** Export multiple sequences as multi-record FASTA. */
export function exportMultiFASTA(records) {
  return toFASTA(records);
}

// ---------------------------------------------------------------------------
// CSV Export
// ---------------------------------------------------------------------------

/** Escape a value for CSV (handles commas, quotes, newlines). */
function csvEscape(value) {
  const str = String(value);
  if (str.includes(',') || str.includes('"') || str.includes('\n')) {
    return '"' + str.replace(/"/g, '""') + '"';
  }
  return str;
}

/** Export codon usage table as CSV. */
export function exportCodonUsageCSV(codonUsage, rscu = null) {
  const header = ['Codon', 'Amino Acid', 'AA Name', 'Count', 'Frequency'];
  if (rscu) header.push('RSCU');
  const rows = [header];
  for (const [codon, data] of Object.entries(codonUsage)) {
    const row = [codon, data.aa, data.aaName, data.count, data.frequency.toFixed(6)];
    if (rscu) {
      const val = rscu[codon];
      row.push(val !== undefined ? val.toFixed(4) : '-');
    }
    rows.push(row);
  }
  return rows.map((r) => r.map(csvEscape).join(',')).join('\n') + '\n';
}

/** Export ORF results as CSV. */
export function exportORFCSV(orfs) {
  const rows = [['Strand', 'Frame', 'Start', 'End', 'Length (nt)', 'Length (aa)', 'Protein']];
  for (const orf of orfs) {
    rows.push([
      orf.strand,
      orf.frame,
      orf.start,
      orf.end,
      orf.lengthNT,
      orf.lengthAA,
      orf.protein,
    ]);
  }
  return rows.map((r) => r.map(csvEscape).join(',')).join('\n') + '\n';
}

/** Export restriction digest fragments as CSV. */
export function exportDigestCSV(digestResult) {
  const rows = [['Fragment #', 'Length (bp)']];
  digestResult.fragments.forEach((len, i) => {
    rows.push([i + 1, len]);
  });
  rows.push([]);
  rows.push(['Enzyme', 'Recognition Site', 'Cut Position']);
  for (const site of digestResult.cutSites) {
    const recognition = ENZYMES[site.enzyme]?.recognition || '';
    rows.push([site.enzyme, recognition, site.cutPosition]);
  }
  return rows.map((r) => r.map(csvEscape).join(',')).join('\n') + '\n';
}

/** Export variant classification as CSV. */
export function exportVariantsCSV(comparison) {
  const rows = [['Type', 'Category', 'HGVS', 'CDS Position', 'Ref Codon', 'Alt Codon', 'Ref AA', 'Alt AA', 'Grantham', 'Severity']];
  for (const v of comparison.variants) {
    rows.push([
      v.type,
      v.granthamCategory || v.category || '',
      v.hgvsC || '',
      v.cdsPosition !== undefined ? v.cdsPosition : '',
      v.refCodon || '',
      v.altCodon || '',
      v.refAA || '',
      v.altAA || '',
      v.grantham !== null && v.grantham !== undefined ? v.grantham : '',
      v.severity || '',
    ]);
  }
  return rows.map((r) => r.map(csvEscape).join(',')).join('\n') + '\n';
}

/** Export Hardy-Weinberg results as CSV. */
export function exportHWECSV(hweResult) {
  const rows = [
    ['Metric', 'Value'],
    ['p (dominant allele frequency)', hweResult.estimatedP ?? hweResult.p],
    ['q (recessive allele frequency)', hweResult.estimatedQ ?? hweResult.q],
    ['p^2 (homozygous dominant)', hweResult.hwe?.p2 ?? hweResult.p2],
    ['2pq (heterozygous)', hweResult.hwe?.twoPQ ?? hweResult.twoPQ],
    ['q^2 (homozygous recessive)', hweResult.hwe?.q2 ?? hweResult.q2],
    ['p^2 + 2pq + q^2', hweResult.hwe?.sum ?? hweResult.sum],
  ];
  if (hweResult.chiSquare) {
    rows.push([]);
    rows.push(['Chi-square', hweResult.chiSquare.chiSquare]);
    rows.push(['Degrees of freedom', hweResult.chiSquare.degreesOfFreedom]);
    rows.push(['p-value', hweResult.chiSquare.pValueDisplay || hweResult.chiSquare.pValue]);
    rows.push(['Significant (p<0.05)', hweResult.chiSquare.significant ? 'Yes' : 'No']);
  }
  return rows.map((r) => r.map(csvEscape).join(',')).join('\n') + '\n';
}

// ---------------------------------------------------------------------------
// JSON Export
// ---------------------------------------------------------------------------

/** Export any result object as formatted JSON. */
export function exportJSON(data, filename = 'genelocus-export') {
  return JSON.stringify(
    {
      tool: 'GeneLocus',
      version: '1.0.0',
      exportDate: new Date().toISOString(),
      data,
    },
    null,
    2
  );
}

// ---------------------------------------------------------------------------
// Printable Lab Report
// ---------------------------------------------------------------------------

/**
 * Generate a printable HTML lab report.
 * Returns a self-contained HTML string (no external resources).
 */
export function generateLabReport(sections) {
  const {
    title = 'GeneLocus Lab Report',
    studentName = '',
    date = new Date().toLocaleDateString(),
    sequenceAnalysis = null,
    orfResults = null,
    restrictionResults = null,
    variantResults = null,
    geneticsResults = null,
  } = sections;

  const parts = [];
  parts.push('<!DOCTYPE html>');
  parts.push('<html lang="en">');
  parts.push('<head>');
  parts.push('<meta charset="UTF-8">');
  parts.push('<meta name="viewport" content="width=device-width, initial-scale=1.0">');
  parts.push('<title>' + escapeHtml(title) + '</title>');
  parts.push('<style>');
  parts.push('body{font-family:Georgia,serif;max-width:800px;margin:40px auto;padding:0 20px;color:#1a1a2e;line-height:1.6}');
  parts.push('h1{border-bottom:3px solid #2563eb;padding-bottom:10px;color:#1e3a5f}');
  parts.push('h2{color:#2563eb;margin-top:30px;border-bottom:1px solid #ccc;padding-bottom:5px}');
  parts.push('table{border-collapse:collapse;width:100%;margin:15px 0}');
  parts.push('th,td{border:1px solid #ddd;padding:8px 12px;text-align:left}');
  parts.push('th{background:#f0f4f8;font-weight:bold}');
  parts.push('.header-info{color:#666;font-size:0.9em;margin-bottom:20px}');
  parts.push('.sequence{font-family:monospace;background:#f5f5f5;padding:10px;word-break:break-all;font-size:0.85em;border-radius:4px}');
  parts.push('.summary-box{background:#e8f0fe;border-left:4px solid #2563eb;padding:12px 16px;margin:15px 0;border-radius:0 4px 4px 0}');
  parts.push('@media print{body{margin:0}h2{page-break-after:avoid}table{page-break-inside:avoid}}');
  parts.push('</style>');
  parts.push('</head>');
  parts.push('<body>');
  parts.push('<h1>' + escapeHtml(title) + '</h1>');
  parts.push('<div class="header-info">');
  if (studentName) parts.push('<p><strong>Student:</strong> ' + escapeHtml(studentName) + '</p>');
  parts.push('<p><strong>Date:</strong> ' + escapeHtml(date) + '</p>');
  parts.push('<p><strong>Tool:</strong> GeneLocus v1.0.0 - Offline DNA Sequence Analysis Workbench</p>');
  parts.push('</div>');

  if (sequenceAnalysis) {
    parts.push('<h2>1. Sequence Analysis</h2>');
    parts.push('<table>');
    parts.push('<tr><th>Property</th><th>Value</th></tr>');
    parts.push('<tr><td>Length</td><td>' + sequenceAnalysis.length + ' bp</td></tr>');
    parts.push('<tr><td>GC Content</td><td>' + sequenceAnalysis.gcPercent + '%</td></tr>');
    parts.push('<tr><td>AT Content</td><td>' + sequenceAnalysis.atPercent + '%</td></tr>');
    parts.push('<tr><td>Melting Temperature (Tm)</td><td>' + (sequenceAnalysis.tm === null ? 'N/A' : sequenceAnalysis.tm + ' C') + '</td></tr>');
    parts.push('<tr><td>A count</td><td>' + sequenceAnalysis.counts.A + '</td></tr>');
    parts.push('<tr><td>T count</td><td>' + sequenceAnalysis.counts.T + '</td></tr>');
    parts.push('<tr><td>G count</td><td>' + sequenceAnalysis.counts.G + '</td></tr>');
    parts.push('<tr><td>C count</td><td>' + sequenceAnalysis.counts.C + '</td></tr>');
    if (sequenceAnalysis.counts.other > 0) {
      parts.push('<tr><td>Ambiguous (N/other)</td><td>' + sequenceAnalysis.counts.other + ' (' + sequenceAnalysis.ambiguousPercent + '%)</td></tr>');
    }
    parts.push('</table>');
    if (sequenceAnalysis.sequence) {
      parts.push('<p><strong>Sequence:</strong></p>');
      parts.push('<div class="sequence">' + escapeHtml(sequenceAnalysis.sequence) + '</div>');
    }
  }

  if (orfResults && orfResults.length > 0) {
    parts.push('<h2>2. Open Reading Frames</h2>');
    parts.push('<p>Found ' + orfResults.length + ' ORF(s) with minimum length threshold.</p>');
    parts.push('<table>');
    parts.push('<tr><th>#</th><th>Strand</th><th>Frame</th><th>Start</th><th>End</th><th>Length (aa)</th></tr>');
    orfResults.forEach((orf, i) => {
      parts.push('<tr><td>' + (i + 1) + '</td><td>' + orf.strand + '</td><td>' + orf.frame + '</td><td>' + orf.start + '</td><td>' + orf.end + '</td><td>' + orf.lengthAA + '</td></tr>');
    });
    parts.push('</table>');
    if (orfResults[0] && orfResults[0].protein) {
      parts.push('<p><strong>Longest ORF protein sequence:</strong></p>');
      parts.push('<div class="sequence">' + escapeHtml(orfResults[0].protein) + '</div>');
    }
  }

  if (restrictionResults) {
    parts.push('<h2>3. Restriction Digest</h2>');
    parts.push('<div class="summary-box">');
    parts.push('<p><strong>Enzymes:</strong> ' + escapeHtml(restrictionResults.enzymes.join(', ')) + '</p>');
    parts.push('<p><strong>Topology:</strong> ' + (restrictionResults.circular ? 'Circular (plasmid)' : 'Linear') + '</p>');
    parts.push('<p><strong>Fragment count:</strong> ' + restrictionResults.fragmentCount + '</p>');
    parts.push('<p><strong>Fragment sizes (bp):</strong> ' + restrictionResults.fragments.join(', ') + '</p>');
    parts.push('<p><strong>Sum check:</strong> ' + restrictionResults.totalBP + ' bp (sequence length: ' + restrictionResults.length + ' bp)</p>');
    parts.push('</div>');
    if (restrictionResults.cutSites.length > 0) {
      parts.push('<table>');
      parts.push('<tr><th>Enzyme</th><th>Site Position</th><th>Cut Position</th></tr>');
      for (const site of restrictionResults.cutSites) {
        parts.push('<tr><td>' + escapeHtml(site.enzyme) + '</td><td>' + site.position + '</td><td>' + site.cutPosition + '</td></tr>');
      }
      parts.push('</table>');
    }
  }

  if (variantResults) {
    parts.push('<h2>4. Variant Effect Analysis</h2>');
    parts.push('<div class="summary-box"><p>' + escapeHtml(variantResults.summary) + '</p></div>');
    for (const v of variantResults.variants) {
      parts.push('<h3>' + escapeHtml(v.type.replace(/_/g, ' ').toUpperCase()) + '</h3>');
      parts.push('<table>');
      if (v.refCodon) parts.push('<tr><td>Reference codon</td><td>' + escapeHtml(v.refCodon) + ' (' + escapeHtml(v.refName || v.refAA) + ')</td></tr>');
      if (v.altCodon) parts.push('<tr><td>Alternate codon</td><td>' + escapeHtml(v.altCodon) + ' (' + escapeHtml(v.altName || v.altAA) + ')</td></tr>');
      if (v.grantham !== null && v.grantham !== undefined) parts.push('<tr><td>Grantham distance</td><td>' + v.grantham + ' (' + escapeHtml((v.granthamCategory || '').replace(/_/g, ' ')) + ')</td></tr>');
      parts.push('<tr><td>Severity</td><td>' + escapeHtml(v.severity || '') + '</td></tr>');
      parts.push('</table>');
      parts.push('<p>' + escapeHtml(v.explanation) + '</p>');
    }
  }

  if (geneticsResults) {
    parts.push('<h2>5. Population Genetics (Hardy-Weinberg)</h2>');
    if (geneticsResults.hwe) {
      parts.push('<table>');
      parts.push('<tr><th>Parameter</th><th>Value</th></tr>');
      parts.push('<tr><td>p (dominant allele)</td><td>' + geneticsResults.hwe.p + '</td></tr>');
      parts.push('<tr><td>q (recessive allele)</td><td>' + geneticsResults.hwe.q + '</td></tr>');
      parts.push('<tr><td>p^2</td><td>' + geneticsResults.hwe.p2 + '</td></tr>');
      parts.push('<tr><td>2pq</td><td>' + geneticsResults.hwe.twoPQ + '</td></tr>');
      parts.push('<tr><td>q^2</td><td>' + geneticsResults.hwe.q2 + '</td></tr>');
      parts.push('<tr><td>Sum (p^2+2pq+q^2)</td><td>' + geneticsResults.hwe.sum + '</td></tr>');
      parts.push('</table>');
    }
    if (geneticsResults.chiSquare) {
      parts.push('<h3>Chi-Square Goodness-of-Fit Test</h3>');
      parts.push('<table>');
      parts.push('<tr><th>Statistic</th><th>Value</th></tr>');
      parts.push('<tr><td>Chi-square</td><td>' + geneticsResults.chiSquare.chiSquare + '</td></tr>');
      parts.push('<tr><td>Degrees of freedom</td><td>' + geneticsResults.chiSquare.degreesOfFreedom + '</td></tr>');
      parts.push('<tr><td>p-value</td><td>' + escapeHtml(geneticsResults.chiSquare.pValueDisplay || String(geneticsResults.chiSquare.pValue)) + '</td></tr>');
      parts.push('<tr><td>Conclusion</td><td>' + escapeHtml(geneticsResults.chiSquare.conclusion) + '</td></tr>');
      parts.push('</table>');
    }
  }

  parts.push('<hr>');
  parts.push('<p style="color:#999;font-size:0.8em;text-align:center">Generated by GeneLocus - Offline-First DNA Sequence Workbench<br>For educational use. Not for clinical diagnosis.<br>AI-assisted development under human direction. All computation runs locally offline.</p>');
  parts.push('</body>');
  parts.push('</html>');

  return parts.join('\n');
}

function escapeHtml(str) {
  return String(str)
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

// ---------------------------------------------------------------------------
// Download helper (browser only)
// ---------------------------------------------------------------------------

/** Trigger a file download in the browser. */
export function downloadFile(content, filename, mimeType = 'text/plain') {
  if (typeof document === 'undefined') return false;
  const blob = new Blob([content], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
  return true;
}
