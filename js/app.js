/**
 * GeneLocus Application Shell
 * UI controller for the GeneLocus workbench.
 * Zero external dependencies. All processing is local.
 */

import {
  parseFASTA, normalizeDNA, complement, reverseComplement, transcribe,
  gcSlidingWindow, translateSixFrames,
  findORFs, proteinMolecularWeight, codonUsage, relativeSynonymousCodonUsage,
  sequenceSummary, AMINO_ACID_NAMES,
} from '../src/engine/sequence.js';

import {
  ENZYMES, ENZYME_NAMES, digest, virtualGel, restrictionMap,
} from '../src/engine/restriction.js';

import { compareSequences } from '../src/engine/variants.js';

import { punnettSquare, hardyWeinbergAnalysis } from '../src/engine/genetics.js';

import { PRESET_LIST, getPreset } from '../src/engine/presets.js';

import {
  exportFASTA, exportORFCSV, exportDigestCSV, exportVariantsCSV,
  exportHWECSV, exportCodonUsageCSV, exportJSON, generateLabReport,
  downloadFile,
} from '../src/engine/export.js';

// ---------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------

const state = {
  currentSequence: '',
  currentORFs: [],
  currentDigest: null,
  currentVariantComparison: null,
  currentHWE: null,
  theme: 'dark',
  guidedDemoIndex: 0,
};

// ---------------------------------------------------------------------------
// DOM Helpers
// ---------------------------------------------------------------------------

const $ = (id) => document.getElementById(id);

function el(tag, className, text) {
  const e = document.createElement(tag);
  if (className) e.className = className;
  if (text !== undefined) e.textContent = text;
  return e;
}

function wrapTable(table) {
  const wrapper = el('div', 'table-scroll');
  wrapper.appendChild(table);
  return wrapper;
}

function downloadFullLabReport(title = 'GeneLocus Lab Report') {
  const report = generateLabReport({
    title,
    sequenceAnalysis: state.currentSequence
      ? { ...sequenceSummary(state.currentSequence), sequence: state.currentSequence }
      : null,
    orfResults: state.currentORFs.length > 0 ? state.currentORFs : null,
    restrictionResults: state.currentDigest,
    variantResults: state.currentVariantComparison,
    geneticsResults: state.currentHWE,
  });
  downloadFile(report, 'genelocus-lab-report.html', 'text/html');
  showToast('Lab report downloaded.');
}

function escapeHtml(str) {
  return String(str)
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

// ---------------------------------------------------------------------------
// Theme Toggle
// ---------------------------------------------------------------------------

function initTheme() {
  const saved = localStorage.getItem('genelocus-theme');
  if (saved) {
    state.theme = saved;
    document.documentElement.setAttribute('data-theme', saved);
  }
  $('theme-toggle').addEventListener('click', () => {
    state.theme = state.theme === 'dark' ? 'light' : 'dark';
    document.documentElement.setAttribute('data-theme', state.theme);
    localStorage.setItem('genelocus-theme', state.theme);
  });
}

// ---------------------------------------------------------------------------
// Tab Navigation
// ---------------------------------------------------------------------------

function initTabs() {
  const buttons = document.querySelectorAll('.tab-btn');
  buttons.forEach((btn) => {
    btn.addEventListener('click', () => {
      const tabId = btn.dataset.tab;
      buttons.forEach((b) => {
        b.classList.toggle('active', b === btn);
        b.setAttribute('aria-selected', b === btn ? 'true' : 'false');
      });
      document.querySelectorAll('.tab-panel').forEach((panel) => {
        panel.classList.toggle('active', panel.id === `tab-${tabId}`);
      });
    });
  });
}

function switchToTab(tabId) {
  const btn = document.querySelector(`.tab-btn[data-tab="${tabId}"]`);
  if (btn) btn.click();
}

// ---------------------------------------------------------------------------
// Sequence & ORFs Tab
// ---------------------------------------------------------------------------

function initSequenceTab() {
  // Populate preset select
  const select = $('seq-preset-select');
  for (const preset of PRESET_LIST) {
    const opt = el('option', '', preset.name);
    opt.value = preset.id;
    select.appendChild(opt);
  }
  select.addEventListener('change', () => {
    if (select.value) {
      const preset = getPreset(select.value);
      if (preset) {
        $('seq-input').value = preset.sequence;
        select.value = '';
        analyzeSequence();
      }
    }
  });

  $('seq-analyze-btn').addEventListener('click', analyzeSequence);
  $('seq-clear-btn').addEventListener('click', () => {
    $('seq-input').value = '';
    state.currentSequence = '';
    state.currentORFs = [];
    $('seq-stats').innerHTML = '<p class="placeholder">Enter a sequence and click Analyze.</p>';
    $('seq-export-row').style.display = 'none';
    $('seq-transformations').innerHTML = '<p class="placeholder">Analyze a sequence to see complement, reverse complement, and RNA transcription.</p>';
    $('gc-chart').innerHTML = '';
    $('six-frame-output').innerHTML = '';
    $('orf-output').innerHTML = '<p class="placeholder">Click "Find ORFs" to search all 6 reading frames.</p>';
    $('codon-usage-output').innerHTML = '<p class="placeholder">Analyze a sequence to see codon usage frequencies.</p>';
    $('orf-export-row').style.display = 'none';
  });
  $('find-orfs-btn').addEventListener('click', findOrfsAndRender);
  $('export-fasta').addEventListener('click', () => {
    if (state.currentSequence) {
      downloadFile(exportFASTA('genelocus-sequence', state.currentSequence), 'sequence.fasta', 'text/plain');
    }
  });
  $('export-orf-csv').addEventListener('click', () => {
    if (state.currentORFs.length > 0) {
      downloadFile(exportORFCSV(state.currentORFs), 'orfs.csv', 'text/csv');
    }
  });
  $('export-json').addEventListener('click', () => {
    if (state.currentSequence) {
      const data = {
        sequence: state.currentSequence,
        summary: sequenceSummary(state.currentSequence),
        orfs: state.currentORFs,
        codonUsage: codonUsage(state.currentSequence),
        rscu: relativeSynonymousCodonUsage(state.currentSequence),
      };
      downloadFile(exportJSON(data), 'genelocus-analysis.json', 'application/json');
    }
  });
}

function getSequenceFromInput() {
  const raw = $('seq-input').value.trim();
  if (!raw) return '';
  // Check if FASTA
  if (raw.startsWith('>')) {
    const records = parseFASTA(raw);
    if (records.length > 0) return normalizeDNA(records[0].sequence);
  }
  return normalizeDNA(raw);
}

function analyzeSequence() {
  const seq = getSequenceFromInput();
  if (!seq) {
    showToast('Please enter a DNA sequence.', 'error');
    return;
  }
  state.currentSequence = seq;

  // Stats
  const summary = sequenceSummary(seq);
  renderStats(summary);
  $('seq-export-row').style.display = 'flex';

  // Sequence transformations (complement, reverse complement, RNA)
  renderTransformations(seq);

  // GC chart
  renderGCChart(seq);

  // Six-frame translation
  renderSixFrames(seq);

  // Codon usage
  renderCodonUsage(seq);

  // Recompute ORFs immediately so exports never leak stale results
  findOrfsAndRender();
}

function renderTransformations(seq) {
  const container = $('seq-transformations');
  container.innerHTML = '';

  const transforms = [
    { label: "Complement (3' to 5')", value: complement(seq) },
    { label: "Reverse Complement (5' to 3')", value: reverseComplement(seq) },
    { label: 'RNA Transcription (T to U)', value: transcribe(seq) },
  ];

  for (const t of transforms) {
    const box = el('div', 'transform-box');
    box.appendChild(el('div', 'transform-label', t.label));
    const seqDiv = el('div', 'transform-seq mono');
    const display = t.value.length > 120 ? t.value.slice(0, 120) + '...' : t.value;
    seqDiv.textContent = display;
    seqDiv.title = t.value;
    box.appendChild(seqDiv);
    box.appendChild(el('div', 'transform-length', `${t.value.length} nt`));
    container.appendChild(box);
  }
}

function renderStats(summary) {
  const container = $('seq-stats');
  container.innerHTML = '';
  const items = [
    { label: 'Length', value: summary.length + ' bp' },
    { label: 'GC Content', value: summary.gcPercent + '%' },
    { label: 'AT Content', value: summary.atPercent + '%' },
    { label: 'Tm', value: summary.tm === null ? 'N/A' : summary.tm + ' C' },
    { label: 'A', value: summary.counts.A },
    { label: 'T', value: summary.counts.T },
    { label: 'G', value: summary.counts.G },
    { label: 'C', value: summary.counts.C },
  ];
  if (summary.counts.other > 0) {
    items.push({
      label: 'Ambiguous (N/other)',
      value: `${summary.counts.other} (${summary.ambiguousPercent}%)`,
    });
  }
  for (const item of items) {
    const div = el('div', 'stat-item');
    div.appendChild(el('div', 'stat-value', String(item.value)));
    div.appendChild(el('div', 'stat-label', item.label));
    container.appendChild(div);
  }
}

function renderGCChart(seq) {
  const svg = $('gc-chart');
  svg.innerHTML = '';
  const profile = gcSlidingWindow(seq, 50, 10);
  if (profile.length === 0) return;

  const W = 800, H = 200;
  const padL = 40, padR = 20, padT = 20, padB = 30;
  const chartW = W - padL - padR;
  const chartH = H - padT - padB;

  const ns = 'http://www.w3.org/2000/svg';

  // Axes
  const xAxis = document.createElementNS(ns, 'line');
  xAxis.setAttribute('x1', padL); xAxis.setAttribute('y1', H - padB);
  xAxis.setAttribute('x2', W - padR); xAxis.setAttribute('y2', H - padB);
  xAxis.setAttribute('stroke', 'currentColor'); xAxis.setAttribute('stroke-width', '1');
  xAxis.setAttribute('opacity', '0.3');
  svg.appendChild(xAxis);

  const yAxis = document.createElementNS(ns, 'line');
  yAxis.setAttribute('x1', padL); yAxis.setAttribute('y1', padT);
  yAxis.setAttribute('x2', padL); yAxis.setAttribute('y2', H - padB);
  yAxis.setAttribute('stroke', 'currentColor'); yAxis.setAttribute('stroke-width', '1');
  yAxis.setAttribute('opacity', '0.3');
  svg.appendChild(yAxis);

  // Y labels (0%, 50%, 100%)
  for (const pct of [0, 50, 100]) {
    const y = padT + chartH * (1 - pct / 100);
    const label = document.createElementNS(ns, 'text');
    label.setAttribute('x', padL - 6);
    label.setAttribute('y', y + 4);
    label.setAttribute('text-anchor', 'end');
    label.setAttribute('font-size', '10');
    label.setAttribute('fill', 'currentColor');
    label.setAttribute('opacity', '0.5');
    label.textContent = pct + '%';
    svg.appendChild(label);

    const grid = document.createElementNS(ns, 'line');
    grid.setAttribute('x1', padL); grid.setAttribute('y1', y);
    grid.setAttribute('x2', W - padR); grid.setAttribute('y2', y);
    grid.setAttribute('stroke', 'currentColor'); grid.setAttribute('stroke-width', '0.5');
    grid.setAttribute('opacity', '0.1');
    svg.appendChild(grid);
  }

  // 50% reference line
  const refLine = document.createElementNS(ns, 'line');
  const refY = padT + chartH * 0.5;
  refLine.setAttribute('x1', padL); refLine.setAttribute('y1', refY);
  refLine.setAttribute('x2', W - padR); refLine.setAttribute('y2', refY);
  refLine.setAttribute('stroke', '#d29922'); refLine.setAttribute('stroke-width', '1');
  refLine.setAttribute('stroke-dasharray', '4 4'); refLine.setAttribute('opacity', '0.5');
  svg.appendChild(refLine);

  // Data line and bounded area fill
  if (profile.length === 1) {
    const y = padT + chartH * (1 - profile[0].gc / 100);
    const linePts = `${padL},${y} ${W - padR},${y}`;

    const polygon = document.createElementNS(ns, 'polygon');
    polygon.setAttribute('points', `${padL},${H - padB} ${linePts} ${W - padR},${H - padB}`);
    polygon.setAttribute('fill', '#2563eb');
    polygon.setAttribute('opacity', '0.08');
    svg.appendChild(polygon);

    const polyline = document.createElementNS(ns, 'polyline');
    polyline.setAttribute('points', linePts);
    polyline.setAttribute('fill', 'none');
    polyline.setAttribute('stroke', '#2563eb');
    polyline.setAttribute('stroke-width', '2');
    svg.appendChild(polyline);

    const dot = document.createElementNS(ns, 'circle');
    dot.setAttribute('cx', padL + chartW / 2);
    dot.setAttribute('cy', y);
    dot.setAttribute('r', '4');
    dot.setAttribute('fill', '#2563eb');
    svg.appendChild(dot);
  } else {
    const maxPos = Math.max(seq.length, ...profile.map((p) => p.position), 1);
    const coords = profile.map((p) => ({
      x: padL + (p.position / maxPos) * chartW,
      y: padT + chartH * (1 - p.gc / 100),
    }));
    const points = coords.map((c) => `${c.x},${c.y}`).join(' ');

    const areaPoints = `${coords[0].x},${H - padB} ${points} ${coords[coords.length - 1].x},${H - padB}`;
    const polygon = document.createElementNS(ns, 'polygon');
    polygon.setAttribute('points', areaPoints);
    polygon.setAttribute('fill', '#2563eb');
    polygon.setAttribute('opacity', '0.08');
    svg.appendChild(polygon);

    const polyline = document.createElementNS(ns, 'polyline');
    polyline.setAttribute('points', points);
    polyline.setAttribute('fill', 'none');
    polyline.setAttribute('stroke', '#2563eb');
    polyline.setAttribute('stroke-width', '2');
    polyline.setAttribute('stroke-linejoin', 'round');
    svg.appendChild(polyline);
  }

  // X label
  const xLabel = document.createElementNS(ns, 'text');
  xLabel.setAttribute('x', W / 2);
  xLabel.setAttribute('y', H - 5);
  xLabel.setAttribute('text-anchor', 'middle');
  xLabel.setAttribute('font-size', '10');
  xLabel.setAttribute('fill', 'currentColor');
  xLabel.setAttribute('opacity', '0.5');
  xLabel.textContent = 'Position (bp) - window size 50bp, step 10bp';
  svg.appendChild(xLabel);
}

function renderSixFrames(seq) {
  const container = $('six-frame-output');
  container.innerHTML = '';
  const frames = translateSixFrames(seq);

  for (const frame of frames) {
    const card = el('div', 'frame-card');
    card.appendChild(el('div', 'frame-label', `Frame ${frame.frame} (${frame.direction})`));
    const proteinDiv = el('div', 'frame-protein');
    const protein = frame.protein;
    let html = '';
    for (let i = 0; i < protein.length; i++) {
      const ch = protein[i];
      if (ch === '*') {
        html += '<span class="stop" title="Stop codon">*</span>';
      } else if (ch === 'M') {
        html += '<span class="start" title="Methionine / potential start codon (ATG)">M</span>';
      } else {
        html += escapeHtml(ch);
      }
    }
    proteinDiv.innerHTML = html || '(no translation)';
    card.appendChild(proteinDiv);
    container.appendChild(card);
  }

  const legend = el('p', 'frame-legend');
  legend.innerHTML = '<span class="start">M</span> = methionine (ATG, potential start codon). <span class="stop">*</span> = stop codon (translation continues across stops in all 6 frames).';
  container.appendChild(legend);
}

function findOrfsAndRender() {
  const seq = state.currentSequence || getSequenceFromInput();
  if (!seq) {
    showToast('Please analyze a sequence first.', 'error');
    return;
  }
  const minLen = parseInt($('min-orf-length').value, 10) || 30;
  const orfs = findORFs(seq, minLen);
  state.currentORFs = orfs;

  const container = $('orf-output');
  container.innerHTML = '';

  if (orfs.length === 0) {
    container.appendChild(el('p', 'placeholder', `No ORFs found with minimum length ${minLen} aa. Try lowering the threshold.`));
    $('orf-export-row').style.display = 'none';
    return;
  }

  // Sort by length descending
  orfs.sort((a, b) => b.lengthAA - a.lengthAA);

  const table = el('table');
  const thead = el('thead');
  const headerRow = el('tr');
  for (const h of ['#', 'Strand', 'Frame', 'Start', 'End', 'Length (nt)', 'Length (aa)', 'MW (Da)', 'Protein (first 30 aa)']) {
    headerRow.appendChild(el('th', '', h));
  }
  thead.appendChild(headerRow);
  table.appendChild(thead);

  const tbody = el('tbody');
  orfs.forEach((orf, i) => {
    const row = el('tr');
    row.appendChild(el('td', '', String(i + 1)));
    row.appendChild(el('td', '', orf.strand));
    row.appendChild(el('td', '', String(orf.frame)));
    row.appendChild(el('td', '', String(orf.start)));
    row.appendChild(el('td', '', String(orf.end)));
    row.appendChild(el('td', '', String(orf.lengthNT)));
    row.appendChild(el('td', '', String(orf.lengthAA)));
    row.appendChild(el('td', '', proteinMolecularWeight(orf.protein).toFixed(1)));
    const proteinPreview = orf.protein.length > 30 ? orf.protein.slice(0, 30) + '...' : orf.protein;
    row.appendChild(el('td', '', proteinPreview));
    tbody.appendChild(row);
  });
  table.appendChild(tbody);
  container.appendChild(wrapTable(table));

  const summary = el('p', 'mt-2');
  summary.innerHTML = `<strong>${orfs.length}</strong> ORF(s) found. Longest: <strong>${orfs[0].lengthAA} aa</strong> on strand <strong>${orfs[0].strand}</strong> frame <strong>${orfs[0].frame}</strong>.`;
  container.appendChild(summary);

  $('orf-export-row').style.display = 'flex';
}

function renderCodonUsage(seq) {
  const container = $('codon-usage-output');
  container.innerHTML = '';
  const usage = codonUsage(seq);
  const rscu = relativeSynonymousCodonUsage(seq);
  const entries = Object.entries(usage);
  if (entries.length === 0) {
    container.appendChild(el('p', 'placeholder', 'No complete codons found.'));
    return;
  }

  // Group by amino acid
  const byAA = {};
  for (const [codon, data] of entries) {
    if (!byAA[data.aa]) byAA[data.aa] = [];
    byAA[data.aa].push({ codon, ...data });
  }

  const table = el('table');
  const thead = el('thead');
  const headerRow = el('tr');
  for (const h of ['Amino Acid', 'Codon', 'Count', 'Frequency', 'RSCU', 'Bar']) {
    headerRow.appendChild(el('th', '', h));
  }
  thead.appendChild(headerRow);
  table.appendChild(thead);

  const tbody = el('tbody');
  // Sort by amino acid name
  const sortedAAs = Object.keys(byAA).sort((a, b) => {
    const nameA = AMINO_ACID_NAMES[a] || a;
    const nameB = AMINO_ACID_NAMES[b] || b;
    return nameA.localeCompare(nameB);
  });

  for (const aa of sortedAAs) {
    const codons = byAA[aa].sort((a, b) => b.count - a.count);
    const maxCount = Math.max(...codons.map((c) => c.count));
    codons.forEach((c, idx) => {
      const row = el('tr');
      if (idx === 0) {
        const aaCell = el('td', '', `${AMINO_ACID_NAMES[aa] || aa} (${aa})`);
        aaCell.rowSpan = codons.length;
        row.appendChild(aaCell);
      }
      row.appendChild(el('td', 'mono', c.codon));
      row.appendChild(el('td', '', String(c.count)));
      row.appendChild(el('td', '', (c.frequency * 100).toFixed(1) + '%'));
      const rscuVal = rscu[c.codon];
      const rscuCell = el('td', '', rscuVal !== undefined ? rscuVal.toFixed(2) : '-');
      if (rscuVal !== undefined && rscuVal > 1.5) rscuCell.style.color = 'var(--accent)';
      if (rscuVal !== undefined && rscuVal < 0.5) rscuCell.style.opacity = '0.5';
      rscuCell.title = 'Relative Synonymous Codon Usage: observed / expected if all synonymous codons used equally';
      row.appendChild(rscuCell);
      const barCell = el('td');
      const bar = el('div');
      bar.style.cssText = `height:8px;background:var(--accent);border-radius:4px;width:${(c.count / maxCount) * 100}%`;
      barCell.appendChild(bar);
      row.appendChild(barCell);
      tbody.appendChild(row);
    });
  }
  table.appendChild(tbody);
  container.appendChild(wrapTable(table));

  const note = el('p', 'hint mt-2');
  note.textContent = 'RSCU = 1.0 means no bias; >1.0 means over-represented; <1.0 means under-represented among synonymous codons.';
  container.appendChild(note);

  const btnRow = el('div', 'btn-row');
  const exportBtn = el('button', 'btn', 'Export Codon Usage (CSV)');
  exportBtn.id = 'export-codon-csv';
  exportBtn.addEventListener('click', () => {
    downloadFile(exportCodonUsageCSV(usage, rscu), 'codon-usage.csv', 'text/csv');
  });
  btnRow.appendChild(exportBtn);
  container.appendChild(btnRow);
}

// ---------------------------------------------------------------------------
// Restriction Digest Tab
// ---------------------------------------------------------------------------

function initRestrictionTab() {
  // Populate enzyme checkboxes
  const container = $('enzyme-checkboxes');
  for (const name of ENZYME_NAMES) {
    const enzyme = ENZYMES[name];
    const label = el('label');
    const cb = document.createElement('input');
    cb.type = 'checkbox';
    cb.value = name;
    cb.id = `enzyme-${name}`;
    label.appendChild(cb);
    label.appendChild(document.createTextNode(name));
    label.title = `${enzyme.recognition} (${enzyme.overhang} overhang)`;
    container.appendChild(label);
  }

  $('digest-btn').addEventListener('click', runDigest);
  $('restriction-clear-btn').addEventListener('click', () => {
    $('restriction-input').value = '';
    document.querySelectorAll('#enzyme-checkboxes input').forEach((cb) => { cb.checked = false; });
    $('restriction-map').innerHTML = '';
    $('digest-summary').innerHTML = '<p class="placeholder">Select enzymes and click Digest.</p>';
    $('gel-svg').innerHTML = '';
    $('fragment-table-container').innerHTML = '';
  });
}

function runDigest() {
  const raw = $('restriction-input').value.trim();
  if (!raw) {
    showToast('Please enter a DNA sequence.', 'error');
    return;
  }

  let seq;
  if (raw.startsWith('>')) {
    const records = parseFASTA(raw);
    seq = records.length > 0 ? normalizeDNA(records[0].sequence) : '';
  } else {
    seq = normalizeDNA(raw);
  }
  if (!seq) { showToast('Invalid sequence.', 'error'); return; }

  const selected = Array.from(document.querySelectorAll('#enzyme-checkboxes input:checked')).map((cb) => cb.value);
  if (selected.length === 0) {
    showToast('Please select at least one restriction enzyme.', 'error');
    return;
  }

  const circular = document.querySelector('input[name="topology"]:checked').value === 'circular';

  const result = digest(seq, selected, circular);
  state.currentDigest = result;

  renderRestrictionMap(seq, selected, circular);
  renderDigestSummary(result);
  renderVirtualGel(result);
  renderFragmentTable(result);
}

function renderRestrictionMap(seq, enzymes, circular) {
  const svg = $('restriction-map');
  svg.innerHTML = '';
  const map = restrictionMap(seq, enzymes, circular, 1000);
  const ns = 'http://www.w3.org/2000/svg';

  // Remove any existing tooltip
  const oldTooltip = document.getElementById('map-tooltip');
  if (oldTooltip) oldTooltip.remove();

  // Create tooltip element
  const tooltip = el('div', 'map-tooltip');
  tooltip.id = 'map-tooltip';
  document.body.appendChild(tooltip);

  function showTooltip(e, site) {
    const enzyme = ENZYMES[site.enzyme];
    tooltip.innerHTML = `<strong>${escapeHtml(site.enzyme)}</strong><br>` +
      `Recognition: <span class="mono">${escapeHtml(enzyme.recognition)}</span><br>` +
      `Site position: ${site.position}<br>` +
      `Cut position: ${site.cutPosition}<br>` +
      `Overhang: ${enzyme.overhang === 'blunt' ? 'Blunt' : escapeHtml(enzyme.overhang + ' (' + enzyme.overhangSeq + ')')}<br>` +
      `<em>Click to highlight in table</em>`;
    tooltip.style.display = 'block';
    const rect = tooltip.getBoundingClientRect();
    const pad = 12;
    let left = e.clientX + pad;
    let top = e.clientY + pad;
    if (left + rect.width > window.innerWidth - pad) {
      left = e.clientX - rect.width - pad;
    }
    if (top + rect.height > window.innerHeight - pad) {
      top = e.clientY - rect.height - pad;
    }
    left = Math.max(pad, Math.min(left, window.innerWidth - rect.width - pad));
    top = Math.max(pad, Math.min(top, window.innerHeight - rect.height - pad));
    tooltip.style.left = left + 'px';
    tooltip.style.top = top + 'px';
  }

  function hideTooltip() {
    tooltip.style.display = 'none';
  }

  function highlightSite(site) {
    // Highlight the corresponding row in the digest summary table
    const rows = document.querySelectorAll('#digest-summary table tbody tr');
    rows.forEach((row) => {
      row.classList.remove('highlighted');
      const firstCell = row.querySelector('td');
      if (firstCell && firstCell.textContent === site.enzyme) {
        const posCell = row.querySelectorAll('td')[2];
        if (posCell && parseInt(posCell.textContent, 10) === site.position) {
          row.classList.add('highlighted');
          row.scrollIntoView({ behavior: 'smooth', block: 'nearest' });
        }
      }
    });
  }

  function makeInteractive(element, site) {
    element.style.cursor = 'pointer';
    element.addEventListener('mousemove', (e) => showTooltip(e, site));
    element.addEventListener('mouseleave', hideTooltip);
    element.addEventListener('click', () => highlightSite(site));
  }

  const colors = ['#f85149', '#d29922', '#3fb950', '#bc8cff', '#39c5cf', '#ff7b72'];
  const enzymeColor = {};
  enzymes.forEach((e, i) => { enzymeColor[e] = colors[i % colors.length]; });

  // Backbone
  if (circular) {
    const W = 420, H = 260;
    const cx = W / 2, cy = H / 2;
    const r = 75, tickOuterR = 85, labelR = 102;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);

    const circle = document.createElementNS(ns, 'circle');
    circle.setAttribute('cx', cx);
    circle.setAttribute('cy', cy);
    circle.setAttribute('r', String(r));
    circle.setAttribute('fill', 'none');
    circle.setAttribute('stroke', 'currentColor');
    circle.setAttribute('stroke-width', '2.5');
    circle.setAttribute('opacity', '0.4');
    svg.appendChild(circle);

    // Center plasmid size caption
    const centerText = document.createElementNS(ns, 'text');
    centerText.setAttribute('x', cx);
    centerText.setAttribute('y', cy + 4);
    centerText.setAttribute('text-anchor', 'middle');
    centerText.setAttribute('font-size', '12');
    centerText.setAttribute('fill', 'currentColor');
    centerText.setAttribute('opacity', '0.7');
    centerText.textContent = `${seq.length} bp`;
    svg.appendChild(centerText);

    // Angular collision spreading for circular labels
    const items = map.sites.map((site) => ({
      site,
      rawAngle: (site.mapPosition / 1000) * 2 * Math.PI - Math.PI / 2,
      labelAngle: (site.mapPosition / 1000) * 2 * Math.PI - Math.PI / 2,
    })).sort((a, b) => a.rawAngle - b.rawAngle);

    if (items.length > 1) {
      const minGap = Math.min(0.32, ((2 * Math.PI) / items.length) * 0.85);
      for (let pass = 0; pass < 24; pass++) {
        let moved = false;
        for (let i = 0; i < items.length; i++) {
          const nextIdx = (i + 1) % items.length;
          let diff = items[nextIdx].labelAngle - items[i].labelAngle;
          if (nextIdx === 0) diff += 2 * Math.PI;
          if (diff < minGap) {
            const push = (minGap - diff) / 2;
            items[i].labelAngle -= push;
            items[nextIdx].labelAngle += push;
            moved = true;
          }
        }
        if (!moved) break;
      }
    }

    // Cut sites on circle
    for (const item of items) {
      const { site, rawAngle, labelAngle } = item;
      const color = enzymeColor[site.enzyme] || '#f85149';
      const x1 = cx + r * Math.cos(rawAngle);
      const y1 = cy + r * Math.sin(rawAngle);
      const x2 = cx + tickOuterR * Math.cos(rawAngle);
      const y2 = cy + tickOuterR * Math.sin(rawAngle);

      const line = document.createElementNS(ns, 'line');
      line.setAttribute('x1', x1); line.setAttribute('y1', y1);
      line.setAttribute('x2', x2); line.setAttribute('y2', y2);
      line.setAttribute('stroke', color);
      line.setAttribute('stroke-width', '2.5');
      makeInteractive(line, site);
      svg.appendChild(line);

      if (Math.abs(labelAngle - rawAngle) > 0.03) {
        const leader = document.createElementNS(ns, 'line');
        leader.setAttribute('x1', x2); leader.setAttribute('y1', y2);
        leader.setAttribute('x2', cx + (labelR - 8) * Math.cos(labelAngle));
        leader.setAttribute('y2', cy + (labelR - 8) * Math.sin(labelAngle));
        leader.setAttribute('stroke', color);
        leader.setAttribute('stroke-width', '1');
        leader.setAttribute('opacity', '0.6');
        makeInteractive(leader, site);
        svg.appendChild(leader);
      }

      const cosA = Math.cos(labelAngle);
      const anchor = cosA > 0.25 ? 'start' : (cosA < -0.25 ? 'end' : 'middle');
      const text = document.createElementNS(ns, 'text');
      text.setAttribute('x', cx + labelR * Math.cos(labelAngle));
      text.setAttribute('y', cy + labelR * Math.sin(labelAngle) + 3);
      text.setAttribute('text-anchor', anchor);
      text.setAttribute('font-size', '11');
      text.setAttribute('font-weight', '600');
      text.setAttribute('fill', color);
      text.textContent = `${site.enzyme} (${site.cutPosition})`;
      makeInteractive(text, site);
      svg.appendChild(text);
    }
  } else {
    const W = 1000, H = 120;
    const midY = H / 2;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);

    const line = document.createElementNS(ns, 'line');
    line.setAttribute('x1', '20'); line.setAttribute('y1', midY);
    line.setAttribute('x2', W - 20); line.setAttribute('y2', midY);
    line.setAttribute('stroke', 'currentColor');
    line.setAttribute('stroke-width', '3');
    line.setAttribute('opacity', '0.4');
    svg.appendChild(line);

    // End caps
    for (const x of [20, W - 20]) {
      const cap = document.createElementNS(ns, 'line');
      cap.setAttribute('x1', x); cap.setAttribute('y1', midY - 8);
      cap.setAttribute('x2', x); cap.setAttribute('y2', midY + 8);
      cap.setAttribute('stroke', 'currentColor');
      cap.setAttribute('stroke-width', '2');
      cap.setAttribute('opacity', '0.4');
      svg.appendChild(cap);
    }

    // Stagger labels to avoid overlap
    const labelY = [midY - 30, midY + 40, midY - 50, midY + 55];
    const siteCounts = {};

    for (const site of map.sites) {
      const x = 20 + (site.mapPosition / 1000) * (W - 40);
      const color = enzymeColor[site.enzyme] || '#f85149';

      const tick = document.createElementNS(ns, 'line');
      tick.setAttribute('x1', x); tick.setAttribute('y1', midY - 10);
      tick.setAttribute('x2', x); tick.setAttribute('y2', midY + 10);
      tick.setAttribute('stroke', color);
      tick.setAttribute('stroke-width', '2');
      makeInteractive(tick, site);
      svg.appendChild(tick);

      // Stagger labels
      const idx = siteCounts[site.enzyme] || 0;
      siteCounts[site.enzyme] = idx + 1;
      const ly = labelY[idx % labelY.length];

      const text = document.createElementNS(ns, 'text');
      text.setAttribute('x', x);
      text.setAttribute('y', ly);
      text.setAttribute('text-anchor', 'middle');
      text.setAttribute('font-size', '9');
      text.setAttribute('fill', color);
      text.textContent = site.enzyme;
      makeInteractive(text, site);
      svg.appendChild(text);
    }
  }
}

function renderDigestSummary(result) {
  const container = $('digest-summary');
  container.innerHTML = '';

  const box = el('div', 'summary-box');
  box.innerHTML = `
    <p><strong>Enzymes:</strong> ${escapeHtml(result.enzymes.join(', '))}</p>
    <p><strong>Topology:</strong> ${result.circular ? 'Circular (plasmid)' : 'Linear'}</p>
    <p><strong>Sequence length:</strong> ${result.length} bp</p>
    <p><strong>Cut sites found:</strong> ${result.cutSites.length}</p>
    <p><strong>Fragment count:</strong> ${result.fragmentCount}</p>
    <p><strong>Fragment sizes (bp):</strong> ${result.fragments.join(', ')}</p>
    <p><strong>Sum of fragments:</strong> ${result.totalBP} bp ${result.totalBP === result.length ? '<span class="text-success">(matches sequence length)</span>' : '<span class="text-danger">(MISMATCH!)</span>'}</p>
  `;
  container.appendChild(box);

  if (result.cutSites.length > 0) {
    const table = el('table', 'mt-2');
    table.innerHTML = '<thead><tr><th>Enzyme</th><th>Recognition</th><th>Site Position</th><th>Cut Position</th><th>Overhang</th></tr></thead>';
    const tbody = el('tbody');
    for (const site of result.cutSites) {
      const enzyme = ENZYMES[site.enzyme];
      const row = el('tr');
      row.innerHTML = `<td>${escapeHtml(site.enzyme)}</td><td class="mono">${enzyme.recognition}</td><td>${site.position}</td><td>${site.cutPosition}</td><td>${enzyme.overhang === 'blunt' ? 'Blunt' : enzyme.overhang + ' (' + enzyme.overhangSeq + ')'}</td>`;
      tbody.appendChild(row);
    }
    table.appendChild(tbody);
    container.appendChild(wrapTable(table));
  }
}

function renderVirtualGel(result) {
  const svg = $('gel-svg');
  svg.innerHTML = '';
  const ns = 'http://www.w3.org/2000/svg';
  const W = 600, H = 400;

  // Gel background
  const bg = document.createElementNS(ns, 'rect');
  bg.setAttribute('x', '0'); bg.setAttribute('y', '0');
  bg.setAttribute('width', W); bg.setAttribute('height', H);
  bg.setAttribute('fill', '#0a0e14');
  svg.appendChild(bg);

  // Wells at top
  const laneCount = 2; // ladder + sample
  const laneWidth = W / (laneCount + 1);

  // Ladder lane
  const ladderSizes = [500, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000];
  const ladderBands = virtualGel(ladderSizes, { minBP: 100, maxBP: 10000, gelLength: 340 });
  const sampleBands = virtualGel(result.fragments, { minBP: 100, maxBP: 10000, gelLength: 340 });

  const lanes = [
    { name: 'Ladder', bands: ladderBands, x: laneWidth },
    { name: 'Sample', bands: sampleBands, x: laneWidth * 2 },
  ];

  for (const lane of lanes) {
    // Well
    const well = document.createElementNS(ns, 'rect');
    well.setAttribute('x', lane.x - 30);
    well.setAttribute('y', '10');
    well.setAttribute('width', '60');
    well.setAttribute('height', '12');
    well.setAttribute('fill', '#1c2128');
    well.setAttribute('stroke', '#30363d');
    well.setAttribute('rx', '2');
    svg.appendChild(well);

    // Lane label
    const label = document.createElementNS(ns, 'text');
    label.setAttribute('x', lane.x);
    label.setAttribute('y', '38');
    label.setAttribute('text-anchor', 'middle');
    label.setAttribute('font-size', '11');
    label.setAttribute('fill', '#8b949e');
    label.textContent = lane.name;
    svg.appendChild(label);

    // Bands
    for (const band of lane.bands) {
      const y = 50 + band.migration;
      const intensity = Math.max(0.3, Math.min(1, band.intensity));
      const rect = document.createElementNS(ns, 'rect');
      rect.setAttribute('x', lane.x - 25);
      rect.setAttribute('y', y);
      rect.setAttribute('width', '50');
      rect.setAttribute('height', '5');
      rect.setAttribute('fill', '#39c5cf');
      rect.setAttribute('opacity', String(intensity));
      rect.setAttribute('rx', '2');
      svg.appendChild(rect);

      // Size label
      const sizeLabel = document.createElementNS(ns, 'text');
      sizeLabel.setAttribute('x', lane.x + 32);
      sizeLabel.setAttribute('y', y + 5);
      sizeLabel.setAttribute('font-size', '9');
      sizeLabel.setAttribute('fill', '#6e7681');
      sizeLabel.textContent = band.size + 'bp';
      svg.appendChild(sizeLabel);
    }
  }

  // Gel border
  const border = document.createElementNS(ns, 'rect');
  border.setAttribute('x', '2'); border.setAttribute('y', '2');
  border.setAttribute('width', W - 4); border.setAttribute('height', H - 4);
  border.setAttribute('fill', 'none');
  border.setAttribute('stroke', '#30363d');
  border.setAttribute('stroke-width', '1');
  svg.appendChild(border);
}

function renderFragmentTable(result) {
  const container = $('fragment-table-container');
  container.innerHTML = '';
  if (result.fragments.length === 0) return;

  const table = el('table');
  table.innerHTML = '<thead><tr><th>Fragment</th><th>Size (bp)</th><th>Size (kb)</th><th>Relative Migration</th></tr></thead>';
  const tbody = el('tbody');
  const bands = virtualGel(result.fragments, { minBP: 100, maxBP: 10000, gelLength: 100 });
  const bandMap = {};
  for (const b of bands) bandMap[b.size] = b.migration;

  result.fragments.forEach((size, i) => {
    const row = el('tr');
    row.innerHTML = `<td>${i + 1}</td><td>${size}</td><td>${(size / 1000).toFixed(2)}</td><td>${(bandMap[size] || 0).toFixed(1)}%</td>`;
    tbody.appendChild(row);
  });
  table.appendChild(tbody);
  container.appendChild(wrapTable(table));

  // Export button
  const btnRow = el('div', 'btn-row');
  const exportBtn = el('button', 'btn', 'Export Digest (CSV)');
  exportBtn.addEventListener('click', () => {
    downloadFile(exportDigestCSV(result), 'digest.csv', 'text/csv');
  });
  btnRow.appendChild(exportBtn);
  container.appendChild(btnRow);
}

// ---------------------------------------------------------------------------
// Variant Effect Lab Tab
// ---------------------------------------------------------------------------

function initVariantsTab() {
  const select = $('variant-preset-select');
  const variantPresets = [
    { id: 'hbb_sickle', name: 'Sickle-Cell (Glu6Val)' },
    { id: 'brca1_frameshift', name: 'BRCA1 Frameshift' },
  ];
  for (const p of variantPresets) {
    const opt = el('option', '', p.name);
    opt.value = p.id;
    select.appendChild(opt);
  }
  select.addEventListener('change', () => {
    if (select.value) {
      const preset = getPreset(select.value);
      if (preset) {
        if (preset.reference) {
          $('variant-ref-input').value = preset.reference;
          $('variant-alt-input').value = preset.sequence;
        } else {
          $('variant-ref-input').value = preset.sequence;
          $('variant-alt-input').value = '';
        }
        select.value = '';
        runVariantComparison();
      }
    }
  });

  $('variant-compare-btn').addEventListener('click', runVariantComparison);
  $('variant-clear-btn').addEventListener('click', () => {
    $('variant-ref-input').value = '';
    $('variant-alt-input').value = '';
    $('variant-results').innerHTML = '';
  });
}

function runVariantComparison() {
  const refRaw = $('variant-ref-input').value.trim();
  const altRaw = $('variant-alt-input').value.trim();

  if (!refRaw || !altRaw) {
    showToast('Please enter both reference and mutant sequences.', 'error');
    return;
  }

  let refSeq, altSeq;
  if (refRaw.startsWith('>')) {
    const r = parseFASTA(refRaw);
    refSeq = r.length > 0 ? normalizeDNA(r[0].sequence) : '';
  } else {
    refSeq = normalizeDNA(refRaw);
  }
  if (altRaw.startsWith('>')) {
    const r = parseFASTA(altRaw);
    altSeq = r.length > 0 ? normalizeDNA(r[0].sequence) : '';
  } else {
    altSeq = normalizeDNA(altRaw);
  }

  const comparison = compareSequences(refSeq, altSeq);
  state.currentVariantComparison = comparison;

  renderVariantResults(comparison);
}

function renderVariantResults(comparison) {
  const container = $('variant-results');
  container.innerHTML = '';

  // Summary card
  const summaryCard = el('div', 'card');
  summaryCard.innerHTML = `<h2>Comparison Summary</h2><p>${escapeHtml(comparison.summary)}</p>`;
  if (comparison.hasVariant) {
    const proteinDiv = el('div', 'mt-2');
    proteinDiv.innerHTML = `
      <p><strong>Reference protein (first 50 aa):</strong></p>
      <div class="mono" style="font-size:0.8rem;word-break:break-all;background:var(--bg-tertiary);padding:8px;border-radius:4px">${escapeHtml(comparison.refProtein.slice(0, 50))}${comparison.refProtein.length > 50 ? '...' : ''}</div>
      <p class="mt-2"><strong>Mutant protein (first 50 aa):</strong></p>
      <div class="mono" style="font-size:0.8rem;word-break:break-all;background:var(--bg-tertiary);padding:8px;border-radius:4px">${escapeHtml(comparison.altProtein.slice(0, 50))}${comparison.altProtein.length > 50 ? '...' : ''}</div>
    `;
    summaryCard.appendChild(proteinDiv);
  }
  container.appendChild(summaryCard);

  // Variant cards
  for (const variant of comparison.variants) {
    const card = el('div', `card variant-card ${variant.type}`);
    const badge = el('span', `variant-badge ${variant.type}`, variant.type.replace(/_/g, ' '));
    card.appendChild(badge);

    if (variant.refCodon && variant.altCodon) {
      const diffDiv = el('div', 'codon-diff');
      diffDiv.innerHTML = `
        <span class="codon-box ref">${escapeHtml(variant.refCodon)}</span>
        <span class="aa-change">${escapeHtml(variant.refName || variant.refAA || '')}</span>
        <span class="codon-arrow">&#8594;</span>
        <span class="codon-box alt">${escapeHtml(variant.altCodon)}</span>
        <span class="aa-change">${escapeHtml(variant.altName || variant.altAA || '')}</span>
      `;
      card.appendChild(diffDiv);
    }

    if (variant.grantham !== null && variant.grantham !== undefined) {
      const gDiv = el('p', 'mt-2');
      const catLabel = (variant.granthamCategory || '').replace(/_/g, ' ');
      gDiv.innerHTML = `<strong>Grantham distance:</strong> ${variant.grantham}${catLabel ? ' (' + escapeHtml(catLabel) + ')' : ''}`;
      card.appendChild(gDiv);
    }

    if (variant.hgvsC) {
      const posDiv = el('p');
      posDiv.innerHTML = `<strong>Variant:</strong> <span class="mono">${escapeHtml(variant.hgvsC)}</span> (nucleotide ${variant.cdsPosition}, codon ${variant.codonNumber})`;
      card.appendChild(posDiv);
    } else if (variant.position !== undefined) {
      const posDiv = el('p');
      posDiv.innerHTML = `<strong>Position:</strong> nucleotide ${variant.position + 1} (codon ${Math.floor(variant.position / 3) + 1})`;
      card.appendChild(posDiv);
    }

    const explDiv = el('div', 'variant-explanation');
    explDiv.textContent = variant.explanation;
    card.appendChild(explDiv);

    container.appendChild(card);
  }

  // Export button
  if (comparison.hasVariant) {
    const btnRow = el('div', 'btn-row');
    const exportBtn = el('button', 'btn', 'Export Variants (CSV)');
    exportBtn.addEventListener('click', () => {
      downloadFile(exportVariantsCSV(comparison), 'variants.csv', 'text/csv');
    });
    btnRow.appendChild(exportBtn);

    const reportBtn = el('button', 'btn', 'Generate Lab Report');
    reportBtn.addEventListener('click', () => {
      downloadFullLabReport('GeneLocus Variant Analysis Report');
    });
    btnRow.appendChild(reportBtn);
    container.appendChild(btnRow);
  }
}

// ---------------------------------------------------------------------------
// Inheritance & HWE Tab
// ---------------------------------------------------------------------------

function initGeneticsTab() {
  $('punnett-btn').addEventListener('click', runPunnett);
  $('hwe-btn').addEventListener('click', runHWE);

  // 1-click Punnett preset chips
  document.querySelectorAll('#punnett-presets .chip-btn').forEach((chip) => {
    chip.addEventListener('click', () => {
      $('punnett-parent1').value = chip.dataset.p1;
      $('punnett-parent2').value = chip.dataset.p2;
      if (chip.dataset.dom) {
        $('punnett-dominance').value = chip.dataset.dom;
      }
      runPunnett();
    });
  });

  // 1-click HWE preset chips
  document.querySelectorAll('#hwe-presets .chip-btn').forEach((chip) => {
    chip.addEventListener('click', () => {
      $('hwe-homodom').value = chip.dataset.hd;
      $('hwe-hetero').value = chip.dataset.he;
      $('hwe-homorec').value = chip.dataset.hr;
      runHWE();
    });
  });
}

function runPunnett() {
  const p1 = $('punnett-parent1').value.trim();
  const p2 = $('punnett-parent2').value.trim();
  const dominance = $('punnett-dominance').value;

  if (!p1 || !p2) {
    showToast('Please enter both parent genotypes.', 'error');
    return;
  }

  const options = {
    dominance,
    dominantPhenotype: 'Dominant',
    recessivePhenotype: 'Recessive',
    intermediatePhenotype: 'Intermediate',
  };

  // Route X-linked crosses BEFORE checking autosomal multi-locus length (> 2)
  const xLinkedRe = /^X[A-Za-z](?:X[A-Za-z]|Y)$/;
  const isXLinked = xLinkedRe.test(p1) || xLinkedRe.test(p2);

  if (!isXLinked && p1.length === p2.length && p1.length > 2 && p1.length % 2 === 0) {
    options.geneNames = [];
    for (let i = 0; i < p1.length; i += 2) {
      const dom = p1[i].toUpperCase();
      const rec = p1[i].toLowerCase();
      options.geneNames.push({
        dominant: dom,
        recessive: rec,
        dominantPhenotype: `Trait ${dom}`,
        recessivePhenotype: `trait ${rec}`,
        intermediatePhenotype: `Intermediate ${dom}`,
      });
    }
  }

  try {
    const result = punnettSquare(p1, p2, options);
    renderPunnett(result);
  } catch (e) {
    showToast('Error generating Punnett square: ' + e.message, 'error');
  }
}

function renderPunnett(result) {
  const container = $('punnett-output');
  container.innerHTML = '';

  // Build table
  const table = el('table', 'punnett-table');

  // Header row
  const thead = el('thead');
  const headerRow = el('tr');
  headerRow.appendChild(el('th', '', ''));
  for (const g of result.gametes2) {
    headerRow.appendChild(el('th', '', g));
  }
  thead.appendChild(headerRow);
  table.appendChild(thead);

  // Body
  const tbody = el('tbody');
  result.grid.forEach((row, i) => {
    const tr = el('tr');
    tr.appendChild(el('th', '', result.gametes1[i]));
    for (const cell of row) {
      const td = el('td');
      td.innerHTML = `${escapeHtml(cell.genotype)}<span class="pheno">${escapeHtml(cell.phenotype)}</span>`;
      tr.appendChild(td);
    }
    tbody.appendChild(tr);
  });
  table.appendChild(tbody);
  container.appendChild(wrapTable(table));

  // Phenotype ratios
  const ratioDiv = el('div', 'mt-2');
  ratioDiv.innerHTML = '<h3>Phenotype Ratios</h3>';

  const colors = ['#2563eb', '#3fb950', '#d29922', '#bc8cff', '#f85149', '#39c5cf'];
  const bar = el('div', 'ratio-bar');
  const legend = el('div', 'ratio-legend');

  result.phenotypeRatios.forEach((ratio, i) => {
    const color = colors[i % colors.length];
    const segment = el('div', 'ratio-segment');
    segment.style.width = ratio.percentage + '%';
    segment.style.background = color;
    segment.textContent = ratio.percentage.toFixed(0) + '%';
    segment.title = `${ratio.phenotype}: ${ratio.count}/${result.totalCells}`;
    bar.appendChild(segment);

    const item = el('div', 'legend-item');
    item.innerHTML = `<span class="legend-color" style="background:${color}"></span> ${escapeHtml(ratio.phenotype)}: ${ratio.count}/${result.totalCells} (${ratio.percentage}%)`;
    legend.appendChild(item);
  });

  ratioDiv.appendChild(bar);
  ratioDiv.appendChild(legend);
  container.appendChild(ratioDiv);

  // Genotype ratios
  const genoDiv = el('div', 'mt-2');
  genoDiv.innerHTML = '<h3>Genotype Ratios</h3>';
  const genoTable = el('table');
  genoTable.innerHTML = '<thead><tr><th>Genotype</th><th>Count</th><th>Fraction</th><th>Percentage</th></tr></thead>';
  const genoTbody = el('tbody');
  for (const g of result.genotypeRatios) {
    const row = el('tr');
    row.innerHTML = `<td class="mono">${escapeHtml(g.genotype)}</td><td>${g.count}</td><td>${g.fraction.toFixed(4)}</td><td>${g.percentage}%</td>`;
    genoTbody.appendChild(row);
  }
  genoTable.appendChild(genoTbody);
  genoDiv.appendChild(wrapTable(genoTable));
  container.appendChild(genoDiv);
}

function runHWE() {
  const homoDom = parseInt($('hwe-homodom').value, 10) || 0;
  const hetero = parseInt($('hwe-hetero').value, 10) || 0;
  const homoRec = parseInt($('hwe-homorec').value, 10) || 0;

  if (homoDom < 0 || hetero < 0 || homoRec < 0) {
    showToast('Genotype counts cannot be negative.', 'error');
    return;
  }

  if (homoDom + hetero + homoRec === 0) {
    showToast('Please enter observed genotype counts.', 'error');
    return;
  }

  const result = hardyWeinbergAnalysis(homoDom, hetero, homoRec);
  state.currentHWE = result;
  renderHWE(result);
}

function renderHWE(result) {
  const container = $('hwe-output');
  container.innerHTML = '';

  const hwe = result.hwe;

  // Formula display
  const formula = el('div', 'hwe-formula');
  formula.innerHTML = `p<sup>2</sup> + 2pq + q<sup>2</sup> = ${hwe.p2} + ${hwe.twoPQ} + ${hwe.q2} = <strong>${hwe.sum}</strong>`;
  container.appendChild(formula);

  // Stats grid
  const grid = el('div', 'hwe-grid');
  const items = [
    { label: 'p (dominant allele)', value: result.estimatedP },
    { label: 'q (recessive allele)', value: result.estimatedQ },
    { label: 'p^2 (homo dom)', value: hwe.p2 },
    { label: '2pq (heterozygous)', value: hwe.twoPQ },
    { label: 'q^2 (homo rec)', value: hwe.q2 },
    { label: 'Carrier frequency', value: hwe.carrierFrequency },
  ];
  for (const item of items) {
    const div = el('div', 'stat-item');
    div.appendChild(el('div', 'stat-value', String(item.value)));
    div.appendChild(el('div', 'stat-label', item.label));
    grid.appendChild(div);
  }
  container.appendChild(grid);

  // Observed vs Expected table
  const table = el('table', 'mt-2');
  table.innerHTML = '<thead><tr><th>Genotype</th><th>Observed</th><th>Expected (HWE)</th><th>Chi-square Contribution</th></tr></thead>';
  const tbody = el('tbody');
  const genotypes = ['Homozygous Dominant', 'Heterozygous', 'Homozygous Recessive'];
  const observed = [result.observed.homoDom, result.observed.hetero, result.observed.homoRec];
  const expected = [result.expected.homoDom, result.expected.hetero, result.expected.homoRec];

  for (let i = 0; i < 3; i++) {
    const row = el('tr');
    const contrib = result.chiSquare.contributions[i];
    row.innerHTML = `<td>${genotypes[i]}</td><td>${observed[i]}</td><td>${expected[i].toFixed(2)}</td><td>${contrib.contribution.toFixed(4)}</td>`;
    tbody.appendChild(row);
  }
  table.appendChild(tbody);
  container.appendChild(wrapTable(table));

  // Chi-square result
  const chiDiv = el('div', `chi-result ${result.chiSquare.significant ? 'significant' : 'not-significant'}`);
  chiDiv.innerHTML = `
    <p><strong>Chi-square test for Hardy-Weinberg Equilibrium</strong></p>
    <p>chi^2 = <strong>${result.chiSquare.chiSquare}</strong>, df = <strong>${result.chiSquare.degreesOfFreedom}</strong>, p-value = <strong>${result.chiSquare.pValueDisplay || result.chiSquare.pValue}</strong></p>
    <p>${escapeHtml(result.chiSquare.conclusion)}</p>
  `;
  container.appendChild(chiDiv);

  // Export button
  const btnRow = el('div', 'btn-row');
  const exportBtn = el('button', 'btn', 'Export HWE (CSV)');
  exportBtn.addEventListener('click', () => {
    downloadFile(exportHWECSV(result), 'hwe-analysis.csv', 'text/csv');
  });
  btnRow.appendChild(exportBtn);
  container.appendChild(btnRow);
}

// ---------------------------------------------------------------------------
// Guided Demo
// ---------------------------------------------------------------------------

function initGuidedDemo() {
  $('guided-demo-btn').addEventListener('click', () => {
    const demo = PRESET_LIST[state.guidedDemoIndex % PRESET_LIST.length];
    state.guidedDemoIndex++;

    const preset = getPreset(demo.id);
    if (!preset) return;

    switchToTab(demo.tab);

    if (demo.tab === 'sequence' || demo.tab === 'restriction') {
      $('seq-input').value = preset.sequence;
      $('restriction-input').value = preset.sequence;
      if (demo.tab === 'sequence') {
        analyzeSequence();
        findOrfsAndRender();
      } else {
        // Auto-select enzymes for GFP plasmid
        if (preset.enzymes) {
          document.querySelectorAll('#enzyme-checkboxes input').forEach((cb) => {
            cb.checked = preset.enzymes.includes(cb.value);
          });
        }
        if (preset.circular) {
          document.querySelector('input[name="topology"][value="circular"]').checked = true;
        }
        runDigest();
      }
    } else if (demo.tab === 'variants') {
      if (preset.reference) {
        $('variant-ref-input').value = preset.reference;
        $('variant-alt-input').value = preset.sequence;
      }
      runVariantComparison();
    } else if (demo.tab === 'genetics') {
      if (preset.hweExample) {
        $('hwe-homodom').value = preset.hweExample.observed.CC;
        $('hwe-hetero').value = preset.hweExample.observed.CT;
        $('hwe-homorec').value = preset.hweExample.observed.TT;
        runHWE();
      }
    }

    // Show a toast
    showToast(`Loaded demo: ${demo.name}`);
  });
}

function showToast(message, type = 'info') {
  const existing = document.querySelector('.toast');
  if (existing) existing.remove();
  const toast = el('div', type === 'error' ? 'toast toast-error' : 'toast', message);
  toast.setAttribute('role', type === 'error' ? 'alert' : 'status');
  document.body.appendChild(toast);
  setTimeout(() => { toast.remove(); }, 3200);
}

// ---------------------------------------------------------------------------
// Pre-populate all tabs for immediate first-10-seconds experience
// ---------------------------------------------------------------------------

function preloadInitialState() {
  // 1. Sequence & ORFs tab: HBB reference + ORFs
  const hbbRef = getPreset('hbb_reference');
  if (hbbRef) {
    $('seq-input').value = hbbRef.sequence;
    analyzeSequence();
    findOrfsAndRender();
  }

  // 2. Restriction Digest tab: GFP plasmid (circular, EcoRI + BamHI)
  const gfp = getPreset('gfp_plasmid');
  if (gfp) {
    $('restriction-input').value = gfp.sequence;
    if (gfp.enzymes) {
      document.querySelectorAll('#enzyme-checkboxes input').forEach((cb) => {
        cb.checked = gfp.enzymes.includes(cb.value);
      });
    }
    const topo = document.querySelector(`input[name="topology"][value="${gfp.circular ? 'circular' : 'linear'}"]`);
    if (topo) topo.checked = true;
    runDigest();
  }

  // 3. Variant Effect Lab tab: HBB sickle-cell (Glu6Val)
  const sickle = getPreset('hbb_sickle');
  if (sickle) {
    $('variant-ref-input').value = sickle.reference;
    $('variant-alt-input').value = sickle.sequence;
    runVariantComparison();
  }

  // 4. Inheritance & HWE tab: Aa x Aa Punnett + 490/420/90 HWE
  $('punnett-parent1').value = 'Aa';
  $('punnett-parent2').value = 'Aa';
  runPunnett();
  $('hwe-homodom').value = '490';
  $('hwe-hetero').value = '420';
  $('hwe-homorec').value = '90';
  runHWE();
}

// ---------------------------------------------------------------------------
// Initialize
// ---------------------------------------------------------------------------

function init() {
  initTheme();
  initTabs();
  initSequenceTab();
  initRestrictionTab();
  initVariantsTab();
  initGeneticsTab();
  initGuidedDemo();

  const labReportBtn = $('lab-report-btn');
  if (labReportBtn) {
    labReportBtn.addEventListener('click', () => downloadFullLabReport('GeneLocus Lab Report'));
  }

  preloadInitialState();

  if ('serviceWorker' in navigator && (location.protocol === 'https:' || location.hostname === 'localhost' || location.hostname === '127.0.0.1')) {
    navigator.serviceWorker.register('./sw.js').catch(() => {});
  }
}

if (document.readyState === 'loading') {
  document.addEventListener('DOMContentLoaded', init);
} else {
  init();
}
