# GeneLocus: Devpost Submission Pack

**Hackathon:** GenomeX (https://genomex.devpost.com/)
**Deadline:** December 26, 2026
**Team:** draarivpatel-ui

---

## Project Name

GeneLocus

## Tagline

Offline-first DNA Sequence, ORF, Restriction-Map & Genetic Variant Effect Workbench

## Elevator Pitch

GeneLocus is a fully client-side bioinformatics workbench that runs entirely in the browser with zero external dependencies. It combines DNA sequence analysis, ORF finding, restriction digest simulation, variant effect prediction, and Mendelian genetics into a single offline-first web application with cache-first offline reload (`sw.js`). No servers, no CDNs, no network requests. All 523 unit tests and 31 build checks pass deterministically.

## The Problem

Existing bioinformatics tools either require expensive software licenses, constant internet connectivity, or complex command-line interfaces. Students and educators need a free, accessible, offline-capable tool for learning DNA analysis, genetics, and molecular biology concepts.

## Our Solution

GeneLocus runs 100% client-side using vanilla JavaScript ES modules. Every computation happens locally in the browser. The application works offline, loads instantly, and respects user privacy (no data ever leaves the machine).

### Key Features

1. **Sequence Analysis**: FASTA parsing, complement/reverse-complement/RNA transcription panel, full-frame 6-frame translation across stop codons, ORF finding, GC content profiling, melting temperature (Wallace rule + SantaLucia 1998 nearest-neighbor), codon usage with RSCU column and CSV export

2. **Restriction Digest**: 16 canonical Type II enzymes, linear and circular digest (including origin-spanning sites and cut deduplication), interactive linear/circular SVG restriction maps with viewport-clamped hover tooltips and click-to-highlight, log-linear virtual gel electrophoresis

3. **Variant Effect Prediction**: Classifies SNPs and indels as synonymous, missense (4-tier severity via verified Grantham 1974 Table 2 distance), nonsense, stop-loss, in-frame indel, or frameshift, with 1-based CDS coordinates (`c.20A>T`, codon 7) and plain-language explanations

4. **Population Genetics**: Punnett squares (monohybrid, dihybrid, X-linked, incomplete dominance, codominance) with dynamic allele inference, locus validation, and 1-click quick-cross chips; Hardy-Weinberg equilibrium and chi-square goodness-of-fit testing via the incomplete gamma function

5. **Educational Presets**: Beta-Globin (HBB) Reference & Sickle-Cell (Glu6Val), 3,432 bp EGFP plasmid digest, NCBI NM_007294.4 BRCA1 N-terminal CDS frameshift demo, and GRCh38 MCM6 intron 13 (rs4988235) lactase persistence HWE study

6. **Export**: FASTA, CSV (ORFs, codon usage, digest, variants, HWE), JSON, and header Lab Report button generating a full printable HTML lab report

## Technology

- Pure HTML5, CSS3, vanilla JavaScript (ES modules)
- SVG for all data visualization
- Cache-first service worker (`sw.js`) for true offline reload
- Zero external runtime dependencies
- Zero CDNs, zero external fonts, zero network requests
- Node.js built-in test runner for 523 deterministic unit tests and 31 build checks
- Light and dark theme support with mobile responsiveness

## Verification

| Metric | Value |
|--------|-------|
| Unit tests | 523 passing, 0 failing |
| Build checks | 31 passing, 0 failing |
| Test framework | node --test (Node.js built-in) |
| External runtime URLs | 0 |
| Math.random() calls | 0 |
| Restriction enzymes | 16 |
| Codons covered | 64 (all) |
| Reading frames | 6 |
| Guided demo steps | 5 (covering all 4 tabs) |
| JS files passing node --check | 14 (all) |
| Em/en dashes in docs | 0 |
| Absolute filesystem paths in tracked files | 0 |

## How to Run

**Live demo:** https://aariv.xyz/genelocus/
**Repo:** https://github.com/draarivpatel-ui/genelocus

**Local development:** The app uses ES modules, which require a local HTTP server:

```bash
python3 -m http.server 8000
# or: npx serve .
```

Then open http://localhost:8000 in your browser.

For tests: `npm test` (requires Node.js >= 18)
For verification: `npm run check`

## AI-Assisted Development Disclosure

This project was built with AI assistance (AI coding assistants) under direct human supervision. All architecture decisions, feature requirements, bioinformatics algorithms, and quality standards were specified by the human developer. The AI agent wrote code under human direction. All code was reviewed, tested (523 unit tests, 31 build checks), and verified by the human developer. The codebase runs fully offline with zero external dependencies.

## What Makes GeneLocus Different

- **True offline-first**: Every computation is local, backed by a minimal cache-first service worker (`sw.js`) for offline reload. No external network requests at all.
- **Educational focus**: Plain-language explanations for variant effects, designed for students and educators
- **Deterministic**: Zero randomness. Same input always produces same output. Critical for education and reproducibility.
- **Comprehensive**: Sequence analysis + restriction digest + variant prediction + population genetics in one tool, with all 4 tabs live on load
- **Tested**: 523 unit tests with exact expected values and 31 automated build checks
- **Accurate statistics**: Chi-square p-values computed via the upper regularized incomplete gamma function, not lookup-table interpolation

## Future Roadmap

- Additional restriction enzymes
- Protein structure visualization
- More genetic code tables (mitochondrial, etc.)
- CRISPR guide RNA design
- Comparative genomics tools

## License

MIT. See the `LICENSE` file for details.
