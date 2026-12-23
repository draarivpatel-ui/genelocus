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

GeneLocus is a fully client-side bioinformatics workbench that runs entirely in the browser with zero external dependencies. It combines DNA sequence analysis, ORF finding, restriction digest simulation, variant effect prediction, and Mendelian genetics into a single offline-first web application. No servers, no CDNs, no network requests. All 463 unit tests pass deterministically.

## The Problem

Existing bioinformatics tools either require expensive software licenses, constant internet connectivity, or complex command-line interfaces. Students and educators need a free, accessible, offline-capable tool for learning DNA analysis, genetics, and molecular biology concepts.

## Our Solution

GeneLocus runs 100% client-side using vanilla JavaScript ES modules. Every computation happens locally in the browser. The application works offline, loads instantly, and respects user privacy (no data ever leaves the machine).

### Key Features

1. **Sequence Analysis**: FASTA parsing, complement/reverse-complement/RNA transcription panel, 6-frame translation, ORF finding, GC content profiling, melting temperature (Wallace rule + SantaLucia 1998 nearest-neighbor), codon usage with RSCU column

2. **Restriction Digest**: 16 canonical Type II enzymes, linear and circular digest, interactive SVG restriction maps with hover tooltips and click-to-highlight, log-linear virtual gel electrophoresis

3. **Variant Effect Prediction**: Classifies SNPs and indels as synonymous, missense (conservative/radical via Grantham distance), nonsense, stop-loss, in-frame indel, or frameshift, with plain-language explanations

4. **Population Genetics**: Punnett squares (monohybrid, dihybrid, X-linked, incomplete dominance, codominance), Hardy-Weinberg equilibrium, chi-square goodness-of-fit testing with accurate p-values via the incomplete gamma function

5. **Educational Presets**: Sickle-cell anemia (Glu6Val), GFP plasmid digest, BRCA1 frameshift (illustrative N-terminal excerpt), lactase persistence HWE study

6. **Export**: FASTA, CSV, JSON, and printable HTML lab reports

## Technology

- Pure HTML5, CSS3, vanilla JavaScript (ES modules)
- SVG for all data visualization
- Zero external runtime dependencies
- Zero CDNs, zero external fonts, zero network requests
- Node.js built-in test runner for 463 deterministic unit tests
- Light and dark theme support

## Verification

| Metric | Value |
|--------|-------|
| Unit tests | 463 passing, 0 failing |
| Test framework | node --test (Node.js built-in) |
| External runtime URLs | 0 |
| Math.random() calls | 0 |
| Restriction enzymes | 16 |
| Codons covered | 64 (all) |
| Reading frames | 6 |
| Educational presets | 4 |
| JS files passing node --check | All |
| Em/en dashes in docs | 0 |
| Absolute filesystem paths in tracked files | 0 |

## How to Run

**Live demo:** https://aariv.xyz/genelocus/

**Local development:** The app uses ES modules, which require a local HTTP server:

```bash
python3 -m http.server 8000
# or: npx serve .
```

Then open http://localhost:8000 in your browser.

For tests: `npm test` (requires Node.js >= 18)
For verification: `npm run check`

## AI-Assisted Development Disclosure

This project was built with AI assistance (Mistral Vibe, an AI coding agent) under direct human supervision. All architecture decisions, feature requirements, bioinformatics algorithms, and quality standards were specified by the human developer. The AI agent wrote code under human direction. All code was reviewed, tested (463 unit tests), and verified by the human developer. The codebase runs fully offline with zero external dependencies.

## What Makes GeneLocus Different

- **True offline-first**: Not a PWA that caches API responses. Every computation is local. No network requests at all.
- **Educational focus**: Plain-language explanations for variant effects, designed for high school students
- **Deterministic**: Zero randomness. Same input always produces same output. Critical for education and reproducibility.
- **Comprehensive**: Sequence analysis + restriction digest + variant prediction + population genetics in one tool
- **Tested**: 463 unit tests with exact expected values, not snapshot tests
- **Accurate statistics**: Chi-square p-values computed via the upper regularized incomplete gamma function, not lookup-table interpolation

## Future Roadmap

- Additional restriction enzymes
- Protein structure visualization
- More genetic code tables (mitochondrial, etc.)
- CRISPR guide RNA design
- Comparative genomics tools

## License

MIT. See the `LICENSE` file for details.
