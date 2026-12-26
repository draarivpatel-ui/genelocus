# GeneLocus

Offline-first DNA Sequence, ORF, Restriction-Map & Genetic Variant Effect Workbench.

Built for the GenomeX hackathon (https://genomex.devpost.com/).

Live demo: https://aariv.xyz/genelocus/

Repo: https://github.com/draarivpatel-ui/genelocus

## What It Does

GeneLocus is a fully client-side bioinformatics workbench that runs entirely in the browser with zero external dependencies. No servers, no CDNs, no network requests. All computation happens locally using vanilla ES modules.

### Features

**Sequence & ORFs Tab**
- FASTA parser (single and multi-record)
- Complement, reverse-complement, and RNA transcription display panel
- GC content and sliding-window GC% profile with SVG chart
- Melting temperature (Tm): Wallace rule for <14 nt, nearest-neighbor SantaLucia 1998 with salt correction for >=14 nt
- Full 64-codon standard genetic code translation across all 6 reading frames (translating through stop codons)
- ORF finder (ATG to TAA/TAG/TGA) with exact coordinates on both strands
- Protein molecular weight calculation
- Codon usage table with relative synonymous codon usage (RSCU) column and CSV export

**Restriction Digest & Gel Tab**
- 16 canonical Type II restriction enzymes (EcoRI, BamHI, HindIII, NotI, XhoI, SalI, PstI, KpnI, SacI, SmaI, EcoRV, NdeI, NheI, SpeI, BglII, XbaI)
- Exact cut offsets with 5' overhang, 3' overhang, and blunt cutters
- Linear and circular (plasmid) digest fragment calculator, including origin-spanning sites and deduplicated cut coordinates
- Interactive SVG restriction map (linear and circular viewBox layouts) with viewport-clamped hover tooltips and click-to-highlight
- Log-linear virtual agarose gel electrophoresis simulator with ladder

**Variant Effect Lab Tab**
- Compares reference vs mutant coding sequences
- Classifies variants as: Synonymous (Silent), Missense (4-tier Grantham severity: conservative, moderately conservative, moderately radical, radical), Nonsense (Premature Stop), Stop-Loss, In-Frame Indel, or Frameshift
- Verified Grantham (1974) Table 2 distance matrix for missense severity assessment
- 1-based CDS variant coordinates (e.g. `c.20A>T`, codon 7) with plain-language educational explanations
- Color-coded codon/amino-acid alignment diff

**Inheritance & HWE Tab**
- Punnett square generator: monohybrid, dihybrid, complete dominance, incomplete dominance, codominance, X-linked, with dynamic allele inference, locus count validation, and 1-click quick-cross chips
- Hardy-Weinberg equilibrium calculator (p^2 + 2pq + q^2 = 1)
- Pearson chi-square goodness-of-fit test with accurate p-values via the upper regularized incomplete gamma function Q(df/2, chi2/2)
- Allele frequency estimation from observed genotype counts

**Presets, Offline Support & Export**
- 5 guided demo steps covering all 4 tabs across 4 curated biological case studies: Beta-Globin (HBB) Reference & Sickle-Cell (Glu6Val), EGFP Plasmid Digest (3,432 bp with synthetic vector backbone), BRCA1 N-terminal CDS (NCBI NM_007294.4) Frameshift Demo, and Lactase Persistence (GRCh38 MCM6 intron 13 rs4988235) Hardy-Weinberg study
- Cache-first service worker (`sw.js`) for full offline reload
- FASTA, CSV (ORFs, codon usage, digest, variants, HWE), JSON export
- Header Lab Report button generating a printable HTML lab report across all 5 analysis sections
- Instant preloaded results on every tab plus 1-click Guided Demo

## Tech Stack

- Pure HTML5, CSS3, and vanilla JavaScript (ES modules)
- SVG for all visualizations (GC chart, linear/circular restriction map, virtual gel)
- Minimal cache-first service worker (`sw.js`) for offline reload
- Zero external runtime dependencies
- Zero CDNs, zero external fonts, zero network requests
- Node.js built-in test runner (`node --test`) for 523 deterministic unit tests and 31 build checks

## Project Structure

```
genelocus-genomex/
  index.html              Main application shell
  styles.css              Light/dark theme stylesheet with mobile layout
  sw.js                   Cache-first service worker for offline reload
  LICENSE                 MIT License
  js/
    app.js                UI controller and event wiring
  src/
    engine/
      sequence.js         DNA/RNA analysis, ORF finder, Tm, GC, codon usage
      restriction.js      Enzyme library, digest, virtual gel
      variants.js         SNP/indel classification, Grantham distance
      genetics.js         Punnett squares, Hardy-Weinberg, chi-square
      presets.js          Curated educational presets (HBB, EGFP, BRCA1, LCT)
      export.js           FASTA/CSV/JSON export, lab report generator
  tests/
    sequence.test.js      Sequence engine tests
    restriction.test.js   Restriction engine tests
    variants.test.js      Variant classification tests
    genetics.test.js      Genetics engine tests
    presets.test.js       Presets and export tests
  scripts/
    check.js              Build verification script (31 checks)
  package.json
  .nojekyll               (0 bytes, for GitHub Pages)
```

## Running Locally

The app uses ES modules, which require a local HTTP server (opening `index.html` directly via `file://` will not work due to CORS restrictions on module imports).

```bash
# Option 1: Python
python3 -m http.server 8000

# Option 2: Node.js
npx serve .
```

Then open http://localhost:8000 in your browser.

For the test suite and verification:

```bash
npm test        # Run 523 deterministic unit tests
npm run check   # Run 31 build verification checks (syntax, URLs, paths, dashes, git hygiene)
```

Requires Node.js >= 18.0.0 for tests. The application itself runs in any modern browser without Node.js.

## Testing

523 deterministic unit tests and 31 build checks covering:

- All 64 codons in the standard genetic code and full-frame 6-frame translation across stop codons
- Reverse-complement involution (rc(rc(s)) == s)
- Exact ORF coordinates on forward and reverse strands
- Linear vs circular digest fragment sums (sum(fragments) == seq.length), origin-spanning circular sites, and cut deduplication
- Exact SNP classifications (synonymous, missense, nonsense, stop-loss, in-frame indel, frameshift) and 1-based CDS notation (c.20A>T, codon 7)
- Sickle-cell GAG->GTG (Glu->Val) classification
- Hardy-Weinberg p^2 + 2pq + q^2 = 1
- Chi-square p-values via accurate incomplete gamma (chi2=0.01/df=1 -> p~0.9203, chi2=3.841/df=1 -> p~0.050, chi2=6.635/df=1 -> p~0.010)
- AT/GC/ambiguous base percentages with ambiguous bases (ACGTNNNN -> 25% AT, 25% GC, 50% N)
- Punnett square ratios (3:1, 1:2:1, 9:3:3:1, X-linked), dynamic non-A alleles (Tt x Tt, Bb x Bb, XHXh x XhY), and mismatched locus validation
- Grantham (1974) Table 2 distance matrix symmetry and exact values
- RSCU calculations
- FASTA round-tripping and CSV/JSON/lab report exports
- Preset sequence authenticity (HBB CDS, 3,432 bp EGFP plasmid, NCBI NM_007294.4 BRCA1 CDS, GRCh38 MCM6 intron 13 rs4988235)

Zero `Math.random()` anywhere in engine or tests. Fully deterministic.

## AI-Assisted Development Disclosure

This project was built with AI assistance (AI coding assistants) under direct human supervision. All architecture decisions, feature requirements, bioinformatics algorithms, and quality standards were specified by the human developer. The AI agent wrote code under human direction, and all code was reviewed and tested by the human developer. The codebase runs fully offline with zero external dependencies.

## License

MIT. See the `LICENSE` file for details.

## Educational Use Only

GeneLocus is an educational tool for learning bioinformatics and genetics concepts. It is not intended for clinical diagnosis or medical use.
