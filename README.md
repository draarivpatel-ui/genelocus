# GeneLocus

Offline-first DNA Sequence, ORF, Restriction-Map & Genetic Variant Effect Workbench.

Built for the GenomeX hackathon (https://genomex.devpost.com/).

Live demo: https://aariv.xyz/genelocus/

## What It Does

GeneLocus is a fully client-side bioinformatics workbench that runs entirely in the browser with zero external dependencies. No servers, no CDNs, no network requests. All computation happens locally using vanilla ES modules.

### Features

**Sequence & ORFs Tab**
- FASTA parser (single and multi-record)
- Complement, reverse-complement, and RNA transcription display panel
- GC content and sliding-window GC% profile with SVG chart
- Melting temperature (Tm): Wallace rule for <14 nt, nearest-neighbor SantaLucia 1998 with salt correction for >=14 nt
- Full 64-codon standard genetic code translation across all 6 reading frames
- ORF finder (ATG to TAA/TAG/TGA) with exact coordinates on both strands
- Protein molecular weight calculation
- Codon usage table with relative synonymous codon usage (RSCU) column

**Restriction Digest & Gel Tab**
- 16 canonical Type II restriction enzymes (EcoRI, BamHI, HindIII, NotI, XhoI, SalI, PstI, KpnI, SacI, SmaI, EcoRV, NdeI, NheI, SpeI, BglII, XbaI)
- Exact cut offsets with 5' overhang, 3' overhang, and blunt cutters
- Linear and circular (plasmid) digest fragment calculator
- Interactive SVG restriction map with hover tooltips and click-to-highlight
- Log-linear virtual agarose gel electrophoresis simulator with ladder

**Variant Effect Lab Tab**
- Compares reference vs mutant coding sequences
- Classifies variants as: Synonymous (Silent), Missense (Conservative vs Radical via Grantham distance), Nonsense (Premature Stop), Stop-Loss, In-Frame Indel, or Frameshift
- Grantham distance matrix (1974) for missense severity assessment
- Plain-language educational explanations for high school students
- Color-coded codon/amino-acid alignment diff

**Inheritance & HWE Tab**
- Punnett square generator: monohybrid, dihybrid, complete dominance, incomplete dominance, codominance, X-linked
- Hardy-Weinberg equilibrium calculator (p^2 + 2pq + q^2 = 1)
- Pearson chi-square goodness-of-fit test with accurate p-values via the upper regularized incomplete gamma function Q(df/2, chi2/2)
- Allele frequency estimation from observed genotype counts

**Presets & Export**
- 4 curated educational presets: Beta-Globin Sickle-Cell (Glu6Val), GFP Plasmid Digest, BRCA1 Frameshift (illustrative N-terminal excerpt), Lactase Persistence & Hardy-Weinberg
- FASTA, CSV, JSON export
- Printable HTML lab report generator
- 1-click Guided Demo that cycles through all presets

## Tech Stack

- Pure HTML5, CSS3, and vanilla JavaScript (ES modules)
- SVG for all visualizations (GC chart, restriction map, virtual gel)
- Zero external runtime dependencies
- Zero CDNs, zero external fonts, zero network requests
- Node.js built-in test runner (`node --test`) for 463 deterministic unit tests

## Project Structure

```
genelocus-genomex/
  index.html              Main application shell
  styles.css              Light/dark theme stylesheet
  LICENSE                 MIT License
  js/
    app.js                UI controller and event wiring
  src/
    engine/
      sequence.js         DNA/RNA analysis, ORF finder, Tm, GC, codon usage
      restriction.js      Enzyme library, digest, virtual gel
      variants.js         SNP/indel classification, Grantham distance
      genetics.js         Punnett squares, Hardy-Weinberg, chi-square
      presets.js          4 curated educational presets
      export.js           FASTA/CSV/JSON export, lab report generator
  tests/
    sequence.test.js      Sequence engine tests
    restriction.test.js   Restriction engine tests
    variants.test.js      Variant classification tests
    genetics.test.js      Genetics engine tests
    presets.test.js       Presets and export tests
  scripts/
    check.js              Build verification script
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
npm test        # Run 463 deterministic unit tests
npm run check   # Run build verification (syntax, URLs, paths, dashes)
```

Requires Node.js >= 18.0.0 for tests. The application itself runs in any modern browser without Node.js.

## Testing

463 deterministic unit tests covering:

- All 64 codons in the standard genetic code
- Reverse-complement involution (rc(rc(s)) == s)
- Exact ORF coordinates on forward and reverse strands
- Linear vs circular digest fragment sums (sum(fragments) == seq.length)
- Exact SNP classifications (synonymous, missense, nonsense, frameshift)
- Sickle-cell GAG->GTG (Glu->Val) classification
- Hardy-Weinberg p^2 + 2pq + q^2 = 1
- Chi-square p-values via accurate incomplete gamma (chi2=0.01/df=1 -> p~0.9203, chi2=3.841/df=1 -> p~0.050, chi2=6.635/df=1 -> p~0.010)
- AT/GC/ambiguous base percentages with ambiguous bases (ACGTNNNN -> 25% AT, 25% GC, 50% N)
- Punnett square ratios (3:1, 1:2:1, 9:3:3:1, X-linked)
- Grantham distance matrix symmetry and known values
- RSCU calculations
- FASTA round-tripping
- Preset integrity and accurate labeling

Zero `Math.random()` anywhere in engine or tests. Fully deterministic.

## AI-Assisted Development Disclosure

This project was built with AI assistance (Mistral Vibe, an AI coding agent) under direct human supervision. All architecture decisions, feature requirements, bioinformatics algorithms, and quality standards were specified by the human developer. The AI agent wrote code under human direction, and all code was reviewed and tested by the human developer. The codebase runs fully offline with zero external dependencies.

## License

MIT. See the `LICENSE` file for details.

## Educational Use Only

GeneLocus is an educational tool for learning bioinformatics and genetics concepts. It is not intended for clinical diagnosis or medical use.
