# bioground — Bio-AI Verification, Evals & Reliability Tooling

Static-deployable interactive verification hub for Shashank Singhal's open bio-AI verification stack:

- **Live Browser Pre-Flight Linter & Cross-Engine Compiler** (`src/verifier.js`): validates Chai-1 FASTA + restraints CSV, Boltz-2 YAML, AlphaFold 3 JSON, and raw mmCIF excerpts entirely client-side with 1-click real structural biology traps (`6OIM`, `1ATP`, `4OO8`, `1IEP`, `3OG7`, Chai-1 sequential chain drop) and live compilation across all 4 co-folding engines.
- **Interactive `proteinground` Eval v3 Explorer** (`src/data/eval-v3.json`): real multi-model (`Claude Opus 5.5` and `Claude Haiku 5.5`) unprimed ablation comparing `proteinground` v0.3 vs. a thin raw-API wrapper (`naive_tools`) vs. `closed_book`, with family-by-family validation sliders and verbatim side-by-side failure transcripts.
- **Unified Open-Source Stack & Computational Biology Study**: `proteinground` v0.3, `foldground` v0.1, `chai-ground`, verified upstream frontier bio-AI PR packages, and the reproducible `PPP2R2B` isoform & PP2A holoenzyme 3D structural audit.
- **Two Empirical Technical Essays** (`src/articles/`).

## Local preview & tests

```bash
# Run client-side verifier unit tests (zero dependencies, Node >= 20)
node --test tests/verifier.test.mjs

# Refresh Eval v3 JSON directly from proteinground run artifacts
python3 scripts/export_eval_v3.py

# Serve locally at http://localhost:4380
npm run serve
```

## Deploy

Zero build step required — deploy `src/` directly to Netlify (`netlify.toml` included), Cloudflare Pages, Vercel, or GitHub Pages.
