# obesity-gene-prediction

Predicting the single-cell transcriptomic response to **held-out single-gene
perturbations** in differentiating human adipocytes (fat cells), using the
Broad Institute × CrunchDAO *Obesity ML Challenge* data.

> Portfolio reproduction of the challenge (the official competition ran
> Dec 2025 – Apr 2026). This repo is a complete, self-contained analysis,
> not a live submission.

## Why this matters
Adipocytes can shift between energy-**storing** and energy-**burning** states.
By knocking out genes one at a time with CRISPR and measuring the single-cell
RNA-seq response, researchers map which genes drive that switch. There are
~20,000 genes — too many to test in the lab — so the task is to **train on the
perturbations we have measured and predict the response of genes we haven't.**

## Data
- Source: Broad Institute (Eric & Wendy Schmidt Center) × CrunchDAO, Crunch 1.
- Format: AnnData `.h5ad` (`obesity_challenge_1.h5ad`), not committed (see `.gitignore`).
- Key fields:
  - `adata.X` — normalized expression (per-cell sum 100k, then `log2(1+x)`)
  - `adata.layers['counts']` — raw counts
  - `adata.obs['gene']` — perturbed target gene; `NC` = non-targeting control
  - `adata.obs[pre_adipo|adipo|lipo|other]` — cell-state program flags
- Scale: 157 perturbed genes (150 transcription factors), day-14 adipocytes.

## Tech stack
Python · scanpy / anndata · pandas · numpy · scikit-learn · matplotlib / seaborn

## How to run
```bash
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
# download obesity_challenge_1.h5ad from CrunchDAO into ./data/
python src/01_explore.py
```

## Results
_TODO: add EDA figures, baseline score, and final model comparison here._

## What I learned / conclusions
_TODO: summarize findings (which genes/programs were hardest to predict, what
features helped, limitations)._
