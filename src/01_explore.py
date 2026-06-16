"""
01_explore.py — First-pass exploration of the Broad x CrunchDAO obesity
single-cell perturbation dataset (Crunch 1).

Goal: load the .h5ad, understand its structure, and produce a few sanity-check
summaries/plots BEFORE any modeling. Run this first.

Setup:
  - Download `obesity_challenge_1.h5ad` from CrunchDAO into ./data/
  - (optional) `signature_genes.csv` into ./data/ for cell-state signatures

Schema reminder (from the competition docs):
  adata.X                  -> normalized expression (per-cell sum 100k, then log2(1+x))
  adata.layers['counts']   -> raw counts
  adata.obs['gene']        -> perturbed target gene; 'NC' = non-targeting control
  adata.obs[pre_adipo/adipo/lipo/other] -> cell-state program enrichment flags
  adata.var                -> gene metadata (index = gene names)
"""

from pathlib import Path

import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt

DATA = Path("data/obesity_challenge_1.h5ad")
FIG = Path("figures")
FIG.mkdir(exist_ok=True)


def main() -> None:
    if not DATA.exists():
        raise SystemExit(
            f"Dataset not found at {DATA}. "
            "Register on CrunchDAO and download obesity_challenge_1.h5ad into ./data/ first."
        )

    adata = sc.read_h5ad(DATA)
    print("=== AnnData object ===")
    print(adata)
    print("\nShape (cells x genes):", adata.shape)

    # --- per-cell metadata (obs) ---
    print("\n=== obs columns ===")
    print(list(adata.obs.columns))

    if "gene" in adata.obs:
        genes = adata.obs["gene"]
        n_ctrl = int((genes == "NC").sum())
        print(f"\n# distinct perturbations (incl. NC): {genes.nunique()}")
        print(f"# control (NC) cells: {n_ctrl}  ({n_ctrl / len(genes):.1%})")
        print("\nTop 10 perturbations by cell count:")
        print(genes.value_counts().head(10))

    # cell-state program flags
    state_cols = [c for c in ("pre_adipo", "adipo", "lipo", "other") if c in adata.obs]
    if state_cols:
        print("\n=== cell-state program flags ===")
        for col in state_cols:
            print(f"{col:>10}: {int(adata.obs[col].sum())} cells")

    # --- expression matrix / layers ---
    print("\n=== X / layers ===")
    print("X dtype/shape:", adata.X.dtype, adata.X.shape)
    print("layers:", list(adata.layers.keys()))

    # --- quick plots ---
    if "gene" in adata.obs:
        counts_per_pert = adata.obs["gene"].value_counts()
        ax = counts_per_pert.plot(kind="hist", bins=40)
        ax.set_xlabel("cells per perturbation")
        ax.set_title("Cells per perturbation")
        plt.tight_layout()
        plt.savefig(FIG / "cells_per_perturbation.png", dpi=120)
        plt.close()

    if "counts" in adata.layers:
        lib = np.asarray(adata.layers["counts"].sum(axis=1)).ravel()
        plt.hist(lib, bins=60)
        plt.xlabel("total raw counts per cell")
        plt.ylabel("# cells")
        plt.title("Library size distribution")
        plt.tight_layout()
        plt.savefig(FIG / "library_size.png", dpi=120)
        plt.close()

    print(f"\nDone. Figures written to {FIG}/")
    print("Next: define the prediction task and a control-mean baseline (02_baseline.py).")


if __name__ == "__main__":
    main()
