"""
01_explore.py — First-pass exploration of the Broad x CrunchDAO obesity
single-cell perturbation dataset (Crunch 1).

Goal: load the .h5ad, understand its structure, and produce a few sanity-check
summaries/plots BEFORE any modeling. Run this first.

Setup:
  - Download `obesity_challenge_1.h5ad` from CrunchDAO into ./data/
  - (optional) `signature_genes.csv` into ./data/ for cell-state signatures

Schema reminder (from the competition docs):
  adata.X                  -> 已经归一化+取过对数的表达量
  adata.layers['counts']   -> 原始没处理过的计数
  adata.obs['gene']        -> 每个细胞被敲掉了哪个基因,'NC' = 对照组(啥都没敲)
  adata.obs[pre_adipo/adipo/lipo/other] -> 脂肪细胞分化的不同状态
  adata.var                -> gene metadata (index = gene names)
"""

from pathlib import Path

import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt

DATA = Path("data/obesity_challenge_1.h5ad") #data指向数据集的路径
FIG = Path("figures") #FIG指向图形输出的路径
FIG.mkdir(exist_ok=True) #如果FIG目录不存在，则创建该目录；如果存在，则不执行任何操作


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
        #提取每个细胞敲除的基因
        genes = adata.obs["gene"]
        #分析上述敲除的基因是不是空白对照组
        n_ctrl = int((genes == "NC").sum())
        #统计不同的敲除基因数量
        print(f"\n# distinct perturbations (incl. NC): {genes.nunique()}")
        #统计空白对照组的数量和占比
        print(f"# control (NC) cells: {n_ctrl}  ({n_ctrl / len(genes):.1%})")
        #统计每个敲除基因的细胞数量，并输出前10个数量最多的敲除基因
        print("\nTop 10 perturbations by cell count:")
        print(genes.value_counts().head(10))

    # cell-state program flags
    state_cols = [c for c in ("pre_adipo", "adipo", "lipo", "other") if c in adata.obs]
    if state_cols:     #如果这个列表非空(至少有一个状态列存在),才往下打印
        print("\n=== cell-state program flags ===")
        for col in state_cols:
            print(f"{col:>10}: {int(adata.obs[col].sum())} cells")
            #:>10 是排版格式,不是数量门槛!它的意思是"把这段文字右对齐,占满 10 个字符宽

    # --- expression matrix / layers ---
    print("\n=== X / layers ===")
    #确认X的类型和形状，以及layers中包含的键
    print("X dtype/shape:", adata.X.dtype, adata.X.shape)
    print("layers:", list(adata.layers.keys()))

    # --- quick plots ---
    #数每个基因有多少细胞
    if "gene" in adata.obs:
        counts_per_pert = adata.obs["gene"].value_counts()
        ax = counts_per_pert.plot(kind="hist", bins=40)
        ax.set_xlabel("cells per perturbation")
        ax.set_title("Cells per perturbation")
        plt.tight_layout()
        plt.savefig(FIG / "cells_per_perturbation.png", dpi=120)
        plt.close()
    #拿出原始计数(细胞×基因的大表),
    #.sum(axis=1) = 沿着"基因"方向横向加总,也就是每个细胞所有基因加起来 = 这个细胞总共测到多少(行话叫"库大小 library size")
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

#如果这个文件是被直接运行的,才执行 main()
if __name__ == "__main__":
    main()
