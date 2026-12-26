#!/usr/bin/env python3
"""
SINGLE-CELL RNA-SEQ ANALYSIS PLATFORM
====================================

A beginner-friendly, single-file pipeline for analysing single-cell RNA-seq data.

What it does
------------
1. Loads data from:
   - A 10x Genomics output folder containing matrix.mtx / features.tsv / barcodes.tsv
   - A 10x Genomics .h5 file
   - An AnnData .h5ad file
   - A CSV file with CELLS as rows and GENES as columns

2. Performs quality control (QC):
   - Counts genes detected in each cell
   - Counts total RNA/UMI counts in each cell
   - Estimates mitochondrial gene percentage
   - Filters low-quality cells and rarely detected genes

3. Normalises expression values and applies log transformation.
4. Selects highly variable genes.
5. Runs PCA, builds a neighbour graph, and calculates a UMAP embedding.
6. Groups similar cells into clusters using Leiden clustering.
7. Finds marker genes for each cluster.
8. Exports tables, plots, an AnnData result file, and a small SQLite database.

IMPORTANT
---------
- This is an educational analysis pipeline, not a clinical diagnostic tool.
- Use raw, non-negative gene-count data whenever possible.
- For CSV input, rows must represent cells and columns must represent genes.
- Gene names should be column headings in the CSV.
- The script does not identify biological cell types automatically. It finds
  clusters and marker genes; a researcher interprets those markers.

Install dependencies (in your terminal)
---------------------------------------
python -m pip install scanpy anndata pandas numpy scipy matplotlib leidenalg igraph

Example commands
----------------
10x folder:
python single_cell_platform.py --input "data/filtered_feature_bc_matrix" --out results

10x H5:
python single_cell_platform.py --input "data/filtered_feature_bc_matrix.h5" --out results

AnnData:
python single_cell_platform.py --input "data/sample.h5ad" --out results

CSV (cells in rows, genes in columns):
python single_cell_platform.py --input "data/expression.csv" --out results

Optional settings:
python single_cell_platform.py --input data/sample.h5ad --out results \\
    --min-genes 200 --min-cells 3 --max-mito 20 --hvg 2000 --resolution 0.8
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from scipy import sparse


# --------------------------- 1. INPUT ---------------------------------------

def load_data(input_path: Path) -> sc.AnnData:
    """Load 10x, h5ad, or CSV data and return an AnnData object."""
    print(f"\n[1/8] Loading data: {input_path}")

    if not input_path.exists():
        raise FileNotFoundError(f"Input path does not exist: {input_path}")

    suffix = input_path.suffix.lower()

    if input_path.is_dir():
        # A 10x folder usually contains matrix.mtx and barcode/feature files.
        adata = sc.read_10x_mtx(
            str(input_path),
            var_names="gene_symbols",
            make_unique=True,
            cache=False
        )
    elif suffix == ".h5":
        adata = sc.read_10x_h5(str(input_path))
        adata.var_names_make_unique()
    elif suffix == ".h5ad":
        adata = sc.read_h5ad(str(input_path))
        adata.var_names_make_unique()
    elif suffix == ".csv":
        # CSV convention used here: one cell per row, one gene per column.
        table = pd.read_csv(input_path, index_col=0)
        if table.empty:
            raise ValueError("The CSV file is empty.")
        if not all(pd.api.types.is_numeric_dtype(t) for t in table.dtypes):
            raise ValueError(
                "CSV must contain numeric expression values after the first "
                "cell-ID column. Check for text columns or misplaced headers."
            )
        values = table.to_numpy(dtype=np.float32)
        if np.any(~np.isfinite(values)):
            raise ValueError("CSV contains missing or infinite values.")
        if np.any(values < 0):
            raise ValueError("Expression counts cannot be negative.")
        adata = sc.AnnData(
            X=sparse.csr_matrix(values),
            obs=pd.DataFrame(index=table.index.astype(str)),
            var=pd.DataFrame(index=table.columns.astype(str))
        )
        adata.var_names_make_unique()
    else:
        raise ValueError(
            "Unsupported input. Use a 10x folder, .h5, .h5ad, or .csv file."
        )

    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("The dataset has zero cells or zero genes.")
    if adata.obs_names.has_duplicates:
        adata.obs_names_make_unique()
    if adata.var_names.has_duplicates:
        adata.var_names_make_unique()

    print(f"      Loaded {adata.n_obs:,} cells and {adata.n_vars:,} genes.")
    return adata


# --------------------------- 2. QUALITY CONTROL -----------------------------

def run_quality_control(
    adata: sc.AnnData,
    output_dir: Path,
    min_genes: int,
    min_cells: int,
    max_mito: float
) -> sc.AnnData:
    """Calculate QC statistics, create a QC plot, and filter the data."""
    print("\n[2/8] Performing quality control...")

    # Human mitochondrial genes commonly begin with MT-.
    # Mouse mitochondrial genes commonly begin with mt-.
    gene_names = adata.var_names.astype(str)
    adata.var["mt"] = gene_names.str.upper().str.startswith("MT-")

    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True
    )

    # Save QC measurements before filtering, so the user can inspect them.
    adata.obs.to_csv(output_dir / "cell_qc_metrics_before_filtering.csv")

    # A compact QC plot: each dot represents one cell.
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    axes[0].hist(adata.obs["total_counts"], bins=50)
    axes[0].set_title("Total counts per cell")
    axes[0].set_xlabel("Total counts")
    axes[1].hist(adata.obs["n_genes_by_counts"], bins=50)
    axes[1].set_title("Genes detected per cell")
    axes[1].set_xlabel("Number of genes")
    axes[2].hist(adata.obs["pct_counts_mt"], bins=50)
    axes[2].set_title("Mitochondrial percentage")
    axes[2].set_xlabel("Mitochondrial counts (%)")
    for ax in axes:
        ax.set_ylabel("Number of cells")
    fig.tight_layout()
    fig.savefig(output_dir / "01_quality_control.png", dpi=180)
    plt.close(fig)

    before_cells, before_genes = adata.n_obs, adata.n_vars

    # Remove cells with too few detected genes or too much mitochondrial RNA.
    keep_cells = (
        (adata.obs["n_genes_by_counts"] >= min_genes)
        & (adata.obs["pct_counts_mt"] <= max_mito)
    )
    adata = adata[keep_cells].copy()

    # Remove genes that are detected in fewer than min_cells cells.
    sc.pp.filter_genes(adata, min_cells=min_cells)

    print(
        f"      Cells: {before_cells:,} -> {adata.n_obs:,}; "
        f"genes: {before_genes:,} -> {adata.n_vars:,}"
    )

    if adata.n_obs < 3 or adata.n_vars < 3:
        raise ValueError(
            "Too few cells or genes remain after QC. Try less strict QC "
            "thresholds or check that the input file is correct."
        )

    adata.obs.to_csv(output_dir / "cell_qc_metrics_after_filtering.csv")
    return adata


# --------------------------- 3. NORMALISATION -------------------------------

def normalise_data(adata: sc.AnnData) -> sc.AnnData:
    """Normalise each cell to a common total and log-transform the values."""
    print("\n[3/8] Normalising expression values...")

    # Keep the filtered raw counts in a layer for later reference.
    adata.layers["counts"] = adata.X.copy()

    # Scale each cell to 10,000 total counts, then apply log(1 + x).
    sc.pp.normalize_total(adata, target_sum=10_000)
    sc.pp.log1p(adata)

    # Save the log-normalised values as .raw for marker-gene testing.
    adata.raw = adata.copy()
    return adata


# --------------------------- 4. VARIABLE GENES ------------------------------

def select_variable_genes(adata: sc.AnnData, hvg_count: int) -> sc.AnnData:
    """Select genes whose expression varies strongly across cells."""
    print("\n[4/8] Selecting highly variable genes...")

    number_to_select = min(hvg_count, adata.n_vars)
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=number_to_select,
        flavor="seurat"
    )

    selected = int(adata.var["highly_variable"].sum())
    print(f"      Selected {selected:,} highly variable genes.")
    if selected < 2:
        raise ValueError(
            "Not enough highly variable genes were found. Check the dataset "
            "or increase the number of genes/cells available."
        )
    return adata


# --------------------------- 5. PCA -----------------------------------------

def run_pca(adata: sc.AnnData, requested_components: int) -> sc.AnnData:
    """Compress gene-expression patterns into principal components."""
    print("\n[5/8] Running PCA...")

    # PCA uses the selected variable genes. zero_center=False avoids forcing
    # a potentially large sparse expression matrix into dense memory.
    max_components = min(
        requested_components,
        adata.n_obs - 1,
        int(adata.var["highly_variable"].sum()) - 1
    )
    if max_components < 2:
        raise ValueError("Not enough data for PCA; need at least 3 cells/genes.")

    sc.tl.pca(
        adata,
        n_comps=max_components,
        use_highly_variable=True,
        zero_center=False,
        svd_solver="arpack"
    )
    return adata


# --------------------------- 6. CELL CLUSTERS + UMAP ------------------------

def cluster_cells(
    adata: sc.AnnData,
    resolution: float,
    neighbours: int
) -> sc.AnnData:
    """Build a cell-neighbour graph, calculate UMAP, and find Leiden clusters."""
    print("\n[6/8] Finding cell groups and creating UMAP...")

    n_neighbours = min(neighbours, adata.n_obs - 1)
    if n_neighbours < 2:
        raise ValueError("At least 3 cells are needed for neighbour analysis.")

    sc.pp.neighbors(
        adata,
        n_neighbors=n_neighbours,
        n_pcs=min(30, adata.obsm["X_pca"].shape[1])
    )
    sc.tl.umap(adata, random_state=42)

    # Leiden groups cells based on their neighbourhood connections.
    sc.tl.leiden(
        adata,
        resolution=resolution,
        key_added="leiden",
        flavor="igraph",
        directed=False
    )

    print(f"      Found {adata.obs['leiden'].nunique()} clusters.")
    return adata


# --------------------------- 7. MARKER GENES -------------------------------

def find_marker_genes(adata: sc.AnnData, output_dir: Path) -> pd.DataFrame:
    """Find genes that are relatively enriched in each cluster."""
    print("\n[7/8] Finding marker genes for each cluster...")

    sc.tl.rank_genes_groups(
        adata,
        groupby="leiden",
        method="wilcoxon",
        use_raw=True
    )

    frames = []
    for cluster in adata.obs["leiden"].cat.categories:
        result = sc.get.rank_genes_groups_df(
            adata,
            group=str(cluster)
        )
        result.insert(0, "cluster", str(cluster))
        frames.append(result)

    marker_table = pd.concat(frames, ignore_index=True)
    marker_table.to_csv(output_dir / "cluster_marker_genes.csv", index=False)

    # Save a short list of the top marker genes for each cluster.
    top_markers = (
        marker_table.sort_values("pvals_adj")
        .groupby("cluster", observed=False)
        .head(10)
    )
    top_markers.to_csv(output_dir / "top_10_markers_per_cluster.csv", index=False)

    return marker_table


# --------------------------- 8. RESULTS + SQLITE ----------------------------

def save_results(
    adata: sc.AnnData,
    marker_table: pd.DataFrame,
    output_dir: Path,
    resolution: float
) -> None:
    """Export plots, tables, the processed object, and a SQLite summary."""
    print("\n[8/8] Saving results...")

    # UMAP coordinates are stored in adata.obsm["X_umap"].
    coordinates = pd.DataFrame(
        adata.obsm["X_umap"],
        columns=["UMAP_1", "UMAP_2"],
        index=adata.obs_names
    )
    coordinates["cluster"] = adata.obs["leiden"].astype(str).values
    coordinates.to_csv(output_dir / "cell_umap_coordinates.csv")

    # Plot the clusters. Each dot represents one cell.
    fig, ax = plt.subplots(figsize=(8, 6))
    cluster_names = sorted(coordinates["cluster"].unique())
    for cluster in cluster_names:
        subset = coordinates[coordinates["cluster"] == cluster]
        ax.scatter(
            subset["UMAP_1"],
            subset["UMAP_2"],
            s=8,
            alpha=0.75,
            label=f"Cluster {cluster}"
        )
    ax.set_title("Single-cell UMAP: Leiden clusters")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.legend(
        title="Cell clusters",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        fontsize="small"
    )
    fig.tight_layout()
    fig.savefig(output_dir / "02_umap_cell_clusters.png", dpi=200)
    plt.close(fig)

    # A table showing the number of cells in each cluster.
    cluster_summary = (
        adata.obs.groupby("leiden", observed=False)
        .size()
        .rename("number_of_cells")
        .reset_index()
        .rename(columns={"leiden": "cluster"})
    )
    cluster_summary["percentage_of_cells"] = (
        cluster_summary["number_of_cells"] / adata.n_obs * 100
    ).round(2)
    cluster_summary.to_csv(output_dir / "cluster_summary.csv", index=False)

    # Save all processed information in AnnData format.
    adata.write_h5ad(output_dir / "processed_single_cell_data.h5ad")

    # Use SQLite to store a simple, queryable project summary.
    database_path = output_dir / "single_cell_results.sqlite"
    with sqlite3.connect(database_path) as connection:
        cluster_summary.to_sql(
            "cluster_summary", connection, if_exists="replace", index=False
        )
        marker_table.to_sql(
            "marker_genes", connection, if_exists="replace", index=False
        )
        run_info = pd.DataFrame([{
            "analysis_date": datetime.now().isoformat(timespec="seconds"),
            "cells_after_qc": int(adata.n_obs),
            "genes_after_qc": int(adata.n_vars),
            "number_of_clusters": int(adata.obs["leiden"].nunique()),
            "leiden_resolution": float(resolution),
            "scanpy_version": sc.__version__
        }])
        run_info.to_sql("run_info", connection, if_exists="replace", index=False)

    print("\nAnalysis complete.")
    print(f"      Final cells: {adata.n_obs:,}")
    print(f"      Final genes: {adata.n_vars:,}")
    print(f"      Clusters: {adata.obs['leiden'].nunique()}")
    print(f"      Results folder: {output_dir.resolve()}")


# --------------------------- MAIN PROGRAM -----------------------------------

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Single-cell RNA-seq analysis in one Python file."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input 10x folder, .h5, .h5ad, or CSV file."
    )
    parser.add_argument(
        "--out", default="single_cell_results",
        help="Folder in which results will be saved."
    )
    parser.add_argument("--min-genes", type=int, default=200)
    parser.add_argument("--min-cells", type=int, default=3)
    parser.add_argument("--max-mito", type=float, default=20.0)
    parser.add_argument("--hvg", type=int, default=2000)
    parser.add_argument("--pcs", type=int, default=30)
    parser.add_argument("--neighbors", type=int, default=15)
    parser.add_argument("--resolution", type=float, default=0.5)
    return parser.parse_args()


def main():
    args = parse_arguments()
    output_dir = Path(args.out)
    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        adata = load_data(Path(args.input))
        adata = run_quality_control(
            adata, output_dir,
            min_genes=args.min_genes,
            min_cells=args.min_cells,
            max_mito=args.max_mito
        )
        adata = normalise_data(adata)
        adata = select_variable_genes(adata, args.hvg)
        adata = run_pca(adata, args.pcs)
        adata = cluster_cells(adata, args.resolution, args.neighbors)
        marker_table = find_marker_genes(adata, output_dir)
        save_results(adata, marker_table, output_dir, args.resolution)

    except Exception as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        print(
            "Check the input format, dependencies, and command-line settings.",
            file=sys.stderr
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
