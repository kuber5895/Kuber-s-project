#!/usr/bin/env python3
"""
MULTI-OMICS DATA INTEGRATION AND DISCOVERY PLATFORM
===================================================

A single-file educational project that combines genomics, transcriptomics,
and proteomics measurements from the same biological samples.

INPUT FORMAT
------------
Provide one CSV per omics layer. In every CSV:
- Each row is one biological sample.
- The first column contains sample IDs.
- Every remaining column is a numeric feature.
- Examples:
    genomics.csv       -> variants / genomic features
    transcriptomics.csv -> gene-expression measurements
    proteomics.csv     -> protein-abundance measurements

All three files must share sample IDs. The program aligns them by sample ID.
Missing measurements are imputed using the median of that feature.

EXAMPLE
-------
sample_id,gene_A,gene_B,gene_C
Sample_1,2.1,4.2,0.8
Sample_2,1.7,3.9,1.2
Sample_3,2.8,4.5,0.6

INSTALL
-------
python -m pip install numpy pandas scipy matplotlib scikit-learn

RUN
---
python multiomics_platform.py \\
    --genomics genomics.csv \\
    --transcriptomics transcriptomics.csv \\
    --proteomics proteomics.csv \\
    --out multiomics_results

OPTIONAL
--------
--components 5       Number of PCA components (default: 5)
--clusters 3         Number of sample groups (default: 3)
--min-samples 5      Minimum shared samples required (default: 5)

WHAT THIS PROJECT DOES
----------------------
1. Loads three omics datasets and aligns their shared samples.
2. Checks data quality and imputes missing values.
3. Standardises each omics layer so measurement scales are comparable.
4. Performs PCA separately on each layer.
5. Measures relationships between layers using correlations of their
   sample-level PCA scores.
6. Combines all standardised layers using early integration.
7. Performs PCA and K-means clustering on the integrated data.
8. Exports tables, plots, an SQLite database, and a processed data file.

IMPORTANT
---------
This is an educational discovery workflow, not a clinical tool.
The input tables must already be prepared so that columns are meaningful
numeric measurements. For real research, feature selection, batch correction,
normalisation, missingness mechanisms, and study design need careful review.
The simple early-integration method used here is not a replacement for
specialised methods such as MOFA, DIABLO, or other validated multi-omics tools.
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score


# --------------------------- 1. LOAD AND ALIGN DATA -------------------------

def load_omics_file(path: Path, layer_name: str) -> pd.DataFrame:
    """Load one sample-by-feature CSV and validate its numeric data."""
    if not path.exists():
        raise FileNotFoundError(f"{layer_name} file not found: {path}")

    frame = pd.read_csv(path, index_col=0)
    if frame.empty or frame.shape[1] == 0:
        raise ValueError(f"{layer_name} file has no usable rows or features.")

    frame.index = frame.index.astype(str)
    frame.columns = frame.columns.astype(str)

    if frame.index.has_duplicates:
        raise ValueError(f"{layer_name} contains duplicate sample IDs.")
    if frame.columns.has_duplicates:
        raise ValueError(f"{layer_name} contains duplicate feature names.")

    # Convert text-like numeric values to numbers; non-numeric cells become NaN.
    frame = frame.apply(pd.to_numeric, errors="coerce")

    # A feature with no numeric observations cannot be analysed.
    frame = frame.dropna(axis=1, how="all")
    if frame.shape[1] == 0:
        raise ValueError(f"{layer_name} has no numeric features.")

    # Infinite values are invalid measurements; treat them as missing.
    frame = frame.replace([np.inf, -np.inf], np.nan)
    return frame


def load_and_align_data(
    genomics_path: Path,
    transcriptomics_path: Path,
    proteomics_path: Path,
    min_samples: int
) -> dict[str, pd.DataFrame]:
    """Load the three layers and retain only samples present in all of them."""
    print("\\n[1/8] Loading and aligning omics datasets...")

    layers = {
        "genomics": load_omics_file(genomics_path, "Genomics"),
        "transcriptomics": load_omics_file(
            transcriptomics_path, "Transcriptomics"
        ),
        "proteomics": load_omics_file(proteomics_path, "Proteomics")
    }

    shared_samples = set(layers["genomics"].index)
    for frame in layers.values():
        shared_samples.intersection_update(frame.index)

    shared_samples = sorted(shared_samples)
    if len(shared_samples) < min_samples:
        raise ValueError(
            f"Only {len(shared_samples)} samples are shared by all files; "
            f"at least {min_samples} are required."
        )

    # Use identical sample order in every layer.
    for name in layers:
        layers[name] = layers[name].loc[shared_samples].copy()

    print(f"      Shared samples: {len(shared_samples):,}")
    for name, frame in layers.items():
        print(f"      {name.title()}: {frame.shape[1]:,} features")
    return layers


# --------------------------- 2. DATA QUALITY CHECKS ------------------------

def calculate_quality_report(
    layers: dict[str, pd.DataFrame],
    output_dir: Path
) -> pd.DataFrame:
    """Summarise missingness and basic feature-level data quality."""
    print("\\n[2/8] Checking data quality...")

    rows = []
    for layer_name, frame in layers.items():
        for feature in frame.columns:
            values = frame[feature]
            observed = values.dropna()
            rows.append({
                "omics_layer": layer_name,
                "feature": feature,
                "missing_count": int(values.isna().sum()),
                "missing_percent": float(values.isna().mean() * 100),
                "observed_mean": (
                    float(observed.mean()) if len(observed) else np.nan
                ),
                "observed_std": (
                    float(observed.std()) if len(observed) > 1 else np.nan
                ),
                "unique_values": int(observed.nunique())
            })

    report = pd.DataFrame(rows)
    report.to_csv(output_dir / "data_quality_report.csv", index=False)

    missing_by_layer = (
        report.groupby("omics_layer")["missing_percent"]
        .mean()
        .rename("average_feature_missing_percent")
    )
    missing_by_layer.to_csv(output_dir / "missingness_by_layer.csv")

    return report


# --------------------------- 3. IMPUTE + STANDARDISE -----------------------

def prepare_layers(
    layers: dict[str, pd.DataFrame]
) -> tuple[dict[str, np.ndarray], dict[str, list[str]], dict[str, dict]]:
    """
    Median-impute missing values and standardise features in each layer.

    Standardisation converts features to approximately mean 0 and standard
    deviation 1. This prevents large numerical scales from dominating
    the integrated analysis.
    """
    print("\\n[3/8] Imputing missing values and standardising layers...")

    prepared = {}
    feature_names = {}
    metadata = {}

    for name, frame in layers.items():
        imputer = SimpleImputer(strategy="median")
        imputed = imputer.fit_transform(frame)

        # Remove features with no variation after imputation.
        variances = np.var(imputed, axis=0)
        keep = variances > 0
        if not np.any(keep):
            raise ValueError(
                f"All features in {name} have zero variance; cannot analyse."
            )

        imputed = imputed[:, keep]
        kept_names = frame.columns.to_numpy()[keep].astype(str).tolist()

        scaler = StandardScaler()
        scaled = scaler.fit_transform(imputed)

        prepared[name] = scaled
        feature_names[name] = kept_names
        metadata[name] = {
            "imputer": imputer,
            "scaler": scaler,
            "kept_columns": keep
        }

        print(
            f"      {name.title()}: {scaled.shape[0]} samples x "
            f"{scaled.shape[1]} usable features"
        )

    return prepared, feature_names, metadata


# --------------------------- 4. PCA PER OMICS LAYER ------------------------

def run_layer_pca(
    prepared: dict[str, np.ndarray],
    requested_components: int,
    output_dir: Path
) -> tuple[dict[str, np.ndarray], dict[str, PCA], pd.DataFrame]:
    """Reduce each omics layer to a small set of principal components."""
    print("\\n[4/8] Running PCA separately for each omics layer...")

    scores = {}
    models = {}
    variance_rows = []

    for name, matrix in prepared.items():
        n_components = min(
            requested_components,
            matrix.shape[0] - 1,
            matrix.shape[1]
        )
        if n_components < 1:
            raise ValueError(f"Not enough data to run PCA for {name}.")

        model = PCA(n_components=n_components, random_state=42)
        layer_scores = model.fit_transform(matrix)

        scores[name] = layer_scores
        models[name] = model

        for component_number, ratio in enumerate(
            model.explained_variance_ratio_, start=1
        ):
            variance_rows.append({
                "omics_layer": name,
                "component": f"PC{component_number}",
                "explained_variance_ratio": float(ratio),
                "cumulative_explained_variance": float(
                    np.sum(model.explained_variance_ratio_[:component_number])
                )
            })

        score_frame = pd.DataFrame(
            layer_scores,
            index=range(matrix.shape[0]),
            columns=[f"PC{i+1}" for i in range(layer_scores.shape[1])]
        )
        score_frame.to_csv(
            output_dir / f"{name}_pca_scores.csv", index_label="sample_order"
        )

    variance_table = pd.DataFrame(variance_rows)
    variance_table.to_csv(
        output_dir / "pca_explained_variance.csv", index=False
    )
    return scores, models, variance_table


# --------------------------- 5. CROSS-OMICS CORRELATION ---------------------

def calculate_cross_layer_correlations(
    scores: dict[str, np.ndarray],
    sample_ids: list[str],
    output_dir: Path
) -> pd.DataFrame:
    """
    Correlate PC scores between every pair of omics layers.

    Each cell/row is a shared biological sample. A correlation between
    genomics PC1 and transcriptomics PC1 indicates whether samples with
    higher scores in one layer tend to have higher scores in the other.
    """
    print("\\n[5/8] Measuring relationships between omics layers...")

    score_frames = {}
    for layer, matrix in scores.items():
        score_frames[layer] = pd.DataFrame(
            matrix,
            index=sample_ids,
            columns=[f"{layer}_PC{i+1}" for i in range(matrix.shape[1])]
        )

    combined_scores = pd.concat(score_frames.values(), axis=1)
    correlation = combined_scores.corr(method="pearson")
    correlation.to_csv(output_dir / "cross_omics_pc_correlations.csv")

    # Also produce a compact layer-to-layer summary using the first PC.
    first_pc = pd.DataFrame({
        layer: matrix[:, 0] for layer, matrix in scores.items()
    }, index=sample_ids)
    layer_correlation = first_pc.corr(method="pearson")
    layer_correlation.to_csv(
        output_dir / "omics_layer_pc1_correlations.csv"
    )

    return correlation


# --------------------------- 6. INTEGRATE ALL LAYERS ------------------------

def integrate_layers(
    prepared: dict[str, np.ndarray],
    output_dir: Path
) -> tuple[np.ndarray, list[str]]:
    """
    Perform early integration by joining standardised features side-by-side.

    The rows remain samples. The columns now contain features from all
    available omics layers.
    """
    print("\\n[6/8] Integrating the three omics layers...")

    blocks = []
    combined_feature_names = []

    for layer_name, matrix in prepared.items():
        blocks.append(matrix)
        # Prefix each feature with its source layer to prevent name clashes.
        combined_feature_names.extend(
            [f"{layer_name}::{i}" for i in range(matrix.shape[1])]
        )

    integrated = np.concatenate(blocks, axis=1)

    pd.DataFrame(
        integrated,
        columns=combined_feature_names
    ).to_csv(output_dir / "integrated_standardised_data.csv", index=False)

    print(
        f"      Integrated matrix: {integrated.shape[0]} samples x "
        f"{integrated.shape[1]} features"
    )
    return integrated, combined_feature_names


# --------------------------- 7. INTEGRATED PCA + CLUSTERING -----------------

def analyse_integrated_data(
    integrated: np.ndarray,
    sample_ids: list[str],
    requested_components: int,
    requested_clusters: int,
    output_dir: Path
) -> tuple[pd.DataFrame, pd.DataFrame, PCA]:
    """Run integrated PCA and group samples using K-means."""
    print("\\n[7/8] Running integrated PCA and sample clustering...")

    n_components = min(
        requested_components,
        integrated.shape[0] - 1,
        integrated.shape[1]
    )
    if n_components < 1:
        raise ValueError("Not enough samples/features for integrated PCA.")

    pca = PCA(n_components=n_components, random_state=42)
    integrated_scores = pca.fit_transform(integrated)

    pca_columns = [f"PC{i+1}" for i in range(n_components)]
    score_table = pd.DataFrame(
        integrated_scores, index=sample_ids, columns=pca_columns
    )
    score_table.to_csv(output_dir / "integrated_pca_scores.csv")

    # K-means requires at least as many samples as requested clusters.
    n_clusters = min(requested_clusters, len(sample_ids))
    if n_clusters < 2:
        raise ValueError("At least 2 clusters are needed for K-means.")

    kmeans = KMeans(
        n_clusters=n_clusters,
        random_state=42,
        n_init=10
    )
    labels = kmeans.fit_predict(integrated)

    score_table["cluster"] = labels.astype(str)
    score_table.to_csv(output_dir / "integrated_pca_and_clusters.csv")

    # Silhouette score is not defined when every sample is its own cluster
    # or when only one cluster is present.
    unique_labels = np.unique(labels)
    if 1 < len(unique_labels) < len(sample_ids):
        silhouette = float(silhouette_score(integrated, labels))
    else:
        silhouette = np.nan

    cluster_summary = (
        pd.Series(labels, name="cluster")
        .value_counts()
        .sort_index()
        .rename_axis("cluster")
        .reset_index(name="number_of_samples")
    )
    cluster_summary["percentage_of_samples"] = (
        cluster_summary["number_of_samples"] / len(sample_ids) * 100
    ).round(2)
    cluster_summary.to_csv(
        output_dir / "sample_cluster_summary.csv", index=False
    )

    # PCA variance table for the integrated matrix.
    integrated_variance = pd.DataFrame({
        "component": pca_columns,
        "explained_variance_ratio": pca.explained_variance_ratio_,
        "cumulative_explained_variance": np.cumsum(
            pca.explained_variance_ratio_
        )
    })
    integrated_variance.to_csv(
        output_dir / "integrated_pca_variance.csv", index=False
    )

    # Two-dimensional PCA plot. If only one component is available, use zero
    # for the second axis so the plot remains well-defined.
    x = integrated_scores[:, 0]
    y = (
        integrated_scores[:, 1]
        if integrated_scores.shape[1] > 1
        else np.zeros_like(x)
    )

    fig, ax = plt.subplots(figsize=(8, 6))
    scatter = ax.scatter(
        x, y, c=labels, cmap="tab10", s=45, alpha=0.85
    )
    ax.set_xlabel("Integrated PC1")
    ax.set_ylabel("Integrated PC2")
    ax.set_title("Multi-Omics Integrated PCA and K-means Clusters")
    legend = ax.legend(
        *scatter.legend_elements(), title="Cluster",
        loc="best"
    )
    ax.add_artist(legend)
    fig.tight_layout()
    fig.savefig(output_dir / "01_integrated_pca_clusters.png", dpi=200)
    plt.close(fig)

    return score_table, cluster_summary, pca


# --------------------------- 8. PLOTS + EXPORTS -----------------------------

def create_correlation_plot(
    correlation: pd.DataFrame,
    output_dir: Path
) -> None:
    """Draw a heatmap of correlations among all layer-specific PCs."""
    print("\\n[8/8] Creating correlation plot and exporting database...")

    values = correlation.to_numpy()
    labels = correlation.columns.tolist()

    fig_width = max(7, min(14, len(labels) * 0.55))
    fig_height = max(6, min(12, len(labels) * 0.5))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    image = ax.imshow(values, vmin=-1, vmax=1, cmap="coolwarm")
    ax.set_xticks(range(len(labels)))
    ax.set_yticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=90, fontsize=8)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_title("Cross-Omics Principal Component Correlations")
    fig.colorbar(image, ax=ax, label="Pearson correlation")
    fig.tight_layout()
    fig.savefig(output_dir / "02_cross_omics_correlation_heatmap.png", dpi=200)
    plt.close(fig)


def save_database_and_report(
    layers: dict[str, pd.DataFrame],
    quality_report: pd.DataFrame,
    correlation: pd.DataFrame,
    score_table: pd.DataFrame,
    cluster_summary: pd.DataFrame,
    output_dir: Path
) -> None:
    """Save core analysis tables to SQLite and write a plain-text summary."""
    database = output_dir / "multiomics_results.sqlite"

    with sqlite3.connect(database) as connection:
        quality_report.to_sql(
            "data_quality", connection, if_exists="replace", index=False
        )
        correlation.to_sql(
            "cross_omics_correlations",
            connection, if_exists="replace", index=True
        )
        score_table.to_sql(
            "integrated_sample_scores",
            connection, if_exists="replace", index=True
        )
        cluster_summary.to_sql(
            "cluster_summary", connection, if_exists="replace", index=False
        )

        run_info = pd.DataFrame([{
            "analysis_date": datetime.now().isoformat(timespec="seconds"),
            "shared_samples": int(len(next(iter(layers.values())))),
            "genomics_features": int(layers["genomics"].shape[1]),
            "transcriptomics_features": int(layers["transcriptomics"].shape[1]),
            "proteomics_features": int(layers["proteomics"].shape[1]),
            "integration_method": "early integration of standardised features"
        }])
        run_info.to_sql(
            "run_info", connection, if_exists="replace", index=False
        )

    report = [
        "MULTI-OMICS ANALYSIS SUMMARY",
        "============================",
        f"Analysis date: {datetime.now().isoformat(timespec='seconds')}",
        f"Shared samples: {len(next(iter(layers.values()))):,}",
        "",
        "Features per input layer:",
    ]
    for name, frame in layers.items():
        report.append(f"  {name}: {frame.shape[1]:,}")

    report.extend([
        "",
        "Cluster sizes:",
        cluster_summary.to_string(index=False),
        "",
        "Interpretation notes:",
        "- PCA components summarise major patterns of variation.",
        "- Correlation describes co-variation, not causation.",
        "- K-means clusters are computational groups, not confirmed cell types.",
        "- Biological interpretation requires domain knowledge and validation."
    ])
    (output_dir / "analysis_summary.txt").write_text(
        "\\n".join(report), encoding="utf-8"
    )


# --------------------------- COMMAND-LINE INTERFACE -------------------------

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Single-file multi-omics integration and discovery project."
    )
    parser.add_argument("--genomics", required=True,
                        help="Genomics CSV: samples in rows, features in columns.")
    parser.add_argument("--transcriptomics", required=True,
                        help="Transcriptomics CSV in the same layout.")
    parser.add_argument("--proteomics", required=True,
                        help="Proteomics CSV in the same layout.")
    parser.add_argument("--out", default="multiomics_results",
                        help="Output directory.")
    parser.add_argument("--components", type=int, default=5,
                        help="Maximum PCA components per analysis (default: 5).")
    parser.add_argument("--clusters", type=int, default=3,
                        help="Number of K-means clusters (default: 3).")
    parser.add_argument("--min-samples", type=int, default=5,
                        help="Minimum number of shared samples (default: 5).")
    return parser.parse_args()


def main():
    args = parse_arguments()

    if args.components < 1:
        raise ValueError("--components must be at least 1.")
    if args.clusters < 2:
        raise ValueError("--clusters must be at least 2.")
    if args.min_samples < 3:
        raise ValueError("--min-samples must be at least 3.")

    output_dir = Path(args.out)
    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        layers = load_and_align_data(
            Path(args.genomics),
            Path(args.transcriptomics),
            Path(args.proteomics),
            args.min_samples
        )

        sample_ids = list(next(iter(layers.values())).index)

        quality_report = calculate_quality_report(layers, output_dir)

        prepared, feature_names, metadata = prepare_layers(layers)

        layer_scores, layer_models, variance_table = run_layer_pca(
            prepared, args.components, output_dir
        )

        correlation = calculate_cross_layer_correlations(
            layer_scores, sample_ids, output_dir
        )

        integrated, integrated_feature_names = integrate_layers(
            prepared, output_dir
        )

        score_table, cluster_summary, integrated_pca = (
            analyse_integrated_data(
                integrated,
                sample_ids,
                args.components,
                args.clusters,
                output_dir
            )
        )

        create_correlation_plot(correlation, output_dir)

        save_database_and_report(
            layers,
            quality_report,
            correlation,
            score_table,
            cluster_summary,
            output_dir
        )

        print("\\nMulti-omics analysis finished successfully.")
        print(f"      Shared samples: {len(sample_ids):,}")
        print(f"      Integrated features: {integrated.shape[1]:,}")
        print(f"      Sample clusters: {cluster_summary.shape[0]:,}")
        print(f"      Results folder: {output_dir.resolve()}")

    except Exception as error:
        print(f"\\nERROR: {error}", file=sys.stderr)
        print(
            "Check that all three CSV files use numeric features, have "
            "matching sample IDs, and contain enough shared samples.",
            file=sys.stderr
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
