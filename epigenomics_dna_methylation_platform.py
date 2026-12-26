#!/usr/bin/env python3
"""
EPIGENOMICS AND DNA METHYLATION ANALYSIS PLATFORM
=================================================

A single-file educational workflow for DNA methylation analysis.

INPUT FILES
-----------
1) methylation.csv (required)
   - Rows = biological samples.
   - First column = sample_id.
   - Remaining columns = CpG site IDs.
   - Values = beta values between 0 and 1.
   - Example:
       sample_id,cg0001,cg0002,cg0003
       S1,0.21,0.72,0.45
       S2,0.25,0.69,0.51

2) metadata.csv (required)
   - One row per sample.
   - First column = sample_id.
   - Must contain a group column with exactly TWO groups.
   - Default group column name is "group".
   - Example:
       sample_id,group
       S1,Control
       S2,Treatment

3) annotation.csv (optional but recommended)
   - Columns: cpg_id, chromosome, position, gene
   - cpg_id must match methylation column names.
   - chromosome and position are needed to group nearby CpGs into regions.
   - gene is optional but enables gene-level summaries.

4) expression.csv (optional)
   - Rows = same biological samples; first column = sample_id.
   - Remaining columns = gene expression measurements.
   - Used to correlate expression with average methylation at CpGs
     assigned to the same gene in annotation.csv.

INSTALL
-------
python -m pip install numpy pandas scipy matplotlib

RUN
---
python epigenomics_methylation_platform.py \\
    --methylation methylation.csv \\
    --metadata metadata.csv \\
    --out epigenomics_results

With annotation and expression:
python epigenomics_methylation_platform.py \\
    --methylation methylation.csv \\
    --metadata metadata.csv \\
    --annotation annotation.csv \\
    --expression expression.csv \\
    --out epigenomics_results

Optional settings:
--group-column group       Metadata column containing the two groups
--min-coverage 0.8         Minimum non-missing fraction for a CpG
--min-delta-beta 0.10      Absolute methylation difference to flag
--region-gap 1000          Maximum bp gap between adjacent CpGs in a region

WHAT IT DOES
------------
1. Loads and aligns methylation, sample metadata, and optional expression data.
2. Checks beta values and filters poorly measured CpG sites.
3. Imputes remaining missing beta values and creates QC summaries.
4. Tests each CpG for a methylation difference between two groups.
5. Corrects p-values for multiple testing (Benjamini-Hochberg FDR).
6. Groups nearby annotated CpGs into candidate differentially methylated regions.
7. Optionally correlates gene-level methylation with gene expression.
8. Creates heatmaps/statistical plots and exports CSV, TXT, and SQLite results.

SCIENTIFIC NOTES
----------------
- Beta values are proportions from 0 to 1. This script expects beta values,
  not raw IDAT files or raw sequencing reads.
- The site-level test is Welch's two-sample t-test. It is a simple educational
  test and does not model batch effects, covariates, cell composition, or
  repeated measurements.
- Nearby CpGs are grouped by genomic distance. The region-level Fisher
  combination is exploratory, not a validated DMR-calling algorithm.
- Correlation does not prove that methylation changes cause expression changes.
- This is not a clinical or diagnostic tool.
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
from scipy.stats import ttest_ind, pearsonr, chi2


# --------------------------- 1. LOAD AND ALIGN INPUTS -----------------------

def read_sample_table(path: Path, label: str) -> pd.DataFrame:
    """Read a CSV whose first column contains sample IDs."""
    if not path.exists():
        raise FileNotFoundError(f"{label} file not found: {path}")

    frame = pd.read_csv(path, index_col=0)
    if frame.empty:
        raise ValueError(f"{label} file is empty.")

    frame.index = frame.index.astype(str)
    if frame.index.has_duplicates:
        raise ValueError(f"{label} file contains duplicate sample IDs.")
    return frame


def load_inputs(
    methylation_path: Path,
    metadata_path: Path,
    annotation_path: Path | None,
    expression_path: Path | None,
    group_column: str
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame | None, pd.DataFrame | None]:
    """Load all files and align them using shared sample identifiers."""
    print("\n[1/8] Loading and aligning input files...")

    methylation = read_sample_table(methylation_path, "Methylation")
    metadata = read_sample_table(metadata_path, "Metadata")

    if group_column not in metadata.columns:
        raise ValueError(
            f"Metadata must contain a '{group_column}' column."
        )

    methylation = methylation.apply(pd.to_numeric, errors="coerce")
    methylation = methylation.replace([np.inf, -np.inf], np.nan)

    expression = None
    if expression_path is not None:
        expression = read_sample_table(expression_path, "Expression")
        expression = expression.apply(pd.to_numeric, errors="coerce")
        expression = expression.replace([np.inf, -np.inf], np.nan)

    annotation = None
    if annotation_path is not None:
        if not annotation_path.exists():
            raise FileNotFoundError(
                f"Annotation file not found: {annotation_path}"
            )
        annotation = pd.read_csv(annotation_path)
        if not {"cpg_id", "chromosome", "position"}.issubset(annotation.columns):
            raise ValueError(
                "Annotation CSV must contain cpg_id, chromosome, position. "
                "A gene column is optional."
            )
        annotation["cpg_id"] = annotation["cpg_id"].astype(str)
        annotation = annotation.drop_duplicates("cpg_id").set_index("cpg_id")
        annotation["position"] = pd.to_numeric(
            annotation["position"], errors="coerce"
        )

    common = set(methylation.index).intersection(metadata.index)
    if expression is not None:
        common.intersection_update(expression.index)

    common_samples = sorted(common)
    if len(common_samples) < 4:
        raise ValueError(
            "Fewer than 4 shared samples were found across the required files."
        )

    methylation = methylation.loc[common_samples].copy()
    metadata = metadata.loc[common_samples].copy()
    if expression is not None:
        expression = expression.loc[common_samples].copy()

    # Keep only samples with a non-missing group label.
    valid_group = metadata[group_column].notna()
    methylation = methylation.loc[valid_group]
    metadata = metadata.loc[valid_group]
    if expression is not None:
        expression = expression.loc[valid_group]

    groups = metadata[group_column].astype(str).unique().tolist()
    if len(groups) != 2:
        raise ValueError(
            f"Exactly two groups are required; found {len(groups)}: {groups}"
        )

    print(f"      Samples: {len(methylation):,}")
    print(f"      CpG sites: {methylation.shape[1]:,}")
    print(f"      Groups: {groups[0]} vs {groups[1]}")
    if expression is not None:
        print(f"      Expression genes: {expression.shape[1]:,}")
    return methylation, metadata, annotation, expression


# --------------------------- 2. QUALITY CONTROL -----------------------------

def quality_control(
    methylation: pd.DataFrame,
    output_dir: Path,
    min_coverage: float
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validate beta values and filter CpGs with too much missing data."""
    print("\n[2/8] Performing methylation quality control...")

    # Beta values are proportions, so values outside [0, 1] are invalid.
    numeric = methylation.to_numpy(dtype=float)
    invalid = np.isfinite(numeric) & ((numeric < 0) | (numeric > 1))
    if np.any(invalid):
        raise ValueError(
            "Methylation values must be beta values between 0 and 1. "
            "Check whether the input contains raw intensities or M-values."
        )

    missing_fraction = methylation.isna().mean(axis=0)
    qc = pd.DataFrame({
        "cpg_id": methylation.columns.astype(str),
        "missing_fraction": missing_fraction.values,
        "coverage_fraction": (1 - missing_fraction).values,
        "mean_beta": methylation.mean(axis=0).values,
        "standard_deviation": methylation.std(axis=0).values
    }).set_index("cpg_id")

    qc.to_csv(output_dir / "cpg_quality_control.csv")

    keep = (1 - missing_fraction) >= min_coverage
    filtered = methylation.loc[:, keep].copy()
    if filtered.shape[1] == 0:
        raise ValueError(
            "No CpG sites passed the coverage threshold. "
            "Try lowering --min-coverage."
        )

    # Median imputation is used only to make downstream educational plots
    # and tests possible. The original missingness is preserved in the QC file.
    medians = filtered.median(axis=0)
    filtered = filtered.fillna(medians)

    # Remove sites with no variation after imputation.
    variable = filtered.std(axis=0) > 0
    filtered = filtered.loc[:, variable]

    if filtered.shape[1] == 0:
        raise ValueError("No variable CpG sites remain after quality control.")

    print(
        f"      CpG sites retained: {filtered.shape[1]:,} "
        f"of {methylation.shape[1]:,}"
    )
    return filtered, qc


# --------------------------- 3. SAMPLE QC + HEATMAP -------------------------

def create_sample_qc(
    methylation: pd.DataFrame,
    metadata: pd.DataFrame,
    group_column: str,
    output_dir: Path
) -> None:
    """Save sample-level methylation summaries and a sample QC plot."""
    print("\n[3/8] Summarising samples...")

    sample_summary = pd.DataFrame({
        "mean_beta": methylation.mean(axis=1),
        "median_beta": methylation.median(axis=1),
        "beta_standard_deviation": methylation.std(axis=1),
        "group": metadata[group_column].astype(str)
    })
    sample_summary.to_csv(output_dir / "sample_methylation_summary.csv")

    fig, ax = plt.subplots(figsize=(9, 5))
    groups = sample_summary["group"].unique()
    data = [
        sample_summary.loc[
            sample_summary["group"] == group, "mean_beta"
        ].to_numpy()
        for group in groups
    ]
    ax.boxplot(data, tick_labels=groups)
    ax.set_ylabel("Mean beta value")
    ax.set_title("Sample-level mean DNA methylation")
    fig.tight_layout()
    fig.savefig(output_dir / "01_sample_qc.png", dpi=180)
    plt.close(fig)


# --------------------------- 4. DIFFERENTIAL METHYLATION --------------------

def analyse_differential_methylation(
    methylation: pd.DataFrame,
    metadata: pd.DataFrame,
    group_column: str
) -> pd.DataFrame:
    """Compare each CpG between two groups using Welch's t-test."""
    print("\n[4/8] Testing for differentially methylated CpG sites...")

    groups = metadata[group_column].astype(str)
    group_names = groups.unique().tolist()
    group_a, group_b = group_names[0], group_names[1]

    samples_a = groups[groups == group_a].index
    samples_b = groups[groups == group_b].index

    results = []
    for cpg in methylation.columns:
        values_a = methylation.loc[samples_a, cpg].dropna().to_numpy(float)
        values_b = methylation.loc[samples_b, cpg].dropna().to_numpy(float)

        if len(values_a) < 2 or len(values_b) < 2:
            p_value = np.nan
        else:
            _, p_value = ttest_ind(
                values_b, values_a, equal_var=False, nan_policy="omit"
            )

        mean_a = float(np.mean(values_a)) if len(values_a) else np.nan
        mean_b = float(np.mean(values_b)) if len(values_b) else np.nan

        results.append({
            "cpg_id": str(cpg),
            "group_a": group_a,
            "group_b": group_b,
            "mean_beta_group_a": mean_a,
            "mean_beta_group_b": mean_b,
            "delta_beta_b_minus_a": mean_b - mean_a,
            "p_value": float(p_value) if np.isfinite(p_value) else np.nan,
            "n_group_a": len(values_a),
            "n_group_b": len(values_b)
        })

    result = pd.DataFrame(results).set_index("cpg_id")
    return result


# --------------------------- 5. MULTIPLE TESTING + DMP TABLE ----------------

def benjamini_hochberg(p_values: pd.Series) -> pd.Series:
    """Return Benjamini-Hochberg adjusted p-values, preserving the index."""
    p = p_values.to_numpy(dtype=float)
    adjusted = np.full(len(p), np.nan)
    valid_indices = np.where(np.isfinite(p))[0]

    if len(valid_indices) == 0:
        return pd.Series(adjusted, index=p_values.index)

    valid_p = p[valid_indices]
    order = np.argsort(valid_p)
    sorted_p = valid_p[order]
    n = len(sorted_p)
    ranks = np.arange(1, n + 1)

    sorted_adjusted = sorted_p * n / ranks
    sorted_adjusted = np.minimum.accumulate(sorted_adjusted[::-1])[::-1]
    sorted_adjusted = np.clip(sorted_adjusted, 0, 1)

    restored = np.empty(n)
    restored[order] = sorted_adjusted
    adjusted[valid_indices] = restored
    return pd.Series(adjusted, index=p_values.index)


def finish_dmp_results(
    results: pd.DataFrame,
    annotation: pd.DataFrame | None,
    output_dir: Path,
    min_delta_beta: float
) -> pd.DataFrame:
    """Add FDR values, annotation, and candidate DMP labels."""
    print("\n[5/8] Correcting p-values and annotating CpG sites...")

    results = results.copy()
    results["fdr_bh"] = benjamini_hochberg(results["p_value"])
    results["minus_log10_p"] = -np.log10(
        results["p_value"].clip(lower=np.finfo(float).tiny)
    )
    results["is_candidate_dmp"] = (
        (results["fdr_bh"] < 0.05)
        & (results["delta_beta_b_minus_a"].abs() >= min_delta_beta)
    )

    if annotation is not None:
        results = results.join(annotation, how="left")

    results = results.sort_values("p_value", na_position="last")
    results.to_csv(output_dir / "differentially_methylated_cpgs.csv")

    candidates = results[results["is_candidate_dmp"]]
    candidates.to_csv(output_dir / "candidate_differentially_methylated_cpgs.csv")
    return results


# --------------------------- 6. DIFFERENTIALLY METHYLATED REGIONS ------------

def identify_candidate_regions(
    results: pd.DataFrame,
    region_gap: int,
    output_dir: Path
) -> pd.DataFrame:
    """
    Group adjacent annotated CpGs on the same chromosome.

    A candidate region is a run of sites whose consecutive genomic positions
    are no farther apart than region_gap. Fisher's method combines site p-values
    as an exploratory region-level score; it is not a validated DMR caller.
    """
    print("\n[6/8] Grouping nearby CpGs into candidate regions...")

    required = {"chromosome", "position"}
    if not required.issubset(results.columns):
        print("      Skipped: provide annotation with chromosome and position.")
        return pd.DataFrame()

    annotated = results.dropna(subset=["chromosome", "position"]).copy()
    annotated["position"] = pd.to_numeric(
        annotated["position"], errors="coerce"
    )
    annotated = annotated.dropna(subset=["position"])
    if annotated.empty:
        print("      Skipped: no usable genomic positions.")
        return pd.DataFrame()

    annotated = annotated.sort_values(["chromosome", "position"])
    regions = []
    current = []

    def save_current(group):
        if not group:
            return
        pvals = np.clip(
            group["p_value"].dropna().to_numpy(float),
            np.finfo(float).tiny, 1.0
        )
        if len(pvals):
            fisher_stat = -2 * np.sum(np.log(pvals))
            region_p = float(chi2.sf(fisher_stat, 2 * len(pvals)))
        else:
            region_p = np.nan

        regions.append({
            "chromosome": str(group.iloc[0]["chromosome"]),
            "start": int(group["position"].min()),
            "end": int(group["position"].max()),
            "number_of_cpgs": len(group),
            "cpg_ids": ";".join(group.index.astype(str)),
            "mean_delta_beta": float(group["delta_beta_b_minus_a"].mean()),
            "fisher_combined_p": region_p,
            "number_of_candidate_dmps": int(group["is_candidate_dmp"].sum())
        })

    previous_chromosome = None
    previous_position = None

    for cpg_id, row in annotated.iterrows():
        chromosome = str(row["chromosome"])
        position = int(row["position"])

        starts_new = (
            not current
            or chromosome != previous_chromosome
            or position - previous_position > region_gap
        )
        if starts_new:
            save_current(pd.DataFrame(current).set_index("cpg_id") if current else [])
            current = []

        item = row.to_dict()
        item["cpg_id"] = cpg_id
        current.append(item)
        previous_chromosome = chromosome
        previous_position = position

    if current:
        save_current(pd.DataFrame(current).set_index("cpg_id"))

    regions_frame = pd.DataFrame(regions)
    if not regions_frame.empty:
        regions_frame["fdr_bh"] = benjamini_hochberg(
            regions_frame["fisher_combined_p"]
        )
        regions_frame.to_csv(
            output_dir / "candidate_methylated_regions.csv", index=False
        )
    return regions_frame


# --------------------------- 7. METHYLATION-EXPRESSION RELATIONSHIP ----------

def correlate_methylation_expression(
    methylation: pd.DataFrame,
    expression: pd.DataFrame | None,
    annotation: pd.DataFrame | None,
    output_dir: Path
) -> pd.DataFrame:
    """
    Correlate each annotated gene's mean CpG beta value with its expression.

    For each gene, average all available annotated CpGs per sample, then
    correlate that sample-level methylation value with the matching expression
    column. Only genes present in both data sources are tested.
    """
    print("\n[7/8] Analysing methylation-expression relationships...")

    if expression is None or annotation is None or "gene" not in annotation.columns:
        print("      Skipped: expression data and gene annotation are required.")
        return pd.DataFrame()

    common_genes = sorted(
        set(annotation["gene"].dropna().astype(str))
        .intersection(expression.columns.astype(str))
    )

    records = []
    for gene in common_genes:
        cpg_ids = annotation.index[
            annotation["gene"].astype(str) == gene
        ].intersection(methylation.columns)

        if len(cpg_ids) == 0:
            continue

        mean_methylation = methylation[cpg_ids].mean(axis=1)
        gene_expression = expression[gene]

        valid = mean_methylation.notna() & gene_expression.notna()
        if valid.sum() < 4:
            continue
        if mean_methylation[valid].nunique() < 2:
            continue
        if gene_expression[valid].nunique() < 2:
            continue

        correlation, p_value = pearsonr(
            mean_methylation[valid].to_numpy(float),
            gene_expression[valid].to_numpy(float)
        )
        records.append({
            "gene": gene,
            "number_of_cpgs": len(cpg_ids),
            "pearson_r": float(correlation),
            "p_value": float(p_value),
            "number_of_samples": int(valid.sum())
        })

    table = pd.DataFrame(records)
    if not table.empty:
        table["fdr_bh"] = benjamini_hochberg(table["p_value"])
        table = table.sort_values("p_value")
    table.to_csv(
        output_dir / "methylation_expression_correlations.csv", index=False
    )
    return table


# --------------------------- 8. VISUALISATIONS + EXPORT ---------------------

def create_heatmap(
    methylation: pd.DataFrame,
    metadata: pd.DataFrame,
    group_column: str,
    output_dir: Path,
    max_sites: int = 50
) -> None:
    """Create a heatmap using the most variable CpG sites."""
    print("\n[8/8] Creating heatmaps and exporting results...")

    variances = methylation.var(axis=0).sort_values(ascending=False)
    selected = variances.head(min(max_sites, len(variances))).index
    matrix = methylation[selected].T.to_numpy()

    # Row-wise z-scores make patterns across samples easier to compare.
    row_mean = matrix.mean(axis=1, keepdims=True)
    row_std = matrix.std(axis=1, keepdims=True)
    row_std[row_std == 0] = 1
    z_matrix = (matrix - row_mean) / row_std

    fig_width = max(8, min(15, methylation.shape[0] * 0.35))
    fig_height = max(6, min(12, len(selected) * 0.18))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    image = ax.imshow(
        z_matrix, aspect="auto", interpolation="nearest",
        cmap="coolwarm", vmin=-2, vmax=2
    )
    ax.set_yticks(range(len(selected)))
    ax.set_yticklabels(selected, fontsize=6)
    ax.set_xticks(range(len(methylation.index)))
    ax.set_xticklabels(
        methylation.index, rotation=90, fontsize=7
    )
    ax.set_xlabel("Samples")
    ax.set_ylabel("CpG sites")
    ax.set_title("DNA Methylation Heatmap (most variable CpGs)")
    fig.colorbar(image, ax=ax, label="CpG-wise z-score")
    fig.tight_layout()
    fig.savefig(output_dir / "02_methylation_heatmap.png", dpi=200)
    plt.close(fig)

    # Plot effect sizes against statistical significance.
    results_path = output_dir / "differentially_methylated_cpgs.csv"
    results = pd.read_csv(results_path, index_col=0)

    fig, ax = plt.subplots(figsize=(8, 5))
    colours = np.where(results["is_candidate_dmp"], "crimson", "grey")
    ax.scatter(
        results["delta_beta_b_minus_a"],
        results["minus_log10_p"],
        c=colours, s=12, alpha=0.7
    )
    ax.axhline(-np.log10(0.05), linestyle="--", linewidth=1)
    ax.axvline(0, linewidth=0.8)
    ax.set_xlabel("Delta beta (group B - group A)")
    ax.set_ylabel("-log10(p-value)")
    ax.set_title("Differential Methylation Overview")
    fig.tight_layout()
    fig.savefig(output_dir / "03_differential_methylation_plot.png", dpi=200)
    plt.close(fig)


def export_results(
    results: pd.DataFrame,
    regions: pd.DataFrame,
    expression_correlations: pd.DataFrame,
    qc: pd.DataFrame,
    metadata: pd.DataFrame,
    group_column: str,
    output_dir: Path
) -> None:
    """Write a summary report and store analysis tables in SQLite."""
    database_path = output_dir / "epigenomics_results.sqlite"

    with sqlite3.connect(database_path) as connection:
        results.reset_index().to_sql(
            "differential_cpgs", connection,
            if_exists="replace", index=False
        )
        qc.reset_index().to_sql(
            "cpg_quality_control", connection,
            if_exists="replace", index=False
        )
        if not regions.empty:
            regions.to_sql(
                "candidate_regions", connection,
                if_exists="replace", index=False
            )
        if not expression_correlations.empty:
            expression_correlations.to_sql(
                "methylation_expression", connection,
                if_exists="replace", index=False
            )

        run_info = pd.DataFrame([{
            "analysis_date": datetime.now().isoformat(timespec="seconds"),
            "samples": int(len(metadata)),
            "groups": ";".join(metadata[group_column].astype(str).unique()),
            "cpg_sites_tested": int(len(results)),
            "candidate_dmps": int(results["is_candidate_dmp"].sum()),
            "candidate_regions": int(len(regions)),
            "expression_gene_correlations": int(len(expression_correlations))
        }])
        run_info.to_sql(
            "run_info", connection, if_exists="replace", index=False
        )

    candidate_count = int(results["is_candidate_dmp"].sum())
    report = [
        "EPIGENOMICS ANALYSIS SUMMARY",
        "============================",
        f"Analysis date: {datetime.now().isoformat(timespec='seconds')}",
        f"Samples analysed: {len(metadata):,}",
        f"Groups: {', '.join(metadata[group_column].astype(str).unique())}",
        f"CpG sites tested: {len(results):,}",
        f"Candidate DMPs (FDR < 0.05 and effect threshold): {candidate_count:,}",
        f"Candidate regions: {len(regions):,}",
        f"Methylation-expression correlations: {len(expression_correlations):,}",
        "",
        "Interpretation cautions:",
        "- The site-level test is an unadjusted Welch t-test.",
        "- Batch effects and other confounders are not modelled.",
        "- Region calls are exploratory and are not validated DMR calls.",
        "- Correlation does not demonstrate causation.",
        "- Results require biological review and independent validation."
    ]
    (output_dir / "analysis_summary.txt").write_text(
        "\n".join(report), encoding="utf-8"
    )


# --------------------------- COMMAND-LINE INTERFACE -------------------------

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Single-file educational DNA methylation analysis platform."
    )
    parser.add_argument("--methylation", required=True,
                        help="Sample-by-CpG beta-value CSV.")
    parser.add_argument("--metadata", required=True,
                        help="Sample metadata CSV with a two-level group column.")
    parser.add_argument("--annotation", default=None,
                        help="Optional CpG annotation CSV.")
    parser.add_argument("--expression", default=None,
                        help="Optional sample-by-gene expression CSV.")
    parser.add_argument("--group-column", default="group",
                        help="Metadata group column (default: group).")
    parser.add_argument("--out", default="epigenomics_results",
                        help="Output folder.")
    parser.add_argument("--min-coverage", type=float, default=0.8,
                        help="Minimum non-missing fraction per CpG.")
    parser.add_argument("--min-delta-beta", type=float, default=0.10,
                        help="Minimum absolute delta beta for candidate DMP.")
    parser.add_argument("--region-gap", type=int, default=1000,
                        help="Maximum bp gap between adjacent CpGs in a region.")
    return parser.parse_args()


def main():
    args = parse_arguments()

    if not 0 < args.min_coverage <= 1:
        raise ValueError("--min-coverage must be greater than 0 and at most 1.")
    if args.min_delta_beta < 0:
        raise ValueError("--min-delta-beta cannot be negative.")
    if args.region_gap < 0:
        raise ValueError("--region-gap cannot be negative.")

    output_dir = Path(args.out)
    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        methylation, metadata, annotation, expression = load_inputs(
            Path(args.methylation),
            Path(args.metadata),
            Path(args.annotation) if args.annotation else None,
            Path(args.expression) if args.expression else None,
            args.group_column
        )

        methylation, qc = quality_control(
            methylation, output_dir, args.min_coverage
        )

        # Keep only CpGs that survived QC in the annotation table.
        if annotation is not None:
            annotation = annotation.reindex(methylation.columns)

        create_sample_qc(
            methylation, metadata, args.group_column, output_dir
        )

        raw_results = analyse_differential_methylation(
            methylation, metadata, args.group_column
        )

        results = finish_dmp_results(
            raw_results, annotation, output_dir, args.min_delta_beta
        )

        regions = identify_candidate_regions(
            results, args.region_gap, output_dir
        )

        expression_correlations = correlate_methylation_expression(
            methylation, expression, annotation, output_dir
        )

        create_heatmap(
            methylation, metadata, args.group_column, output_dir
        )

        export_results(
            results, regions, expression_correlations,
            qc, metadata, args.group_column, output_dir
        )

        print("\nEpigenomics analysis finished.")
        print(f"      Samples: {len(methylation):,}")
        print(f"      CpG sites tested: {len(results):,}")
        print(
            "      Candidate DMPs: "
            f"{int(results['is_candidate_dmp'].sum()):,}"
        )
        print(f"      Candidate regions: {len(regions):,}")
        print(f"      Results folder: {output_dir.resolve()}")

    except Exception as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        print(
            "Check beta values, sample IDs, group labels, annotation columns, "
            "and input file formats.",
            file=sys.stderr
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
