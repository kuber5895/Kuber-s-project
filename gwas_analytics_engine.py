#!/usr/bin/env python3
"""
GENOME-WIDE ASSOCIATION STUDY (GWAS) ANALYTICS ENGINE
====================================================

Educational, single-file GWAS pipeline.

INPUT FILES
-----------
1) Genotype CSV:
   - One row per individual/sample.
   - One column per genetic variant.
   - First column contains sample IDs.
   - Genotypes are allele dosages: 0, 1, or 2.
   - Missing genotypes may be blank/NA.

   Example:
   sample_id,rs100,rs200,rs300
   S1,0,1,2
   S2,1,0,1
   S3,2,1,0

2) Phenotype CSV:
   - One row per individual.
   - First column contains the same sample IDs.
   - Must contain a column named "phenotype".
   - For a quantitative trait, phenotype values are numeric.
   - For a binary trait, use 0 and 1.
   - Optional extra columns are treated as covariates (e.g. age, sex,
     and pre-computed ancestry principal components).

   Example:
   sample_id,phenotype,age,sex,PC1,PC2
   S1,12.4,35,0,0.12,-0.04
   S2,18.1,42,1,-0.08,0.02

3) Optional variant metadata CSV:
   - Columns: variant_id, chromosome, position
   - variant_id values must match genotype column names.
   - If omitted, the program tries to read chromosome and position from
     variant names such as "1:12345" or "chr1:12345".

INSTALL
-------
python -m pip install numpy pandas scipy matplotlib statsmodels

RUN
---
Quantitative phenotype:
python gwas_analytics_engine.py --genotypes genotypes.csv \\
    --phenotypes phenotypes.csv --out gwas_results

Binary phenotype (0/1):
python gwas_analytics_engine.py --genotypes genotypes.csv \\
    --phenotypes phenotypes.csv --out gwas_results --trait-type binary

With variant positions:
python gwas_analytics_engine.py --genotypes genotypes.csv \\
    --phenotypes phenotypes.csv --variants variants.csv --out gwas_results

IMPORTANT
---------
- This is an educational research workflow, not a clinical or diagnostic tool.
- Genotypes must already be quality-controlled and encoded as 0/1/2
  allele dosages. This script does not perform variant calling or phasing.
- Population structure can create false associations. Supply ancestry PCs
  as columns in the phenotype CSV when they are available.
- The script performs single-variant association tests. It is not a substitute
  for a validated GWAS workflow such as PLINK-based quality control and
  large-cohort analysis.
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
from datetime import datetime
from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import chi2, norm
import statsmodels.api as sm


# --------------------------- 1. LOAD INPUTS ---------------------------------

def read_csv_with_sample_ids(path: Path, label: str) -> pd.DataFrame:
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
    genotype_path: Path,
    phenotype_path: Path,
    variant_path: Path | None
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load genotype, phenotype, and optional variant-position tables."""
    print("\n[1/8] Loading input files...")

    genotypes = read_csv_with_sample_ids(genotype_path, "Genotype")
    phenotypes = read_csv_with_sample_ids(phenotype_path, "Phenotype")

    if "phenotype" not in phenotypes.columns:
        raise ValueError(
            "The phenotype CSV must contain a column named 'phenotype'."
        )

    # Keep only individuals present in both files, in the same order.
    common_ids = genotypes.index.intersection(phenotypes.index)
    if len(common_ids) < 5:
        raise ValueError(
            "Fewer than 5 shared sample IDs were found. Check both CSV files."
        )
    genotypes = genotypes.loc[common_ids].copy()
    phenotypes = phenotypes.loc[common_ids].copy()

    # Convert genotype values to numbers. Blank entries become NaN.
    genotypes = genotypes.apply(pd.to_numeric, errors="coerce")
    values = genotypes.to_numpy(dtype=float)
    valid = np.isnan(values) | np.isin(values, [0, 1, 2])
    if not np.all(valid):
        raise ValueError(
            "Genotype values must be 0, 1, 2, or missing. "
            "Check the genotype CSV encoding."
        )

    # Phenotype and covariates must be numeric for this implementation.
    for column in phenotypes.columns:
        phenotypes[column] = pd.to_numeric(
            phenotypes[column], errors="coerce"
        )

    if phenotypes["phenotype"].isna().any():
        raise ValueError(
            "The phenotype column contains missing or non-numeric values."
        )

    if variant_path is not None:
        variants = pd.read_csv(variant_path)
        required = {"variant_id", "chromosome", "position"}
        if not required.issubset(variants.columns):
            raise ValueError(
                "Variant metadata must contain variant_id, chromosome, "
                "and position columns."
            )
        variants["variant_id"] = variants["variant_id"].astype(str)
        variants = variants.set_index("variant_id")
        variants = variants.reindex(genotypes.columns.astype(str))
    else:
        variants = infer_variant_metadata(genotypes.columns)

    print(f"      Shared individuals: {len(common_ids):,}")
    print(f"      Genetic variants: {genotypes.shape[1]:,}")
    print(f"      Covariate columns: {phenotypes.shape[1] - 1:,}")
    return genotypes, phenotypes, variants


def infer_variant_metadata(columns: pd.Index) -> pd.DataFrame:
    """Try to extract chromosome and base-pair position from variant names."""
    rows = []
    for name in columns.astype(str):
        match = re.match(r"^(?:chr)?([^:_-]+)[:_](\d+)$", name, re.I)
        if match:
            chromosome, position = match.group(1), int(match.group(2))
        else:
            chromosome, position = "Unknown", np.nan
        rows.append({
            "variant_id": name,
            "chromosome": chromosome,
            "position": position
        })
    return pd.DataFrame(rows).set_index("variant_id")


# --------------------------- 2. SAMPLE / VARIANT QC -------------------------

def quality_control(
    genotypes: pd.DataFrame,
    phenotypes: pd.DataFrame,
    variants: pd.DataFrame,
    max_missing: float,
    min_maf: float
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Filter samples and variants using missingness and minor allele frequency."""
    print("\n[2/8] Performing basic quality control...")

    # Keep samples with a phenotype and at least some genotype information.
    sample_missing = genotypes.isna().mean(axis=1)
    keep_samples = (sample_missing <= max_missing) & phenotypes["phenotype"].notna()
    genotypes = genotypes.loc[keep_samples].copy()
    phenotypes = phenotypes.loc[keep_samples].copy()

    # Variant missingness: fraction of samples without a genotype.
    variant_missing = genotypes.isna().mean(axis=0)

    # Estimate allele frequency from observed 0/1/2 dosages.
    allele_frequency = genotypes.mean(axis=0, skipna=True) / 2.0
    maf = np.minimum(allele_frequency, 1 - allele_frequency)

    keep_variants = (
        (variant_missing <= max_missing)
        & (maf >= min_maf)
        & allele_frequency.notna()
    )

    qc_table = pd.DataFrame({
        "variant_id": genotypes.columns.astype(str),
        "missing_rate": variant_missing.values,
        "allele_frequency": allele_frequency.values,
        "minor_allele_frequency": maf.values,
        "passed_qc": keep_variants.values
    }).set_index("variant_id")

    genotypes = genotypes.loc[:, keep_variants].copy()
    variants = variants.reindex(genotypes.columns)
    qc_table.to_csv("variant_qc_metrics.csv")

    if genotypes.shape[0] < 5:
        raise ValueError("Too few samples remain after sample quality control.")
    if genotypes.shape[1] == 0:
        raise ValueError(
            "No variants passed QC. Review --max-missing and --min-maf."
        )

    print(f"      Samples retained: {genotypes.shape[0]:,}")
    print(f"      Variants retained: {genotypes.shape[1]:,}")
    return genotypes, phenotypes, variants


# --------------------------- 3. BUILD DESIGN MATRIX -------------------------

def make_design_matrix(
    phenotypes: pd.DataFrame,
    trait_type: str
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Prepare outcome and covariate matrix for association testing."""
    y = phenotypes["phenotype"].to_numpy(dtype=float)

    if trait_type == "binary":
        unique_values = set(np.unique(y))
        if not unique_values.issubset({0.0, 1.0}) or len(unique_values) != 2:
            raise ValueError(
                "For --trait-type binary, phenotype must contain both 0 and 1."
            )

    covariate_frame = phenotypes.drop(columns=["phenotype"]).copy()

    # Fill occasional missing covariate values with that column's median.
    for column in covariate_frame.columns:
        covariate_frame[column] = covariate_frame[column].fillna(
            covariate_frame[column].median()
        )

    if covariate_frame.shape[1] > 0:
        covariate_frame = (
            covariate_frame - covariate_frame.mean()
        ) / covariate_frame.std(ddof=0).replace(0, 1)
        x_cov = covariate_frame.to_numpy(dtype=float)
        names = list(covariate_frame.columns)
    else:
        x_cov = np.empty((len(y), 0), dtype=float)
        names = []

    # Add intercept (constant) as the first column.
    design = np.column_stack([np.ones(len(y)), x_cov])
    return y, design, names


# --------------------------- 4. SINGLE-VARIANT ASSOCIATION ------------------

def test_one_variant(
    genotype: np.ndarray,
    y: np.ndarray,
    covariate_design: np.ndarray,
    trait_type: str
) -> dict:
    """
    Test whether one variant is associated with the phenotype.

    Quantitative trait: ordinary least-squares regression.
    Binary trait: logistic regression.

    The tested model includes the genotype dosage and all supplied covariates.
    """
    valid = np.isfinite(genotype) & np.isfinite(y)
    g = genotype[valid]
    outcome = y[valid]
    cov = covariate_design[valid]

    if len(g) < 5 or np.unique(g).size < 2:
        return {
            "beta": np.nan, "standard_error": np.nan,
            "p_value": np.nan, "n": len(g), "status": "insufficient variation"
        }

    design = np.column_stack([cov, g])

    try:
        if trait_type == "quantitative":
            fit = sm.OLS(outcome, design).fit()
            beta = float(fit.params[-1])
            standard_error = float(fit.bse[-1])
            p_value = float(fit.pvalues[-1])
        else:
            # Logistic regression estimates the change in log-odds per allele.
            fit = sm.GLM(
                outcome, design, family=sm.families.Binomial()
            ).fit(maxiter=100, disp=0)
            beta = float(fit.params[-1])
            standard_error = float(fit.bse[-1])
            p_value = float(fit.pvalues[-1])

        if not np.isfinite(p_value):
            raise ValueError("Non-finite p-value")

        return {
            "beta": beta,
            "standard_error": standard_error,
            "p_value": p_value,
            "n": len(g),
            "status": "ok"
        }

    except Exception:
        return {
            "beta": np.nan, "standard_error": np.nan,
            "p_value": np.nan, "n": len(g), "status": "model failed"
        }


def run_association_tests(
    genotypes: pd.DataFrame,
    phenotypes: pd.DataFrame,
    trait_type: str
) -> pd.DataFrame:
    """Run one regression model per genetic variant."""
    print("\n[3/8] Running genome-wide association tests...")

    y, design, covariate_names = make_design_matrix(phenotypes, trait_type)
    print(f"      Trait type: {trait_type}")
    print(f"      Adjusting for: {covariate_names or 'intercept only'}")

    results = []
    total = genotypes.shape[1]

    for number, variant_id in enumerate(genotypes.columns, start=1):
        result = test_one_variant(
            genotypes[variant_id].to_numpy(dtype=float),
            y,
            design,
            trait_type
        )
        result["variant_id"] = str(variant_id)
        results.append(result)

        if number % max(1, total // 10) == 0 or number == total:
            print(f"      Tested {number:,}/{total:,} variants")

    result_frame = pd.DataFrame(results).set_index("variant_id")
    return result_frame


# --------------------------- 5. MULTIPLE-TEST CORRECTION --------------------

def adjust_p_values(results: pd.DataFrame) -> pd.DataFrame:
    """Calculate Bonferroni and Benjamini-Hochberg adjusted p-values."""
    print("\n[4/8] Correcting for multiple comparisons...")

    results = results.copy()
    p = results["p_value"].to_numpy(dtype=float)
    valid = np.isfinite(p)
    number_tests = int(valid.sum())

    results["bonferroni_p"] = np.nan
    results["fdr_bh_p"] = np.nan

    if number_tests == 0:
        raise ValueError("No valid association tests completed.")

    valid_p = p[valid]
    results.loc[valid, "bonferroni_p"] = np.minimum(
        valid_p * number_tests, 1.0
    )

    # Benjamini-Hochberg false-discovery-rate procedure.
    order = np.argsort(valid_p)
    sorted_p = valid_p[order]
    ranks = np.arange(1, number_tests + 1)
    adjusted_sorted = sorted_p * number_tests / ranks
    adjusted_sorted = np.minimum.accumulate(adjusted_sorted[::-1])[::-1]
    adjusted_sorted = np.clip(adjusted_sorted, 0, 1)

    adjusted = np.empty(number_tests)
    adjusted[order] = adjusted_sorted
    results.loc[valid, "fdr_bh_p"] = adjusted

    results["minus_log10_p"] = -np.log10(
        results["p_value"].clip(lower=np.finfo(float).tiny)
    )
    return results


# --------------------------- 6. MANHATTAN PLOT ------------------------------

def make_manhattan_plot(
    results: pd.DataFrame,
    variants: pd.DataFrame,
    output_dir: Path
) -> None:
    """Create a Manhattan plot from chromosome and position metadata."""
    print("\n[5/8] Creating Manhattan plot...")

    plot_data = results.join(variants, how="left").reset_index()
    plot_data = plot_data.dropna(
        subset=["position", "minus_log10_p", "chromosome"]
    )

    if plot_data.empty:
        print("      Skipped: no chromosome/position metadata was available.")
        return

    plot_data["position"] = pd.to_numeric(
        plot_data["position"], errors="coerce"
    )
    plot_data = plot_data.dropna(subset=["position"])
    if plot_data.empty:
        print("      Skipped: variant positions are not numeric.")
        return

    chromosome_order = sorted(
        plot_data["chromosome"].astype(str).unique(),
        key=lambda x: (not x.isdigit(), int(x) if x.isdigit() else x)
    )

    offsets = {}
    cumulative = 0
    tick_positions = []
    tick_labels = []
    for chromosome in chromosome_order:
        subset = plot_data[plot_data["chromosome"].astype(str) == chromosome]
        minimum = subset["position"].min()
        maximum = subset["position"].max()
        offsets[chromosome] = cumulative - minimum
        tick_positions.append((cumulative + maximum - minimum) / 2)
        tick_labels.append(chromosome)
        cumulative += maximum - minimum + 1

    plot_data["chromosome"] = plot_data["chromosome"].astype(str)
    plot_data["x"] = [
        row.position + offsets[row.chromosome]
        for row in plot_data.itertuples()
    ]

    fig, ax = plt.subplots(figsize=(13, 5))
    for index, chromosome in enumerate(chromosome_order):
        subset = plot_data[plot_data["chromosome"] == chromosome]
        ax.scatter(
            subset["x"], subset["minus_log10_p"],
            s=9, alpha=0.75,
            label=chromosome
        )

    # Conventional reference line for p = 5 x 10^-8.
    ax.axhline(
        -np.log10(5e-8), linestyle="--", linewidth=1,
        label="Reference: p = 5e-8"
    )
    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("-log10(p-value)")
    ax.set_title("GWAS Manhattan Plot")
    ax.legend(title="Chromosome", bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(output_dir / "01_manhattan_plot.png", dpi=200)
    plt.close(fig)


# --------------------------- 7. QQ PLOT -------------------------------------

def make_qq_plot(results: pd.DataFrame, output_dir: Path) -> None:
    """Compare observed p-values with the p-values expected under the null."""
    print("\n[6/8] Creating QQ plot...")

    p_values = results["p_value"].dropna().to_numpy(dtype=float)
    p_values = p_values[np.isfinite(p_values)]
    p_values = np.clip(p_values, np.finfo(float).tiny, 1.0)

    if len(p_values) < 2:
        print("      Skipped: not enough valid p-values.")
        return

    observed = -np.log10(np.sort(p_values))
    expected_p = (np.arange(1, len(p_values) + 1) - 0.5) / len(p_values)
    expected = -np.log10(expected_p)

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(expected, observed, s=12, alpha=0.7)
    limit = max(float(expected.max()), float(observed.max()))
    ax.plot([0, limit], [0, limit], linestyle="--", linewidth=1)
    ax.set_xlabel("Expected -log10(p-value)")
    ax.set_ylabel("Observed -log10(p-value)")
    ax.set_title("GWAS Quantile-Quantile Plot")
    fig.tight_layout()
    fig.savefig(output_dir / "02_qq_plot.png", dpi=200)
    plt.close(fig)


# --------------------------- 8. EXPORT + SQLITE -----------------------------

def save_outputs(
    results: pd.DataFrame,
    genotypes: pd.DataFrame,
    phenotypes: pd.DataFrame,
    variants: pd.DataFrame,
    output_dir: Path,
    trait_type: str
) -> None:
    """Save result tables, plots, summary report, and SQLite database."""
    print("\n[7/8] Exporting association results...")

    complete = results.join(variants, how="left")
    complete = complete.sort_values("p_value", na_position="last")
    complete.to_csv(output_dir / "gwas_association_results.csv")

    significant = complete[complete["bonferroni_p"] < 0.05]
    significant.to_csv(output_dir / "bonferroni_significant_variants.csv")

    fdr_significant = complete[complete["fdr_bh_p"] < 0.05]
    fdr_significant.to_csv(output_dir / "fdr_significant_variants.csv")

    # A concise text report makes the run easy to review.
    valid_p = complete["p_value"].dropna()
    best = complete.head(10)
    report_lines = [
        "GWAS ANALYSIS SUMMARY",
        "=====================",
        f"Analysis date: {datetime.now().isoformat(timespec='seconds')}",
        f"Trait type: {trait_type}",
        f"Individuals analysed: {len(genotypes):,}",
        f"Variants tested: {len(results):,}",
        f"Successful tests: {len(valid_p):,}",
        f"Bonferroni-significant variants: {len(significant):,}",
        f"FDR-significant variants: {len(fdr_significant):,}",
        "",
        "Top 10 variants by p-value:",
        best[["beta", "standard_error", "p_value", "bonferroni_p", "fdr_bh_p"]]
        .to_string(),
        "",
        "Interpretation reminder: association does not prove causation."
    ]
    (output_dir / "analysis_summary.txt").write_text(
        "\n".join(report_lines), encoding="utf-8"
    )

    print("\n[8/8] Creating SQLite database...")
    database_path = output_dir / "gwas_results.sqlite"
    with sqlite3.connect(database_path) as connection:
        complete.reset_index().to_sql(
            "association_results", connection,
            if_exists="replace", index=False
        )
        significant.reset_index().to_sql(
            "bonferroni_significant", connection,
            if_exists="replace", index=False
        )
        fdr_significant.reset_index().to_sql(
            "fdr_significant", connection,
            if_exists="replace", index=False
        )
        run_info = pd.DataFrame([{
            "analysis_date": datetime.now().isoformat(timespec="seconds"),
            "individuals": int(len(genotypes)),
            "variants_tested": int(len(results)),
            "trait_type": trait_type
        }])
        run_info.to_sql(
            "run_info", connection, if_exists="replace", index=False
        )

    print("\nGWAS analysis finished.")
    print(f"      Individuals: {len(genotypes):,}")
    print(f"      Variants tested: {len(results):,}")
    print(f"      Bonferroni significant: {len(significant):,}")
    print(f"      FDR significant: {len(fdr_significant):,}")
    print(f"      Results folder: {output_dir.resolve()}")


# --------------------------- COMMAND-LINE SETTINGS --------------------------

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Single-file educational GWAS analytics engine."
    )
    parser.add_argument("--genotypes", required=True,
                        help="Genotype CSV: samples in rows, variants in columns.")
    parser.add_argument("--phenotypes", required=True,
                        help="Phenotype CSV with a 'phenotype' column.")
    parser.add_argument("--variants", default=None,
                        help="Optional CSV with variant_id, chromosome, position.")
    parser.add_argument("--out", default="gwas_results",
                        help="Output directory.")
    parser.add_argument("--trait-type", choices=["quantitative", "binary"],
                        default="quantitative")
    parser.add_argument("--max-missing", type=float, default=0.10,
                        help="Maximum missing fraction allowed (default 0.10).")
    parser.add_argument("--min-maf", type=float, default=0.01,
                        help="Minimum minor allele frequency (default 0.01).")
    return parser.parse_args()


def main():
    args = parse_arguments()
    output_dir = Path(args.out)
    output_dir.mkdir(parents=True, exist_ok=True)

    if not 0 <= args.max_missing <= 1:
        raise ValueError("--max-missing must be between 0 and 1.")
    if not 0 <= args.min_maf <= 0.5:
        raise ValueError("--min-maf must be between 0 and 0.5.")

    try:
        genotypes, phenotypes, variants = load_inputs(
            Path(args.genotypes),
            Path(args.phenotypes),
            Path(args.variants) if args.variants else None
        )

        genotypes, phenotypes, variants = quality_control(
            genotypes, phenotypes, variants,
            max_missing=args.max_missing,
            min_maf=args.min_maf
        )

        results = run_association_tests(
            genotypes, phenotypes, args.trait_type
        )
        results = adjust_p_values(results)

        make_manhattan_plot(results, variants, output_dir)
        make_qq_plot(results, output_dir)

        save_outputs(
            results, genotypes, phenotypes, variants,
            output_dir, args.trait_type
        )

    except Exception as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        print(
            "Check the input files, sample IDs, genotype encoding, "
            "and installed dependencies.",
            file=sys.stderr
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
