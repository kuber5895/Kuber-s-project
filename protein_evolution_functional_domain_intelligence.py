#!/usr/bin/env python3
"""
PROTEIN EVOLUTION AND FUNCTIONAL DOMAIN INTELLIGENCE SYSTEM
===========================================================

A single-file educational pipeline for analysing a family of protein
sequences, detecting conserved patterns, comparing sequence similarity,
summarising annotated domains, and inferring an exploratory phylogenetic tree.

INPUT
-----
Required:
  proteins.fasta
    A FASTA file containing protein sequences. Each record should have a
    unique sequence ID and amino-acid letters.

Optional:
  domains.csv
    A table of externally annotated protein domains:
      sequence_id,domain,start,end
    Coordinates are 1-based and inclusive. Domain labels should come from
    a trusted annotation source or a user's curated dataset.

  motifs.csv
    Optional motifs to search for:
      motif_name,pattern
    Patterns use Python regular-expression syntax. Example:
      HExxH,H.E..H

INSTALL
-------
python -m pip install biopython numpy pandas matplotlib

RUN
---
python protein_evolution_intelligence.py --fasta proteins.fasta --out protein_results

With optional domain and motif annotations:
python protein_evolution_intelligence.py \\
    --fasta proteins.fasta \\
    --domains domains.csv \\
    --motifs motifs.csv \\
    --out protein_results

OPTIONAL SETTINGS
-----------------
--identity-threshold 0.30   Threshold for reporting related sequence pairs
--motif-conservation 0.70   Minimum fraction of sequences with a motif
--max-motifs 20             Maximum automatically discovered motifs

PIPELINE
--------
1. Read and validate protein FASTA sequences.
2. Calculate amino-acid composition and sequence-level quality summaries.
3. Align sequences to a common reference coordinate system using
   Biopython pairwise alignments (a lightweight progressive reference
   alignment suitable for small, related protein families).
4. Detect conserved alignment columns and derive short consensus motifs.
5. Calculate pairwise identity/similarity and generate a similarity matrix.
6. Search user-supplied regular-expression motifs.
7. Summarise supplied domain annotations and their positions.
8. Build an exploratory neighbour-joining tree from pairwise distances.
9. Export reports, CSV tables, plots, FASTA alignment, Newick tree and SQLite.

SCIENTIFIC LIMITATIONS
----------------------
- This is an educational family-analysis tool, not a substitute for curated
  resources such as Pfam, InterPro, SMART, or validated orthology pipelines.
- Motifs discovered from a small family are candidate patterns, not confirmed
  functional sites.
- Domain annotations are not predicted by this script. They must be supplied
  in domains.csv from a trusted source or curated analysis.
- Pairwise-reference alignment and the resulting neighbour-joining tree are
  exploratory. For publication-quality phylogenetics, use a high-quality
  multiple sequence alignment (e.g. MAFFT) and select an appropriate
  evolutionary model and tree-support procedure.
- Similarity does not by itself prove common function or orthology.
"""

from __future__ import annotations

import argparse
import re
import sqlite3
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio import Phylo


# --------------------------- 1. READ AND VALIDATE FASTA ---------------------

VALID_AA = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")


def load_proteins(fasta_path: Path) -> dict[str, str]:
    """Read protein sequences from FASTA and perform basic validation."""
    print("\\n[1/9] Loading protein sequences...")

    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    records = list(SeqIO.parse(str(fasta_path), "fasta"))
    if len(records) < 3:
        raise ValueError("At least three protein sequences are required.")

    proteins = {}
    for record in records:
        sequence_id = record.id.strip()
        sequence = str(record.seq).upper().replace("*", "")

        if not sequence_id:
            raise ValueError("A FASTA record has an empty identifier.")
        if sequence_id in proteins:
            raise ValueError(f"Duplicate FASTA identifier: {sequence_id}")
        if not sequence:
            raise ValueError(f"Sequence {sequence_id} is empty.")

        invalid = sorted(set(sequence) - VALID_AA)
        if invalid:
            raise ValueError(
                f"Sequence {sequence_id} contains invalid protein symbols: "
                f"{', '.join(invalid)}"
            )
        proteins[sequence_id] = sequence

    lengths = [len(sequence) for sequence in proteins.values()]
    print(f"      Protein sequences: {len(proteins):,}")
    print(f"      Length range: {min(lengths)}–{max(lengths)} amino acids")
    return proteins


# --------------------------- 2. COMPOSITION AND QUALITY --------------------

def calculate_sequence_statistics(
    proteins: dict[str, str],
    output_dir: Path
) -> pd.DataFrame:
    """Calculate length, amino-acid composition, and simple sequence metrics."""
    print("\\n[2/9] Calculating protein composition and sequence statistics...")

    rows = []
    composition_rows = []

    for sequence_id, sequence in proteins.items():
        counts = Counter(sequence)
        length = len(sequence)
        rows.append({
            "sequence_id": sequence_id,
            "length_aa": length,
            "unique_amino_acids": len(counts),
            "unknown_or_ambiguous_count": sum(
                counts[aa] for aa in "BXZJUO" if aa in counts
            ),
            "cysteine_count": counts.get("C", 0),
            "glycine_count": counts.get("G", 0),
            "proline_count": counts.get("P", 0),
            "aromatic_count": sum(counts.get(aa, 0) for aa in "FYW"),
            "hydrophobic_count": sum(counts.get(aa, 0) for aa in "AILMFWVY")
        })

        for amino_acid in sorted(VALID_AA):
            composition_rows.append({
                "sequence_id": sequence_id,
                "amino_acid": amino_acid,
                "count": counts.get(amino_acid, 0),
                "percentage": counts.get(amino_acid, 0) / length * 100
            })

    statistics = pd.DataFrame(rows)
    composition = pd.DataFrame(composition_rows)
    statistics.to_csv(output_dir / "sequence_statistics.csv", index=False)
    composition.to_csv(output_dir / "amino_acid_composition.csv", index=False)
    return statistics


# --------------------------- 3. REFERENCE-BASED MULTIPLE ALIGNMENT ----------

def make_pairwise_aligner() -> Align.PairwiseAligner:
    """Configure a global protein aligner with BLOSUM62 scoring."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = __import__(
        "Bio.Align.substitution_matrices", fromlist=["load"]
    ).load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    return aligner


def pairwise_alignment_strings(
    reference: str,
    query: str,
    aligner: Align.PairwiseAligner
) -> tuple[str, str]:
    """Return two aligned strings from the best global pairwise alignment."""
    alignment = aligner.align(reference, query)[0]
    coordinates = alignment.coordinates

    ref_parts = []
    query_parts = []

    for index in range(len(coordinates[0]) - 1):
        r0, r1 = int(coordinates[0][index]), int(coordinates[0][index + 1])
        q0, q1 = int(coordinates[1][index]), int(coordinates[1][index + 1])

        r_step = r1 - r0
        q_step = q1 - q0

        if r_step > 0 and q_step > 0:
            ref_parts.append(reference[r0:r1])
            query_parts.append(query[q0:q1])
        elif r_step > 0:
            ref_parts.append(reference[r0:r1])
            query_parts.append("-" * r_step)
        elif q_step > 0:
            ref_parts.append("-" * q_step)
            query_parts.append(query[q0:q1])

    return "".join(ref_parts), "".join(query_parts)


def progressive_reference_alignment(
    proteins: dict[str, str]
) -> tuple[list[str], list[str]]:
    """
    Build a simple alignment by aligning every sequence to the first sequence.

    Insertions are placed into shared reference inter-residue slots. This is
    useful for small, related teaching datasets but is not a replacement for
    a dedicated MSA program on divergent families.
    """
    print("\\n[3/9] Aligning sequences to a common reference...")

    identifiers = list(proteins)
    reference_id = identifiers[0]
    reference = proteins[reference_id]
    aligner = make_pairwise_aligner()

    pair_data = {}
    max_insertions = [0] * (len(reference) + 1)

    for sequence_id in identifiers:
        if sequence_id == reference_id:
            aligned_ref, aligned_query = reference, reference
        else:
            aligned_ref, aligned_query = pairwise_alignment_strings(
                reference, proteins[sequence_id], aligner
            )

        insertions = [""] * (len(reference) + 1)
        residues = [""] * len(reference)
        ref_position = 0

        for ref_char, query_char in zip(aligned_ref, aligned_query):
            if ref_char == "-":
                insertions[ref_position] += query_char
            else:
                if ref_position < len(reference):
                    residues[ref_position] = query_char
                ref_position += 1

        for slot, insertion in enumerate(insertions):
            max_insertions[slot] = max(
                max_insertions[slot], len(insertion)
            )
        pair_data[sequence_id] = (insertions, residues)

    aligned_sequences = []
    for sequence_id in identifiers:
        insertions, residues = pair_data[sequence_id]
        pieces = []

        for slot in range(len(reference) + 1):
            insertion = insertions[slot]
            pieces.append(insertion + "-" * (max_insertions[slot] - len(insertion)))
            if slot < len(reference):
                pieces.append(residues[slot] if residues[slot] else "-")

        aligned_sequences.append("".join(pieces))

    alignment_length = len(aligned_sequences[0])
    if any(len(sequence) != alignment_length for sequence in aligned_sequences):
        raise RuntimeError("Internal alignment error: aligned lengths differ.")

    print(
        f"      Reference: {reference_id}; "
        f"alignment length: {alignment_length:,} columns"
    )
    return identifiers, aligned_sequences


def save_alignment(
    identifiers: list[str],
    aligned_sequences: list[str],
    output_dir: Path
) -> None:
    """Write the generated alignment as a FASTA file."""
    records = [
        SeqRecord(Seq(sequence), id=sequence_id, description="reference-aligned")
        for sequence_id, sequence in zip(identifiers, aligned_sequences)
    ]
    SeqIO.write(records, str(output_dir / "protein_alignment.fasta"), "fasta")


# --------------------------- 4. CONSERVED COLUMNS AND MOTIFS ----------------

def discover_conserved_patterns(
    identifiers: list[str],
    aligned_sequences: list[str],
    conservation_threshold: float,
    max_motifs: int,
    output_dir: Path
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Find conserved alignment columns and merge adjacent columns into blocks."""
    print("\\n[4/9] Detecting conserved positions and candidate motifs...")

    matrix = np.array([list(sequence) for sequence in aligned_sequences])
    rows = []
    conserved_positions = []

    for column_index in range(matrix.shape[1]):
        column = matrix[:, column_index]
        residues = [residue for residue in column if residue != "-"]
        if not residues:
            continue

        counts = Counter(residues)
        residue, count = counts.most_common(1)[0]
        fraction = count / len(identifiers)
        gap_fraction = float(np.mean(column == "-"))

        rows.append({
            "alignment_position": column_index + 1,
            "most_common_residue": residue,
            "conservation_fraction": fraction,
            "gap_fraction": gap_fraction,
            "residue_counts": ";".join(
                f"{aa}:{n}" for aa, n in counts.most_common()
            )
        })

        if fraction >= conservation_threshold and gap_fraction <= 0.2:
            conserved_positions.append((column_index, residue, fraction))

    conservation_table = pd.DataFrame(rows)
    conservation_table.to_csv(
        output_dir / "conserved_alignment_positions.csv", index=False
    )

    # Merge nearby conserved positions into short candidate motif blocks.
    blocks = []
    current = []
    for item in conserved_positions:
        if not current or item[0] == current[-1][0] + 1:
            current.append(item)
        else:
            if len(current) >= 3:
                blocks.append(current)
            current = [item]
    if len(current) >= 3:
        blocks.append(current)

    motif_rows = []
    for number, block in enumerate(blocks[:max_motifs], start=1):
        start = block[0][0] + 1
        end = block[-1][0] + 1
        consensus = "".join(item[1] for item in block)
        mean_conservation = float(np.mean([item[2] for item in block]))
        motif_rows.append({
            "motif_id": f"CONSERVED_{number}",
            "alignment_start": start,
            "alignment_end": end,
            "consensus_pattern": consensus,
            "length": len(consensus),
            "mean_conservation": mean_conservation
        })

    motif_table = pd.DataFrame(motif_rows)
    motif_table.to_csv(output_dir / "discovered_candidate_motifs.csv", index=False)
    return conservation_table, motif_table


# --------------------------- 5. PAIRWISE SIMILARITY --------------------------

def calculate_pairwise_similarity(
    identifiers: list[str],
    aligned_sequences: list[str],
    identity_threshold: float,
    output_dir: Path
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calculate aligned identity and conservative similarity for each pair."""
    print("\\n[5/9] Comparing sequence similarity and evolutionary distance...")

    # Similarity uses BLOSUM62-positive substitutions among aligned residues.
    matrix = np.zeros((len(identifiers), len(identifiers)), dtype=float)
    identity_matrix = np.zeros_like(matrix)
    aligner = make_pairwise_aligner()
    substitution = aligner.substitution_matrix

    pair_rows = []
    for i in range(len(identifiers)):
        matrix[i, i] = 1.0
        identity_matrix[i, i] = 1.0

        for j in range(i + 1, len(identifiers)):
            seq_a = aligned_sequences[i]
            seq_b = aligned_sequences[j]

            compared = [
                (a, b) for a, b in zip(seq_a, seq_b)
                if a != "-" and b != "-"
            ]
            if not compared:
                identity = 0.0
                similarity = 0.0
            else:
                identity = sum(a == b for a, b in compared) / len(compared)
                similarity = sum(
                    substitution[a, b] > 0 for a, b in compared
                ) / len(compared)

            matrix[i, j] = matrix[j, i] = identity
            identity_matrix[i, j] = identity_matrix[j, i] = identity

            pair_rows.append({
                "sequence_a": identifiers[i],
                "sequence_b": identifiers[j],
                "aligned_residue_pairs": len(compared),
                "percent_identity": identity * 100,
                "percent_positive_substitutions": similarity * 100,
                "distance": 1 - identity,
                "passes_identity_threshold": identity >= identity_threshold
            })

    identity_table = pd.DataFrame(
        matrix, index=identifiers, columns=identifiers
    )
    identity_table.to_csv(output_dir / "pairwise_identity_matrix.csv")

    similarity_table = pd.DataFrame(
        pair_rows
    ).sort_values("percent_identity", ascending=False)
    similarity_table.to_csv(
        output_dir / "pairwise_similarity_report.csv", index=False
    )

    return identity_table, similarity_table


# --------------------------- 6. USER-SUPPLIED MOTIF SEARCH -------------------

def search_user_motifs(
    proteins: dict[str, str],
    motif_path: Path | None,
    output_dir: Path
) -> pd.DataFrame:
    """Search optional regular-expression motifs in unaligned sequences."""
    print("\\n[6/9] Searching user-supplied functional motif patterns...")

    if motif_path is None:
        print("      No motifs.csv supplied; motif search skipped.")
        empty = pd.DataFrame(columns=[
            "sequence_id", "motif_name", "pattern", "start", "end", "match"
        ])
        empty.to_csv(output_dir / "user_motif_matches.csv", index=False)
        return empty

    if not motif_path.exists():
        raise FileNotFoundError(f"Motif file not found: {motif_path}")

    motif_definitions = pd.read_csv(motif_path)
    if not {"motif_name", "pattern"}.issubset(motif_definitions.columns):
        raise ValueError("motifs.csv must contain motif_name and pattern.")

    matches = []
    for _, motif in motif_definitions.iterrows():
        name = str(motif["motif_name"])
        pattern = str(motif["pattern"])

        try:
            compiled = re.compile(pattern)
        except re.error as error:
            raise ValueError(f"Invalid regex for motif {name}: {error}") from error

        for sequence_id, sequence in proteins.items():
            for found in compiled.finditer(sequence):
                matches.append({
                    "sequence_id": sequence_id,
                    "motif_name": name,
                    "pattern": pattern,
                    "start": found.start() + 1,
                    "end": found.end(),
                    "match": found.group()
                })

    table = pd.DataFrame(matches, columns=[
        "sequence_id", "motif_name", "pattern", "start", "end", "match"
    ])
    table.to_csv(output_dir / "user_motif_matches.csv", index=False)
    print(f"      Motif matches found: {len(table):,}")
    return table


# --------------------------- 7. DOMAIN ANNOTATION SUMMARY --------------------

def analyse_domains(
    domain_path: Path | None,
    proteins: dict[str, str],
    output_dir: Path
) -> pd.DataFrame:
    """
    Validate and summarise domain annotations supplied by the user.

    The script does not infer domain identities. It analyses a domain table
    produced by a trusted annotation source or curated by the user.
    """
    print("\\n[7/9] Analysing functional domain annotations...")

    columns = ["sequence_id", "domain", "start", "end", "length"]
    if domain_path is None:
        print("      No domains.csv supplied; domain analysis skipped.")
        empty = pd.DataFrame(columns=columns)
        empty.to_csv(output_dir / "domain_annotations.csv", index=False)
        return empty

    if not domain_path.exists():
        raise FileNotFoundError(f"Domain file not found: {domain_path}")

    domains = pd.read_csv(domain_path)
    required = {"sequence_id", "domain", "start", "end"}
    if not required.issubset(domains.columns):
        raise ValueError(
            "domains.csv must contain sequence_id, domain, start, and end."
        )

    domains["sequence_id"] = domains["sequence_id"].astype(str)
    domains["start"] = pd.to_numeric(domains["start"], errors="coerce")
    domains["end"] = pd.to_numeric(domains["end"], errors="coerce")

    if domains[["start", "end"]].isna().any().any():
        raise ValueError("Domain start/end coordinates must be numeric.")

    domains["start"] = domains["start"].astype(int)
    domains["end"] = domains["end"].astype(int)

    for _, row in domains.iterrows():
        sequence_id = row["sequence_id"]
        if sequence_id not in proteins:
            raise ValueError(
                f"Domain annotation refers to unknown sequence: {sequence_id}"
            )
        if row["start"] < 1 or row["end"] < row["start"]:
            raise ValueError(
                f"Invalid domain coordinates for {sequence_id}: "
                f"{row['start']}-{row['end']}"
            )
        if row["end"] > len(proteins[sequence_id]):
            raise ValueError(
                f"Domain end exceeds sequence length for {sequence_id}."
            )

    domains["length"] = domains["end"] - domains["start"] + 1
    domains.to_csv(output_dir / "domain_annotations.csv", index=False)

    summary = (
        domains.groupby("domain")
        .agg(
            number_of_annotations=("sequence_id", "count"),
            number_of_sequences=("sequence_id", "nunique"),
            mean_domain_length=("length", "mean")
        )
        .reset_index()
        .sort_values("number_of_sequences", ascending=False)
    )
    summary.to_csv(output_dir / "domain_family_summary.csv", index=False)
    return domains


# --------------------------- 8. NEIGHBOUR-JOINING TREE -----------------------

def build_phylogenetic_tree(
    identifiers: list[str],
    identity_table: pd.DataFrame,
    output_dir: Path
) -> None:
    """Build an exploratory neighbour-joining tree from 1 - pairwise identity."""
    print("\\n[8/9] Building an exploratory neighbour-joining tree...")

    names = list(identifiers)
    lower_triangle = []

    for i, name_i in enumerate(names):
        row = []
        for j in range(i + 1):
            if i == j:
                row.append(0.0)
            else:
                identity = float(identity_table.loc[name_i, names[j]])
                row.append(max(0.0, 1.0 - identity))
        lower_triangle.append(row)

    distance_matrix = DistanceMatrix(names, lower_triangle)
    constructor = DistanceTreeConstructor()
    tree = constructor.nj(distance_matrix)

    tree_path = output_dir / "protein_neighbour_joining_tree.newick"
    Phylo.write(tree, str(tree_path), "newick")

    fig = plt.figure(figsize=(10, max(5, len(names) * 0.35)))
    ax = fig.add_subplot(1, 1, 1)
    Phylo.draw(tree, axes=ax, do_show=False, show_confidence=False)
    ax.set_title("Exploratory Protein Neighbour-Joining Tree")
    fig.tight_layout()
    fig.savefig(output_dir / "03_phylogenetic_tree.png", dpi=200)
    plt.close(fig)


# --------------------------- 9. VISUALISATIONS + DATABASE -------------------

def create_plots(
    statistics: pd.DataFrame,
    identity_table: pd.DataFrame,
    conservation_table: pd.DataFrame,
    domains: pd.DataFrame,
    output_dir: Path
) -> None:
    """Create sequence-length, identity, conservation, and domain plots."""
    print("\\n[9/9] Creating plots and exporting the database...")

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(statistics["sequence_id"], statistics["length_aa"])
    ax.set_ylabel("Length (amino acids)")
    ax.set_title("Protein Sequence Lengths")
    ax.tick_params(axis="x", rotation=70)
    fig.tight_layout()
    fig.savefig(output_dir / "01_sequence_lengths.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 7))
    image = ax.imshow(
        identity_table.to_numpy(), vmin=0, vmax=1, cmap="viridis"
    )
    ax.set_xticks(range(len(identity_table.columns)))
    ax.set_yticks(range(len(identity_table.index)))
    ax.set_xticklabels(identity_table.columns, rotation=90, fontsize=7)
    ax.set_yticklabels(identity_table.index, fontsize=7)
    ax.set_title("Pairwise Protein Sequence Identity")
    fig.colorbar(image, ax=ax, label="Fraction identity")
    fig.tight_layout()
    fig.savefig(output_dir / "02_sequence_identity_heatmap.png", dpi=200)
    plt.close(fig)

    if not conservation_table.empty:
        fig, ax = plt.subplots(figsize=(10, 4))
        ax.plot(
            conservation_table["alignment_position"],
            conservation_table["conservation_fraction"]
        )
        ax.axhline(0.7, linestyle="--", linewidth=1)
        ax.set_ylim(0, 1.05)
        ax.set_xlabel("Alignment position")
        ax.set_ylabel("Most common residue fraction")
        ax.set_title("Conservation Across Protein Alignment")
        fig.tight_layout()
        fig.savefig(output_dir / "04_conservation_profile.png", dpi=200)
        plt.close(fig)

    if not domains.empty:
        domain_counts = domains["domain"].value_counts().head(20)
        fig, ax = plt.subplots(figsize=(9, 5))
        domain_counts.sort_values().plot(kind="barh", ax=ax)
        ax.set_xlabel("Number of annotations")
        ax.set_title("Most Frequently Annotated Protein Domains")
        fig.tight_layout()
        fig.savefig(output_dir / "05_domain_frequency.png", dpi=200)
        plt.close(fig)


def export_database_and_summary(
    proteins: dict[str, str],
    statistics: pd.DataFrame,
    similarity: pd.DataFrame,
    conservation: pd.DataFrame,
    motifs: pd.DataFrame,
    motif_matches: pd.DataFrame,
    domains: pd.DataFrame,
    output_dir: Path
) -> None:
    """Store key result tables in SQLite and write a plain-text report."""
    database_path = output_dir / "protein_evolution_results.sqlite"

    with sqlite3.connect(database_path) as connection:
        statistics.to_sql(
            "sequence_statistics", connection, if_exists="replace", index=False
        )
        similarity.to_sql(
            "pairwise_similarity", connection, if_exists="replace", index=False
        )
        conservation.to_sql(
            "conserved_positions", connection, if_exists="replace", index=False
        )
        motifs.to_sql(
            "candidate_motifs", connection, if_exists="replace", index=False
        )
        motif_matches.to_sql(
            "user_motif_matches", connection, if_exists="replace", index=False
        )
        domains.to_sql(
            "domain_annotations", connection, if_exists="replace", index=False
        )

        run_info = pd.DataFrame([{
            "analysis_date": datetime.now().isoformat(timespec="seconds"),
            "number_of_proteins": len(proteins),
            "minimum_sequence_length": min(map(len, proteins.values())),
            "maximum_sequence_length": max(map(len, proteins.values())),
            "database_note": "Educational exploratory protein-family analysis"
        }])
        run_info.to_sql(
            "run_info", connection, if_exists="replace", index=False
        )

    top_pairs = similarity.head(5)
    report = [
        "PROTEIN EVOLUTION AND FUNCTIONAL DOMAIN ANALYSIS",
        "================================================",
        f"Analysis date: {datetime.now().isoformat(timespec='seconds')}",
        f"Protein sequences analysed: {len(proteins):,}",
        f"Candidate conserved motif blocks: {len(motifs):,}",
        f"User-defined motif matches: {len(motif_matches):,}",
        f"Domain annotations supplied: {len(domains):,}",
        "",
        "Top pairwise identity comparisons:",
        top_pairs.to_string(index=False) if not top_pairs.empty else "None",
        "",
        "Interpretation cautions:",
        "- Similarity is evidence for relatedness, not proof of function.",
        "- Automatically discovered motifs are candidate patterns.",
        "- Domain annotations were supplied externally, not predicted here.",
        "- The tree is exploratory and uses simple 1 - identity distances.",
        "- Use a high-quality MSA and suitable evolutionary model for research."
    ]
    (output_dir / "analysis_summary.txt").write_text(
        "\\n".join(report), encoding="utf-8"
    )


# --------------------------- COMMAND-LINE INTERFACE -------------------------

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Protein family, motif, domain, and evolutionary analysis."
    )
    parser.add_argument("--fasta", required=True,
                        help="Input protein FASTA file.")
    parser.add_argument("--domains", default=None,
                        help="Optional domain annotation CSV.")
    parser.add_argument("--motifs", default=None,
                        help="Optional regular-expression motif CSV.")
    parser.add_argument("--out", default="protein_evolution_results",
                        help="Output directory.")
    parser.add_argument("--identity-threshold", type=float, default=0.30,
                        help="Identity threshold for related-pair flag (0-1).")
    parser.add_argument("--motif-conservation", type=float, default=0.70,
                        help="Minimum column conservation fraction (0-1).")
    parser.add_argument("--max-motifs", type=int, default=20,
                        help="Maximum number of discovered motif blocks.")
    return parser.parse_args()


def main():
    args = parse_arguments()

    if not 0 <= args.identity_threshold <= 1:
        raise ValueError("--identity-threshold must be between 0 and 1.")
    if not 0 < args.motif_conservation <= 1:
        raise ValueError("--motif-conservation must be greater than 0 and at most 1.")
    if args.max_motifs < 1:
        raise ValueError("--max-motifs must be at least 1.")

    output_dir = Path(args.out)
    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        proteins = load_proteins(Path(args.fasta))

        statistics = calculate_sequence_statistics(proteins, output_dir)

        identifiers, aligned_sequences = progressive_reference_alignment(
            proteins
        )
        save_alignment(identifiers, aligned_sequences, output_dir)

        conservation, discovered_motifs = discover_conserved_patterns(
            identifiers,
            aligned_sequences,
            args.motif_conservation,
            args.max_motifs,
            output_dir
        )

        identity_table, similarity = calculate_pairwise_similarity(
            identifiers,
            aligned_sequences,
            args.identity_threshold,
            output_dir
        )

        motif_matches = search_user_motifs(
            proteins,
            Path(args.motifs) if args.motifs else None,
            output_dir
        )

        domains = analyse_domains(
            Path(args.domains) if args.domains else None,
            proteins,
            output_dir
        )

        build_phylogenetic_tree(
            identifiers, identity_table, output_dir
        )

        create_plots(
            statistics, identity_table, conservation, domains, output_dir
        )

        export_database_and_summary(
            proteins,
            statistics,
            similarity,
            conservation,
            discovered_motifs,
            motif_matches,
            domains,
            output_dir
        )

        print("\\nProtein analysis completed successfully.")
        print(f"      Proteins analysed: {len(proteins):,}")
        print(f"      Pairwise comparisons: {len(similarity):,}")
        print(f"      Candidate motif blocks: {len(discovered_motifs):,}")
        print(f"      Domain annotations: {len(domains):,}")
        print(f"      Results folder: {output_dir.resolve()}")

    except Exception as error:
        print(f"\\nERROR: {error}", file=sys.stderr)
        print(
            "Check the FASTA format, unique sequence IDs, protein alphabet, "
            "and optional CSV column names.",
            file=sys.stderr
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
