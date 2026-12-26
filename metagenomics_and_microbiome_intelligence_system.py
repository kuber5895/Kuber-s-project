"""Metagenomics and Microbiome Intelligence System (single-file CLI)."""

from __future__ import annotations

import argparse
import gzip
import json
import math
import sqlite3
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage

try:
    from Bio import SeqIO
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False


DEFAULT_TAXONOMY_DB: dict[str, tuple[str, str]] = {
    # k-mer signature -> (taxon_name, lineage)
    "ATGCGTAC": ("Escherichia coli", "Bacteria;Proteobacteria;Gammaproteobacteria;Enterobacteriaceae"),
    "GCTAGCTA": ("Bacteroides fragilis", "Bacteria;Bacteroidota;Bacteroidia;Bacteroidaceae"),
    "TGCATGCA": ("Lactobacillus acidophilus", "Bacteria;Bacillota;Bacilli;Lactobacillaceae"),
    "CGTACGTA": ("Pseudomonas aeruginosa", "Bacteria;Pseudomonadota;Gammaproteobacteria;Pseudomonadaceae"),
    "AACCGGTT": ("Akkermansia muciniphila", "Bacteria;Verrucomicrobiota;Verrucomicrobiae;Akkermansiaceae"),
    "TTGGCCAA": ("Faecalibacterium prausnitzii", "Bacteria;Bacillota;Clostridia;Ruminococcaceae"),
    "GGCCAATT": ("Methanobrevibacter smithii", "Archaea;Euryarchaeota;Methanobacteria;Methanobacteriaceae"),
    "CCGGTTAA": ("Staphylococcus epidermidis", "Bacteria;Bacillota;Bacilli;Staphylococcaceae"),
}


@dataclass
class ReadRecord:
    sample_id: str
    read_id: str
    sequence: str
    gc_content: float
    length: int


def open_text_auto(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_fasta_records(path: Path, sample_id: str) -> list[ReadRecord]:
    records: list[ReadRecord] = []
    if HAS_BIOPYTHON and path.suffix != ".gz":
        for rec in SeqIO.parse(str(path), "fasta"):
            seq = str(rec.seq).upper().replace("U", "T")
            records.append(_build_read_record(sample_id, rec.id, seq))
        return records

    header = None
    chunks: list[str] = []
    with open_text_auto(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(chunks).upper().replace("U", "T")
                    records.append(_build_read_record(sample_id, header, seq))
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            seq = "".join(chunks).upper().replace("U", "T")
            records.append(_build_read_record(sample_id, header, seq))
    return records


def _build_read_record(sample_id: str, read_id: str, seq: str) -> ReadRecord:
    valid = [b for b in seq if b in ("A", "C", "G", "T")]
    length = len(valid)
    gc = (sum(1 for b in valid if b in ("G", "C")) / length) if length else 0.0
    return ReadRecord(sample_id=sample_id, read_id=read_id, sequence=seq, gc_content=gc, length=length)


def classify_read(seq: str, k: int = 8, db: dict[str, tuple[str, str]] = DEFAULT_TAXONOMY_DB) -> tuple[str, str, float]:
    clean = "".join(b for b in seq.upper() if b in ("A", "C", "G", "T"))
    if len(clean) < k:
        return ("Unclassified", "Unclassified", 0.0)
    kmers = [clean[i : i + k] for i in range(len(clean) - k + 1)]
    hits = [db[km] for km in kmers if km in db]
    if not hits:
        return ("Unclassified", "Unclassified", 0.0)
    counts = Counter(hits)
    (taxon, lineage), hit_count = counts.most_common(1)[0]
    confidence = hit_count / len(kmers)
    return (taxon, lineage, confidence)


def init_sqlite_db(db_path: Path) -> sqlite3.Connection:
    conn = sqlite3.connect(str(db_path))
    cur = conn.cursor()
    cur.executescript(
        """
        CREATE TABLE IF NOT EXISTS samples (
            sample_id TEXT PRIMARY KEY,
            source_file TEXT NOT NULL,
            read_count INTEGER NOT NULL,
            mean_gc REAL NOT NULL,
            mean_length REAL NOT NULL
        );

        CREATE TABLE IF NOT EXISTS read_assignments (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            sample_id TEXT NOT NULL,
            read_id TEXT NOT NULL,
            taxon TEXT NOT NULL,
            lineage TEXT NOT NULL,
            confidence REAL NOT NULL,
            gc_content REAL NOT NULL,
            length INTEGER NOT NULL,
            FOREIGN KEY (sample_id) REFERENCES samples(sample_id)
        );

        CREATE TABLE IF NOT EXISTS diversity_metrics (
            sample_id TEXT PRIMARY KEY,
            richness INTEGER NOT NULL,
            shannon_h REAL NOT NULL,
            simpson_d REAL NOT NULL,
            pielou_j REAL NOT NULL,
            FOREIGN KEY (sample_id) REFERENCES samples(sample_id)
        );
        """
    )
    conn.commit()
    return conn


def store_sample_results(
    conn: sqlite3.Connection,
    sample_id: str,
    source_file: str,
    records: list[ReadRecord],
    assignments: list[tuple[str, str, float]],
) -> None:
    cur = conn.cursor()
    cur.execute("DELETE FROM read_assignments WHERE sample_id = ?", (sample_id,))
    cur.execute("DELETE FROM samples WHERE sample_id = ?", (sample_id,))

    read_count = len(records)
    mean_gc = float(np.mean([r.gc_content for r in records])) if records else 0.0
    mean_len = float(np.mean([r.length for r in records])) if records else 0.0

    cur.execute(
        "INSERT INTO samples (sample_id, source_file, read_count, mean_gc, mean_length) VALUES (?, ?, ?, ?, ?)",
        (sample_id, source_file, read_count, mean_gc, mean_len),
    )

    rows = [
        (rec.sample_id, rec.read_id, taxon, lineage, conf, rec.gc_content, rec.length)
        for rec, (taxon, lineage, conf) in zip(records, assignments)
    ]
    cur.executemany(
        """
        INSERT INTO read_assignments (sample_id, read_id, taxon, lineage, confidence, gc_content, length)
        VALUES (?, ?, ?, ?, ?, ?, ?)
        """,
        rows,
    )
    conn.commit()


def compute_alpha_diversity(counts: np.ndarray) -> dict[str, float]:
    counts = np.asarray(counts, dtype=float)
    counts = counts[counts > 0]
    richness = int(counts.size)
    if richness == 0:
        return {"richness": 0.0, "shannon_h": 0.0, "simpson_d": 0.0, "pielou_j": 0.0}
    total = counts.sum()
    p = counts / total
    shannon_h = float(-np.sum(p * np.log(p)))
    simpson_d = float(1.0 - np.sum(p ** 2))
    pielou_j = float(shannon_h / math.log(richness)) if richness > 1 else 0.0
    return {
        "richness": float(richness),
        "shannon_h": shannon_h,
        "simpson_d": simpson_d,
        "pielou_j": pielou_j,
    }


def build_abundance_matrix(conn: sqlite3.Connection) -> pd.DataFrame:
    df = pd.read_sql_query(
        """
        SELECT sample_id, taxon, COUNT(*) AS read_count
        FROM read_assignments
        GROUP BY sample_id, taxon
        """,
        conn,
    )
    if df.empty:
        return pd.DataFrame()
    matrix = df.pivot(index="sample_id", columns="taxon", values="read_count").fillna(0.0)
    return matrix


def bray_curtis_matrix(rel_abundance: pd.DataFrame) -> pd.DataFrame:
    if rel_abundance.empty:
        return pd.DataFrame()
    samples = list(rel_abundance.index)
    arr = rel_abundance.to_numpy(dtype=float)
    n = len(samples)
    dist = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            denom = np.sum(arr[i] + arr[j])
            d = (np.sum(np.abs(arr[i] - arr[j])) / denom) if denom > 0 else 0.0
            dist[i, j] = dist[j, i] = d
    return pd.DataFrame(dist, index=samples, columns=samples)


def update_diversity_table(conn: sqlite3.Connection, matrix: pd.DataFrame) -> None:
    cur = conn.cursor()
    cur.execute("DELETE FROM diversity_metrics")
    for sample_id, row in matrix.iterrows():
        metrics = compute_alpha_diversity(row.to_numpy(dtype=float))
        cur.execute(
            """
            INSERT INTO diversity_metrics (sample_id, richness, shannon_h, simpson_d, pielou_j)
            VALUES (?, ?, ?, ?, ?)
            """,
            (
                sample_id,
                int(metrics["richness"]),
                metrics["shannon_h"],
                metrics["simpson_d"],
                metrics["pielou_j"],
            ),
        )
    conn.commit()


def generate_synthetic_cohort(out_dir: Path, seed: int = 42) -> list[Path]:
    rng = np.random.default_rng(seed)
    out_dir.mkdir(parents=True, exist_ok=True)
    motifs = list(DEFAULT_TAXONOMY_DB.keys())
    profiles = {
        "gut_healthy": [0.05, 0.30, 0.25, 0.02, 0.15, 0.20, 0.02, 0.01],
        "gut_dysbiosis": [0.35, 0.08, 0.05, 0.25, 0.02, 0.03, 0.02, 0.20],
        "soil_rhizosphere": [0.15, 0.05, 0.05, 0.45, 0.05, 0.05, 0.15, 0.05],
    }
    bases = np.array(["A", "C", "G", "T"])
    paths: list[Path] = []
    for sample_id, probs in profiles.items():
        fasta_path = out_dir / f"{sample_id}.fasta"
        lines: list[str] = []
        for i in range(120):
            motif = motifs[int(rng.choice(len(motifs), p=probs))]
            flank_l = "".join(rng.choice(bases, size=int(rng.integers(20, 45))))
            flank_r = "".join(rng.choice(bases, size=int(rng.integers(20, 45))))
            seq = f"{flank_l}{motif}{flank_r}"
            lines.append(f">{sample_id}_read_{i:03d}")
            lines.append(seq)
        fasta_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        paths.append(fasta_path)
    return paths


def run_pipeline(fasta_paths: Iterable[Path], db_path: Path, out_dir: Path, k: int = 8) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    conn = init_sqlite_db(db_path)

    loaded_samples = 0
    for path in fasta_paths:
        if not path.exists():
            continue
        sample_id = path.stem.replace(".fa", "").replace(".fasta", "")
        records = parse_fasta_records(path, sample_id)
        assignments = [classify_read(r.sequence, k=k) for r in records]
        store_sample_results(conn, sample_id, str(path), records, assignments)
        loaded_samples += 1

    matrix = build_abundance_matrix(conn)
    if matrix.empty:
        conn.close()
        return {"status": "empty", "samples": 0}

    update_diversity_table(conn, matrix)
    rel_abundance = matrix.div(matrix.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    bc_df = bray_curtis_matrix(rel_abundance)

    matrix.to_csv(out_dir / "abundance_counts.csv")
    rel_abundance.to_csv(out_dir / "relative_abundance.csv")
    bc_df.to_csv(out_dir / "bray_curtis_distance.csv")

    alpha_df = pd.read_sql_query("SELECT * FROM diversity_metrics ORDER BY sample_id", conn)
    alpha_df.to_csv(out_dir / "alpha_diversity.csv", index=False)

    linkage_summary = []
    if len(bc_df) >= 2:
        condensed = squareform(bc_df.to_numpy(dtype=float), checks=False)
        Z = linkage(condensed, method="average")
        linkage_summary = Z.tolist()

    summary = {
        "samples_ingested": loaded_samples,
        "taxa_detected": int(matrix.shape[1]),
        "alpha_diversity": alpha_df.to_dict(orient="records"),
        "bray_curtis_distance": bc_df.to_dict(),
        "upgma_linkage": linkage_summary,
    }
    (out_dir / "intelligence_report.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    conn.close()
    return summary


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Metagenomics and Microbiome Intelligence System")
    parser.add_argument("--fasta", nargs="*", type=Path, help="Input FASTA/FASTA.GZ sample files")
    parser.add_argument("--demo", action="store_true", help="Generate and analyze synthetic cohort FASTA files")
    parser.add_argument("--db", type=Path, default=Path("microbiome.db"), help="SQLite database path")
    parser.add_argument("--out", type=Path, default=Path("microbiome_output"), help="Output directory")
    parser.add_argument("-k", type=int, default=8, help="K-mer size for taxonomic matching")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    fasta_files = list(args.fasta or [])
    if args.demo or not fasta_files:
        fasta_files = generate_synthetic_cohort(args.out / "synthetic_fasta")

    report = run_pipeline(fasta_files, args.db, args.out, k=args.k)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())