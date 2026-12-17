"""Inputs shared by exploratory PCA, paired differential testing and GSEA."""
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from ..inputs import read_counts, read_samples, verify_inputs

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "build" / "advanced"
DEFAULT = ROOT / "build" / "workflow" / "default"


def options(section):
    return json.loads((ROOT / "config/advanced.json").read_text())[section]


def save_json(name, record):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


def save_table(name, df):
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / name, index=False, sep="\t", na_rep="NA", lineterminator="\n")


def reference(name, filename):
    folder = ROOT / "references" / name
    path = folder / filename
    digest = sha256(path.read_bytes()).hexdigest()
    lines = (folder / "SHA256SUMS").read_text().splitlines()
    if f"{digest}  {filename}" not in lines:
        raise ValueError(f"Unexpected reference checksum for {filename}")
    return path


def symbols():
    table = pd.read_csv(reference("genes", "genes.tsv"), sep="\t", keep_default_na=False)
    if not table.gene.is_unique or not table.symbol.is_unique:
        raise ValueError("Ambiguous gene symbol table")
    return dict(zip(table.gene, table.symbol))


def model_inputs():
    """Mirror the baseline expression filter, keeping *all* passing genes.

    The earlier screen provides a gene index only. PyDESeq2 always receives
    the corresponding integer counts and estimates its own size factors.
    """
    data = ROOT / "data"
    verify_inputs(data)
    samples = read_samples(data / "samples.tsv")
    raw = read_counts(data / "counts.tsv", samples)
    screen = pd.read_csv(DEFAULT / "effects.tsv", sep="\t", index_col="gene")
    if not screen.index.is_unique or len(screen) < 2:
        raise ValueError("Expected at least two unique genes in the expression filter")
    meta = pd.DataFrame([s.__dict__ for s in samples]).set_index("run")
    meta["condition"] = pd.Categorical(meta.condition, categories=["untrt", "trt"])
    counts = pd.DataFrame({g: raw[g] for g in screen.index}, index=meta.index, dtype=np.int64)
    counts.columns.name = "gene"
    return counts, meta, screen
