"""Read the frozen experiment. Pairing follows labels, even after shuffling."""
import csv
from dataclasses import dataclass
import hashlib
from pathlib import Path
import re


@dataclass(frozen=True)
class Sample:
    run: str
    donor: str
    condition: str
    geo: str


def verify_inputs(directory: Path):
    """Check both files before parsing. Refuse absent or extra manifest entries."""
    lines = (directory / "SHA256SUMS").read_text().splitlines()
    if len(lines) != 2:
        raise ValueError("Expected exactly two SHA-256 entries")
    for name in ("counts.tsv", "samples.tsv"):
        digest = hashlib.sha256((directory / name).read_bytes()).hexdigest()
        if f"{digest}  data/{name}" not in lines:
            raise ValueError(f"SHA-256 mismatch for {name}")


def read_samples(path: Path):
    """Return samples ordered by donor, then untreated before treated."""
    with path.open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        if next(rows, []) != ["run", "donor", "condition", "geo"]:
            raise ValueError("Malformed sample header")
        samples = []
        for row in rows:
            if len(row) != 4 or not all(value.strip() for value in row):
                raise ValueError("Incomplete sample record")
            samples.append(Sample(*row))
    donors = sorted({s.donor for s in samples})
    by_pair = {(s.donor, s.condition): s for s in samples}
    pairs = [(d, c) for d in donors for c in ("untrt", "trt")]
    if len(samples) != 8 or len(donors) != 4 or set(by_pair) != set(pairs):
        raise ValueError("Expected four donors with one untrt and one trt each")
    if len({s.run for s in samples}) != 8 or len({s.geo for s in samples}) != 8:
        raise ValueError("Duplicate run or GEO accession")
    return [by_pair[p] for p in pairs]


def read_counts(path: Path, samples):
    """Validate counts and align columns to the canonical sample order."""
    counts = {}
    with path.open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows, [])
        if (len(header) != len(samples) + 1 or header[0] != "gene"
                or set(header[1:]) != {s.run for s in samples}):
            raise ValueError("Matrix columns must match sample runs exactly")
        order = [header.index(s.run) for s in samples]
        for line, row in enumerate(rows, 2):
            if len(row) != len(header) or not re.fullmatch(r"ENSG[0-9]{11}", row[0]):
                raise ValueError(f"Invalid matrix row {line}")
            if row[0] in counts:
                raise ValueError(f"Duplicate gene {row[0]}")
            if not all(value.isascii() and value.isdecimal() for value in row[1:]):
                raise ValueError(f"Invalid count at row {line}")
            counts[row[0]] = tuple(int(row[i]) for i in order)
    if not counts or any(sum(column) == 0 for column in zip(*counts.values())):
        raise ValueError("Empty matrix or zero library size")
    return counts
