"""Compute the shared, unfiltered expression matrix once per input snapshot."""
from dataclasses import asdict, dataclass
import gzip
import json
from pathlib import Path

from .inputs import Sample, read_counts, read_samples, verify_inputs
from .normalize import normalize_all, size_factors


@dataclass
class Prepared:
    samples: list[Sample]
    totals: list[int]
    factors: tuple[float, ...]
    reference: int
    normalized: dict[str, tuple[float, ...]]

    def save(self, path: Path):
        """Round-trip Python floats exactly. The display TSV is rounded to 8 decimals."""
        record = dict(samples=[asdict(s) for s in self.samples], totals=self.totals,
                      factors=self.factors, reference=self.reference, normalized=self.normalized)
        data = json.dumps(record, allow_nan=False, separators=(",", ":")).encode()
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(gzip.compress(data, compresslevel=3, mtime=0))

    @classmethod
    def load(cls, path: Path):
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            data = json.load(handle)
        return cls([Sample(**s) for s in data["samples"]], data["totals"],
                   tuple(data["factors"]), data["reference"],
                   {g: tuple(row) for g, row in data["normalized"].items()})


def prepare(directory: Path):
    """Validate the fixed experiment and normalize before applying any profile."""
    verify_inputs(directory)
    samples = read_samples(directory / "samples.tsv")
    raw = read_counts(directory / "counts.tsv", samples)
    totals = [sum(column) for column in zip(*raw.values())]
    factors, reference = size_factors(raw)
    return Prepared(samples, totals, factors, reference, dict(normalize_all(raw, factors)))
