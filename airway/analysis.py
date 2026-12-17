"""Orchestrate the fixed analysis and one-at-a-time sensitivity checks."""
from dataclasses import dataclass
from pathlib import Path

from .effects import Response, responses, screen
from .inputs import Sample, read_counts, read_samples, verify_inputs
from .normalize import normalize, size_factors

# Marker selected from the original paper, followed by a post hoc counterexample.
EXAMPLES = {"ENSG00000103196": "CRISPLD2", "ENSG00000111087": "GLI1"}


@dataclass
class Analysis:
    samples: list[Sample]
    totals: list[int]
    factors: tuple[float, ...]
    rows: list[Response]
    summary: dict

    @property
    def donors(self):
        return [s.donor for s in self.samples[::2]]


def analyze(directory: Path):
    """Make the core screen and rerun it with one assumption changed at a time."""
    verify_inputs(directory)
    samples = read_samples(directory / "samples.tsv")
    raw = read_counts(directory / "counts.tsv", samples)
    totals = [sum(col) for col in zip(*raw.values())]
    factors, reference = size_factors(raw)
    trials = []
    for minimum, pseudo in [(10, 0.5), (5, 0.5), (20, 0.5), (10, 1.0)]:
        normalized = dict(normalize(raw, factors, minimum))
        current = list(responses(normalized, pseudo))
        selected = {r.gene for r in current if abs(r.mean) >= 1
                    and r.concordant and r.survives()}
        if not trials:
            baseline = selected
            rows = current
        trials.append(dict(minimum=minimum, pseudocount=pseudo, retained=len(current),
                           large=sum(abs(r.mean) >= 1 for r in current),
                           both=len(selected), shared=len(baseline & selected)))
    summary = dict(genes=len(raw), reference=reference, retained=len(rows),
                   screen=screen(rows), sensitivity=trials)
    return Analysis(samples, totals, factors, rows, summary)
