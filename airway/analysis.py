"""Run the configured analysis and one-at-a-time sensitivity checks."""
from dataclasses import dataclass
from pathlib import Path

from .config import Settings
from .effects import Response, responses, screen
from .inputs import Sample, read_counts, read_samples, verify_inputs
from .normalize import normalize, size_factors

# Marker selected from the original paper, followed by a post hoc counterexample.
EXAMPLES = {"ENSG00000103196": "CRISPLD2", "ENSG00000111087": "GLI1"}


@dataclass
class Analysis:
    settings: Settings
    samples: list[Sample]
    totals: list[int]
    factors: tuple[float, ...]
    rows: list[Response]
    summary: dict

    @property
    def donors(self):
        return [s.donor for s in self.samples[::2]]


def analyze(directory: Path, settings=None):
    """Make the core screen and rerun it with one assumption changed at a time."""
    if settings is None:
        settings = Settings.load()
    threshold = settings.log2fc_threshold
    verify_inputs(directory)
    samples = read_samples(directory / "samples.tsv")
    raw = read_counts(directory / "counts.tsv", samples)
    totals = [sum(col) for col in zip(*raw.values())]
    factors, reference = size_factors(raw)
    trials = []
    for minimum, pseudo in settings.scenarios():
        normalized = dict(normalize(raw, factors, minimum, settings.min_samples))
        current = list(responses(normalized, pseudo))
        selected = {r.gene for r in current if r.passes_both(threshold)}
        if not trials:
            baseline = selected
            rows = current
        trials.append(dict(minimum=minimum, pseudocount=pseudo, retained=len(current),
                           large=sum(abs(r.mean) >= threshold for r in current),
                           both=len(selected), shared=len(baseline & selected)))
    summary = dict(genes=len(raw), reference=reference, retained=len(rows),
                   screen=screen(rows, threshold), sensitivity=trials)
    return Analysis(settings, samples, totals, factors, rows, summary)
