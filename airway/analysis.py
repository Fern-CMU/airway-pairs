"""Run the configured analysis and one-at-a-time sensitivity checks."""
from dataclasses import dataclass
from pathlib import Path

from .config import Settings
from .effects import Response, responses, screen
from .inputs import Sample
from .normalize import filter_rows
from .prepare import Prepared, prepare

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

    def plot_values(self):
        """Keep only the unrounded values used to draw the two examples."""
        return {EXAMPLES[r.gene]: [*r.effects, r.mean] for r in self.rows if r.gene in EXAMPLES}


def analyze(directory: Path, settings=None):
    """Make the core screen and rerun it with one assumption changed at a time."""
    if settings is None:
        settings = Settings.load()
    return analyze_prepared(prepare(directory), settings)


def analyze_prepared(data: Prepared, settings: Settings):
    """Apply one profile to the same unrounded matrix as all other profiles."""
    threshold = settings.log2fc_threshold
    trials = []
    for minimum, pseudo in settings.scenarios():
        normalized = dict(filter_rows(data.normalized.items(), minimum, settings.min_samples))
        current = list(responses(normalized, pseudo))
        selected = {r.gene for r in current if r.passes_both(threshold)}
        if not trials:
            baseline = selected
            rows = current
        trials.append(dict(minimum=minimum, pseudocount=pseudo, retained=len(current),
                           large=sum(abs(r.mean) >= threshold for r in current),
                           both=len(selected), shared=len(baseline & selected)))
    summary = dict(genes=len(data.normalized), reference=data.reference, retained=len(rows),
                   screen=screen(rows, threshold), sensitivity=trials)
    return Analysis(settings, data.samples, data.totals, data.factors, rows, summary)
