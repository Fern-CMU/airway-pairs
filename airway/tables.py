"""Machine-readable results. Classifications are computed before rounding."""
from pathlib import Path
import csv
import json

from .analysis import Analysis, EXAMPLES


def write_tables(a: Analysis, out: Path):
    """Save QC, summary and all retained genes in source order."""
    out.mkdir(exist_ok=True, parents=True)
    a.settings.save(out / "config.json")
    threshold = a.settings.log2fc_threshold
    with (out / "samples.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["run", "donor", "condition", "total_counts", "size_factor"])
        for sample, total, sf in zip(a.samples, a.totals, a.factors):
            writer.writerow([sample.run, sample.donor, sample.condition, total, f"{sf:.8f}"])
    with (out / "effects.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", "example_symbol", "mean_log2", "geometric_ratio",
                         *["log2_" + d for d in a.donors],
                         *["without_" + d for d in a.donors],
                         "large", "concordant", "omission_pass", "both", "every_donor"])
        for r in a.rows:
            large = abs(r.mean) >= threshold
            values = (r.mean, 2**r.mean, *r.effects, *r.omitted)
            flags = (large, r.concordant, r.survives(threshold),
                     r.passes_both(threshold), r.every_donor(threshold))
            writer.writerow([r.gene, EXAMPLES.get(r.gene, ""),
                             *(f"{x:.8f}" for x in values), *map(int, flags)])
    (out / "summary.json").write_text(json.dumps(a.summary, indent=2) + "\n")
