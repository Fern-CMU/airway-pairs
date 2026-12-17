"""Compare selected Ensembl IDs after changing only the count floor."""
import argparse
import csv
import json
from pathlib import Path


def selected(folder):
    with (folder / "effects.tsv").open(newline="") as handle:
        return {r["gene"] for r in csv.DictReader(handle, delimiter="\t") if r["both"] == "1"}


def compare(out):
    base, strict = out / "default", out / "strict"
    a, b = [json.loads((folder / "config.json").read_text()) for folder in (base, strict)]
    if a.pop("min_count") >= b.pop("min_count") or a != b:
        raise ValueError("Raise only min_count for the strict profile")
    original, retained = selected(base), selected(strict)
    if not retained <= original:
        raise ValueError("Unexpected new hits after filtering with fixed size factors")
    with (out / "comparison.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", "status"])
        for gene in sorted(original):
            writer.writerow([gene, "retained" if gene in retained else "filtered_out"])
    print(f"Retained {len(retained)} of {len(original)}. Filtered out {len(original - retained)}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path("build"))
    compare(parser.parse_args().root)
