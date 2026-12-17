"""File-based stages shared by Snakemake and the offline Make runner."""
import argparse
import json
from pathlib import Path

from .analysis import analyze_prepared
from .config import Settings
from .figure import render_figure
from .prepare import Prepared, prepare
from .tables import write_tables


def run_screen(matrix, config, folder):
    """Write the four tables and a small figure input using full precision."""
    settings = Settings.load(config)
    result = analyze_prepared(Prepared.load(matrix), settings)
    write_tables(result, folder)
    values = dict(donors=result.donors, examples=result.plot_values())
    (folder / "plot.json").write_text(json.dumps(values, indent=2) + "\n")
    totals = result.summary["screen"]["total"]
    print(f"{folder.name} / {totals['both']} of {totals['large']} pass both checks")


def run_plot(folder):
    """Redraw one figure without loading the expression matrix."""
    values = json.loads((folder / "plot.json").read_text())
    settings = Settings.load(folder / "config.json")
    svg = render_figure(values["donors"], settings, values["examples"])
    (folder / "donors.svg").write_text(svg, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("data", type=Path)
    prep.add_argument("matrix", type=Path)
    screen = sub.add_parser("screen")
    screen.add_argument("matrix", type=Path)
    screen.add_argument("config", type=Path)
    screen.add_argument("folder", type=Path)
    sub.add_parser("plot").add_argument("folder", type=Path)
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare(args.data).save(args.matrix)
    elif args.stage == "screen":
        run_screen(args.matrix, args.config, args.folder)
    else:
        run_plot(args.folder)


if __name__ == "__main__":
    main()
