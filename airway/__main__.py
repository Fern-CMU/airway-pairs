"""Run from the repository root with python3 -m airway."""
import argparse
from pathlib import Path

from .analysis import analyze
from .config import DEFAULT, Settings
from .figure import example_figure
from .tables import write_tables


def main():
    parser = argparse.ArgumentParser(description="Reproduce the paired airway screen")
    parser.add_argument("--config", type=Path, default=DEFAULT, help="analysis settings (JSON)")
    parser.add_argument("--out", type=Path, default=Path("build"), help="results directory")
    args = parser.parse_args()
    data = Path(__file__).resolve().parents[1] / "data"
    if args.out.resolve() in (data, data.parent / "results", DEFAULT.parent):
        parser.error("Keep generated files separate from inputs and reference results")
    try:
        settings = Settings.load(args.config)
    except (OSError, ValueError, OverflowError) as exc:
        parser.error(f"Invalid configuration {args.config}: {exc}")
    result = analyze(data, settings)
    write_tables(result, args.out)
    (args.out / "donors.svg").write_text(example_figure(result), encoding="utf-8")
    counts = result.summary["screen"]["total"]
    print(f"{counts['both']:,} of {counts['large']:,} large responses pass both checks.")
    print(f"Results in {args.out}")


if __name__ == "__main__":
    main()
