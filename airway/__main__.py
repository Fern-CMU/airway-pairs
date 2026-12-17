"""Run from the repository root with python3 -m airway."""
import argparse
from pathlib import Path

from .analysis import analyze
from .figure import example_figure
from .tables import write_tables


def main():
    parser = argparse.ArgumentParser(description="Reproduce the paired airway screen")
    parser.add_argument("--out", type=Path, default=Path("build"), help="results directory")
    args = parser.parse_args()
    data = Path(__file__).resolve().parents[1] / "data"
    if args.out.resolve() == data:
        parser.error("Keep results separate from input data")
    result = analyze(data)
    write_tables(result, args.out)
    (args.out / "donors.svg").write_text(example_figure(result), encoding="utf-8")
    counts = result.summary["screen"]["total"]
    print(f"{counts['both']:,} of {counts['large']:,} large responses pass both checks.")
    print(f"Results in {args.out}")


if __name__ == "__main__":
    main()
