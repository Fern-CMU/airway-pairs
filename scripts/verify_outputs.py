"""Check final workflow files against the archived SHA-256 digests."""
import argparse
from hashlib import sha256
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
FILES = ("config.json", "donors.svg", "effects.tsv", "samples.tsv", "summary.json")
EXPECTED = {"comparison.tsv"} | {f"{p}/{f}" for p in ("default", "strict") for f in FILES}


def verify(directory):
    """Require all final outputs, independent of the runner or intermediate files."""
    manifest = ROOT / "results" / "workflow.sha256"
    seen = set()
    for number, line in enumerate(manifest.read_text(encoding="utf-8").splitlines(), 1):
        digest, _, name = line.partition("  ")
        if name not in EXPECTED or not re.fullmatch("[0-9a-f]{64}", digest):
            raise ValueError(f"Invalid manifest entry on line {number}: {name!r}")
        if name in seen:
            raise ValueError(f"Duplicate manifest entry: {name}")
        seen.add(name)
        path = directory / name
        if not path.is_file():
            raise ValueError(f"Missing output: {name}")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch: {name}")
    if EXPECTED - seen:
        raise ValueError("Missing from manifest: " + ", ".join(sorted(EXPECTED - seen)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=ROOT / "build" / "workflow",
                        help="output directory (default: build/workflow)")
    args = parser.parse_args()
    try:
        verify(args.directory)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"Verification failed: {exc}\n")
    print(f"Verified SHA-256 for all {len(EXPECTED)} final outputs.")
