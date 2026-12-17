"""Exercise a real workflow runner in a disposable copy of the experiment."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
TABLES = ("config.json", "samples.tsv", "effects.tsv", "summary.json", "donors.svg")


def identical(actual, expected):
    if actual.read_bytes() != expected.read_bytes():
        raise AssertionError(f"{actual} differs from {expected}")


def check(root, runner):
    """Never edit the source inputs or trust a previous build."""
    for name in ("airway", "data", "scripts", "config", "workflow"):
        if (ROOT / name).is_dir():
            shutil.copytree(ROOT / name, root / name, ignore=shutil.ignore_patterns("__pycache__"))
    for name in ("Makefile", "Snakefile"):
        shutil.copy2(ROOT / name, root / name)

    make = ["make", f"PYTHON={sys.executable}"]
    command = make + ["workflow"] if runner == "make" else [
        sys.executable, "-m", "snakemake", "--cores", "2"]
    build = root / "build"
    out = build / "workflow"
    profiles = ("default", "strict")
    targets = [out / "normalized.json.gz", out / "comparison.tsv"]
    targets += [out / p / f for p in profiles for f in (*TABLES, "plot.json")]

    def run():
        subprocess.run(command, cwd=root, check=True)
        return {file: file.stat().st_mtime_ns for file in targets}

    def compare_reference():
        subprocess.run(make + ["compare"], cwd=root, check=True)
        for profile in profiles:
            for name in TABLES:
                identical(out / profile / name, build / profile / name)
        identical(out / "comparison.tsv", build / "comparison.tsv")

    before = run()
    subprocess.run([sys.executable, ROOT / "scripts/verify_outputs.py",
                    "--directory", out], cwd=root, check=True)
    compare_reference()
    print("Matched 11 reference files.", flush=True)
    if run() != before:
        raise AssertionError("An unchanged run rewrote outputs")

    # GNU Make 3.81 can compare timestamps at whole-second precision.
    time.sleep(1.1)
    strict = root / "config" / "strict.json"
    settings = json.loads(strict.read_text())
    settings["min_count"] = 25
    strict.write_text(json.dumps(settings) + "\n")
    after = run()
    for file in targets:
        if file.parent == out / "default" or file.name == "normalized.json.gz":
            if before[file] != after[file]:
                raise AssertionError(f"Strict settings triggered a rebuild of {file}")
    compare_reference()
    total = json.loads((out / "strict" / "summary.json").read_text())["screen"]["total"]
    print(f"Strict floor 25 matched the CLI with {total['both']} hits.", flush=True)

    figure = out / "default" / "donors.svg"
    figure.unlink()
    restored = run()
    identical(figure, build / "default" / "donors.svg")
    if any(restored[f] != after[f] for f in targets if f != figure):
        raise AssertionError("Replacing one SVG rewrote other outputs")

    time.sleep(1.1)
    with (root / "data" / "samples.tsv").open("a") as handle:
        handle.write("\n")
    failure = subprocess.run(command, cwd=root, text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT)
    if failure.returncode == 0 or "SHA-256 mismatch for samples.tsv" not in failure.stdout:
        raise AssertionError(f"Expected a checksum failure. Runner log follows\n{failure.stdout}")
    print(f"{runner} passed parity, no-op, selective rebuild, SVG recovery and checksum checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runner", choices=("make", "snakemake"), required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="airway-check-") as tmp:
        check(Path(tmp), args.runner)
