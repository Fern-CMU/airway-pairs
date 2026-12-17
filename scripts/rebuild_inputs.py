"""Regenerate the TSVs in a separate folder, then check them against the snapshot."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile
from urllib.request import urlopen

REVISION = "94aa90997bbf493d5202ba5d57ccb1517868a1cc"
URL = f"https://raw.githubusercontent.com/bioc/airway/{REVISION}/data/airway.RData"
DIGEST = "98d05e82867ae4bed92295eb8863ab6c1aa694876f2b29b455c30a559f801cd0"
ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="use a local airway.RData")
    args = parser.parse_args()
    if args.source:
        content = args.source.read_bytes()
    else:
        with urlopen(URL, timeout=60) as response:
            content = response.read()
    if hashlib.sha256(content).hexdigest() != DIGEST:
        raise SystemExit("Unexpected upstream SHA-256. Stopping before loading RData.")
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "airway.RData"
        path.write_bytes(content)
        subprocess.run(["Rscript", "--vanilla", ROOT / "scripts/export_airway.R",
                        path, tmp], check=True)
        for name in ("samples.tsv", "counts.tsv"):
            rebuilt = (Path(tmp) / name).read_bytes().replace(b"\r\n", b"\n")
            if rebuilt != (ROOT / "data" / name).read_bytes():
                raise SystemExit(f"{name} differs from the checked-in export")
            print(f"Verified {name} against {REVISION}")


if __name__ == "__main__":
    main()
