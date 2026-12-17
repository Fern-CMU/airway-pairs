"""Rebuild approved, unambiguous HGNC labels for the frozen airway count matrix."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import io
from pathlib import Path
import re
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
URL = ("https://storage.googleapis.com/public-download-files/hgnc/archive/"
       "archive/quarterly/tsv/hgnc_complete_set_2026-10-06.tsv")
SHA256 = "8bf6f686e640dbc864a346484626953621b0500d900d26cd085a35c2782d725d"


def labels(source, genes):
    """Resolve ambiguity across the entire HGNC release before taking the subset."""
    by_id, by_symbol = defaultdict(set), defaultdict(set)
    for record in csv.DictReader(source, delimiter="\t"):
        if record["status"] != "Approved" or not record["symbol"]:
            continue
        symbol = record["symbol"]
        for gene in record["ensembl_gene_id"].split("|"):
            if re.fullmatch(r"ENSG[0-9]{11}", gene):
                by_id[gene].add(symbol)
                by_symbol[symbol].add(gene)
    for gene in sorted(genes.intersection(by_id)):
        if len(by_id[gene]) == 1:
            symbol, = by_id[gene]
            if len(by_symbol[symbol]) == 1:
                yield gene, symbol


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Use a local copy of the archived TSV")
    parser.add_argument("--out", type=Path, help="Write a new table instead of verifying genes.tsv")
    args = parser.parse_args()
    if args.source:
        raw = args.source.read_bytes()
    else:
        with urlopen(URL, timeout=90) as response:
            raw = response.read()
    if sha256(raw).hexdigest() != SHA256:
        raise SystemExit("HGNC source checksum mismatch")
    with (HERE.parents[1] / "data/counts.tsv").open(encoding="utf-8") as matrix:
        genes = {r["gene"] for r in csv.DictReader(matrix, delimiter="\t")}
    rows = labels(io.StringIO(raw.decode("utf-8")), genes)
    data = ("gene\tsymbol\n" + "".join(f"{g}\t{s}\n" for g, s in rows)).encode("utf-8")
    if args.out:
        args.out.write_bytes(data)
    elif data != (HERE / "genes.tsv").read_bytes():
        raise SystemExit("Rebuilt gene labels differ from genes.tsv")
    print(f"{len(data.splitlines()) - 1:,} approved labels, SHA-256 {sha256(data).hexdigest()}")


if __name__ == "__main__":
    main()
