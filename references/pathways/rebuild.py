"""Regenerate the Ensembl GMT from fixed WikiPathways and HGNC releases."""
import argparse
import csv
import hashlib
import io
from collections import defaultdict
from pathlib import Path
import re
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
GMT = HERE / "wikipathways-20261110-gmt-Homo_sapiens.gmt"
HGNC = ("https://storage.googleapis.com/public-download-files/hgnc/archive/"
        "archive/quarterly/tsv/hgnc_complete_set_2026-10-06.tsv")
GMT_SHA = "c41856b2ee245cfbd0b394f5f0be1db9bb6dbebabdd03eaa8de6c8bf2b6315d7"
HGNC_SHA = "8bf6f686e640dbc864a346484626953621b0500d900d26cd085a35c2782d725d"


def verified_rows(raw, digest):
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Input checksum mismatch. Expected {digest}.")
    return io.StringIO(raw.decode("utf-8"), newline="")


def crosswalk(hgnc):
    """Accept unambiguous gene pairs in both directions."""
    forward, reverse = defaultdict(set), defaultdict(set)
    for row in csv.DictReader(hgnc, delimiter="\t"):
        ncbi, ens = row["entrez_id"], row["ensembl_gene_id"]
        if (row["status"] == "Approved" and ncbi.isdigit()
                and re.fullmatch(r"ENSG[0-9]{11}", ens)):
            forward[ncbi].add(ens)
            reverse[ens].add(ncbi)
    return {key: gene for key, genes in forward.items() for gene in genes
            if len(genes) == len(reverse[gene]) == 1}


def build(gmt, mapping):
    """Keep one occurrence per Ensembl ID within each pathway."""
    lines = {}
    ncbi_ids, ens_ids = set(), set()
    for label, url, *members in csv.reader(gmt, delimiter="\t"):
        title, release, wp, species = label.rsplit("%", 3)
        genes = sorted({mapping[g] for g in members if g in mapping})
        if (release != "WikiPathways_20261110" or species != "Homo sapiens"
                or not re.fullmatch(r"WP[0-9]+", wp) or wp in lines or not genes):
            raise ValueError(f"Unexpected or empty pathway: {label}")
        lines[wp] = "\t".join([f"{wp} | {title}", url, *genes])
        ncbi_ids.update(members)
        ens_ids.update(genes)
    print(f"{len(lines)} pathways, {len(ens_ids)} genes, "
          f"{len(ncbi_ids - mapping.keys())} unmapped NCBI Gene IDs.")
    return "".join(lines[k] + "\n" for k in sorted(lines, key=lambda s: int(s[2:]))).encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hgnc", type=Path, help="local copy of the quarterly TSV")
    parser.add_argument("--out", type=Path, help="write a new GMT instead of checking the snapshot")
    args = parser.parse_args()
    if args.hgnc:
        raw = args.hgnc.read_bytes()
    else:
        with urlopen(HGNC, timeout=90) as source:
            raw = source.read()
    mapping = crosswalk(verified_rows(raw, HGNC_SHA))
    rebuilt = build(verified_rows(GMT.read_bytes(), GMT_SHA), mapping)
    if args.out:
        args.out.write_bytes(rebuilt)
    elif rebuilt != (HERE / "pathways.gmt").read_bytes():
        raise SystemExit("Rebuilt pathways differ from the snapshot.")
    else:
        print("Matched pathways.gmt byte for byte.")


if __name__ == "__main__":
    main()
