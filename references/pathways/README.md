# Human WikiPathways gene sets

[WikiPathways](https://www.wikipathways.org/) supplies pathway membership.
The [HUGO Gene Nomenclature Committee (HGNC)](https://www.genenames.org/)
supplies identifiers. Both data sources use [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
See the [WikiPathways terms](https://www.wikipathways.org/terms.html) and
[HGNC licence](https://www.genenames.org/about/license/).

- [Human GMT, 10 November 2026](https://data.wikipathways.org/20261110/gmt/wikipathways-20261110-gmt-Homo_sapiens.gmt).
  The original NCBI Gene IDs are preserved in the dated source file here because
  the monthly archive rotates. [SHA256SUMS](SHA256SUMS) covers both GMT files.
- [HGNC quarterly complete set, 6 October 2026](https://storage.googleapis.com/public-download-files/hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2026-10-06.tsv).
  SHA-256 `8bf6f686e640dbc864a346484626953621b0500d900d26cd085a35c2782d725d`.

## Mapping and scope

The tab-separated [pathways.gmt](pathways.gmt) contains one row per pathway.
Its first field joins the stable WikiPathways ID and title with ` | `.
The second field preserves the source URL. The remaining fields contain distinct
Ensembl human gene IDs in ascending order. Pathways are ordered by numeric WP ID.

Only approved HGNC records with numeric NCBI Gene IDs and a single
`ENSG` ID followed by 11 digits were used. The crosswalk requires a one-to-one
match in both directions. Of 9,029 distinct input IDs, 8,969 mapped and 60
were dropped. Deduplication within each pathway reduced 41,883 entries to
40,285 distinct pathway–gene pairs. After mapping, 40,160 pairs remained
across all 991 pathways. Genes can appear in several pathways.

The reference is independent of the experiment. The size filter for enrichment
is applied after intersecting each pathway with the ranked gene list.
Consequently, the number of pathways tested can be smaller than 991.

## Rebuild and verify

The analysis reads the bundled Ensembl GMT offline. For an optional independent
check, run `python references/pathways/rebuild.py` from the repository root.
It checks the dated source files by SHA-256 and verifies the reconstructed
GMT byte for byte. By default it fetches the HGNC quarterly TSV. Use
`--hgnc /path/to/hgnc_complete_set_2026-10-06.tsv` to supply it offline.
Use `--out /path/to/new.gmt` to write a separate copy.
