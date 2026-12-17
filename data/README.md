# Counts and sample key

Source material by Michael Love, [Bioconductor airway](https://doi.org/10.18129/B9.bioc.airway),
package snapshot 1.35.0, [revision 94aa909](https://github.com/bioc/airway/tree/94aa90997bbf493d5202ba5d57ccb1517868a1cc).
The package declares [LGPL](https://github.com/bioc/airway/blob/94aa90997bbf493d5202ba5d57ccb1517868a1cc/DESCRIPTION).
The exported data retain the upstream terms. See [LGPL 2.1](COPYING.LESSER).

Himes BE et al. (2014), [PLoS ONE 9, e99625](https://doi.org/10.1371/journal.pone.0099625).
The full [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)
has four treatment conditions. This snapshot has only untreated and
dexamethasone-only libraries (1 μM, 18 h). No albuterol arms are included.

- `counts.tsv` contains all 63,677 Ensembl genes as rows and integer counts
  for eight SRR runs as columns. No filtering, rescaling or rounding was applied.
- `samples.tsv` maps SRR run to cell line (donor), dexamethasone condition
  (`untrt` or `trt`) and GEO sample accession. The R export selects and renames
  the Run, cell, dex and SampleName fields. Pair by donor, never by position.
- `SHA256SUMS` records the two exact LF-terminated files.

From the repository root, optional provenance check (needs base R and Python):
`python3 scripts/rebuild_inputs.py`. The script downloads the pinned object,
checks SHA-256 before loading it and compares fresh exports in a temporary
directory with both files here. Use `--source /path/to/airway.RData` offline.
The export uses the pinned object's internal layout, which may differ in
future releases. No FASTQ processing is performed here.
