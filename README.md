# Airway Pairs

How many genes with at least a twofold average response to dexamethasone
still meet that threshold when any one donor is left out?

This is a descriptive analysis of four paired human airway smooth muscle
cell lines from [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).
The unit of replication is the donor. Each contributes one untreated and
one treated library. We use the [Bioconductor airway](https://doi.org/10.18129/B9.bioc.airway)
count matrix and keep the original donor labels.

The analysis will distinguish average effect size, agreement in direction,
and sensitivity to omitting a donor. CRISPLD2 is a worked example from
[Himes et al. (2014)](https://doi.org/10.1371/journal.pone.0099625).
