"""Library normalization and expression filtering for the eight paired libraries."""
from math import exp, fsum, log
from statistics import median


def size_factors(counts):
    """Return median count/geometric-mean ratios and the reference gene count.

    Exclude rows with a zero only when constructing the reference. Genes
    expressed in just one condition remain eligible for the later screen.
    """
    ratios = []
    for row in counts.values():
        if min(row) > 0:
            reference = exp(fsum(map(log, row)) / len(row))
            ratios.append(tuple(value / reference for value in row))
    if not ratios:
        raise ValueError("No genes positive in every library")
    return tuple(map(median, zip(*ratios))), len(ratios)


def normalize(counts, factors, minimum=10, libraries=4):
    """Keep a row when at least 'libraries' normalized counts reach 'minimum'."""
    for gene, row in counts.items():
        if len(row) != len(factors):
            raise ValueError("One size factor required per sample")
        values = tuple(n / factor for n, factor in zip(row, factors))
        if sum(value >= minimum for value in values) >= libraries:
            yield gene, values
