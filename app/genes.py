"""`gene` features: a gene feature that covers exactly the bases of a CDS is hidden by the display's "CDS only" switch (the CDS says it all).
Nothing groups features under a gene: the gene is an ordinary feature."""

import units

GENE = "gene"


def span_of(features, n, circular):
    """(start, end) over the features (end past `n` for one through the origin of a circle: units.extent)."""
    hulls = [units.extent(f, n, circular) for f in features]
    return min(s for s, _ in hulls), max(e for _, e in hulls)


def redundant_genes(features):
    """Indices of the gene features at exactly the bases (and strand) of a CDS."""
    cds = {(tuple(f.spans), f.strand) for f in features if f.kind == "CDS"}
    return {f.index for f in features if f.kind == GENE and (tuple(f.spans), f.strand) in cds}
