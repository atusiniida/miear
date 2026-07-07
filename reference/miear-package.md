# miear: Matrix Information Enrichment Analysis

R bindings (via Rcpp/RcppArmadillo) for Matrix Information Enrichment
Analysis (MIEA), a model-free unsupervised gene set screening method
(Niida et al. 2010,
[doi:10.1093/bioinformatics/btq592](https://doi.org/10.1093/bioinformatics/btq592)
). For each candidate gene set, miea() scores information richness of
its expression profile via the entropy of its singular value spectrum,
assigns a p-value using adaptive permutation testing, and derives a
per-sample activity profile and per-gene loading from the leading
singular vectors.

## See also

Useful links:

- <https://github.com/atusiniida/miear>

- <https://atusiniida.github.io/miear/>

- Report bugs at <https://github.com/atusiniida/miear/issues>

## Author

**Maintainer**: Atsushi Niida <atusiniida@gmail.com>

Authors:

- Atsushi Niida <atusiniida@gmail.com>
