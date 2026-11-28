# phyndr

[![R-CMD-check](https://github.com/traitecoevo/phyndr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/traitecoevo/phyndr/actions/workflows/R-CMD-check.yaml)

Biologists are increasingly using curated, public data sets to conduct phylogenetic comparative analyses. Unfortunately, there is often a mismatch between species for which there is phylogenetic data and those for which other data is available. As a result, researchers are commonly forced to either drop species from analyses entirely or else impute the missing data.

In this package we have implemented a simple solution to increase the overlap while avoiding potential the biases introduced by imputing data.  If some external topological or taxonomic information is available, this can be used to maximize the overlap between the data and the phylogeny. The algorithms in `phyndr` replace a species lacking data with a species  that has data. This swap can be made because for those two species, all phylogenetic relationships are exactly equivalent.

This project was developed by Matthew Pennell, [Rich FitzJohn](http://richfitz.github.io), and [Will Cornwell](https://willcornwell.org/).

More information about the method is available in [Pennell et al. 2016 Methods in Ecology and Evolution](https://doi.org/10.1111/2041-210X.12517) or on [github](https://github.com/traitecoevo/phyndr-ms).

## Installation
You can install `phyndr` from GitHub using [`remotes`](https://remotes.r-lib.org). The package contains C code, so you will need a compiler (Rtools on Windows, or the command line tools on macOS).
```r
install.packages("remotes")
remotes::install_github("traitecoevo/phyndr")
```
`phyndr` was archived from CRAN in 2018 and cannot currently be installed with `install.packages()`.

## Example
```r
library(phyndr)
phy <- ape::read.tree(text="((A_a:1,B_a:1):1,C_a:2);")
## No trait data for A_a, but there is for two other species in genus A
res <- phyndr_genus(phy, c("A_x", "A_y", "B_a", "C_a"))
res$clades
trees <- phyndr_combn(res)
```
