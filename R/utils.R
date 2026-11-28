vlapply <- function(X, FUN, ...) {
  vapply(X, FUN, logical(1), ...)
}
viapply <- function(X, FUN, ...) {
  vapply(X, FUN, integer(1), ...)
}
vnapply <- function(X, FUN, ...) {
  vapply(X, FUN, numeric(1), ...)
}
vcapply <- function(X, FUN, ...) {
  vapply(X, FUN, character(1), ...)
}

pastec <- function(...) {
  paste(..., collapse=", ")
}

## Dated trees are often not quite ultrametric because branch lengths
## have been rounded, so allow tip heights to differ by up to one part
## in a million.  This is relative to the height of the tree, so does not
## depend on the units of the branch lengths.
check_ultrametric <- function(phy) {
  if (!is.ultrametric(phy, tol=1e-6)) {
    stop("phy must be ultrametric", call.=FALSE)
  }
}

## drop_tip cannot build a tree with fewer than two tips, so fail early
## with an informative message.
check_overlap <- function(phy, to_drop) {
  if (length(setdiff(phy$tip.label, to_drop)) < 2L) {
    stop("Not enough overlap between phy and data_species: ",
         "fewer than two tips would remain", call.=FALSE)
  }
}
