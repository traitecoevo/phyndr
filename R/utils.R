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

## drop_tip cannot build a tree with fewer than two tips, so fail early
## with an informative message.
check_overlap <- function(phy, to_drop) {
  if (length(setdiff(phy$tip.label, to_drop)) < 2L) {
    stop("Not enough overlap between phy and data_species: ",
         "fewer than two tips would remain", call.=FALSE)
  }
}
