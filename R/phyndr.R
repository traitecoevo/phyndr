##' Number of possible distinct trees that can be generated from a
##' phyndr set.
##' @title Number of distinct trees
##' @param phy A phyndr phylogeny
##' @return A single number: the number of distinct trees.
##' @examples
##' phy <- ape::read.tree(text="((A_a:1,B_a:1):1,C_a:2);")
##' res <- phyndr_genus(phy, c("A_x", "A_y", "B_a", "C_a"))
##' phyndr_n_distinct(res)
##' @export
phyndr_n_distinct <- function(phy) {
  prod(viapply(phy$clades, length))
}

##' Sample distinct set of tip labels from a phyndr tree.
##' \code{phyndr_sample} returns a tree (phylo object) while
##' \code{phyndr_sample_n} generates a list of trees.
##' @title Sample one distinct set of tip labels from a phyndr tree
##' @param phy A phyndr tree
##' @return \code{phyndr_sample} returns a \code{phylo} object;
##' \code{phyndr_sample_n} returns a list of \code{n} of them.
##' @examples
##' phy <- ape::read.tree(text="((A_a:1,B_a:1):1,C_a:2);")
##' res <- phyndr_genus(phy, c("A_x", "A_y", "B_a", "C_a"))
##' phyndr_sample(res)$tip.label
##' trees <- phyndr_sample_n(res, 3)
##' @export
phyndr_sample <- function(phy) {
  if (!inherits(phy, "phyndr")) {
    stop("Expected a phyndr tree")
  }
  repl <- vcapply(phy$clades, sample, 1L)
  phy$tip.label[match(names(repl), phy$tip.label)] <- unname(repl)
  phy$clades <- NULL
  class(phy) <- setdiff(class(phy), "phyndr")
  phy
}

##' @export
##' @rdname phyndr_sample
##' @param n Number of trees to generate
phyndr_sample_n <- function(phy, n) {
  replicate(n, phyndr_sample(phy), FALSE)
}

##' Generate all distinct sets of tip labels from a phyndr tree
##' @title Generate all distinct sets of tip labels from a phyndr tree
##' @param phy A phyndr tree
##' @param max_n Maximum number of trees to generate; if the number of
##' distinct trees is larger than this, we'll throw an error instead.
##' @return A list of \code{phylo} objects.
##' @examples
##' phy <- ape::read.tree(text="((A_a:1,B_a:1):1,C_a:2);")
##' res <- phyndr_genus(phy, c("A_x", "A_y", "B_a", "C_a"))
##' lapply(phyndr_combn(res), function(x) x$tip.label)
##' @export
phyndr_combn <- function(phy, max_n=1000) {
  if (!inherits(phy, "phyndr")) {
    stop("Expected a phyndr tree")
  }
  if (phyndr_n_distinct(phy) > max_n) {
    stop("Too many trees would be generated")
  }

  ## Do all the processing once:
  idx <- match(names(phy$clades), phy$tip.label)
  phy2 <- phy
  phy2$clades <- NULL
  class(phy2) <- setdiff(class(phy2), "phyndr")

  ## Only one possible tree:
  if (length(phy$clades) == 0L) {
    return(list(phy2))
  }

  f <- function(x) {
    phy2$tip.label[idx] <- unname(x)
    phy2
  }

  repl <- as.matrix(do.call("expand.grid", phy$clades))
  apply(repl, 1, f)
}
