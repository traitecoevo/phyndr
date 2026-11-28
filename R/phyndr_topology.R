##' phyndr for topo trees
##' @title phyndr for topo trees
##' @param phy An ape phylogeny.  The tree must be ultrametric and
##' this is enforced on entry.  To allow for rounding, tip heights may
##' differ by up to one millionth of the height of the tree; branch
##' lengths are not adjusted.
##' @param data_species A vector of species names for which we have
##' trait data.  Species names in both the tree and in this vector
##' must be separated with underscores, not with spaces.
##' @param topology A topological tree used to determine patterns of
##' relatedness among species in \code{phy}.  The better resolved this
##' tree is and the better the overlap it has with \code{phy} and
##' \code{data_species} the more useful this will be.  Branch length
##' information is not used.
##' @return A tree of class \code{c("phyndr", "phylo")}.  The element
##' \code{clades} is a named list giving, for each tip that can be
##' relabelled, the candidate species, all of which have data.  The tip
##' label used to name each element is a placeholder that may not have
##' data itself, so use \code{\link{phyndr_sample}} or
##' \code{\link{phyndr_combn}} to get trees for analysis.
##' @examples
##' phy <- ape::read.tree(text="((A_a:1,B_a:1):1,C_a:2);")
##' topology <- ape::read.tree(text="(((A_a,A_b),B_a),C_a);")
##' phyndr_topology(phy, c("A_b", "B_a", "C_a"), topology)$clades
##' @importFrom stats reorder setNames
##' @export
phyndr_topology <- function(phy, data_species, topology) {
  check_ultrametric(phy)
  ## First, discard all species that are in the time tree but not in
  ## the topo tree and don't have data as these cannot be used.  I
  ## feel we could discard more than this (think of the case of a
  ## single data point) but perhaps that can't be done.
  to_drop <- setdiff(phy$tip.label, union(data_species, topology$tip.label))
  check_overlap(phy, to_drop)
  phy <- drop_tip(phy, to_drop)

  ## Pruning the topology tree down to a single tip is not possible, so
  ## leave it as it is in that case.
  to_drop <- setdiff(topology$tip.label, union(data_species, phy$tip.label))
  if (length(topology$tip.label) - length(to_drop) != 1L) {
    topology <- drop_tip(topology, to_drop)
  }

  ## Organise the time tree into postorder because we'll need that:
  phy <- reorder(phy, "postorder")

  index <- tree_index(phy)
  n_tip <- length(phy$tip.label)
  n_node <- n_tip + phy$Nnode
  is_tip <- seq_len(n_node) <= n_tip

  candidates <- vector("list", n_node)
  complete <- logical(n_node)

  ## Species that have data have themselves as possibilities:
  phy_data <- intersect(data_species, phy$tip.label)
  candidates[match(phy_data, phy$tip.label)] <- phy_data
  complete[match(phy_data, phy$tip.label)] <- TRUE

  ## Species without data are more complicated; we need to find the
  ## biggest clade in the topo tree that includes the tip that does
  ## not include any other species in the time tree.
  phy_nodata <- setdiff(phy$tip.label, data_species)

  tmp <- find_exclusive_clades(phy_nodata, phy$tip.label, topology)
  candidates[match(phy_nodata, phy$tip.label)] <-
    lapply(tmp, "[[", "species")

  ## Which clades in the topo tree contain a time tree species with
  ## data?
  topo <- tree_index(topology)
  topo_has_data <- clade_count(topo, topology$tip.label %in% phy_data) > 0L
  ## Node in the topo tree that is the MRCA of the species below each
  ## node in the time tree; only needed while there is no data there.
  topo_mrca <- integer(n_node)
  topo_mrca[is_tip] <- match(phy$tip.label, topology$tip.label)

  ## A node is collapsed if neither its time tree clade nor the
  ## corresponding topo tree clade includes any data.
  for (nd in unique(phy$edge[, 1])) {
    nd_d <- index$kids[[nd]]

    if (any(complete[nd_d])) {
      complete[[nd]] <- TRUE
    } else {
      m <- topo_mrca[nd_d]
      if (anyNA(m)) {
        ## Unlikely to be triggered...
        stop("Error reconciling trees")
      }
      node <- m[[1L]]
      for (other in m[-1L]) {
        node <- mrca_pair(topo, node, other)
      }
      topo_mrca[[nd]] <- node
      complete[[nd]] <- topo_has_data[[node]]
    }
  }

  ## The candidates for a collapsed clade are those of all its tips.
  ## They are only assembled for the largest collapsed clades, which
  ## replace everything below them.
  collapsed <- !is_tip & !complete
  below_collapsed <- !is.na(index$parent) & collapsed[index$parent]
  top <- which(collapsed & !below_collapsed)
  top_tips <- lapply(top, function(nd) clade_tips(index, nd))
  desc <- vector("list", n_node)
  desc[top] <- lapply(top_tips, function(i) phy$tip.label[i])
  candidates[top] <- lapply(top_tips, function(i)
    unlist(candidates[i], use.names=FALSE))
  candidates[which(below_collapsed)] <- list(NULL)

  ## Only species with data can be used as replacements.
  candidates_data <- filter_candidates(candidates, data_species)

  nc <- lengths(candidates_data)

  to_drop_tips <- phy$tip.label[nc == 0L & is_tip]

  ## Sort out the internal nodes:
  nodes <- nc > 0L & !is_tip
  nodes_keep <- vcapply(desc[nodes], "[[", 1L)
  nodes_drop <- unlist(lapply(desc[nodes], "[", -1L))
  nodes_cand <- setNames(candidates_data[nodes], nodes_keep)

  tips_cand <- setNames(candidates_data[is_tip], phy$tip.label)

  to_drop <- setdiff(union(nodes_drop, to_drop_tips), nodes_keep)

  check_overlap(phy, to_drop)
  phy2 <- drop_tip(phy, to_drop)

  clades <- tips_cand
  clades[nodes_keep] <- nodes_cand
  clades <- clades[phy2$tip.label]

  ## hmm.  I think that the n=1 cases here should just be straight up
  ## relabellings.
  is_single <- viapply(clades, length) == 1L
  clades_single <- unlist(clades[is_single])

  relabel <- clades_single[clades_single != names(clades_single)]
  if (length(relabel) > 0L) {
    phy2$tip.label[match(names(relabel), phy2$tip.label)] <- unname(relabel)
  }

  clades <- clades[!is_single]

  phy2$clades <- clades
  if (!inherits(phy2, "phyndr")) {
    class(phy2) <- c("phyndr", class(phy2))
  }
  phy2
}

## Equivalent to lapply(x, intersect, allowed), but only searches
## 'allowed' once.
filter_candidates <- function(x, allowed) {
  value <- as.character(unlist(x, use.names=FALSE))
  group <- rep(seq_along(x), lengths(x))
  keep <- value %in% allowed
  value <- value[keep]
  group <- group[keep]
  keep <- !duplicated(data.frame(group, value))
  unname(split(value[keep], factor(group[keep], levels=seq_along(x))))
}
