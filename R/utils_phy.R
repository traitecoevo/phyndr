split_genus <- function(str) {
  str_split <- strsplit(str, "[_ ]+")
  vcapply(str_split, "[[", 1L)
}

## Index a tree once so that clade and MRCA lookups do not need to
## search the edge matrix.  Tips are visited in preorder, with sibling
## clades in the order that they appear in the edge matrix, so the tips
## below any node are a contiguous block of 'tips'.  This order matters
## because it determines the order of replacement candidates.
##
## All vectors other than 'tips' are indexed by node number:
##   parent: parent node (NA for the root)
##   kids: list of child nodes
##   start, end: first and last preorder positions within the clade
##   first, n_tips: position in 'tips' of the clade's first tip, and
##     the number of tips in the clade
tree_index <- function(phy) {
  n_tip <- length(phy$tip.label)
  from <- as.integer(phy$edge[, 1L])
  to <- as.integer(phy$edge[, 2L])
  n <- n_tip + phy$Nnode

  parent <- rep(NA_integer_, n)
  parent[to] <- from
  kids <- unname(split(to, factor(from, levels=seq_len(n))))

  ## Depth first traversal, without recursion:
  preorder <- integer(n)
  stack <- integer(n)
  stack[[1L]] <- n_tip + 1L
  top <- 1L
  for (k in seq_len(n)) {
    node <- stack[[top]]
    top <- top - 1L
    preorder[[k]] <- node
    x <- kids[[node]]
    if (length(x) > 0L) {
      stack[top + seq_along(x)] <- rev(x)
      top <- top + length(x)
    }
  }

  size <- rep(1L, n)
  for (node in rev(preorder[-1L])) {
    p <- parent[[node]]
    size[[p]] <- size[[p]] + size[[node]]
  }

  start <- integer(n)
  start[preorder] <- seq_len(n)
  end <- start + size - 1L

  is_tip <- preorder <= n_tip
  n_before <- c(0L, cumsum(is_tip))
  first <- n_before[start] + 1L

  list(parent=parent, kids=kids, start=start, end=end,
       tips=preorder[is_tip], first=first,
       n_tips=n_before[end + 1L] - first + 1L)
}

## Tip indices below 'node' (or the node itself, if it is a tip).
clade_tips <- function(index, node) {
  index$tips[seq.int(index$first[[node]], length.out=index$n_tips[[node]])]
}

## For every node, the number of its tips for which 'x' is TRUE; 'x' is
## indexed by tip number.
clade_count <- function(index, x) {
  total <- c(0L, cumsum(x[index$tips]))
  total[index$first + index$n_tips] - total[index$first]
}

## Most recent common ancestor of two nodes.
mrca_pair <- function(index, a, b) {
  start <- index$start
  end <- index$end
  while (start[[a]] > start[[b]] || end[[a]] < end[[b]]) {
    a <- index$parent[[a]]
  }
  a
}

## Most recent common ancestor of a set of tips: this is that of the
## first and last of them in preorder.
mrca_tips <- function(index, tips) {
  s <- index$start[tips]
  mrca_pair(index, tips[[which.min(s)]], tips[[which.max(s)]])
}

## Is a group of tips (indices) monophyletic?
is_monophyletic <- function(index, tips) {
  length(tips) == 1L ||
    index$n_tips[[mrca_tips(index, tips)]] == length(tips)
}

## Find the things that make a group non-monophyletic; 'table' gives
## the group of every tip.
find_paraphyletic <- function(tips, table, index) {
  if (length(tips) == 1L) {
    character(0)
  } else {
    desc <- clade_tips(index, mrca_tips(index, tips))
    setdiff(table[desc], table[[tips[[1L]]]])
  }
}

## For each tip species in 'tip', find the largest clade in phy that
## includes it but does not include any other species listed in the
## vector 'exclude'.  Returns a list with elements 'species' and
## 'node' for each, or NULL for species that are not in phy.
find_exclusive_clades <- function(tip, exclude, phy) {
  index <- tree_index(phy)
  n_exclude <- clade_count(index, phy$tip.label %in% exclude)
  i <- match(tip, phy$tip.label)
  ## A species does not exclude itself, so we need to know where all
  ## tips that share its label are:
  copies <- split(index$start[seq_along(phy$tip.label)],
                  factor(match(phy$tip.label, tip), levels=seq_along(tip)))
  self_excluded <- tip %in% exclude

  f <- function(k) {
    node <- i[[k]]
    if (is.na(node)) {
      return(NULL)
    }
    moved <- FALSE
    repeat {
      p <- index$parent[[node]]
      if (is.na(p)) {
        break
      }
      n_self <- if (self_excluded[[k]]) {
        sum(copies[[k]] >= index$start[[p]] & copies[[k]] <= index$end[[p]])
      } else {
        0L
      }
      if (n_exclude[[p]] > n_self) {
        break
      }
      node <- p
      moved <- TRUE
    }
    species <- if (moved) phy$tip.label[clade_tips(index, node)] else tip[[k]]
    list(species=species, node=node)
  }

  lapply(seq_along(tip), f)
}
