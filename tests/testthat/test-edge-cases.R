phy <- ape::read.tree(text="((A_a:1,B_a:1):1,(C_a:1.5,D_a:1.5):0.5);")

test_that("result is a phyndr tree even if nothing needs relabelling", {
  res <- phyndr_genus(phy, phy$tip.label)
  expect_s3_class(res, "phyndr")
  expect_length(res$clades, 0)
  expect_equal(phyndr_n_distinct(res), 1)
  expect_equal(phyndr_sample(res)$tip.label, phy$tip.label)
})

test_that("phyndr_combn returns the single possible tree", {
  res <- phyndr_topology(phy, phy$tip.label, phy)
  trees <- phyndr_combn(res)
  expect_length(trees, 1)
  expect_equal(trees[[1]]$tip.label, phy$tip.label)
})

test_that("insufficient overlap gives an informative error", {
  msg <- "Not enough overlap"
  expect_error(phyndr_genus(phy, "Z_z"), "Zero overlap")
  expect_error(phyndr_topology(phy, "Z_z", ape::read.tree(text="(X_x,Y_y);")),
               msg)
  expect_error(phyndr_topology(phy, "C_a", phy), msg)
})

test_that("a topology sharing one species with the data is not an error", {
  topology <- ape::read.tree(text="((A_a,X_x),Y_y);")
  res <- phyndr_topology(phy, phy$tip.label, topology)
  expect_equal(res$tip.label, phy$tip.label)
})

test_that("taxonomy without species row names is an error", {
  taxonomy <- data.frame(genus=c("A", "B", "C", "D"))
  expect_error(phyndr_taxonomy(phy, c("A_z", "B_z", "C_a"), taxonomy),
               "row names")
})

test_that("rounding error in tip heights is tolerated", {
  rounded <- phy
  rounded$edge.length[rounded$edge[, 2] == 1] <- 1 + 4e-7
  expect_false(ape::is.ultrametric(rounded))
  data_species <- c("A_x", "B_a", "C_a", "D_a")
  expect_s3_class(phyndr_genus(rounded, data_species), "phyndr")
  expect_s3_class(phyndr_topology(rounded, phy$tip.label, phy), "phyndr")
})

test_that("rounding is only judged against the height of the whole tree", {
  ## B_x is dropped before the family level because B_a has data, leaving
  ## a much shorter tree in which the same rounding error is relatively
  ## much larger
  tree <- ape::read.tree(text="(B_x:100,((B_a:1,C_a:1):1,D_a:2.00005):98);")
  taxonomy <- data.frame(genus=c("B", "B", "C", "D"),
                         family=c("F2", "F2", "F2", "F3"),
                         row.names=tree$tip.label)
  res <- phyndr_taxonomy(tree, c("B_a", "C_a", "D_a"), taxonomy)
  expect_equal(res$tip.label, c("B_a", "C_a", "D_a"))
})

test_that("trees that are not ultrametric are rejected at any scale", {
  for (scale in c(1e-4, 1, 1e4)) {
    bad <- phy
    bad$edge.length[bad$edge[, 2] == 1] <- 1.01
    bad$edge.length <- bad$edge.length * scale
    expect_error(phyndr_genus(bad, phy$tip.label), "must be ultrametric")
    expect_error(phyndr_topology(bad, phy$tip.label, phy),
                 "must be ultrametric")
  }
})
