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
