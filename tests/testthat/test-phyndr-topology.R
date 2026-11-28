test_that("phyndr_topology", {
  phy <- read.tree("Conifer-timetree.tre")
  topology <- read.tree("pinales_topotree.tre")

  ## Expected values below depend on the sampler introduced in R 3.6.0
  set.seed(1)
  keep <- sample(phy$tip.label, 100)
  phy <- drop_tip(phy, setdiff(phy$tip.label, keep))

  set.seed(1)
  data_species <- sample(union(phy$tip.label, topology$tip.label), 200)

  res <- phyndr_topology(phy, data_species, topology)
  expect_length(res$tip.label, 56)

  expect_type(res$clades, "list")
  expect_equal(phyndr_n_distinct(res), 9)
  expect_true(all(unlist(res$clades) %in% data_species))

  expect_error(phyndr_sample(phy), "Expected a phyndr")
  set.seed(1)
  phy2 <- phyndr_sample(res)
  expect_false(inherits(phy2, "phyndr"))
  expect_null(phy2$clades)
  expect_false(identical(phy2$tip.label, res$tip.label))

  set.seed(1)
  tmp <- phyndr_sample_n(res, 5)
  expect_equal(tmp[[1]], phy2)
  expect_length(tmp, 5)

  expect_identical(phyndr_sample_n(res, 0), list())

  set.seed(1)
  expect_identical(phyndr_sample_n(res, 1), list(phy2))

  expect_error(phyndr_combn(phy), "Expected a phyndr")
  phyl <- phyndr_combn(res)
  expect_type(phyl, "list")
  expect_length(phyl, phyndr_n_distinct(res))
  expect_s3_class(phyl[[1]], "phylo")
  expect_false(inherits(phyl[[1]], "phyndr"))
  expect_false(identical(phyl[[1]]$tip.label, res$tip.label))

  labels <- lapply(phyl, function(x) x$tip.label)
  expect_equal(anyDuplicated(labels), 0)
  expect_true(all(unlist(labels) %in% data_species))

  expect_error(phyndr_combn(res, 8), "Too many trees would be generated")
})

test_that("species without data are never offered as replacements", {
  phy <- ape::read.tree(text="((A_a:1,B_a:1):1,C_a:2);")
  topology <- ape::read.tree(text="(((A_a,A_b),B_a),C_a);")
  res <- phyndr_topology(phy, c("A_b", "B_a", "C_a"), topology)
  ## A_b is the only option, so the tip is simply relabelled
  expect_equal(res$tip.label, c("A_b", "B_a", "C_a"))
  expect_length(res$clades, 0)

  ## With two options, neither of which is the original species
  topology <- ape::read.tree(text="((((A_a,A_b),A_c),B_a),C_a);")
  res <- phyndr_topology(phy, c("A_b", "A_c", "B_a", "C_a"), topology)
  expect_equal(sort(res$clades[["A_a"]]), c("A_b", "A_c"))
  for (tree in phyndr_combn(res)) {
    expect_false("A_a" %in% tree$tip.label)
  }
})

test_that("a clade with only one possible replacement is kept", {
  phy <- ape::read.tree(text="(((A:1,B:1):1,C:2):1,D:3);")
  topology <- ape::read.tree(text="((((A,E),B),C),D);")
  ## E can stand in for the (A, B) clade
  res <- phyndr_topology(phy, c("E", "C", "D"), topology)
  expect_equal(res$tip.label, c("E", "C", "D"))
  expect_length(res$clades, 0)
  expect_equal(ape::branching.times(res), ape::branching.times(
    ape::read.tree(text="((E:2,C:2):1,D:3);")))
})
