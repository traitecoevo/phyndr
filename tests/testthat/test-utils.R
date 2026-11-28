test_that("find_exclusive_clades", {
  phy <- read.tree("pinales.tre")
  exclude <- c(grep("Pinus_", phy$tip.label, value=TRUE),
               grep("Larix_", phy$tip.label, value=TRUE))
  sp <- find_exclusive_clades("Abies_recurvata", exclude, phy)[[1]]

  expect_equal(intersect(sp$species, exclude), character(0))
  expect_equal(sp$node, 188)
  desc <- ape::extract.clade(phy, sp$node)$tip.label
  expect_equal(sp$species, desc)
})

test_that("drop_tip agrees with ape::drop.tip", {
  set.seed(1)
  for (i in 1:50) {
    phy <- ape::rcoal(20)
    tips <- sample(phy$tip.label, sample(18, 1))
    expect_equal(drop_tip(phy, tips), ape::drop.tip(phy, tips))
  }
})

test_that("tree index agrees with ape", {
  set.seed(1)
  for (i in 1:20) {
    phy <- ape::rtree(30)
    if (i %% 2 == 0) {
      phy <- reorder(phy, "postorder")
    }
    index <- tree_index(phy)
    for (node in 31:59) {
      expect_setequal(phy$tip.label[clade_tips(index, node)],
                      ape::extract.clade(phy, node)$tip.label)
    }
    tips <- sample(30, sample(2:6, 1))
    expect_equal(mrca_tips(index, tips), ape::getMRCA(phy, tips))
  }
})

test_that("a repeated label only discounts its copies within a clade", {
  topology <- ape::read.tree(text="(((A,X),B),(A,Y));")
  res <- find_exclusive_clades("A", c("A", "B"), topology)[[1]]
  expect_equal(res$species, c("A", "X"))
})
