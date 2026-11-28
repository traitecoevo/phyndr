test_that("find_exclusive_clade", {
  phy <- read.tree("pinales.tre")
  exclude <- c(grep("Pinus_", phy$tip.label, value=TRUE),
               grep("Larix_", phy$tip.label, value=TRUE))
  sp <- find_exclusive_clade("Abies_recurvata", exclude, phy)

  expect_equal(intersect(sp$species, exclude), character(0))
  expect_equal(sp$node, 188)
  desc <- phy$tip.label[get_descendants(sp$node, phy, tips.only=TRUE)]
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
