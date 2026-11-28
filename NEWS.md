# phyndr 0.2.0

Maintenance release for current versions of R, `ape` and `testthat`.

## Bug fixes

* **This changes results.**  `phyndr_topology()` no longer drops a clade
  that has exactly one possible replacement with data.  Previously the whole
  clade was removed, so trees can now have more tips than before.
* **This changes results.**  `phyndr_topology()` no longer offers species
  without data as replacements.  Previously, trees from `phyndr_sample()` or
  `phyndr_combn()` could include such species, and `phyndr_n_distinct()`
  counted them.  Candidates repeated because of duplicated labels in
  `topology` are now listed once.  Analyses that used `phyndr_topology()`
  with earlier versions should be checked.
* `phyndr_genus()` and `phyndr_taxonomy()` now always return a `phyndr`
  tree.  Previously a plain `phylo` object was returned when nothing needed
  relabelling, which `phyndr_sample()` and `phyndr_combn()` rejected.
* `phyndr_combn()` now returns a list containing one tree, rather than an
  empty list, when only one tree is possible.
* Too little overlap between the tree and the data now gives an informative
  error.  Previously this gave errors such as "vector size cannot be
  infinite", or `phyndr_topology()` returned a tree with no tips.
* `phyndr_topology()` no longer fails when pruning would leave a single tip
  in the topology tree.
* `phyndr_taxonomy()` now raises an error if no row names of `taxonomy`
  match any species (see issue #26).

## Internal changes

* Native routines are registered and C code uses the `Rf_` prefixed API.
* Tests use testthat 3rd edition.  Expected values for
  `phyndr_topology()` changed because of the fixes above and because R 3.6.0
  changed the default behaviour of `sample()`.
* Added examples, return value documentation, a citation file and GitHub
  Actions checks (replacing Travis CI).
