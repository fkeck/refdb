# test <- read.csv("tests/testthat/data_baetidae_bold.csv")

test_that("Test plot functions", {
  test <- read.csv("data_baetidae_bold.csv")
  test <- refdb_set_fields_BOLD(test)

  res <- igraph_from_taxo(test)

  expect_s3_class(res, class = "igraph")
  expect_length(res, 10L)

  p <- refdb_plot_tax_tree(test)
  p <- refdb_plot_tax_treemap(test)
  p <- refdb_plot_seqlen_hist(test)

})


test_that("taxonomic barplot panels follow taxonomic rank order", {
  test <- data.frame(
    species_col = c("Species a", "Species b"),
    phylum_col = c("Phylum a", "Phylum a"),
    family_col = c("Family a", "Family b")
  )
  test <- refdb_set_fields(
    test,
    taxonomy = c(
      species = "species_col",
      phylum = "phylum_col",
      family = "family_col"
    )
  )

  plot <- refdb_plot_tax_barplot(test)
  panels <- ggplot2::ggplot_build(plot)$layout$layout$name

  expect_equal(
    as.character(panels),
    c("phylum_col", "family_col", "species_col")
  )
})
