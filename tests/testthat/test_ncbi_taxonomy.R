test_that("NCBI taxonomy replaces canonically named taxonomy columns", {
  test <- tibble::tibble(
    id = "record-1",
    original_subkingdom = NA_character_,
    kingdom = NA_character_,
    family = NA_character_,
    genus = NA_character_,
    species = NA_character_
  )
  test <- refdb_set_fields(
    test,
    id = "id",
    taxonomy = c(
      subkingdom = "original_subkingdom",
      kingdom = "kingdom",
      family = "family",
      genus = "genus",
      species = "species"
    )
  )

  local_mocked_bindings(
    get_ncbi_taxonomy = function(id, verbose = TRUE) {
      tibble::tibble(
        id = id,
        kingdom = "Animalia",
        family = "Braconidae",
        genus = "Sathon",
        species = "Sathon falcatus"
      )
    }
  )

  result <- refdb_set_ncbitax(
    test,
    force_species_name = FALSE,
    verbose = FALSE
  )

  expect_named(
    result,
    c("id", "kingdom", "family", "genus", "species")
  )
  expect_equal(result$species, "Sathon falcatus")
  expect_equal(
    attr(result, "refdb_fields")$taxonomy,
    c(
      kingdom = "kingdom",
      family = "family",
      genus = "genus",
      species = "species"
    )
  )
})
