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

test_that("NCBI taxonomy resolution reports progress and the current taxon", {
  species <- c("Sathon falcatus", "Baetis rhodani")
  test <- tibble::tibble(
    id = paste0("record-", seq_along(species)),
    species = species
  )
  test <- refdb_set_fields(
    test,
    id = "id",
    taxonomy = c(species = "species")
  )

  local_mocked_bindings(
    get_ncbi_taxonomy = function(id, verbose = TRUE) {
      tibble::tibble(id = id, species = species[id])
    }
  )
  local_mocked_bindings(
    get_uid_ = function(sci_com, ...) {
      list(list(uid = match(sci_com, species)))
    },
    .package = "taxize"
  )

  bar_args <- NULL
  updates <- list()
  done_id <- NULL
  local_mocked_bindings(
    cli_progress_bar = function(...) {
      bar_args <<- list(...)
      "taxonomy-progress"
    },
    cli_progress_update = function(...) {
      updates[[length(updates) + 1]] <<- list(...)
    },
    cli_progress_done = function(id, ...) {
      done_id <<- id
    },
    .package = "cli"
  )

  refdb_set_ncbitax(test)

  statuses <- vapply(
    Filter(function(x) !is.null(x$status), updates),
    function(x) x$status,
    character(1)
  )
  positions <- vapply(updates, function(x) x$set, numeric(1))

  expect_equal(bar_args$total, length(species))
  expect_match(bar_args$format, "{cli::pb_status}", fixed = TRUE)
  expect_equal(statuses, species)
  expect_equal(
    vapply(updates[c(1, 3)], function(x) x$force, logical(1)),
    rep(TRUE, length(species))
  )
  expect_equal(positions, c(0, 1, 1, 2))
  expect_identical(done_id, "taxonomy-progress")
})
