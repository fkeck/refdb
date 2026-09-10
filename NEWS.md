# refdb (development version)

* `refdb_set_ncbitax()` now retries malformed NCBI taxonomy responses, avoids
  redundant requests for unambiguous names, and preserves matches found at the
  last available taxonomic rank.

* `refdb_set_ncbitax()` now displays a progress bar while resolving NCBI
  taxonomy names.

* `refdb_set_ncbitax()` now preserves replacement NCBI taxonomy when original
  taxonomy columns use canonical rank names.

* `refdb_export_utax()` gains a `skip_na` argument, which defaults to `TRUE`,
  to omit taxonomic ranks with missing values from exported sequence labels.

* `refdb_plot_tax_barplot()` now orders panels from broadest to finest
  taxonomic rank according to `valid_taxo_rank()`.
