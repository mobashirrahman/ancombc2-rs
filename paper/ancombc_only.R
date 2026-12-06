# ANCOM-BC-only figures (PAPER_ANCOMBC_ONLY=1). The competing methods (CORNCOB, LinDA, LOCOM,
# LMM-CLR) were not rerun, so the figure scripts would stop at their first missing CSV. This
# returns a placeholder for each competitor file, shaped like the ANCOM-BC2 result in the same
# directory and tagged, and bind_rows() drops the tagged rows. Every other line of the authors'
# code runs unchanged, and the colours stay as published because the method factor levels do.
local({
  read_csv0 = readr::read_csv
  assign("read_csv", function(file, ...) {
    if (grepl("_sim_", file) && !grepl("_ancombc2?\\.csv$", file)) {
      ref = read_csv0(sub("_[a-z]+\\.csv$", "_ancombc2.csv", file), show_col_types = FALSE)
      message("ANCOM-BC-only figure: omitting ", basename(file))
      return(tibble::tibble(X1 = rep(NA_real_, nrow(ref)), X2 = NA_real_, .paper_missing = TRUE))
    }
    read_csv0(file, ...)
  }, envir = globalenv())
  assign("bind_rows", function(...) {
    x = dplyr::bind_rows(...)
    if (".paper_missing" %in% names(x)) {
      x = x[!(x$.paper_missing %in% TRUE), , drop = FALSE]
      x$.paper_missing = NULL
    }
    x
  }, envir = globalenv())
})
