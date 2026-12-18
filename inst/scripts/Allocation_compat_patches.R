# Compatibility fixes to drop into Allocation.R for cross-platform peer review:

# 1. Replace the hardcoded Times New Roman line in Section 5 with a safe fallback:
family_fig <- "Times New Roman"
if (capabilities("cairo") && requireNamespace("systemfonts", quietly = TRUE)) {
  has_tnr <- nrow(systemfonts::match_fonts("Times New Roman")) > 0L
  if (!has_tnr) family_fig <- "serif"
} else {
  family_fig <- "serif"
}

# 2. Wrap zip::zip() inside normalise_xlsx() so it does not fail if `zip` is absent:
if (requireNamespace("zip", quietly = TRUE)) {
  zip::zip(dest, list.files(tmp, all.files = TRUE, recursive = TRUE), root = tmp, mode = "mirror")
  stopifnot(file.copy(dest, path, overwrite = TRUE))
  unlink(dest)
} else {
  message("Package 'zip' not installed; skipping optional xlsx range normalisation.")
}
