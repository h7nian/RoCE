# Find ScienceDataRelease.zip and extract the three required Stata files.
graduation_data <- function() {
  home <- Sys.getenv("USERPROFILE", unset = path.expand("~"))
  archive <- file.path(home, "Downloads", "ScienceDataRelease.zip")
  if (!file.exists(archive)) {
    if (!interactive()) stop("Save ScienceDataRelease.zip in Downloads: https://doi.org/10.7910/DVN/NHIXNT/8OZXAV")
    message("Select ScienceDataRelease.zip from Harvard Dataverse.")
    archive <- file.choose()
  }

  folder <- tempfile("graduation-survey-")
  files <- file.path("ScienceDataRelease", "data_original", names(release_sha256))
  utils::unzip(archive, files = files, exdir = folder, junkpaths = TRUE)
  folder
}

# Resolve the output path outside the code and survey folders.
private_work_path <- function(work, app, raw) {
  stopifnot(is.character(work), length(work) == 1L, !is.na(work), nzchar(trimws(work)))

  # Explain where the analysis files can be saved.
  fail <- function() stop("Choose a private work folder outside the repository and data release.")

  # Resolve an existing path before comparing folders.
  canonical <- function(x) normalizePath(x, winslash = "/", mustWork = TRUE)
  parent <- path.expand(work)
  suffix <- character()
  while (!dir.exists(parent)) {
    leaf <- basename(parent)
    if (file.exists(parent) || leaf %in% c("", ".", "..") || dirname(parent) == parent) fail()
    suffix <- c(leaf, suffix)
    parent <- dirname(parent)
  }
  path <- canonical(parent)
  for (part in suffix) path <- file.path(path, part)

  # Support a Git checkout and an extracted source tree without .git metadata.
  app <- canonical(app)
  repo <- app
  while (!file.exists(file.path(repo, ".git")) && dirname(repo) != repo) repo <- dirname(repo)
  if (!file.exists(file.path(repo, ".git")))
    repo <- sub("/(scripts/real_data|analysis)/graduation$", "", app)

  # Compare whole directory names, ignoring case.
  key <- function(x) paste0(tolower(sub("/+$", "", x)), "/")
  if (any(startsWith(key(path), key(c(app, repo, canonical(raw)))))) fail()
  path
}

# Create an empty analysis folder without overwriting existing files.
new_work_folder <- function(raw, work, app = getwd()) {
  raw <- normalizePath(raw, mustWork = TRUE)
  app <- normalizePath(app, mustWork = TRUE)
  work <- private_work_path(work, app, raw)
  existing <- list.files(work, all.files = TRUE, no.. = TRUE)
  if (length(existing)) stop("Use a new or empty work directory.")
  if (file.exists(work) && !dir.exists(work)) stop("work must be a directory")
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  normalizePath(work, mustWork = TRUE)
}

# Load the packages used to read the surveys and impute baseline covariates.
preparation_packages <- function() {
  packages <- c("haven", "jsonlite", "digest", "mice")
  for (package in packages) {
    # Keep the standard R functions used by the analysis when loading mice.
    if (!require(package, character.only = TRUE, quietly = TRUE,
                 exclude = if (package == "mice") c("filter", "cbind", "rbind"))) {
      stop("Missing R package: ", package)
    }
  }
  if (getNamespaceVersion("mice") != "3.19.0") {
    warning("The original analysis used mice 3.19.0. Imputed values may differ.",
            call. = FALSE, immediate. = TRUE)
  }
}
