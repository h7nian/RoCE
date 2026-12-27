# Read the original Stata files from Harvard Dataverse, doi:10.7910/DVN/NHIXNT,
# version 3.1. File checks distinguish them from converted or re-saved exports.
release_sha256 <- c(
  pooled_hh.dta = "edbd66c56016acd7469c9365ed0d97bf9f549e78bb063a8fe6c272f1b3f496ae",
  pooled_mb.dta = "3100b1874011f86f810d8ebc28730959cf5937b4c0a74b958ffb016af5776f8e",
  pooled_hh_baseline_sumstats.dta = "61955ba204065b020c82d127d4b5e53c13492128fae3f40a7ec4362dd95c18e9"
)
country_names <- c("Ethiopia", "Ghana", "Honduras", "India", "Pakistan", "Peru")
outcome_fields <- c(consumption = "ctotal_pcmonth_end", food_security = "fs_adultskip_end")

# Read the Stata storage types so single- and double-precision values stay distinct.
stata_types <- function(path, n) {
  con <- file(path, "rb")
  on.exit(close(con))
  header <- readBin(con, "raw", n = 4096L)

  # Find the first byte after a Stata header tag.
  locate <- function(tag) {
    bytes <- charToRaw(tag)
    ix <- which(header == bytes[1L])
    ix <- ix[vapply(ix, function(i) {
      i + length(bytes) - 1L <= length(header) &&
        identical(header[i + seq_along(bytes) - 1L], bytes)
    }, logical(1))]
    stopifnot(length(ix) == 1L)
    ix + length(bytes)
  }
  b <- locate("<byteorder>")
  endian <- switch(rawToChar(header[b + 0:2]), LSF = "little", MSF = "big")
  start <- locate("<variable_types>")
  readBin(header[start + seq_len(2L * n) - 1L], integer(), n = n,
          size = 2L, signed = FALSE, endian = endian)
}

# Round values to the precision of a Stata float.
float32 <- function(x) {
  readBin(writeBin(as.double(x), raw(), size = 4L), "double", n = length(x), size = 4L)
}

# Find the shortest decimal strings that recover the original stored values.
short_decimal <- function(x, single) {
  out <- rep("", length(x))
  active <- which(!is.na(x))
  for (digits in seq_len(if (single) 9L else 17L)) {
    if (!length(active)) break
    text <- sprintf(paste0("%.", digits, "g"), x[active])
    back <- jsonlite::fromJSON(paste0("[", paste(text, collapse = ","), "]"))
    if (single) back <- float32(back)
    keep <- back == x[active]
    out[active[keep]] <- text[keep]
    active <- active[!keep]
  }
  stopifnot(!length(active))
  out
}

# Join the household and baseline files by ID and average adult responses
# within each household, using the available responses for each measure.
read_release <- function(raw, fields) {
  frames <- lapply(names(release_sha256), function(file) {
    path <- file.path(raw, file)
    if (!file.exists(path) || digest::digest(file = path, algo = "sha256") != release_sha256[[file]]) {
      stop("Unexpected release file: ", file, ". Use Dataverse v3.1.")
    }
    data <- as.data.frame(haven::read_dta(path))
    types <- setNames(stata_types(path, ncol(data)), names(data))
    data[] <- lapply(data, function(v) {
      attributes(v) <- NULL
      v
    })
    stopifnot(!anyNA(data$id), !anyDuplicated(data$id))
    attr(data, "stata_types") <- types
    data
  })
  hh <- frames[[1L]]
  adults <- frames[[2L]]
  baseline <- frames[[3L]]
  types <- attr(hh, "stata_types")
  stopifnot(all(na.omit(hh$fs_adultskip_end) %in% 0:1))
  keys <- c("id", "country", "treatment")
  ix <- match(hh$id, baseline$id)
  if (nrow(hh) != nrow(baseline) || anyNA(ix) ||
      !all(vapply(keys, function(k) identical(hh[[k]], baseline[[k]][ix]), logical(1)))) {
    stop("Inconsistent household, country or assignment across files.")
  }
  # The household file determines row order. Add baseline fields by household
  # ID only after checking agreement on country and treatment assignment.
  extra <- fields[!fields %in% names(hh) & !startsWith(fields, "adultmean_")]
  hh[extra] <- baseline[ix, extra, drop = FALSE]
  types <- c(types, attr(baseline, "stata_types")[extra])

  # Average available adult responses separately for each measure. An unmatched
  # household stays in the cohort with a missing value for that measure.
  ix <- match(adults$id_hh, hh$id)
  keep <- !is.na(ix) & !is.na(adults$country) & !is.na(adults$treatment) &
    adults$country == hh$country[ix] & adults$treatment == hh$treatment[ix]
  keep[is.na(keep)] <- FALSE
  groups <- split(which(keep), ix[keep])
  adult_fields <- fields[startsWith(fields, "adultmean_")]
  for (variable in adult_fields) {
    source <- sub("^adultmean_", "", variable)
    single <- attr(adults, "stata_types")[[source]] == 65527L
    values <- adults[[source]]
    means <- vapply(groups, function(i) {
      x <- values[i]
      x <- x[!is.na(x)]
      if (!length(x)) return(NA_real_)
      # Compensated sums use source precision at every step and release order.
      cast <- if (single) float32 else identity
      total <- correction <- 0
      for (value in x) {
        adjusted <- cast(value - correction)
        next_total <- cast(total + adjusted)
        correction <- cast(cast(next_total - total) - adjusted)
        total <- next_total
      }
      cast(total / length(x))
    }, numeric(1))
    hh[[variable]] <- rep(NA_real_, nrow(hh))
    hh[[variable]][as.integer(names(groups))] <- means
    types[variable] <- if (single) 65527L else 65526L
  }
  attr(hh, "stata_types") <- types
  hh
}

# Write survey values at full precision or as short decimals. The choice of
# precision can affect ties in predictive mean matching.
write_release_csv <- function(data, path, types, legacy = FALSE) {
  out <- lapply(names(data), function(variable) {
    x <- data[[variable]]
    if (!is.numeric(x)) return(x)
    if (legacy) {
      text <- short_decimal(x, types[[variable]] == 65527L)
      # A .0 suffix preserves floating-point column types in the CSV reader.
      if (types[[variable]] %in% c(65526L, 65527L)) {
        whole <- nzchar(text) & !grepl("[.eE]", text)
        text[whole] <- paste0(text[whole], ".0")
      }
      return(text)
    }
    text <- sprintf("%.17g", x)
    text[is.na(x)] <- ""
    text
  })
  names(out) <- names(data)
  write.table(as.data.frame(out, stringsAsFactors = FALSE), path, sep = ",",
              row.names = FALSE, col.names = TRUE, quote = TRUE, na = "")
}

# Keep households with an observed outcome and record the covariates available
# to each country and each target-source pair.
prepare_outcomes <- function(households, covariates, work) {
  features <- setNames(lapply(country_names, function(country) {
    covariates$variable[covariates$country == country]
  }), as.character(1:6))
  types <- attr(households, "stata_types")

  # Keep the covariate lists fixed across outcomes. Consumption is included in
  # the food-security file only to identify rows for decimal conversion; neither
  # endline outcome is a predictor in the imputation or adjustment matrices.
  for (outcome in names(outcome_fields)) {
    y <- outcome_fields[[outcome]]
    out <- file.path(work, outcome, "data-prep")
    stopifnot(dir.create(out, recursive = TRUE))
    jsonlite::write_json(features, file.path(out, "features.json"), pretty = TRUE, auto_unbox = FALSE)
    pairs <- list()
    for (target in names(features)) {
      for (source in setdiff(names(features), target)) {
        pair <- list(target = target, source = source,
                     features = features[[target]][features[[target]] %in% features[[source]]])
        if (outcome == "consumption") pair$omissions <- list()
        pairs[[length(pairs) + 1L]] <- pair
      }
    }
    jsonlite::write_json(pairs, file.path(out, "pair_maps.json"), pretty = TRUE, auto_unbox = TRUE)
    counts <- list()
    for (country in 1:6) {
      released <- households[households$country == country, , drop = FALSE]
      data <- released[!is.na(released[[y]]), , drop = FALSE]
      fields <- features[[as.character(country)]]
      columns <- c("id", "country", "treatment", y,
                   if (outcome == "food_security") "ctotal_pcmonth_end", fields)
      for (legacy in c(FALSE, TRUE)) {
        suffix <- if (legacy) "_legacy.csv" else "_raw.csv"
        path <- file.path(out, paste0("country", country, suffix))
        write_release_csv(data[columns], path, types, legacy)
      }
      if (outcome == "food_security") {
        cc <- complete.cases(data[fields])
        counts[[country]] <- data.frame(
          country = country, name = country_names[country], released_n = nrow(released),
          observed_y_n = nrow(data), missing_y_n = sum(is.na(released[[y]])), p = length(fields),
          complete_case_n = sum(cc), incomplete_x_n = sum(!cc), incomplete_x_pct = mean(!cc) * 100,
          missing_x_cells = sum(is.na(data[fields])),
          baseline_outcome_missing_n = sum(is.na(data$fs_adultskip_bsl))
        )
      }
    }
    if (length(counts)) {
      counts <- do.call(rbind, counts)
      # Preserve decimal precision for aggregate percentages too.
      counts$incomplete_x_pct <- short_decimal(counts$incomplete_x_pct, single = FALSE)
      write.csv(counts, file.path(out, "cohort_counts.csv"), row.names = FALSE)
    }
  }
  cat("Raw reconstruction complete; outcomes were not imputed.\n")
  invisible(work)
}
