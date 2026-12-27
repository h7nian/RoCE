# For Ethiopia, India and Pakistan, read these fields at their original
# decimal precision. Rounding can change which households match for imputation.
legacy_fields <- c(
  "ctotal_pcmonth_end", "asset_index_bsl", "asset_prod_index_bsl",
  "asset_hh_index_bsl", "iagri_month_bsl", "ipaidlabor_month_bsl",
  "ctotal_pcmonth_bsl", "cnonfood_pcmonth_bsl", "cfood_pcmonth_bsl",
  "index_foodsecurity_bsl", "fs_enoughfood_bsl", "fs_adultskip_bsl",
  "fs_wholeday_bsl", "fs_childskip_bsl", "fs_twomeals_bsl", "percep_econ_bsl",
  "loan_totalamt_bsl", "loan_informalamt_bsl", "loan_formalamt_bsl", "hhsize_bsl",
  "chealth_pcmonth_bsl", "adultmean_index_health_bsl", "adultmean_percep_health_bsl",
  "adultmean_time_agri_bsl", "adultmean_time_animals_bsl",
  "adultmean_time_business_bsl", "adultmean_time_paidlabor_bsl",
  "adultmean_index_political_bsl", "adultmean_pol_leaderask_bsl"
)

# Split households into ten folds, balancing fold sizes within each treatment arm.
folds <- function(data, seed) {
  set.seed(seed)
  fold <- integer(nrow(data))
  # Balance fold sizes within treatment groups. Draw the treated group first
  # to match the country-specific split used by the SS estimator.
  for (treatment in c(1, 0)) {
    rows <- which(data$treatment == treatment)
    stopifnot(length(rows) >= 10)
    fold[rows] <- sample(rep(1:10, length.out = length(rows)))
  }
  lapply(1:10, function(k) {
    rows <- which(fold == k)
    list(original_idx = rows, n = length(rows))
  })
}

# Save complete cases and five imputations per outcome. Impute baseline variables
# within each country and use training data to standardize each fold.
prepare_datasets <- function(work) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  countries <- as.character(1:6)
  country_names <- c("Ethiopia", "Ghana", "Honduras", "India", "Pakistan", "Peru")

  for (outcome in c("consumption", "food_security")) {
    prep <- file.path(work, outcome, "data-prep")
    features <- jsonlite::read_json(file.path(prep, "features.json"), simplifyVector = TRUE)
    y <- if (outcome == "consumption") "ctotal_pcmonth_end" else "fs_adultskip_end"
    clean <- cc <- partitions_mi <- partitions_cc <- setNames(vector("list", 6), countries)
    counts <- list()

    for (country in countries) {
      data <- read.csv(file.path(prep, paste0("country", country, "_raw.csv")),
                       colClasses = c(id = "character"), check.names = FALSE)
      if (country %in% c("1", "4", "5")) {
        legacy <- read.csv(file.path(prep, paste0("country", country, "_legacy.csv")),
                           colClasses = c(id = "character"), check.names = FALSE)
        fields <- intersect(legacy_fields, names(data))
        if (outcome == "consumption") {
          data[fields] <- legacy[fields]
        } else {
          # Only consumption-cohort X carries over; binary Y is unchanged.
          fields <- intersect(fields, features[[country]])
          common <- !is.na(data$ctotal_pcmonth_end)
          data[common, fields] <- legacy[common, fields]
        }
      }
      rownames(data) <- NULL
      x <- as.matrix(data[features[[country]]])
      complete <- complete.cases(x)
      clean[[country]] <- data
      cc[[country]] <- data[complete, , drop = FALSE]
      seed <- 20261019L + as.integer(country)
      # Define separate CC and observed-outcome partitions. Reuse the latter
      # in all five imputations, regardless of which country is the target.
      partitions_mi[[country]] <- folds(data, seed)
      partitions_cc[[country]] <- folds(cc[[country]], seed)
      saveRDS(data, file.path(prep, paste0("country", country, "_unimputed.rds")))
      counts[[country]] <- data.frame(
        country = country, name = country_names[as.integer(country)],
        MI_n = nrow(data), own_X = ncol(x), CC_n = sum(complete),
        original_missing_selected = sum(is.na(x)),
        MI_treated = sum(data$treatment == 1), MI_control = sum(data$treatment == 0),
        CC_treated = sum(data$treatment[complete] == 1),
        CC_control = sum(data$treatment[complete] == 0)
      )
    }
    if (outcome == "consumption") {
      write.csv(do.call(rbind, counts), file.path(prep, "cohort_counts.csv"), row.names = FALSE)
    }

    for (mi in 0:5) {
      rows <- if (mi == 0) cc else clean
      partitions <- if (mi == 0) partitions_cc else partitions_mi
      completed <- setNames(lapply(countries, function(country) {
        original <- as.matrix(rows[[country]][features[[country]]])
        if (mi == 0) return(original)
        seed <- 20261019L + mi * 10000L + as.integer(country)
        x <- as.data.frame(original)
        set.seed(seed)
        # Use only baseline predictors for predictive mean matching within each country and outcome.
        setup <- mice::mice(x, m = 1, maxit = 0, printFlag = FALSE, seed = seed)
        method <- setNames(ifelse(colSums(is.na(x)) > 0, "pmm", ""), features[[country]])
        initialized <- x
        # Keep the column order and draws, including columns with no missing values.
        for (j in seq_along(x)) {
          observed <- x[[j]][!is.na(x[[j]])]
          missing <- is.na(x[[j]])
          stopifnot(length(unique(observed)) > 1)
          initialized[missing, j] <- sample(observed, sum(missing), replace = TRUE)
        }
        fit <- mice::mice(
          x, m = 1, maxit = 10, method = method,
          predictorMatrix = setup$predictorMatrix, data.init = initialized,
          seed = seed, printFlag = FALSE, donors = 5L,
          remove.constant = FALSE, remove.collinear = FALSE
        )
        result <- as.matrix(mice::complete(fit, 1))
        observed <- !is.na(original)
        stopifnot(is.null(setup$loggedEvents), is.null(fit$loggedEvents),
                  all(is.finite(result)), identical(result[observed], original[observed]))
        cat(outcome, "imputation", mi, "country", country, "complete\n")
        flush.console()
        result
      }), countries)

      # Use each training sample to standardize both training and held-out observations.
      views <- lapply(1:10, function(k) {
        train <- setNames(lapply(countries, function(country) {
          setdiff(seq_len(nrow(completed[[country]])), partitions[[country]][[k]]$original_idx)
        }), countries)
        universe <- unique(unlist(features, use.names = FALSE))
        center <- scale <- setNames(numeric(length(universe)), universe)
        owners <- list()
        ntrain <- center
        # Pool training rows only, over countries that retain each feature.
        for (variable in universe) {
          owners[[variable]] <- countries[vapply(features, function(f) variable %in% f, logical(1))]
          values <- unlist(lapply(owners[[variable]], function(country) {
            completed[[country]][train[[country]], variable]
          }), use.names = FALSE)
          center[variable] <- mean(values)
          scale[variable] <- sd(values)
          ntrain[variable] <- length(values)
        }
        stopifnot(all(is.finite(center)), all(is.finite(scale)), all(scale > 0))
        # Tag each column with its training rows and scale. Pairwise fits check
        # these tags in addition to matching the variable names.
        transform <- setNames(vapply(universe, function(variable) {
          digest::digest(list(
            feature = variable, center = center[variable], scale = scale[variable],
            countries = owners[[variable]],
            training_ids = lapply(owners[[variable]], function(country) rows[[country]]$id[train[[country]]])
          ), algo = "sha256")
        }, character(1)), universe)
        X <- setNames(lapply(countries, function(country) {
          fields <- features[[country]]
          x <- sweep(sweep(completed[[country]], 2, center[fields], "-"), 2, scale[fields], "/")
          rownames(x) <- rows[[country]]$id
          attr(x, "feature_transform") <- transform[fields]
          x
        }), countries)
        list(X = X, center = center, scale = scale, training_rows = train,
             feature_countries = owners, n_training = ntrain, feature_transform = transform)
      })
      bundle <- list(
        views = views, completed = completed, rows = rows, partitions = partitions,
        features = features, mi = mi,
        preprocessing = paste("Countrywise selected-X-only PMM, five independent completions,",
                              "ten iterations, five donors; pooled featurewise outer-training scaling."),
        outcome = y
      )
      path <- file.path(prep, if (mi == 0) "CC.rds" else sprintf("mi%02d.rds", mi))
      saveRDS(bundle, paste0(path, ".partial"))
      stopifnot(file.rename(paste0(path, ".partial"), path))
      message(outcome, ": saved ", basename(path))
      flush.console()
    }
    writeLines(capture.output(sessionInfo()), file.path(prep, "session_info.txt"))
  }
}
