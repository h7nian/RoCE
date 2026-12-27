# Table S3: covariate counts by country (diagonal) and overlap between countries.
cohorts <- read.csv(file.path(input, "cohorts.csv"), stringsAsFactors = FALSE)
x <- read.csv(file.path(input, "covariates.csv"), stringsAsFactors = FALSE)
cohorts <- cohorts[match(display_order, cohorts$country), ]
sets <- split(x$variable, x$country)[display_order]
stopifnot(all(lengths(sets) == cohorts$covariates))
overlap_counts <- sapply(sets, function(a) vapply(sets, function(b) length(intersect(a, b)), integer(1)))
write.csv(data.frame(country = display_order, overlap_counts), file.path(output, "Table-S3.csv"), row.names = FALSE)

# Table S4: among households with an observed outcome, count those missing
# at least one selected covariate.
availability <- cohorts[setdiff(names(cohorts), "covariates")]
availability <- rbind(availability, data.frame(country = "Total", as.list(colSums(availability[-1]))))
for (outcome in outcomes) {
  observed <- availability[[paste0(outcome, "_observed")]]
  cc <- availability[[paste0(outcome, "_cc")]]
  availability[[paste0(outcome, "_missing_x")]] <- observed - cc
  availability[[paste0(outcome, "_missing_pct")]] <- 100 * (observed - cc) / observed
}
rownames(availability) <- NULL
write.csv(availability, file.path(output, "Table-S4.csv"), row.names = FALSE)

# Format each matrix row as a LaTeX table row.
tex_rows <- function(x) paste0(apply(x, 1, paste, collapse = " & "), " \\\\")

# Format household counts with thousands separators.
count <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)

# Show the number and percentage of households missing a selected covariate.
missing_x <- function(n, pct) sprintf("%s (%.1f)", count(n), pct)
overlap <- overlap_counts
overlap[upper.tri(overlap)] <- ""
rows1 <- tex_rows(cbind(display_order, overlap))
rows2 <- with(availability, tex_rows(cbind(country, count(released),
  count(consumption_observed), missing_x(consumption_missing_x, consumption_missing_pct),
  count(food_security_observed), missing_x(food_security_missing_x, food_security_missing_pct))))

writeLines(c(r"{\begin{table}[!htb]
\centering
\caption{Baseline covariate counts by country and country pair.}
\label{tab:grad-overlap}
\renewcommand{\baselinestretch}{1.05}\small
\renewcommand{\arraystretch}{1.15}
\setlength{\tabcolsep}{1.4em}
\resizebox{\textwidth}{!}{%
\begin{tabular}{@{}lcccccc@{}}
\toprule
Country & Ethiopia & India & Pakistan & Ghana & Honduras & Peru \\
\midrule}",
  rows1,
  r"{\bottomrule
\end{tabular}%
}
\par\smallskip
{\footnotesize\raggedright
\textit{Note:} Diagonal entries count all selected target covariates. Off-diagonal entries count the shared covariates used in each source-assisted fit.
\par}
\end{table}}"), file.path(output, "Table-S3.tex"))

writeLines(c(r"{\begin{table}[!htb]
\centering
\caption{Outcome availability and missing baseline covariates by country.}
\label{tab:grad-missing}
\renewcommand{\baselinestretch}{1.05}\small
\renewcommand{\arraystretch}{1.15}
\setlength{\tabcolsep}{0.8em}
\resizebox{\textwidth}{!}{%
\begin{tabular}{@{}lccccc@{}}
\toprule
& & \multicolumn{2}{c}{Consumption}
  & \multicolumn{2}{c}{Food security} \\
\cmidrule(lr){3-4}\cmidrule(l){5-6}
Country & Total & Observed $Y$ & Missing $X$, $n$ (\%)
                & Observed $Y$ & Missing $X$, $n$ (\%) \\
\midrule}",
  head(rows2, -1), "\\midrule", tail(rows2, 1),
  r"{\bottomrule
\end{tabular}%
}
\par\smallskip
{\footnotesize\raggedright
\textit{Note:} Observed $Y$ is the number of households with the
corresponding outcome observed. Missing $X$ gives the number and
percentage of these households missing at least one selected
baseline covariate.
\par}
\end{table}}"), file.path(output, "Table-S4.tex"))
