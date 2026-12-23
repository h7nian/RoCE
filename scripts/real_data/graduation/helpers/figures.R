# Write one PDF per outcome for Figures 5, 6, S7 and S8.
render_figures <- function(effects, weights, output) {
  countries <- c("Ethiopia", "India", "Pakistan", "Ghana", "Honduras", "Peru")
  outcomes <- c("consumption", "food_security")
  titles <- c("Monthly consumption per capita", "Food security")
  labels <- c("Mean difference (2014 PPP USD)",
              "Risk difference (percentage points)")
  colors <- c("#557D78", "#A38B78", "#382200", "#4C78A8", "#B65C72", "#9A8E28")
  styles <- c("Target-only" = "#444444", RoCE = "#D55E00", SS = "#E69F00")

  # Use Cairo for embedded fonts when available.
  cairo <- isTRUE(capabilities("cairo"))
  sans_font <- if (cairo) "Arial" else "Helvetica"
  serif_font <- if (cairo) "Latin Modern Roman:style=8 Regular" else "NewCenturySchoolbook"

  # Convert coordinates in PDF points to grid units.
  pt <- function(x) grid::unit(x, "bigpts")

  # Draw a line segment between two points.
  line <- function(x0, y0, x1, y1, color, width, type = "solid") {
    grid::grid.lines(pt(c(x0, x1)), pt(c(y0, y1)),
      gp = grid::gpar(col = color, lwd = width / 0.75, lty = type, lineend = "butt"))
  }

  # Draw a bar or box from its lower-left corner.
  rectangle <- function(x, y, width, height, fill = NA, color = NA, stroke = 0.45) {
    grid::grid.rect(pt(x), pt(y), pt(width), pt(height), just = c("left", "bottom"),
      gp = grid::gpar(fill = fill, col = color, lwd = stroke / 0.75))
  }

  # Place a label at the specified baseline.
  text <- function(x, baseline, label, size, align = "center", family = "sans",
                   color = "#222222") {
    family <- if (family == "sans") sans_font else serif_font
    grid::grid.text(label, pt(x), pt(baseline), just = c(align, "bottom"),
      gp = grid::gpar(fontfamily = family, fontsize = size, col = color))
  }

  # Measure a label in PDF points to position the next label.
  text_width <- function(label, size) {
    grid::convertWidth(grid::grobWidth(grid::textGrob(label,
      gp = grid::gpar(fontfamily = sans_font, fontsize = size))), "bigpts", valueOnly = TRUE)
  }

  # Draw a single panel and close its PDF device.
  panel <- function(path, width, height, title, draw) {
    if (cairo) {
      grDevices::cairo_pdf(path, width = width / 72, height = height / 72,
        family = sans_font, onefile = FALSE, bg = "white")
    } else {
      grDevices::pdf(path, width = width / 72, height = height / 72,
        family = sans_font, title = title, paper = "special", onefile = FALSE,
        useDingbats = FALSE, compress = TRUE, bg = "white")
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    draw()
  }

  # Draw one effect estimate and its confidence interval.
  interval <- function(a, x, b, y, method) {
    color <- styles[[method]]
    line(a, y, b, y, color, 1.2)
    for (z in c(a, b)) line(z, y - 2.7, z, y + 2.7, color, 1.2)
    if (method == "SS") {
      grid::grid.polygon(pt(c(x, x - 3.3, x + 3.3)), pt(c(y + 3.3, y - 2.5, y - 2.5)),
        gp = grid::gpar(fill = color, col = NA))
    } else {
      grid::grid.circle(pt(x), pt(y), r = pt(2.5), gp = grid::gpar(fill = color, col = NA))
    }
  }
  forest_coordinates <- list()
  bar_coordinates <- list()
  files <- character()
  for (series in c("CC", "MI")) for (j in seq_along(outcomes)) {
    outcome <- outcomes[j]
    tag <- gsub("_", "-", outcome, fixed = TRUE)
    prefix <- if (series == "CC") "graduation-" else "graduation-MI-"
    filename <- paste0(prefix, tag, ".pdf")
    # The main-text panels include a title band that the paper crops when
    # adding its subcaptions. The MI panels use the subcaptions alone.
    height <- if (series == "CC") 247 else 230
    limits <- if (outcome == "consumption") {
      if (series == "CC") c(-17.5, 17.5) else c(-19, 19)
    } else c(-23, 17)
    ticks <- if (outcome == "consumption") seq(-15, 15, 5) else seq(-20, 15, 5)

    # Map an effect or confidence limit to its horizontal position.
    scale <- function(value) 54 + (value - limits[1]) * 180 / diff(limits)
    d <- effects[effects$series == series & effects$outcome == outcome, ]
    stopifnot(all(d$lower > limits[1]), all(d$upper < limits[2]))
    d$x <- scale(d$estimate)
    d$x_lower <- scale(d$lower)
    d$x_upper <- scale(d$upper)
    d$y <- ifelse(d$method == "SS", 63.5,
      227 - (match(d$country, countries) - 0.5) * 25.5 +
        ifelse(d$method == "Target-only", 4.4, -4.4))
    d$file <- filename
    forest_coordinates[[filename]] <- d
    panel(file.path(output, filename), 238, height, paste("Graduation:", titles[j]), function() {
      if (series == "CC") text(144, height - 13.7, titles[j], 11.2)
      rectangle(54, 53, 180, 174, color = "#D9DFE5")
      for (i in seq_along(countries)) {
        mid <- 227 - (i - 0.5) * 25.5
        text(49, mid - 3.5, countries[i], 10.3, "right")
        for (offset in c(4.4, -4.4)) line(54, mid + offset, 234, mid + offset, "#D9DFE5", 0.43)
      }
      line(54, 74, 234, 74, "#ADB7BF", 0.65)
      line(54, 63.5, 234, 63.5, "#D9DFE5", 0.43)
      text(49, 60, "All sites", 10.3, "right")
      for (start_y in seq(53, 227, 6)) {
        line(scale(0), start_y, scale(0), min(start_y + 3, 227), "#888888", 0.7)
      }
      for (i in seq_len(nrow(d))) interval(d$x_lower[i], d$x[i], d$x_upper[i], d$y[i], d$method[i])
      for (tick in ticks) {
        tick_label <- if (tick < 0 && cairo) paste0("\u2212", abs(tick)) else
          if (tick < 0) bquote(-.(abs(tick))) else as.character(tick)
        text(scale(tick), 40.5, tick_label, 9.9)
      }
      text(144, 24.6, labels[j], 10.6)
      widths <- 23 + vapply(names(styles), text_width, numeric(1), size = 10.5)
      start <- (238 - sum(widths) - 30) / 2
      for (method in names(styles)) {
        interval(start, start + 9, start + 18, 8.6, method)
        text(start + 23, 5, method, 10.5, "left")
        start <- start + widths[[method]] + 15
      }
    })
    files <- c(files, filename)

    filename <- paste0("coefficients-", series, "-", tag, ".pdf")
    # Each pair of bars represents a target country. Stack contributing
    # countries in the order of the paper's legend, from bottom to top.
    x_unit <- 0.89 * 72 / 2.54
    y_unit <- 2.85 * 72 / 2.54
    origin_x <- 19.653
    origin_y <- 27.986
    w <- weights[weights$series == series & weights$outcome == outcome, ]
    w$x <- w$x_upper <- w$y <- w$y_upper <- NA_real_
    panel(file.path(output, filename), 353.651, 116.659, "Graduation: source coefficients", function() {
      for (i in seq_along(countries)) {
        for (arm in c("T", "C")) {
          x <- origin_x + (2.35 * (i - 1) + if (arm == "T") 0 else 0.76) * x_unit
          index <- which(w$target == countries[i] & w$arm == arm)
          index <- index[match(countries, w$country[index])]
          lower <- c(0, head(cumsum(w$weight[index]), -1))
          upper <- cumsum(w$weight[index])
          for (k in seq_along(index)) {
            row <- index[k]
            w$x[row] <<- x
            w$x_upper[row] <<- x + 0.65 * x_unit
            w$y[row] <<- origin_y + lower[k] * y_unit
            w$y_upper[row] <<- origin_y + upper[k] * y_unit
            rectangle(x, origin_y + lower[k] * y_unit, 0.65 * x_unit,
              w$weight[row] * y_unit, fill = colors[k])
          }
          text(x + 0.325 * x_unit, 18.986, arm, 7.970112, family = "serif", color = "black")
        }
        text(origin_x + (2.35 * (i - 1) + 0.7) * x_unit, 6.869,
          countries[i], 7.970112, family = "serif", color = "black")
      }
      for (tick in c(0, 0.5, 1)) {
        text(16.134, origin_y + tick * y_unit - 2.568, as.character(tick),
          7.970112, "right", family = "serif", color = "black")
      }
    })
    w$file <- filename
    bar_coordinates[[filename]] <- w
    files <- c(files, filename)
  }
  invisible(list(files = file.path(output, files),
    forest = do.call(rbind, forest_coordinates), bars = do.call(rbind, bar_coordinates)))
}
