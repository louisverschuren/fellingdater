# Internal functions behind trs_crossdate(): slide one test series along all
# references, and turn the resulting counts and correlations into crossdating
# statistics. The statistics follow trs_tSt(), trs_tbp(), trs_tho() and trs_pv(),
# which work on one position at a time; the tests compare both.

#' Matrices needed for crossdating: ring widths, both transformations, and the
#' sign of the year-to-year change
#' @noRd
crossdate_input <- function(df) {
     widths <- as.matrix(df)
     sets <- list(
          raw = widths,
          tbp = as.matrix(trs_tbp_transform(df)),
          tho = as.matrix(trs_tho_transform(df)),
          sign = rbind(NA_real_, sign(diff(widths)))
     )
     lapply(sets, function(set) {
          storage.mode(set) <- "double"
          unname(set)
     })
}

#' Crossdating statistics from the counts and correlations of slide_series()
#' @noRd
crossdate_statistics <- function(win) {
     # Student's t; (nearly) perfect correlations give an infinite t-value
     t_value <- function(r, df, perfect) {
          t <- rep(NA_real_, length(r))
          ok <- !is.na(r) & df > 0
          t[ok] <- round(r[ok] * sqrt(df[ok]) / sqrt(1 - r[ok]^2), 2)
          infinite <- ok & abs(r) >= perfect
          t[infinite] <- sign(r[infinite]) * Inf
          t
     }
     # For t_BP and t_Ho, negative and undefined correlations are set to zero
     no_negative <- function(r) {
          r[is.na(r) | r < 0] <- 0
          r
     }
     # Gaps can leave too few year-to-year changes for GLK and SGC
     n_sign <- ifelse(win$n_sign >= 2, win$n_sign, NA)
     p_value <- function(agreement) {
          s <- 1 / (2 * sqrt(n_sign + 1))
          pmin(1, 2 * (1 - stats::pnorm((agreement - 0.5) / s)))
     }

     sgc <- win$n_same / n_sign
     ssgc <- win$n_semi / n_sign
     n_opposite <- n_sign - win$n_same - win$n_semi
     glk <- 1 - (win$n_semi + 2 * n_opposite) / (2 * n_sign)

     data.frame(
          r_pearson = win$r_raw,
          t_St = t_value(win$r_raw, win$overlap - 2, 0.99999),
          t_BP = t_value(no_negative(win$r_tbp), win$n_tbp - 4 - 2, 0.99999),
          # n_tho counts growth ratios: one fewer than the number of years
          t_Ho = t_value(no_negative(win$r_tho), win$n_tho + 1 - 3, 0.999999),
          sgc = round(sgc * 100, 1),
          ssgc = round(ssgc * 100, 1),
          sgc_p = p_value(sgc),
          glk = round(glk * 100, 1),
          glk_p = p_value(glk)
     )
}

#' Slide one test series along all references
#'
#' @param x List with the `raw`, `tbp`, `tho` and `sign` vectors of one series.
#' @param y List with the matching matrices of the references.
#' @param shifts First and last shift to test; ring p of x is compared with ring
#'   p + shift of y.
#' @param min_overlap Minimum number of common years.
#'
#' @return A list of vectors with one element per reference and shift that reach
#'   `min_overlap`: number of common values and correlation per type of data, and
#'   the number of (semi-)synchronous growth changes.
#' @noRd
slide_series <- function(x, y, shifts, min_overlap) {
     sets <- c("raw", "tbp", "tho", "sign")
     .Call(
          slide_series_c,
          x[sets],
          y[sets],
          as.integer(shifts),
          # more years than the references have give no positions, whatever the value
          as.integer(min(min_overlap, nrow(y$raw) + 1))
     )
}
