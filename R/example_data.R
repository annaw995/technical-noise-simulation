#' Generate a small synthetic data set with a reference channel
#'
#' Log10 intensities have an intensity-dependent technical variance
#' (`0.01 + 1.5 * exp(-1.1 * (x - 2))`), a run-wise shift, channel offsets and
#' random precursor dropout. The reference channel only has this technical
#' noise. Every other channel additionally has precursor-specific variance on
#' top of it (`extra_var`, standing in for biological variation, e.g. of
#' protein turnover), so that its total variance is higher than the technical
#' variance predicted from the reference for part of the precursors, as in real
#' data. Intended for examples and tests.
#'
#' @param n_precursors,n_runs Size of the data set.
#' @param channels Channel names (content of `intensity_channel`).
#' @param reference The reference channel: must be one of `channels`. It carries
#'   technical noise only. Use the same name in [normalize_runs()].
#' @param offsets Log10 ratio of each non-reference channel to the reference,
#'   used to create `intensity`: a vector named by channel. By default the
#'   non-reference channels are at -0.5, -0.9, -1.3, ... in the order of `channels`.
#' @param extra_var Mean of the additional, precursor-specific variance of the
#'   non-reference channels (drawn per precursor and channel from an exponential
#'   distribution, so it is small for many and large for some precursors). Set to
#'   `0` for technical noise only.
#' @param seed Random seed.
#' @return Long tibble with columns `run`, `protein_id`, `gene`, `precursor_id`,
#'   `intensity_type`, `intensity_channel`, `intensity`.
#' @export
example_noise_data <- function(n_precursors = 300, n_runs = 80,
                               channels = c("H", "L", "M"),
                               reference = "H",
                               offsets = NULL,
                               extra_var = 0.05,
                               seed = 1) {
  if (!reference %in% channels)
    stop("`reference` (\"", reference, "\") must be one of `channels`.", call. = FALSE)
  targets <- setdiff(channels, reference)
  if (is.null(offsets)) offsets <- stats::setNames(-0.5 - 0.4 * (seq_along(targets) - 1), targets)
  if (!all(targets %in% names(offsets)))
    stop("`offsets` must be named for every non-reference channel: ",
         paste(targets, collapse = ", "), ".", call. = FALSE)
  set.seed(seed)
  prec <- data.frame(
    precursor_id = sprintf("PEP%04d_2", seq_len(n_precursors)),
    protein_id = sprintf("P%04d", ceiling(seq_len(n_precursors) / 3)),
    mu = stats::rnorm(n_precursors, 5, 1), p = stats::rbeta(n_precursors, 8, 1.5),
    stringsAsFactors = FALSE)
  prec$gene <- paste0("GENE", prec$protein_id)
  # precursor- and channel-specific additional variance (non-reference channels only)
  extra <- lapply(stats::setNames(targets, targets), function(ch)
    if (extra_var > 0) stats::rexp(n_precursors, rate = 1 / extra_var) else rep(0, n_precursors))
  shift <- stats::rnorm(n_runs, 0, 0.15)
  vf <- function(x) 0.01 + 1.5 * exp(-1.1 * (x - 2))
  rows <- list()
  for (it in c("Ms1.Translated", "Precursor.Translated")) {
    for (r in seq_len(n_runs)) {
      present <- stats::runif(n_precursors) < prec$p
      sub <- prec[present, ]
      for (ch in channels) {
        is_ref <- ch == reference
        mu <- sub$mu + if (is_ref) 0 else offsets[[ch]]
        v <- vf(mu) + if (is_ref) 0 else extra[[ch]][present]
        x <- mu + shift[r] + stats::rnorm(nrow(sub), 0, sqrt(v))
        rows[[length(rows) + 1]] <- data.frame(
          run = paste0("run", r), protein_id = sub$protein_id, gene = sub$gene,
          precursor_id = sub$precursor_id, intensity_type = it,
          intensity_channel = ch, intensity = 10^x, stringsAsFactors = FALSE)
      }
    }
  }
  tibble::as_tibble(do.call(rbind, rows))
}
