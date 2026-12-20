#' Generate a small synthetic data set with a reference channel
#'
#' Log10 intensities have an intensity-dependent technical variance
#' (`0.01 + 1.5 * exp(-1.1 * (x - 2))`), a run-wise shift, channel offsets and
#' random precursor dropout. Intended for examples and tests.
#'
#' @param n_precursors,n_runs Size of the data set.
#' @param channels Channel names; the first is the reference. Content of `intensity_channel`.
#' @param offsets Log10 ratio of each non-reference channel to the reference, used to create `intensity`.
#' @param seed Random seed.
#' @return Long tibble with columns `run`, `protein_id`, `gene`, `precursor_id`,
#'   `intensity_type`, `intensity_channel`, `intensity`.
#' @export
example_noise_data <- function(n_precursors = 300, n_runs = 80,
                               channels = c("H", "L", "M"),
                               offsets = c(L = -0.5, M = -0.9),
                               seed = 1) {
  set.seed(seed)
  prec <- data.frame(
    precursor_id = sprintf("PEP%04d_2", seq_len(n_precursors)),
    protein_id = sprintf("P%04d", ceiling(seq_len(n_precursors) / 3)),
    mu = stats::rnorm(n_precursors, 5, 1), p = stats::rbeta(n_precursors, 8, 1.5),
    stringsAsFactors = FALSE)
  prec$gene <- paste0("GENE", prec$protein_id)
  shift <- stats::rnorm(n_runs, 0, 0.15)
  vf <- function(x) 0.01 + 1.5 * exp(-1.1 * (x - 2))
  rows <- list()
  for (it in c("Ms1.Translated", "Precursor.Translated")) {
    for (r in seq_len(n_runs)) {
      present <- stats::runif(n_precursors) < prec$p
      sub <- prec[present, ]
      for (ch in channels) {
        mu <- sub$mu + if (ch == channels[1]) 0 else offsets[[ch]]
        x <- mu + shift[r] + stats::rnorm(nrow(sub), 0, sqrt(vf(mu)))
        rows[[length(rows) + 1]] <- data.frame(
          run = paste0("run", r), protein_id = sub$protein_id, gene = sub$gene,
          precursor_id = sub$precursor_id, intensity_type = it,
          intensity_channel = ch, intensity = 10^x, stringsAsFactors = FALSE)
      }
    }
  }
  tibble::as_tibble(do.call(rbind, rows))
}
