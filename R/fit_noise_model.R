#' Step 2: Model the technical noise from the reference channel
#'
#' Per precursor (reference channel, normalised log10 intensity) the mean and
#' variance across runs are computed (precursors with fewer than `min_obs`
#' observations are discarded). Precursors are split per group x intensity type
#' into `n_bins` equally populated intensity bins; the median variance per bin
#' is modelled as
#'
#' `var = c + a * exp(-b * log10 intensity)`, with `a, b >= 0`
#'
#' (bounded non-linear least squares, `nls(algorithm = "port")`). The model
#' only uses the reference channel and is therefore independent of which
#' channel that is. Use [plot_noise_model()] for the QC plot.
#'
#' Also stored: per precursor x channel the mean intensity and the mean /
#' variance of the log10 ratio to the reference.
#'
#' @param normalized Output of [normalize_runs()].
#' @param min_obs Minimum number of paired observations of a precursor.
#' @param n_bins Number of intensity bins (reduced automatically if there are
#'   too few precursors).
#'
#' @return An object of class `technoisesim_model`.
#' @export
fit_noise_model <- function(normalized, min_obs = 70, n_bins = 120) {
  if (!inherits(normalized, "technoisesim_normalized"))
    stop("`normalized` must be the output of normalize_runs().", call. = FALSE)
  reference <- normalized$reference
  targets <- normalized$targets
  channels <- normalized$channels

  d <- normalized$data
  wide <- tidyr::pivot_wider(
    d[, c("group", "run", "protein", "precursor", "itype", "channel",
          "log10_norm_intensity", "log10_intensity")],
    id_cols = c("group", "run", "protein", "precursor", "itype"),
    names_from = "channel", values_from = c("log10_norm_intensity", "log10_intensity"))
  keys <- as.data.frame(wide[, c("group", "run", "protein", "precursor", "itype")],
                        stringsAsFactors = FALSE)
  Mn <- as.matrix(wide[, paste0("log10_norm_intensity_", channels), drop = FALSE])
  Mraw <- as.matrix(wide[, paste0("log10_intensity_", channels), drop = FALSE])
  colnames(Mn) <- channels; colnames(Mraw) <- channels

  gene_map <- unique(d[!is.na(d$gene), c("protein", "gene")])
  gene_map <- gene_map[!duplicated(gene_map$protein), , drop = FALSE]

  st <- compute_precursor_stats(keys, Mn, reference, targets, min_obs, Mraw)
  if (nrow(st$ref) == 0)
    stop("No precursor has >= ", min_obs, " observations (`min_obs`).", call. = FALSE)
  st$ref$gene <- gene_map$gene[match(st$ref$protein, gene_map$protein)]
  st$channel$gene <- gene_map$gene[match(st$channel$protein, gene_map$protein)]

  fit <- fit_variance_models(st$ref, n_bins)

  structure(
    list(models = fit$models, binned = fit$binned,
         precursor_stats = st$ref, channel_stats = st$channel,
         norm_factors = normalized$norm_factors,
         reference = reference, channels = channels, targets = targets,
         params = c(normalized$params, list(min_obs = min_obs, n_bins = n_bins))),
    class = "technoisesim_model")
}

#' @export
print.technoisesim_model <- function(x, ...) {
  cat("<technoisesim_model>\n")
  cat("  reference channel :", x$reference, "\n")
  cat("  target channels   :", paste(x$targets, collapse = ", "), "\n")
  cat("  precursors        :", nrow(x$precursor_stats), "(group x intensity type)\n\n")
  print(as.data.frame(x$models[, c("group", "itype", "a", "b", "c", "r2", "n_precursors")]),
        row.names = FALSE, digits = 4)
  invisible(x)
}

# ---------------------------------------------------------------------------
# internals
# ---------------------------------------------------------------------------

compute_precursor_stats <- function(keys, Mn, reference, targets, min_obs, Mraw) {
  base <- keys[, c("group", "protein", "precursor", "itype")]

  # Mn: run-normalised log10 intensities (model and variances); Mraw: raw log10
  # intensities (only their per-precursor means are stored)
  ref_stats <- cbind(base, ref = Mn[, reference], ref_raw = Mraw[, reference]) |>
    dplyr::group_by(group, protein, precursor, itype) |>
    dplyr::summarise(n_obs = dplyr::n(),
                     mean_ref = mean(ref),
                     mean_ref_raw = mean(ref_raw),
                     var_ref = stats::var(ref),
                     sd_ref = stats::sd(ref),
                     .groups = "drop") |>
    dplyr::filter(n_obs >= min_obs)

  ch <- lapply(targets, function(tg) {
    cbind(base, ref = Mn[, reference], x = Mn[, tg], x_raw = Mraw[, tg]) |>
      dplyr::filter(!is.na(x)) |>
      dplyr::mutate(r = x - ref) |>
      dplyr::group_by(group, protein, precursor, itype) |>
      dplyr::summarise(n_obs_channel = dplyr::n(),
                       mean_int = mean(x),
                       mean_int_raw = mean(x_raw),
                       var_int = stats::var(x),
                       mean_log_ratio = mean(r),
                       var_log_ratio = stats::var(r),
                       .groups = "drop") |>
      dplyr::mutate(channel = tg)
  })
  ch <- dplyr::bind_rows(ch) |>
    dplyr::semi_join(ref_stats, by = c("group", "protein", "precursor", "itype"))

  list(ref = ref_stats, channel = ch)
}

fit_variance_models <- function(ref_stats, n_bins) {
  binned <- list(); models <- list()
  for (g in unique(ref_stats$group)) for (it in unique(ref_stats$itype[ref_stats$group == g])) {
    s <- ref_stats[ref_stats$group == g & ref_stats$itype == it & is.finite(ref_stats$var_ref), ]
    nb <- min(n_bins, floor(nrow(s) / 5))
    if (nb < 5) {
      warning("Too few precursors for group '", g, "', intensity type '", it,
              "' to fit a noise model (", nrow(s), "); skipped.", call. = FALSE)
      next
    }
    s$signal_bin <- dplyr::ntile(s$mean_ref, nb)
    b <- s |>
      dplyr::group_by(signal_bin) |>
      dplyr::summarise(bin_int = stats::median(mean_ref),
                       bin_var = stats::median(var_ref),
                       bin_var_lo = stats::quantile(var_ref, 0.25),
                       bin_var_hi = stats::quantile(var_ref, 0.75),
                       bin_sd = stats::median(sd_ref),
                       bin_sd_lo = stats::quantile(sd_ref, 0.25),
                       bin_sd_hi = stats::quantile(sd_ref, 0.75),
                       n_precursors = dplyr::n(), .groups = "drop")
    b$group <- g; b$itype <- it
    f <- fit_exp_decay_var(b)
    if (is.null(f)) {
      warning("Noise model did not converge for group '", g, "', intensity type '",
              it, "'.", call. = FALSE)
      next
    }
    models[[length(models) + 1]] <- data.frame(
      group = g, itype = it, a = f$a, b = f$b, c = f$c, r2 = f$r2,
      n_bins = nb, n_precursors = nrow(s),
      x_min = min(b$bin_int), x_max = max(b$bin_int), stringsAsFactors = FALSE)
    binned[[length(binned) + 1]] <- b
  }
  if (!length(models)) stop("No noise model could be fitted.", call. = FALSE)
  list(models = tibble::as_tibble(do.call(rbind, models)),
       binned = dplyr::bind_rows(binned)[, c("group", "itype", "signal_bin",
              "bin_int", "bin_var", "bin_var_lo", "bin_var_hi", "bin_sd",
              "bin_sd_lo", "bin_sd_hi", "n_precursors")])
}

# var = c + a * exp(-b * x), a, b >= 0 (port algorithm)
fit_exp_decay_var <- function(b) {
  x <- b$bin_int; y <- b$bin_var
  c0 <- max(min(y), 0)
  a0 <- max(y) - c0
  b0 <- 1 / max(diff(range(x)), 1e-6)
  starts <- list(c(a0, b0, c0), c(a0 * 1.2, b0 * 1.2, c0 * 1.2),
                 c(a0 * 0.8, b0 * 0.8, c0 * 0.8), c(a0, b0 * 2, c0), c(a0, b0 / 2, c0))
  for (s in starts) {
    fit <- tryCatch(
      stats::nls(y ~ c + a * exp(-b * x), data = data.frame(x = x, y = y),
                 start = list(a = s[1], b = s[2], c = s[3]),
                 algorithm = "port", lower = c(a = 0, b = 0, c = -Inf),
                 control = stats::nls.control(maxiter = 200)),
      error = function(e) NULL)
    if (!is.null(fit)) {
      p <- stats::coef(fit)
      yhat <- as.numeric(stats::fitted(fit))
      r2 <- 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
      return(list(a = unname(p["a"]), b = unname(p["b"]), c = unname(p["c"]), r2 = r2))
    }
  }
  NULL
}
