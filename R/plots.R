#' QC plot: noise model fit (step 2)
#'
#' Binned median variance of the reference channel (error bars = interquartile
#' range of the precursors in the bin) against log10 intensity with the fitted
#' exponential-decay curve and R2, per group x intensity type.
#' @param model A `technoisesim_model`.
#' @return A ggplot.
#' @export
plot_noise_model <- function(model) {
  m <- model$models
  curve <- do.call(rbind, lapply(seq_len(nrow(m)), function(i) {
    x <- seq(m$x_min[i], m$x_max[i], length.out = 200)
    data.frame(group = m$group[i], itype = m$itype[i], bin_int = x,
               pred = pmax(m$c[i] + m$a[i] * exp(-m$b[i] * x), 0))
  }))
  lab <- data.frame(group = m$group, itype = m$itype, r2 = paste0("R2 = ", round(m$r2, 4)))
  ggplot2::ggplot(model$binned, ggplot2::aes(bin_int, bin_var)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = bin_var_lo, ymax = bin_var_hi),
                           colour = "grey70", width = 0) +
    ggplot2::geom_point(size = 1) +
    ggplot2::geom_line(data = curve, ggplot2::aes(y = pred), colour = "firebrick", linewidth = 0.8) +
    ggplot2::geom_text(data = lab, ggplot2::aes(label = r2), x = Inf, y = Inf,
                       hjust = 1.1, vjust = 1.5, inherit.aes = FALSE) +
    ggplot2::facet_grid(itype ~ group, scales = "free") +
    ggplot2::labs(x = paste0("Mean log10 intensity (", model$reference, ")"),
                  y = "Variance of log10 intensity (bin median, IQR)",
                  title = "Technical noise model") +
    ggplot2::theme_bw()
}

#' QC plot: binned variance by intensity rank (step 2)
#' @inheritParams plot_noise_model
#' @return A ggplot.
#' @export
plot_variance_bins <- function(model) {
  ggplot2::ggplot(model$binned, ggplot2::aes(signal_bin, bin_var, colour = group)) +
    ggplot2::geom_point() +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = bin_var_lo, ymax = bin_var_hi)) +
    ggplot2::facet_grid(itype ~ .) +
    ggplot2::labs(x = "Intensity bin", y = "Variance", colour = "Group") +
    ggplot2::theme_bw()
}

#' QC plot: run normalisation shifts (step 1)
#' @param x A `technoisesim_normalized` or `technoisesim_model`.
#' @return A ggplot.
#' @export
plot_normalization <- function(x) {
  nf <- x$norm_factors
  nf$run <- factor(nf$run, levels = unique(nf$run[order(nf$shift)]))
  ggplot2::ggplot(nf, ggplot2::aes(run, shift)) +
    ggplot2::geom_col(fill = "steelblue") +
    ggplot2::facet_grid(itype ~ group, scales = "free_x") +
    ggplot2::labs(x = "Run (sorted)", y = "Median log10 shift vs reference run",
                  title = "Run normalisation") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank())
}

#' QC plot: observed vs predicted ratio variance (step 3)
#'
#' Observed variance of the log10 ratio per precursor against the predicted
#' technical variance. Points on/below the diagonal are explained by technical
#' noise; points above carry additional (e.g. biological) variance.
#' @param model A `technoisesim_model`.
#' @param variance Optional output of [predict_channel_variance()].
#' @return A ggplot.
#' @export
plot_ratio_variance <- function(model, variance = NULL) {
  if (is.null(variance)) variance <- predict_channel_variance(model)
  variance <- droplevels(variance[!is.na(variance$tech_var) & !is.na(variance$var_log_ratio), ])
  ggplot2::ggplot(variance, ggplot2::aes(tech_var, var_log_ratio)) +
    ggplot2::geom_point(alpha = 0.15, size = 0.5) +
    ggplot2::geom_abline(colour = "firebrick") +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::facet_grid(itype ~ channel) +
    ggplot2::labs(x = "Predicted technical variance of log10 ratio",
                  y = "Observed variance of log10 ratio") +
    ggplot2::theme_bw()
}

#' All model QC plots
#' @param model A `technoisesim_model`.
#' @param normalized Optionally the `technoisesim_normalized` object (the
#'   model already contains `norm_factors`, so this is rarely needed).
#' @return Named list of ggplots.
#' @export
noise_qc_plots <- function(model, normalized = NULL) {
  list(normalization = plot_normalization(if (is.null(normalized)) model else normalized),
       noise_model = plot_noise_model(model),
       variance_bins = plot_variance_bins(model),
       ratio_variance = plot_ratio_variance(model),
       predicted_variance = plot_predicted_variance(model))
}

utils::globalVariables(c(
  "group", "protein", "precursor", "itype", "ref", "x", "r", "ref_raw", "x_raw", "n_obs", "mean_ref",
  "var_ref", "sd_ref", ".frac", "signal_bin", "bin_int", "bin_var", "bin_var_lo",
  "bin_var_hi", "pred", "shift", "run", "var_log_ratio", "value", "source",
  "sim_var", "tech_var", "pred_var", "total_var", "sim_id", "gene", ".rank", "fraction_complete", ".y", ".fill", ".f_ref", "fraction_type"))

#' QC plot: technical noise (simulated) vs total noise (observed) per channel
#'
#' One facet per channel. For every precursor x intensity type the variance of
#' the simulated values (x axis, technical noise) is plotted against the
#' observed total variance across runs (y axis, technical + biological noise).
#' For a simulation with `what = "intensity"` the simulated log10 intensities
#' (reference channel included) are compared with the observed variance of the
#' log10 intensity; for `what = "ratio"` the simulated log10 ratios are
#' compared with the observed variance of the log10 ratio. Points above the
#' diagonal carry variance that is not technical; points on the diagonal are
#' fully explained by technical noise.
#'
#' @param sim Simulation from [simulate_precursors()] or
#'   [apply_dropouts()].
#' @param model The `technoisesim_model` used to create `sim`.
#' @return A ggplot.
#' @export
plot_simulated_variance <- function(sim, model) {
  what <- attr(sim, "what")
  if (is.null(what))
    what <- if (any(grepl("^sim_log10_intensity_", names(sim)))) "intensity" else "ratio"
  pre <- if (what == "ratio") "sim_log10_ratio_" else "sim_log10_intensity_"
  cols <- grep(paste0("^", pre), names(sim), value = TRUE)
  chans <- sub(paste0("^", pre), "", cols)
  sv <- do.call(rbind, lapply(chans, function(ch) {
    d <- data.frame(group = sim$group, protein = sim$protein, precursor = sim$precursor,
                    itype = sim$itype, x = sim[[paste0(pre, ch)]], stringsAsFactors = FALSE)
    d <- dplyr::summarise(dplyr::group_by(d, group, protein, precursor, itype),
                          sim_var = stats::var(x, na.rm = TRUE), .groups = "drop")
    d$channel <- ch
    as.data.frame(d)
  }))
  bykey <- c("group", "protein", "precursor", "itype", "channel")
  if (what == "ratio") {
    obs <- as.data.frame(model$channel_stats[, c(bykey, "var_log_ratio")])
    names(obs)[names(obs) == "var_log_ratio"] <- "total_var"
  } else {
    obs <- as.data.frame(predict_channel_variance(model)[, c(bykey, "total_var")])
    obs$channel <- as.character(obs$channel)
  }
  d <- merge(sv, obs, by = bykey)
  d <- d[is.finite(d$sim_var) & is.finite(d$total_var), ]
  lab <- if (what == "ratio") "log10 ratio" else "log10 intensity"
  ggplot2::ggplot(d, ggplot2::aes(sim_var, total_var, colour = itype)) +
    ggplot2::geom_point(alpha = 0.15, size = 0.5) +
    ggplot2::geom_abline(colour = "firebrick") +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::facet_wrap(~ channel) +
    ggplot2::labs(x = paste("Technical noise: variance of simulated", lab),
                  y = paste("Total noise: observed variance of", lab),
                  colour = "Intensity type") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(alpha = 1, size = 2))) +
    ggplot2::theme_bw()
}

#' QC plot: predicted technical variance vs total variance per channel
#'
#' One facet per channel (the reference channel included, as a control) and
#' group, points coloured by intensity type. For every precursor the variance predicted by the noise model
#' at the channel's mean intensity (x axis, technical noise) is plotted against
#' the observed variance of the log10 intensity across runs (y axis, total
#' noise). Points on the diagonal are explained by technical noise; points above
#' it carry additional (e.g. biological) variance. This works on intensities and
#' needs no ratios.
#'
#' @param model A `technoisesim_model`.
#' @param variance Optional output of [predict_channel_variance()].
#' @return A ggplot.
#' @export
plot_predicted_variance <- function(model, variance = NULL) {
  if (is.null(variance)) variance <- predict_channel_variance(model)
  d <- variance[is.finite(variance$pred_var) & is.finite(variance$total_var) &
                  variance$pred_var > 0 & variance$total_var > 0, ]
  ggplot2::ggplot(d, ggplot2::aes(pred_var, total_var, colour = itype)) +
    ggplot2::geom_point(alpha = 0.15, size = 0.5) +
    ggplot2::geom_abline(colour = "black") +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::facet_grid(group ~ channel) +
    ggplot2::labs(x = "Technical noise: predicted variance of log10 intensity",
                  y = "Total noise: observed variance of log10 intensity",
                  colour = "Intensity type") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(alpha = 1, size = 2))) +
    ggplot2::theme_bw()
}
