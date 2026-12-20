# Evaluate the noise model at given intensities (internal helper).
#
# @param model A `technoisesim_model`.
# @param group,intensity_type Group and intensity type of each value (recycled).
# @param log10_intensity Log10 intensity (of any channel).
# @param min_var Predictions are floored at this value (the model can become
#   slightly negative at high intensity if `c < 0`).
# @return Numeric vector of variances; `NA` if no model exists for the
#   group / intensity type.
predict_noise_variance <- function(model, group, intensity_type, log10_intensity,
                                   min_var = 0) {
  n <- max(length(group), length(intensity_type), length(log10_intensity))
  group <- rep_len(group, n); intensity_type <- rep_len(intensity_type, n)
  m <- model$models
  i <- match(paste(group, intensity_type, sep = "\r"), paste(m$group, m$itype, sep = "\r"))
  pmax(m$c[i] + m$a[i] * exp(-m$b[i] * log10_intensity), min_var)
}

#' Step 3: Predict the technical variance of every channel
#'
#' For every precursor x intensity type x channel the technical variance of the
#' log10 intensity (`pred_var`) is predicted from the noise model at the
#' channel's mean intensity and returned next to the observed total variance of
#' the log10 intensity across runs (`total_var`). For the reference channel the
#' model was fitted on exactly these variances, so it serves as a control; for
#' the other channels the prediction is a true extrapolation of the
#' reference-based model.
#'
#' For the non-reference channels the table also contains the log10 ratio
#' channel / reference: assuming independent noise in reference and channel, its
#' technical variance is `tech_var = var_ref + pred_var`, to be compared with the
#' observed `var_log_ratio`. These columns are `NA` for the reference rows.
#'
#' @param model A `technoisesim_model`.
#' @param channels Character vector of channels to predict (the reference
#'   channel and/or target channels of the model). `NULL` (default) predicts all
#'   channels in the model, reference included.
#' @param min_var Floor for predicted variances.
#' @return A tibble with one row per group x protein x precursor x intensity
#'   type x channel and columns `n_obs` (observations of the channel),
#'   `mean_ref`, `var_ref` (reference), `mean_int` (mean run-normalised log10
#'   intensity of the channel), `mean_int_raw` (mean raw log10 intensity of the
#'   channel), `pred_var` (predicted technical variance, evaluated at the
#'   normalised mean `mean_int`), `total_var` (observed variance of the
#'   normalised log10 intensity), `mean_log_ratio`, `var_log_ratio` (observed)
#'   and `tech_var` (predicted technical variance of the log10 ratio).
#' @export
predict_channel_variance <- function(model, channels = NULL, min_var = 0) {
  if (!inherits(model, "technoisesim_model"))
    stop("`model` must be the output of fit_noise_model().", call. = FALSE)
  if (!"var_int" %in% names(model$channel_stats))
    stop("The model has no channel intensity variances; refit it with the ",
         "current version of fit_noise_model().", call. = FALSE)
  all_ch <- c(model$reference, model$targets)
  if (is.null(channels)) channels <- all_ch
  unknown <- setdiff(channels, all_ch)
  if (length(unknown))
    stop("Unknown channel(s): ", paste(unknown, collapse = ", "),
         ". Channels in the model: ", paste(all_ch, collapse = ", "), ".", call. = FALSE)
  k <- c("group", "protein", "gene", "precursor", "itype")
  ps <- model$precursor_stats
  # models fitted with older versions have no raw means
  if (!"mean_ref_raw" %in% names(ps)) ps$mean_ref_raw <- NA_real_
  cstats <- model$channel_stats
  if (!"mean_int_raw" %in% names(cstats)) cstats$mean_int_raw <- NA_real_
  ps <- ps[, c(k, "n_obs", "mean_ref", "mean_ref_raw", "var_ref")]

  parts <- list()
  if (model$reference %in% channels) {
    ref <- ps
    ref$channel <- model$reference
    ref$mean_int <- ref$mean_ref
    ref$mean_int_raw <- ref$mean_ref_raw
    ref$total_var <- ref$var_ref
    ref$mean_log_ratio <- NA_real_
    ref$var_log_ratio <- NA_real_
    parts$ref <- ref
  }
  tg <- intersect(channels, model$targets)
  if (length(tg)) {
    cs <- cstats[cstats$channel %in% tg, ]
    ch <- dplyr::inner_join(
      cs[, c(k, "channel", "n_obs_channel", "mean_int", "mean_int_raw", "var_int", "mean_log_ratio", "var_log_ratio")],
      ps[, c("group", "protein", "precursor", "itype", "mean_ref", "var_ref")],
      by = c("group", "protein", "precursor", "itype"))
    names(ch)[names(ch) == "n_obs_channel"] <- "n_obs"
    names(ch)[names(ch) == "var_int"] <- "total_var"
    parts$ch <- ch
  }
  out <- dplyr::bind_rows(parts)
  out$pred_var <- predict_noise_variance(model, out$group, out$itype, out$mean_int, min_var)
  out$tech_var <- ifelse(out$channel == model$reference, NA_real_, out$var_ref + out$pred_var)
  out$channel <- factor(out$channel, levels = intersect(all_ch, channels))
  out[, c("group", "protein", "gene", "precursor", "itype", "channel", "n_obs",
          "mean_ref", "var_ref", "mean_int", "mean_int_raw", "pred_var", "total_var",
          "mean_log_ratio", "var_log_ratio", "tech_var")]
}
