#' Step 4: Simulate precursors (log10 intensities or log10 ratios)
#'
#' For each precursor x intensity type, `n_sim` technical replicates are drawn
#' with independent noise. Two options (`what`):
#'
#' * `"intensity"`: for every channel in `variance` (the reference included, as QC) the
#'   log10 intensity is drawn independently from
#'   `Normal(mean_int, pred_var)`: the channel's mean log10 intensity and the
#'   technical variance predicted by the noise model at that mean intensity.
#'   Only predicted variances are used and no ratios are derived.
#' * `"ratio"`: for every non-reference channel in `variance` the log10 ratio
#'   channel / reference is drawn from `Normal(mean_log_ratio, tech_var)`, where
#'   `tech_var = pred_var + var_ref`: the technical variance predicted for the
#'   channel plus the observed total variance of the reference channel
#'   (reference and channel noise are assumed independent to be more conservative).
#'
#' The columns come from [predict_channel_variance()]. Which channels are
#' simulated is determined by the channels present in `variance`
#' (`predict_channel_variance(model, channels = ...)`).
#'
#' For intensities the mean can be the mean of the run-normalised log10
#' intensities (`mean_type = "normalized"`, default) or of the raw log10
#' intensities (`mean_type = "raw"`). The variance is the same in both cases:
#' it is predicted by the noise model (which is defined on normalised
#' intensities) at the normalised mean intensity. Ratios are not affected by the
#' run normalisation (it shifts all channels of a run equally).
#'
#' @param model A `technoisesim_model`.
#' @param variance Output of [predict_channel_variance()] (computed for all
#'   channels if `NULL`; supply it to reuse, restrict or modify predictions).
#' @param n_sim Number of simulations per precursor.
#' @param seed Optional random seed.
#' @param what `"intensity"` (default): simulate the log10 intensity of every
#'   channel; `"ratio"`: simulate the log10 ratio channel / reference of every
#'   non-reference channel.
#' @param mean_type Only for `what = "intensity"`: centre the simulated
#'   intensities on the mean of the run-normalised (`"normalized"`, default) or
#'   of the raw (`"raw"`) log10 intensities of each precursor x channel.
#'
#' @return A tibble with one row per group x protein x precursor x intensity
#'   type x `sim_id`. For `what = "intensity"` one column
#'   `sim_log10_intensity_<channel>` per simulated channel; for
#'   `what = "ratio"` one column `sim_log10_ratio_<channel>` per non-reference
#'   channel. A value is `NA` if the precursor was not observed in that channel.
#' @export
simulate_precursors <- function(model, variance = NULL, n_sim = 500, seed = NULL,
                                what = c("intensity", "ratio"),
                                mean_type = c("normalized", "raw")) {
  what <- match.arg(what)
  mean_type <- match.arg(mean_type)
  if (what == "ratio" && mean_type == "raw")
    warning("`mean_type` only applies to intensities; ratios are not affected by the run ",
            "normalisation.", call. = FALSE)
  if (!inherits(model, "technoisesim_model"))
    stop("`model` must be the output of fit_noise_model().", call. = FALSE)
  if (is.null(variance)) variance <- predict_channel_variance(model)
  if (!is.null(seed)) set.seed(seed)
  k <- c("group", "protein", "precursor", "itype")
  id <- function(x) paste(x$group, x$protein, x$precursor, x$itype, sep = "\r")

  have <- as.character(unique(variance$channel))
  chans <- if (what == "ratio") intersect(model$targets, have)
           else intersect(c(model$reference, model$targets), have)
  if (!length(chans))
    stop("`variance` contains no channel to simulate for what = \"", what, "\".", call. = FALSE)
  sel <- variance[as.character(variance$channel) %in% chans, ]
  mean_col <- if (what == "intensity" && mean_type == "raw") "mean_int_raw" else "mean_int"
  if (what == "intensity" && !mean_col %in% names(sel))
    stop("`variance` has no column `", mean_col, "`; compute it with predict_channel_variance().",
         call. = FALSE)
  if (what == "intensity" && all(is.na(sel[[mean_col]])))
    stop("The model contains no raw mean intensities; refit it with the current version of ",
         "fit_noise_model().", call. = FALSE)

  # precursors with at least one row in the simulated channels
  keys <- unique(sel[, c(k, "gene")])
  keys <- keys[!duplicated(id(keys)), ]
  kid <- id(keys)
  nk <- nrow(keys)

  rep_each <- function(x) rep(x, each = n_sim)
  rnorm_vec <- function(mu, sd) {
    ok <- is.finite(mu) & is.finite(sd)
    mu[!ok] <- 0; sd[!ok] <- 0
    x <- stats::rnorm(length(mu), mu, sd)
    x[!ok] <- NA_real_
    x
  }

  out <- tibble::tibble(
    group = rep_each(keys$group), protein = rep_each(keys$protein),
    gene = rep_each(keys$gene), precursor = rep_each(keys$precursor),
    itype = rep_each(keys$itype), sim_id = rep(seq_len(n_sim), times = nk))

  for (ch in chans) {
    v <- sel[as.character(sel$channel) == ch, ]
    i <- match(kid, id(v))
    if (what == "ratio") {
      out[[paste0("sim_log10_ratio_", ch)]] <-
        rnorm_vec(rep_each(v$mean_log_ratio[i]), rep_each(sqrt(v$tech_var[i])))
    } else {
      out[[paste0("sim_log10_intensity_", ch)]] <-
        rnorm_vec(rep_each(v[[mean_col]][i]), rep_each(sqrt(v$pred_var[i])))
    }
  }
  attr(out, "n_sim") <- n_sim
  attr(out, "what") <- what
  attr(out, "mean_type") <- if (what == "intensity") mean_type else NA_character_
  attr(out, "reference") <- model$reference
  out
}
