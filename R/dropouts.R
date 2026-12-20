#' Step 5a: Experimental dropout fractions
#'
#' The fraction of runs in which a precursor was observed, relative to the
#' most frequently observed precursor (reference channel) of the same group:
#' `n_obs / max(n_obs)`. Only precursors with at least `min_obs` observations
#' are part of the model (see [fit_noise_model()]), so only these have a
#' fraction.
#'
#' * `specific = FALSE` (default): one fraction per precursor x intensity type
#'   (`fraction_type`, from the reference channel); `fraction_complete` is the
#'   highest of these over the intensity types of a precursor. This is the
#'   fraction applied by [apply_dropouts()], jointly for all intensity types and
#'   channels.
#' * `specific = TRUE`: one fraction per precursor x intensity type x **channel**
#'   (reference channel included), using the number of observations of that
#'   channel (for non-reference channels: observations paired with a reference
#'   value) divided by the same group maximum of the reference channel.
#'
#' @param model A `technoisesim_model`.
#' @param specific Compute channel- and intensity-type specific fractions.
#' @return A tibble. For `specific = FALSE`: one row per group x protein x
#'   precursor x intensity type with `n_obs`, `mean_ref`, `fraction_type` and
#'   `fraction_complete`. For `specific = TRUE`: one row per group x protein x
#'   precursor x intensity type x `channel` with `n_obs`, `mean_ref` and
#'   `fraction_complete` (the channel / intensity-type specific fraction).
#' @export
compute_dropout_fractions <- function(model, specific = FALSE) {
  if (!inherits(model, "technoisesim_model"))
    stop("`model` must be the output of fit_noise_model().", call. = FALSE)
  ps <- model$precursor_stats

  if (!specific) {
    return(ps |>
      dplyr::group_by(group) |>
      dplyr::mutate(fraction_type = n_obs / max(n_obs)) |>
      dplyr::group_by(group, protein, gene, precursor) |>
      dplyr::mutate(fraction_complete = max(fraction_type)) |>
      dplyr::ungroup() |>
      dplyr::select(group, protein, gene, precursor, itype, n_obs, mean_ref,
                    fraction_type, fraction_complete))
  }

  mx <- ps |> dplyr::group_by(group) |> dplyr::summarise(max_obs = max(n_obs), .groups = "drop")
  k <- c("group", "protein", "gene", "precursor", "itype")
  ref <- ps[, c(k, "n_obs", "mean_ref")]
  ref$channel <- model$reference
  ch <- model$channel_stats[, c(k, "channel", "n_obs_channel")]
  names(ch)[names(ch) == "n_obs_channel"] <- "n_obs"
  ch <- dplyr::left_join(ch, ps[, c("group", "protein", "precursor", "itype", "mean_ref")],
                         by = c("group", "protein", "precursor", "itype"))
  dplyr::bind_rows(ref, ch) |>
    dplyr::left_join(mx, by = "group") |>
    dplyr::mutate(fraction_complete = pmin(n_obs / max_obs, 1)) |>
    dplyr::select(group, protein, gene, precursor, itype, channel, n_obs, mean_ref,
                  fraction_complete)
}

#' Step 5b: Drop simulations according to the dropout fractions
#'
#' The table is not aggregated; dropped simulations are removed.
#'
#' With fractions from `compute_dropout_fractions(model)` (default), a random
#' subset of `round(fraction_complete * n_sim)` of the `sim_id`s of each
#' precursor is kept, the same for all intensity types and channels; the other
#' rows are removed.
#'
#' With channel- and intensity-type specific fractions
#' (`compute_dropout_fractions(model, specific = TRUE)`), every precursor x
#' intensity type is handled separately. By default (`complete_reference = TRUE`)
#' the reference channel is never dropped; with `complete_reference = FALSE` it
#' keeps `round(f_reference * n_sim)` random simulations. Every other channel
#' keeps `round(f_channel * n_sim)` random simulations among those where the
#' reference is kept (the channel fraction counts observations paired with a
#' reference value). Dropped values are set to `NA` (the intensity of the dropped channel,
#' or the ratio if the channel or the reference is dropped) and rows in which
#' everything is `NA` are removed. A precursor without a fraction for a channel
#' loses that channel completely.
#'
#' @param sim Output of [simulate_precursors()].
#' @param fractions Output of [compute_dropout_fractions()].
#' @param seed Optional random seed.
#' @param complete_reference Only for channel-specific fractions: if `TRUE`
#'   (default) the reference channel has no dropout (its fraction is set to 1,
#'   i.e. no missing reference values); every other channel then keeps
#'   `round(f_channel * n_sim)` random simulations among all. If `FALSE` the
#'   reference is dropped with its own fraction. Joint dropout (fractions
#'   without channel) is not affected.
#' @return `sim` after dropout. The fractions that were applied are stored in
#'   the attribute `"dropout_fractions"`.
#' @export
apply_dropouts <- function(sim, fractions, seed = NULL, complete_reference = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  n_sim <- attr(sim, "n_sim"); if (is.null(n_sim)) n_sim <- max(sim$sim_id)
  attrs <- attributes(sim)[intersect(c("n_sim", "what", "mean_type", "reference"), names(attributes(sim)))]

  out <- if ("channel" %in% names(fractions)) {
    apply_dropouts_specific(sim, fractions, n_sim, complete_reference)
  } else {
    apply_dropouts_joint(sim, fractions, n_sim)
  }
  for (a in names(attrs)) attr(out, a) <- attrs[[a]]
  attr(out, "dropout_fractions") <- fractions
  out
}

apply_dropouts_joint <- function(sim, fractions, n_sim) {
  frac <- unique(fractions[, c("group", "protein", "precursor", "fraction_complete")])
  keys <- unique(sim[, c("group", "protein", "precursor", "sim_id")])
  keys <- dplyr::left_join(keys, frac, by = c("group", "protein", "precursor"))
  if (anyNA(keys$fraction_complete))
    stop("No dropout fraction for some precursors in `sim`; use fractions from the ",
         "same model.", call. = FALSE)
  keys <- keys |>
    dplyr::group_by(group, protein, precursor) |>
    dplyr::mutate(.rank = rank(stats::runif(dplyr::n()), ties.method = "first")) |>
    dplyr::filter(.rank <= round(fraction_complete * n_sim)) |>
    dplyr::ungroup() |>
    dplyr::select(group, protein, precursor, sim_id)
  dplyr::inner_join(sim, keys, by = c("group", "protein", "precursor", "sim_id"))
}

apply_dropouts_specific <- function(sim, fractions, n_sim, complete_reference = TRUE) {
  k <- c("group", "protein", "precursor", "itype")
  # channels in the simulation: ratio columns (non-reference channels) or
  # intensity columns (channels, reference possibly included)
  sim_ch <- unique(sub("^sim_log10_(ratio|intensity)_", "",
                       grep("^sim_log10_(ratio|intensity)_", names(sim), value = TRUE)))
  ref_name <- attr(sim, "reference")
  if (is.null(ref_name)) {
    # older objects: the reference is the channel of the fraction table without a ratio column
    ref_name <- setdiff(unique(fractions$channel),
                        sub("^sim_log10_ratio_", "", grep("^sim_log10_ratio_", names(sim), value = TRUE)))
  }
  if (length(ref_name) != 1 || !ref_name %in% fractions$channel)
    stop("Could not identify the reference channel from `fractions` and `sim`.", call. = FALSE)
  targets <- setdiff(sim_ch, ref_name)
  has_ref_int <- paste0("sim_log10_intensity_", ref_name) %in% names(sim)

  keys <- unique(sim[, c(k, "sim_id")])
  fr <- function(ch, nm) {
    f <- fractions[fractions$channel == ch, c(k, "fraction_complete")]
    names(f)[names(f) == "fraction_complete"] <- nm
    f
  }
  keys <- dplyr::left_join(keys, fr(ref_name, ".f_ref"), by = k)
  if (anyNA(keys$.f_ref))
    stop("No reference-channel dropout fraction for some precursors in `sim`; use ",
         "fractions from the same model.", call. = FALSE)
  for (ch in targets)
    keys <- dplyr::left_join(keys, fr(ch, paste0(".f_", ch)), by = k)

  if (complete_reference) {
    keys$.keep_ref <- TRUE
  } else {
    keys <- keys |>
      dplyr::group_by(group, protein, precursor, itype) |>
      dplyr::mutate(.keep_ref = rank(stats::runif(dplyr::n()), ties.method = "first") <=
                      round(.f_ref * n_sim)) |>
      dplyr::ungroup()
  }
  for (ch in targets) {
    f <- keys[[paste0(".f_", ch)]]
    keys[[paste0(".u_", ch)]] <- ifelse(keys$.keep_ref, stats::runif(nrow(keys)), Inf)
    keys[[paste0(".nk_", ch)]] <- round(ifelse(is.na(f), 0, f) * n_sim)
  }
  key_chr <- do.call(paste, c(as.list(keys[k]), sep = "\r"))
  key_int <- match(key_chr, unique(key_chr))
  for (ch in targets) {
    tmp <- keys[, c(k, paste0(".u_", ch), paste0(".nk_", ch))]
    names(tmp)[5:6] <- c("u", "nk")
    # one integer key per group x protein x precursor x itype; ave() over four
    # factors would build interaction() over the full level product (huge)
    tmp$.keep <- stats::ave(tmp$u, key_int,
                            FUN = function(x) rank(x, ties.method = "first")) <= tmp$nk
    keys[[paste0(".keep_", ch)]] <- tmp$.keep & keys$.keep_ref
  }
  keys <- keys[, c(k, "sim_id", ".keep_ref", paste0(".keep_", targets))]

  out <- dplyr::left_join(sim, keys, by = c(k, "sim_id"))
  if (has_ref_int)
    out[[paste0("sim_log10_intensity_", ref_name)]][!out$.keep_ref] <- NA_real_
  for (ch in targets) {
    kp <- out[[paste0(".keep_", ch)]]
    for (cn in paste0(c("sim_log10_ratio_", "sim_log10_intensity_"), ch))
      if (cn %in% names(out)) out[[cn]][!kp] <- NA_real_
  }
  simcols <- grep("^sim_log10_", names(out), value = TRUE)
  alive <- rowSums(!is.na(as.matrix(out[, simcols, drop = FALSE]))) > 0
  out <- out[alive, , drop = FALSE]
  out[, setdiff(names(out), c(".keep_ref", paste0(".keep_", targets)))]
}

#' QC plot: dropout fractions (step 5)
#'
#' @param fractions Output of [compute_dropout_fractions()]. For channel- and
#'   intensity-type specific fractions (`specific = TRUE`) bars are filled by
#'   channel and faceted by intensity type x group; otherwise bars are filled by
#'   intensity type and faceted by group.
#' @param type `"histogram"`: distribution of the fractions. `"intensity"`:
#'   fraction against mean reference log10 intensity (shows how strongly dropout
#'   depends on intensity).
#' @return A ggplot.
#' @export
plot_dropout_fractions <- function(fractions, type = c("histogram", "intensity")) {
  type <- match.arg(type)
  spec <- "channel" %in% names(fractions)
  fractions$.y <- if (spec) fractions$fraction_complete else fractions$fraction_type
  fractions$.fill <- if (spec) fractions$channel else fractions$itype
  lab <- if (spec) "Channel" else "Intensity type"
  if (type == "histogram") {
    p <- ggplot2::ggplot(fractions, ggplot2::aes(.y, fill = .fill)) +
      ggplot2::geom_histogram(bins = 40, colour = "white", position = "dodge") +
      ggplot2::labs(x = "Fraction of runs observed (relative to max)",
                    y = "Precursors", fill = lab, title = "Dropout fractions")
  } else {
    p <- ggplot2::ggplot(fractions, ggplot2::aes(mean_ref, .y, colour = .fill)) +
      ggplot2::geom_point(alpha = 0.2, size = 0.6) +
      ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE) +
      ggplot2::labs(x = "Mean reference log10 intensity",
                    y = "Fraction of runs observed", colour = lab,
                    title = "Dropout vs intensity")
  }
  p <- if (spec) p + ggplot2::facet_grid(itype ~ group, scales = if (type == "histogram") "free_y" else "fixed")
       else p + ggplot2::facet_wrap(~ group, scales = if (type == "histogram") "free_y" else "fixed")
  p + ggplot2::theme_bw()
}
