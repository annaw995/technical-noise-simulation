#' Step 1: Precursor-centric run normalisation using the reference channel
#'
#' The reference channel is assumed to be identical in every run, and global shifts in distributions are caused by 
#' run-dependent shifts. Since the reference channel cannot be used for normalization of the other channels intensities, 
#' it precursor-level median normalization is performed. Per group x intensity type:
#'
#' 1. The run with the most distinct precursors is chosen as reference run.
#' 2. For every other run the median log10 difference of the reference channel
#'    to the reference run is computed on the shared precursors to that reference run.
#' 3. This shift is subtracted from **all** channels of the run (ratios between
#'    channels are therefore unchanged).
#'
#' Intensities are log10-transformed and every channel is paired with the
#' reference channel (same run / precursor / intensity type). Rows without a
#' reference value cannot be used and are dropped. No other filtering is done;
#' filter the peptide table before calling this function.
#'
#' @section Input:
#' `data` is a long table with one row per run x precursor x intensity type x
#' channel with (at least) the columns named by `run`, `protein_id`,
#' `precursor_id`, `intensity_type`, `channel` and `intensity` (linear scale;
#' `NA` or `<= 0` are treated as missing). `gene` and `group` are optional.
#' The data should already be filtered (quality, outliers, ...) by the user.
#'
#' @param data Long-format `data.frame`/tibble, see Input.
#' @param reference Value of the `channel` column that identifies the reference
#'   channel.
#' @param protein_id,gene,precursor_id,intensity_type,channel,intensity,run
#'   Names of the columns in `data`. `gene` may be missing from `data`.
#' @param group Optional name of a column defining independent experiments
#'   (e.g. instrument or batch). Normalisation and noise models are computed
#'   separately per group. `NULL` = one group.
#' @param normalize Set to `FALSE` to skip the shift (all shifts 0).
#'
#' @return An object of class `technoisesim_normalized`: a list with `data`
#'   (long tibble with `log10_intensity`, `log10_norm_intensity`, `shift`),
#'   `norm_factors`, `reference`, `channels`, `targets` and `params`.
#' @export
normalize_runs <- function(data, reference,
                           protein_id = "protein_id",
                           gene = "gene",
                           precursor_id = "precursor_id",
                           intensity_type = "intensity_type",
                           channel = "intensity_channel",
                           intensity = "intensity",
                           run = "run",
                           group = NULL,
                           normalize = TRUE) {

  d <- standardize_input(data, protein_id, gene, precursor_id, intensity_type,
                         channel, intensity, run, group)
  channels <- sort(unique(d$channel))
  if (!reference %in% channels)
    stop("`reference` ('", reference, "') not found in column '", channel,
         "'. Available: ", paste(channels, collapse = ", "), call. = FALSE)
  targets <- setdiff(channels, reference)
  if (length(targets) < 1)
    stop("At least one non-reference channel is required.", call. = FALSE)

  gene_map <- unique(d[!is.na(d$gene), c("protein", "gene")])
  gene_map <- gene_map[!duplicated(gene_map$protein), , drop = FALSE]

  d$log_int <- log10(d$intensity)
  wide <- tidyr::pivot_wider(
    d[, c("group", "run", "protein", "precursor", "itype", "channel", "log_int")],
    id_cols = c("group", "run", "protein", "precursor", "itype"),
    names_from = "channel", values_from = "log_int")
  keys <- as.data.frame(wide[, c("group", "run", "protein", "precursor", "itype")],
                        stringsAsFactors = FALSE)
  M <- as.matrix(wide[, channels, drop = FALSE])

  keep <- !is.na(M[, reference])
  if (!any(keep)) stop("No observations with a reference value.", call. = FALSE)
  n_removed <- sum(!keep)
  keys <- keys[keep, , drop = FALSE]; M <- M[keep, , drop = FALSE]

  sh <- compute_run_shifts(keys, M, reference, normalize)
  ok <- !is.na(sh$shift)
  if (any(!ok))
    warning(sum(!ok), " observations from runs without shared precursors with the ",
            "reference run were removed.", call. = FALSE)
  keys <- keys[ok, , drop = FALSE]; M <- M[ok, , drop = FALSE]; shift <- sh$shift[ok]

  long <- lapply(channels, function(ch) {
    out <- keys
    out$gene <- gene_map$gene[match(out$protein, gene_map$protein)]
    out$channel <- ch
    out$log10_intensity <- M[, ch]
    out$log10_norm_intensity <- M[, ch] - shift
    out$shift <- shift
    out[!is.na(out$log10_intensity), , drop = FALSE]
  })
  long <- tibble::as_tibble(do.call(rbind, long))

  structure(
    list(data = long,
         norm_factors = sh$norm_factors,
         reference = reference, channels = channels, targets = targets,
         params = list(normalize = normalize,
                       n_removed_observations = n_removed)),
    class = "technoisesim_normalized")
}

#' @export
print.technoisesim_normalized <- function(x, ...) {
  cat("<technoisesim_normalized>\n")
  cat("  reference channel:", x$reference, "\n")
  cat("  target channels  :", paste(x$targets, collapse = ", "), "\n")
  cat("  runs             :", length(unique(x$data$run)), "\n")
  cat("  rows without reference value removed:", x$params$n_removed_observations, "\n")
  invisible(x)
}

# ---------------------------------------------------------------------------
# internals
# ---------------------------------------------------------------------------

standardize_input <- function(data, protein_id, gene, precursor_id, intensity_type,
                              channel, intensity, run, group) {
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  need <- c(protein_id, precursor_id, intensity_type, channel, intensity, run, group)
  miss <- setdiff(need, names(data))
  if (length(miss))
    stop("Column(s) not found in `data`: ", paste(miss, collapse = ", "), call. = FALSE)

  if (!is.null(gene) && gene %in% names(data)) {
    g <- as.character(data[[gene]])
  } else {
    message("No gene column found; gene names will be NA.")
    g <- rep(NA_character_, nrow(data))
  }
  d <- data.frame(
    group = if (is.null(group)) rep("all", nrow(data)) else as.character(data[[group]]),
    run = as.character(data[[run]]),
    protein = as.character(data[[protein_id]]),
    gene = g,
    precursor = as.character(data[[precursor_id]]),
    itype = as.character(data[[intensity_type]]),
    channel = as.character(data[[channel]]),
    intensity = suppressWarnings(as.numeric(data[[intensity]])),
    stringsAsFactors = FALSE)

  d <- d[!is.na(d$intensity) & d$intensity > 0 &
           !is.na(d$protein) & !is.na(d$precursor), , drop = FALSE]
  k <- c("group", "run", "protein", "precursor", "itype", "channel")
  if (anyDuplicated(d[, k]))
    stop("Duplicated rows for run x protein x precursor x intensity type x channel. ",
         "Each combination must be unique.", call. = FALSE)
  d
}

compute_run_shifts <- function(keys, M, reference, normalize) {
  gi <- paste(keys$group, keys$itype, sep = "\r")
  pk <- paste(keys$protein, keys$precursor, sep = "\r")
  shift <- rep(NA_real_, nrow(keys))
  nf <- list()
  for (g in unique(gi)) {
    idx <- which(gi == g)
    runs <- keys$run[idx]
    npep <- tapply(pk[idx], runs, function(x) length(unique(x)))
    ref_run <- names(npep)[which.max(npep)]
    if (!normalize) {
      shift[idx] <- 0
      next
    }
    in_ref <- runs == ref_run
    ref_vals <- stats::setNames(M[idx[in_ref], reference], pk[idx[in_ref]])
    delta <- M[idx, reference] - ref_vals[pk[idx]]
    med <- tapply(delta, runs, function(x)
      if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE))
    nsh <- tapply(!is.na(delta), runs, sum)
    shift[idx] <- as.numeric(med[runs])
    nf[[g]] <- data.frame(group = keys$group[idx[1]], itype = keys$itype[idx[1]],
                          run = names(med), ref_run = ref_run,
                          shift = as.numeric(med), n_shared = as.integer(nsh),
                          stringsAsFactors = FALSE)
  }
  norm_factors <- if (length(nf)) tibble::as_tibble(do.call(rbind, nf)) else
    tibble::tibble(group = character(), itype = character(), run = character(),
                   ref_run = character(), shift = numeric(), n_shared = integer())
  list(shift = shift, norm_factors = norm_factors)
}
