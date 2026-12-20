dat <- example_noise_data(n_precursors = 120, n_runs = 90, channels = c("H", "L", "M"), seed = 2)
norm <- normalize_runs(dat, reference = "H")
model <- fit_noise_model(norm, min_obs = 50, n_bins = 30)

test_that("normalisation removes run shifts of the reference channel", {
  expect_s3_class(norm, "technoisesim_normalized")
  ref <- norm$data[norm$data$channel == "H" & norm$data$itype == "Ms1.Translated", ]
  med <- tapply(ref$log10_norm_intensity, ref$run, median)
  expect_lt(sd(med), 0.1)
  # no filtering: every row with a reference value is kept
  expect_equal(nrow(norm$data), sum(!is.na(dat$intensity)))
})

test_that("noise model recovers the generating variance curve", {
  expect_s3_class(model, "technoisesim_model")
  expect_true(all(model$models$r2 > 0.9))
  expect_equal(predict_noise_variance(model, "all", "Ms1.Translated", 4),
               0.01 + 1.5 * exp(-1.1 * 2), tolerance = 0.35)
})

test_that("any channel can be the reference", {
  m2 <- fit_noise_model(normalize_runs(dat, reference = "L"), min_obs = 50, n_bins = 30)
  expect_equal(m2$targets, c("H", "M"))
})

test_that("variance prediction", {
  v <- predict_channel_variance(model)
  expect_setequal(as.character(unique(v$channel)), c("H", "L", "M"))
  t <- v[v$channel != "H", ]
  expect_true(all(t$tech_var >= t$var_ref))
  expect_true(all(is.na(v$tech_var[v$channel == "H"])))
  expect_equal(predict_channel_variance(model, channels = c("L", "M"))$tech_var, t$tech_var)
})

test_that("ratio and intensity simulations agree with predicted variance", {
  r <- simulate_precursors(model, n_sim = 200, seed = 1, what = "ratio")
  expect_true(all(c("sim_log10_ratio_L", "sim_log10_ratio_M") %in% names(r)))
  expect_false(any(grepl("intensity", names(r))))
  i <- simulate_precursors(model, n_sim = 200, seed = 1, what = "intensity")
  # intensity simulation: one column per channel (reference included), no ratios
  expect_true(all(c("sim_log10_intensity_H", "sim_log10_intensity_L",
                    "sim_log10_intensity_M") %in% names(i)))
  expect_false(any(grepl("ratio", names(i))))
  v <- predict_channel_variance(model)
  key <- function(x) paste(x$protein, x$precursor, x$itype)

  # ratio: variance = predicted channel variance + total variance of the reference
  vl <- v[v$channel == "L", ]
  sv <- tapply(r$sim_log10_ratio_L, key(r), var)
  expect_equal(median(sv / tapply(vl$tech_var, key(vl), mean)[names(sv)], na.rm = TRUE), 1, tolerance = 0.15)
  expect_equal(vl$tech_var, vl$var_ref + vl$pred_var)

  # intensity: every channel (reference too) has the variance predicted by the noise model
  for (ch in c("H", "L", "M")) {
    vc <- v[v$channel == ch, ]
    si <- tapply(i[[paste0("sim_log10_intensity_", ch)]], key(i), var)
    expect_equal(median(si / tapply(vc$pred_var, key(vc), mean)[names(si)], na.rm = TRUE), 1, tolerance = 0.15)
    sm <- tapply(i[[paste0("sim_log10_intensity_", ch)]], key(i), mean)
    expect_equal(median(sm - tapply(vc$mean_int, key(vc), mean)[names(sm)], na.rm = TRUE), 0, tolerance = 0.05)
  }

  # channels present in `variance` decide what is simulated
  i2 <- simulate_precursors(model, predict_channel_variance(model, channels = c("L", "M")), n_sim = 10, seed = 1)
  expect_false("sim_log10_intensity_H" %in% names(i2))
})

test_that("plots build", {
  p <- noise_qc_plots(model)
  for (x in p) expect_s3_class(x, "ggplot")
  expect_no_error(ggplot2::ggplotGrob(p$noise_model))
})

test_that("group column and input checks", {
  dat$batch <- ifelse(as.integer(sub("run", "", dat$run)) <= 45, "A", "B")
  m <- fit_noise_model(normalize_runs(dat, "H", group = "batch"), min_obs = 25, n_bins = 20)
  expect_setequal(unique(m$models$group), c("A", "B"))
  expect_error(normalize_runs(dat, "nonexistent"), "not found")
  expect_error(normalize_runs(dplyr::select(dat, -run), "H"), "Column")
})

test_that("dropouts follow the experimental fractions and do not aggregate", {
  fr <- compute_dropout_fractions(model)
  expect_true(all(fr$fraction_type > 0 & fr$fraction_type <= fr$fraction_complete))
  fr_u <- unique(fr[, c("group", "protein", "precursor", "fraction_complete")])
  expect_equal(max(fr$fraction_complete), 1)
  sim <- simulate_precursors(model, n_sim = 200, seed = 1, what = "ratio")
  d <- apply_dropouts(sim, fr, seed = 2)
  expect_lt(nrow(d), nrow(sim))
  expect_equal(names(d), names(sim))
  # per precursor, the number of kept sim_ids equals round(fraction * n_sim)
  kept <- tapply(d$sim_id, paste(d$group, d$protein, d$precursor), function(x) length(unique(x)))
  exp_n <- round(fr_u$fraction_complete * 200)
  names(exp_n) <- paste(fr_u$group, fr_u$protein, fr_u$precursor)
  expect_equal(as.numeric(kept), as.numeric(exp_n[names(kept)]))
  expect_s3_class(plot_dropout_fractions(fr), "ggplot")
  expect_s3_class(plot_dropout_fractions(fr, "intensity"), "ggplot")
  expect_error(apply_dropouts(sim[1:10, ], fr[0, ]), "No dropout fraction")
})

test_that("simulated vs total variance plot builds", {
  for (s in list(simulate_precursors(model, n_sim = 100, seed = 1, what = "ratio"),
                 simulate_precursors(model, n_sim = 100, seed = 1, what = "intensity"))) {
    p <- plot_simulated_variance(s, model)
    expect_s3_class(p, "ggplot")
    expect_gt(nrow(p$data), 100)
    expect_no_error(ggplot2::ggplotGrob(p))
  }
})

test_that("channel- and intensity-type specific dropouts", {
  d2 <- dat
  set.seed(5)
  # channel L is missing more often than H in Ms1.Translated only
  drop <- d2$intensity_channel == "L" & d2$intensity_type == "Ms1.Translated" & runif(nrow(d2)) < 0.3
  d2 <- d2[!drop, ]
  m2 <- fit_noise_model(normalize_runs(d2, "H"), min_obs = 30, n_bins = 30)
  fs <- compute_dropout_fractions(m2, specific = TRUE)
  expect_setequal(unique(fs$channel), c("H", "L", "M"))
  mean_f <- tapply(fs$fraction_complete, paste(fs$itype, fs$channel), mean)
  expect_lt(mean_f[["Ms1.Translated L"]], mean_f[["Ms1.Translated H"]] - 0.1)
  expect_equal(mean_f[["Precursor.Translated L"]], mean_f[["Precursor.Translated H"]], tolerance = 0.02)

  sim <- simulate_precursors(m2, n_sim = 200, seed = 1, what = "intensity")
  # default: reference never dropped
  d0 <- apply_dropouts(sim, fs, seed = 2)
  expect_false(anyNA(d0$sim_log10_intensity_H))
  expect_equal(nrow(d0), nrow(sim))
  d <- apply_dropouts(sim, fs, seed = 2, complete_reference = FALSE)
  expect_equal(names(d), names(sim))
  key <- paste(d$group, d$protein, d$precursor, d$itype)
  fk <- paste(fs$group, fs$protein, fs$precursor, fs$itype)
  for (ch in c("H", "L")) {
    f <- fs[fs$channel == ch, ]
    fkc <- paste(f$group, f$protein, f$precursor, f$itype)
    n_kept <- tapply(!is.na(d[[paste0("sim_log10_intensity_", ch)]]), key, sum)
    n_kept <- n_kept[names(n_kept) %in% fkc]
    expect_equal(as.numeric(n_kept), as.numeric(round(f$fraction_complete[match(names(n_kept), fkc)] * 200)))
  }
  # a channel value exists only where the reference is kept (nested dropout)
  expect_false(any(!is.na(d$sim_log10_intensity_L) & is.na(d$sim_log10_intensity_H)))
  expect_false(any(grepl("ratio", names(d))))
  # ratio-only simulation works as well
  dr <- apply_dropouts(simulate_precursors(m2, n_sim = 50, seed = 1, what = "ratio"), fs, seed = 2)
  expect_true(all(c("sim_log10_ratio_L", "sim_log10_ratio_M") %in% names(dr)))
  expect_s3_class(plot_dropout_fractions(fs), "ggplot")
  expect_s3_class(plot_dropout_fractions(fs, "intensity"), "ggplot")
})

test_that("predicted vs total channel variance covers reference and targets", {
  m <- model
  v <- predict_channel_variance(m)
  expect_setequal(as.character(unique(v$channel)), c("H", "L", "M"))
  expect_true(all(is.finite(v$total_var)))
  expect_true(all(c("pred_var", "total_var") %in% names(v)))
  expect_s3_class(plot_predicted_variance(m, v), "ggplot")
})

test_that("predict_channel_variance can be restricted to channels", {
  all_v <- predict_channel_variance(model)
  expect_setequal(as.character(unique(all_v$channel)), c("H", "L", "M"))
  v <- predict_channel_variance(model, channels = c("L", "H"))
  expect_setequal(as.character(unique(v$channel)), c("H", "L"))
  expect_equal(nrow(v), sum(all_v$channel %in% c("H", "L")))
  expect_equal(nrow(predict_channel_variance(model, channels = "M")), sum(all_v$channel == "M"))
  expect_error(predict_channel_variance(model, channels = "X"), "Unknown channel")
})

test_that("intensity simulation can use the raw or the normalized mean", {
  v <- predict_channel_variance(model)
  key <- function(x) paste(x$protein, x$precursor, x$itype)
  # raw means in the model = mean of the raw log10 intensities of the same rows
  d <- norm$data[norm$data$channel == "H", ]
  ref_raw <- tapply(d$log10_intensity, paste(d$protein, d$precursor, d$itype), mean)
  vh <- v[v$channel == "H", ]
  expect_equal(as.numeric(vh$mean_int_raw), as.numeric(ref_raw[key(vh)]))
  expect_gt(max(abs(vh$mean_int_raw - vh$mean_int)), 0)   # run shifts make them differ

  s_raw <- simulate_precursors(model, n_sim = 300, seed = 1, what = "intensity", mean_type = "raw")
  s_nrm <- simulate_precursors(model, n_sim = 300, seed = 1, what = "intensity", mean_type = "normalized")
  expect_equal(attr(s_raw, "mean_type"), "raw")
  for (ch in c("H", "L", "M")) {
    vc <- v[v$channel == ch, ]
    col <- paste0("sim_log10_intensity_", ch)
    m_raw <- tapply(s_raw[[col]], key(s_raw), mean)
    m_nrm <- tapply(s_nrm[[col]], key(s_nrm), mean)
    expect_lt(median(abs(m_raw - tapply(vc$mean_int_raw, key(vc), mean)[names(m_raw)]), na.rm = TRUE), 0.02)
    expect_lt(median(abs(m_nrm - tapply(vc$mean_int, key(vc), mean)[names(m_nrm)]), na.rm = TRUE), 0.02)
    # the variance is the predicted one in both cases
    v_raw <- tapply(s_raw[[col]], key(s_raw), var)
    expect_equal(median(v_raw / tapply(vc$pred_var, key(vc), mean)[names(v_raw)], na.rm = TRUE), 1, tolerance = 0.15)
  }
  expect_warning(simulate_precursors(model, n_sim = 5, what = "ratio", mean_type = "raw"), "only applies")
  old <- model
  old$precursor_stats$mean_ref_raw <- NULL; old$channel_stats$mean_int_raw <- NULL
  expect_error(simulate_precursors(old, n_sim = 5, mean_type = "raw"), "no raw mean")
})
