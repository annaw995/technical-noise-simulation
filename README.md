# technoisesim

Simulate technical noise for proteomics data that contains a **reference channel** (heavy SILAC spike-in, dimethyl-standard, ...) and any number of other channels (e.g. L and M of a pulse labelling experiment). Package is based on the technical noise simulation described in [Welter et al.](https://www.biorxiv.org/content/10.64898/2026.05.11.724258v1.full), and the corresponding scripts uploaded on [Zenodo](https://doi.org/10.5281/zenodo.23818964).

In brief, all variance of the reference channel is assumed to be technical. A non-linear model is learned on the reference channel that predicts precursor variance based on precursor intensity (all in log space). This model is then applied to the other channels, thereby estimating their technical variance. These variances are then used to predict either precursor intensities or precursor channel/reference ratios, depending on what is needed. Aggregation to protein level is up to the experimental setup and therefore not included. 

## Installation

```r
# install.packages("remotes")
remotes::install_github("annaw995/technical-noise-simulation", build_vignettes = TRUE)
library(technoisesim)
```

## Input (long format, peptide/precursor level)

Filter the table (quality, outliers, ratio cut-offs, ...) **before** using the package;
the package does not filter.

| column (default name) | content |
|---|---|
| `run` | run / cell id |
| `protein_id` | protein group id |
| `gene` (optional) | gene name |
| `precursor_id` | e.g. sequence + charge |
| `intensity_type` | e.g. `Ms1.Translated`, `Precursor.Translated` |
| `intensity_channel` | channel name; one of them is passed as `reference` |
| `intensity` | linear intensity |
| `group` (optional, any name) | instrument/batch; everything is fitted per group |

Column names can be changed through arguments.

## Workflow

```r
library(technoisesim)
dat   <- example_noise_data(channels = c("H", "L", "M"), reference = "H") # create an example data set

norm  <- normalize_runs(dat, reference = "H")   # 1 precursor-centric normalisation
model <- fit_noise_model(norm)                  # 2 reference-based noise model, takes reference channel specified in norm
plot_noise_model(model)                         #   QC plot (noise_qc_plots(model): all QC plots)
vars  <- predict_channel_variance(model)      # 3 technical variance of every channel (+ QC: plot_predicted_variance)

sim_r <- simulate_precursors(model, vars, what = "ratio")      # 4 channel/reference log10 ratios
sim_i <- simulate_precursors(model, vars, what = "intensity")  #   or precursor log10 intensities per channel
plot_simulated_variance(sim_r, model)           #   QC: simulated vs total observed variance per channel

fr    <- compute_dropout_fractions(model)       # 5 experimental dropout fractions per precursor
plot_dropout_fractions(fr)                      #   QC plot
sim_d <- apply_dropouts(sim_r, fr)              #   drop simulations accordingly (no aggregation)
fr_s  <- compute_dropout_fractions(model, specific = TRUE)  # optional: per channel and intensity type
sim_s <- apply_dropouts(sim_r, fr_s)                        #   dropped independently per channel / intensity type
```

## Model

* The reference channel is identical in every run, so run-wise shifts are technical. Per group x intensity type, the median shift of each run to the run with the most precursors (on shared precursors) is subtracted from all channels to normalise precursors intensities.
* Per precursor (>= `min_obs` observations) the variance and mean intensity of the reference is computed. Precursors are then binned by mean intensity in `n_bins`. A NLS `var = c + a*exp(-b*x)` is fitted to predict median variance per mean intensity per group x intensity type.
* The technical variance of a channel (`pred_var`, reference included for QC) is the model evaluated at that channel's mean intensity. For a ratio, reference and channel noise are assumed independent: `tech_var = pred_var (channel) + var_ref`, with `var_ref` the observed total variance of the reference.
* Simulations draw `n_sim` values per precursor from normal distributions: intensities 
  (`what = "intensity"`) of each channel from `Normal(mean_int, pred_var)`, ratios (`what = "ratio"`)
  from `Normal(mean_log_ratio, tech_var)`. Predicted variances are floored at 0. 
* Dropout: per precursor `n_obs / max(n_obs)` of its group (highest over intensity types); 
  `round(fraction * n_sim)` random `sim_id`s are kept per precursor (jointly across
  intensity types), within each protein group. Rows are dropped, nothing is aggregated.
  Only precursors with >= `min_obs` observations have a fraction.
  With `specific = TRUE` the fractions are channel- and intensity-type specific: the reference
  keeps `f_ref * n_sim` simulations, every other channel `f_channel * n_sim` among those where
  the reference is kept; dropped values become `NA`.
  
## Disclaimer
- Note, that the simulation works best if the intensity range from the reference channel and the sample channels have high overlaps. Otherwise the model will not be trained for low abundant precursors.
- This approach was tested for single-cell proteomics data only.
- Predicting the references technical variance based on the model and also use it for intensity simulations is just added as QC. For quantities inferred from sample-to-reference ratios, the total variance of the reference channel is used.
