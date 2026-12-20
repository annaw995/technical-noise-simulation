setwd("technical_noise_simulation_package") # usethis::use_mit_license()

library(devtools);
load_all(".");


library(roxygen2); # Read in the roxygen2 R package
roxygenise(clean = T);      # Builds the help files


# Vignettes need pandoc. RStudio provides it; outside RStudio, point to the bundled copy.
if (!rmarkdown::pandoc_available()) {
  Sys.setenv(RSTUDIO_PANDOC = "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools")
}

# Install from source and build the vignettes (install.packages(repos = NULL) does not build them)
devtools::install(".", build_vignettes = TRUE, upgrade = "never")

library(technoisesim)

