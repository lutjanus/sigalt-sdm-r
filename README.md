# sigalt-sdm-r

*[Leer en español](README.es.md)* · Python version: [sigalt-sdm-py](https://github.com/lutjanus/sigalt-sdm-py)

**Species distribution models: occurrences, MaxEnt, Random Forest, BRT, ExDet and change indicators**

Occurrence cleaning and thinning, random or target-group background, correlation filter, spatial-block cross-validation, partial ROC, a MaxEnt wrapper (calibration, AICc and prediction from .lambdas files), Random Forest and BRT for presence–background data, ExDet novelty, and area-weighted change indicators (gain, loss, Jaccard, Schoener's D), plus a full pipeline driven by one YAML file.

## Installation

```r
# install.packages("remotes")
remotes::install_github("lutjanus/sigalt-sdm-r")
library(sigaltSDM)
```

Dependencies: terra, sf, randomForest, gbm, MASS, yaml, jsonlite.

MaxEnt needs Java and `maxent.jar` 3.4.x from the [AMNH site](https://biodiversityinformatics.amnh.org/open_source/maxent/) (not redistributed); projections are computed from the `.lambdas` file.

## Usage

```r
library(sigaltSDM)

# 1. Clean occurrences (GBIF/OBIS/field)
occ <- read_occurrences("gbif.csv")
res <- clean_occurrences(occ, max_uncertainty = 5000, years = c(2000, 2020),
                         exclude_basis = c("FOSSIL_SPECIMEN", "LIVING_SPECIMEN"),
                         template = "env/present/sst.tif", thin = "cell")
write.csv(res$data, "occ.csv", row.names = FALSE); res$log

# 2. Full pipeline from YAML (same file as the Python version)
run_sdm(system.file("examples", "sdm_config.yaml", package = "sigaltSDM"))

# 3. Pieces on their own
ex <- exdet(reference_table, projection_table)          # NT1, NT2, class, MIC
compare_maps(present_matrix, future_matrix, thr = 0.42, template = read_stack("env/present"))
lam <- read_lambdas("maxent_final/species.lambdas"); predict_lambdas(lam, new_data)
```

From the terminal:

```bash
Rscript "$(Rscript -e 'cat(system.file("scripts", "run_sdm.R", package = "sigaltSDM"))')" ...
```

Each function is documented in its source file under `R/`.

## Notes

- Same calculations as the Python version, written in R. On identical inputs both give the same numbers (checked to ~1e-7 or better for every deterministic function).
- Steps that draw random numbers (background points, folds, bootstraps, Monte Carlo) use each language's own generator, so they match in distribution, not draw by draw.
- Random Forest and BRT use the R packages randomForest and gbm (scikit-learn in Python): same settings and balancing, different implementations.
- The Gaussian filter of the target-group bias surface reproduces `scipy.ndimage.gaussian_filter` exactly.

## Tests

```r
testthat::test_local()   # synthetic data only
```

Set `MAXENT_JAR=/path/to/maxent.jar` before running the tests to also check the MaxEnt wrapper against Java.

## Related repositories

[computer vision](https://github.com/lutjanus/sigalt-vision-py), [niche](https://github.com/lutjanus/sigalt-niche-py) · [R](https://github.com/lutjanus/sigalt-niche-r), [habitats](https://github.com/lutjanus/sigalt-habitats-py) · [R](https://github.com/lutjanus/sigalt-habitats-r), [3D meshes](https://github.com/lutjanus/sigalt-mesh3d-py) · [R](https://github.com/lutjanus/sigalt-mesh3d-r), [statistics](https://github.com/lutjanus/sigalt-stats-py) · [R](https://github.com/lutjanus/sigalt-stats-r), [Monte Carlo economics](https://github.com/lutjanus/sigalt-econ-py) · [R](https://github.com/lutjanus/sigalt-econ-r)

## Citation and licence

MIT licence. Cite this software as in [CITATION.cff](CITATION.cff) (add the Zenodo DOI after the first release), together with the methods you used: Phillips et al. (2006, 2017) for MaxEnt; Mesgaran et al. (2014) for ExDet; Peterson et al. (2008) for partial ROC; Warren & Seifert (2011) for AICc; Valavi et al. (2021) for RF/BRT with presence–background data.
