# sigalt-sdm-r

*[Read in English](README.md)* · Versión en Python: [sigalt-sdm-py](https://github.com/lutjanus/sigalt-sdm-py)

**Modelos de distribución de especies: ocurrencias, MaxEnt, Random Forest, BRT, ExDet e indicadores de cambio**

Depuración y raleo de ocurrencias, fondo aleatorio o de grupo objetivo, filtro de correlación, validación cruzada por bloques espaciales, ROC parcial, envoltorio de MaxEnt (calibración, AICc y predicción desde archivos .lambdas), Random Forest y BRT para datos de presencia-fondo, novedad ambiental con ExDet e indicadores de cambio ponderados por área (ganancia, pérdida, Jaccard, D de Schoener), con un flujo completo que se configura en un solo YAML.

## Instalación

```r
# install.packages("remotes")
remotes::install_github("lutjanus/sigalt-sdm-r")
library(sigaltSDM)
```

Dependencias: terra, sf, randomForest, gbm, MASS, yaml, jsonlite.

MaxEnt necesita Java y `maxent.jar` 3.4.x del [sitio del AMNH](https://biodiversityinformatics.amnh.org/open_source/maxent/) (no se redistribuye); las proyecciones se calculan desde el archivo `.lambdas`.

## Uso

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

Desde la terminal:

```bash
Rscript "$(Rscript -e 'cat(system.file("scripts", "run_sdm.R", package = "sigaltSDM"))')" ...
```

Cada función está documentada en su archivo dentro de `R/`.

## Notas

- Hace los mismos cálculos que la versión en Python, escritos en R. Con los mismos datos de entrada ambas dan las mismas cifras (comprobado hasta ~1e-7 o mejor en cada función determinista).
- Los pasos con números aleatorios (puntos de fondo, particiones, bootstrap, Monte Carlo) usan el generador de cada lenguaje, así que coinciden en distribución, no valor por valor.
- Random Forest y BRT usan los paquetes randomForest y gbm de R (scikit-learn en Python): misma configuración y balanceo, distinta implementación.
- El filtro gaussiano de la superficie de sesgo reproduce exactamente `scipy.ndimage.gaussian_filter`.

## Pruebas

```r
testthat::test_local()   # solo datos sintéticos
```

Define `MAXENT_JAR=/ruta/a/maxent.jar` antes de correr las pruebas para comparar también el envoltorio de MaxEnt con Java.

## Repositorios relacionados

[visión](https://github.com/lutjanus/sigalt-vision-py), [nicho](https://github.com/lutjanus/sigalt-niche-py) · [R](https://github.com/lutjanus/sigalt-niche-r), [hábitats](https://github.com/lutjanus/sigalt-habitats-py) · [R](https://github.com/lutjanus/sigalt-habitats-r), [mallas 3D](https://github.com/lutjanus/sigalt-mesh3d-py) · [R](https://github.com/lutjanus/sigalt-mesh3d-r), [estadística](https://github.com/lutjanus/sigalt-stats-py) · [R](https://github.com/lutjanus/sigalt-stats-r), [Monte Carlo económico](https://github.com/lutjanus/sigalt-econ-py) · [R](https://github.com/lutjanus/sigalt-econ-r)

## Cita y licencia

Licencia MIT. Cita este software como indica [CITATION.cff](CITATION.cff) (agrega el DOI de Zenodo después de la primera versión), junto con los métodos que usaste: Phillips et al. (2006, 2017) for MaxEnt; Mesgaran et al. (2014) for ExDet; Peterson et al. (2008) for partial ROC; Warren & Seifert (2011) for AICc; Valavi et al. (2021) for RF/BRT with presence–background data.
