# AusIslBiogeogrTraits Copilot instructions

## Repository purpose and layout

This repository supports the analysis for *Island biogeography similarly predicts species and trait diversity of vertebrate communities on oceanic islands*. It is an R analysis workspace, not an R package or application. The complete workflow is in `scripts/islbiogeogrtraits.R`; `data/` holds source GIS, distance, and trait data, while `www/` contains README assets.

The script's analysis proceeds in dependency order:

1. Read island geometry and area/distance data, download Atlas of Living Australia (ALA) occurrence records through `galah`, remove mainland records, and create occurrence shapefiles.
2. Intersect occurrence and island layers in QGIS, then import the resulting taxon-specific island shapefiles.
3. Clean taxonomy for mammals, birds, reptiles, and amphibians; aggregate unique species by island `FID`; fit species--area and boosted-regression-tree models.
4. Join mammal SahulTraits and bird AVONET data to calculate Gower distances, PCoA trait spaces, and functional-diversity indices with `mFD`/`gawdis`.
5. Build pairwise presence/absence matrices and calculate Jaccard dissimilarity, turnover, nestedness, and trait turnover against between-island distance.

Later sections reuse objects and CSV/RDS outputs made by earlier sections. Treat the script as an ordered interactive analysis; do not run an arbitrary later block in a clean R session without first loading or recreating its prerequisites.

## Running and validation

There is no build system, test suite, linter, package manifest, or individual-test command. The only analysis entry point is:

```sh
Rscript scripts/islbiogeogrtraits.R
```

This command is not immediately reproducible from a fresh clone: the script uses absolute `setwd()` paths under `~/Documents/Papers/Biogeography/Aus Isl traits/` and expects local `out/`, `rds/`, and `R images/` directories and generated intermediate files. For targeted work, open the script in R/RStudio, set the relevant working-directory paths, and run the smallest ordered section that creates and consumes the objects being changed.

Install the libraries explicitly loaded by the script: `boot`, `colorBlindness`, `cowplot`, `dismo`, `dplyr`, `galah`, `gawdis`, `gbm`, `ggforce`, `ggplot2`, `ggpubr`, `gridExtra`, `hypervolume`, `mFD`, `readxl`, `reshape2`, `sf`, `terra`, `tibble`, `tidyr`, and `betapart`. It also calls `vegan` and `doParallel` with namespace qualification.

## Data and external workflow

- The bird ALA archive is committed as `data/gis/ausislavalazip_chunk_aa` through `_ah`. Reassemble it before extracting: `cat data/gis/ausislavalazip_chunk_* > data/gis/ausislavala.zip`.
- The GIS ZIPs must be extracted before `terra::vect()` can read the shapefiles. The script expects the extracted files and the QGIS-produced intersection layers in its `gis/` working directory.
- The repository intentionally excludes serialised RDS files. The script retains download/read-RDS alternatives to document the ALA acquisition workflow, but pre-processed shapefiles are the usable starting point when the RDS files are unavailable.
- Do not silently replace the QGIS intersection step: it produces `ausislmamala`, `ausislavala`, `ausislreptala`, and `ausislamphala` layers required by the species-richness and trait analyses.
- The script also expects locally generated centroid and pairwise-distance CSVs in `out/` (for example, `ausislcorrlatloncrds.csv` and `ausislands_centroid_distMat.csv`); these are not versioned inputs.
- Resolve the script's legacy local paths before execution: it refers to `data/SahulTraits/` and `data/bird traits/`, while the versioned trait files are in `data/traits/`.

## Analysis conventions

- `FID` is the shared island identifier. Preserve its type and use it for every merge between occurrence, island, centroid, trait, and pairwise-distance data.
- Area and distance are stored in metres or square metres. Models deliberately use `log10(area_2 / 1e6)` for square kilometres and `log10(distance / 1000)` for kilometres; retain these transformations and units when extending a model.
- Taxonomic cleaning is explicit and taxon-specific: remove introduced, marine, vagrant, higher-taxon, ambiguous, and extinct records before counting unique `scientific`--`FID` pairs. Preserve and update the existing exclusion/recode lists rather than bypassing them.
- Trait calculations require exact species-name alignment between cleaned ALA data and SahulTraits/AVONET data. Keep the `scientific` name normalisation and inspect unmatched species after changing either source.
- `mFD` trait metadata (`tt`) must stay aligned with `sp_traits`: species are row names, trait categories use `N`, `Q`, or `F`, fuzzy traits share a `fuzzy_name`, and `tt` is reordered with `match(names(sp_traits), tt$trait_name)`.
- Pairwise Jaccard tables contain one row per unordered island pair after diagonal and duplicate pairs are removed. Keep `FID`/`TargetFID` integer-compatible before joining physical distances.
- Long-running pairwise stages allocate a PSOCK cluster with `detectCores() - 1`; ensure `parallel::stopCluster()` remains paired with every cluster creation.
