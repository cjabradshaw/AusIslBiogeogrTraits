# Island biogeography predicts vertebrate 🦅🦎🦘🐸 trait space
<a href="https://doi.org/10.5281/zenodo.21736674"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.21736674.svg" alt="DOI"></a><img align="right" src="www/aus islands map.jpg" alt="islands of Australia" width="350" style="margin-bottom: 20px">

<br>
Corey Bradshaw<br>
<a href="http://globalecologyflinders.com">Global Ecology</a>, Flinders University, Australia<br>
<a href="mailto:corey.bradshaw@flinders.edu.au">e-mail</a><br>
<br>
John Llewelyn<br>
<a href="http://globalecologyflinders.com">Global Ecology</a>, Flinders University, Australia<br>
<a href="mailto:john.llewelyn@flinders.edu.au">e-mail</a><br>
<br>
Accompanies paper:<br>
<br>
Bradshaw, CJA, A Naglis, F Saltré, C Mudge, C Bellard, G Strona, V Weisbecker, AE Reside, CR Dickman, J Llewelyn. Species richness and trait diversity show parallel island-biogeographic patterns across Australian islands. In review<br>

## Overview
This repository contains the R workflow and input data used to examine how island area and isolation relate to vertebrate species richness and functional trait diversity across Australian islands. Analyses cover birds 🦅, mammals 🦘, reptiles 🦎, and amphibians 🐸 for species richness, with trait-space analyses for all four groups where complete trait coverage permits.

## Workflow
1. Load Australian island, mainland, and distance layers, then obtain Atlas of Living Australia occurrence records for each vertebrate group.
2. Exclude mainland records and intersect occurrences with island polygons in QGIS to assign the shared island identifier (`FID`).
3. Remove introduced, marine, ambiguous, and otherwise unsuitable records; standardise taxonomy; then calculate unique species richness for each island.
4. Model species richness against island area and mainland isolation, including boosted-regression-tree analyses of relative predictor influence.
5. Match cleaned bird and mammal records to <em>AVONET</em> and <em>SahulTraits</em> data, respectively; calculate Gower distances and principal-coordinate trait spaces; and estimate functional-diversity metrics.
6. Match reptiles to <em>ReptTraits</em> and amphibians to <em>AmphiBIO</em> plus the amphibian morphology database; analyse separate trait suites for body size/life history, ecology, and morphology, retaining coverage and source provenance rather than imputing missing values.
7. Classify islands with no records as either explicitly confirmed zeros or unknown survey status; export sensitivity models that compare recorded-presence, confirmed-zero, and all-no-records-as-zero scenarios.
8. Compare observed functional richness with richness-constrained random assemblages drawn from the regional trait pool, reporting null intervals, standardised effect sizes, and area/isolation models.
9. Calculate pairwise species and functional dissimilarity among islands, partitioning beta diversity into turnover and nestedness components, and relate these to between-island distance.

The workflow is implemented in dependency order in `scripts/islbiogeogrtraits.R`. It is designed for interactive execution because later sections reuse objects created earlier and require local intermediate GIS and RDS files.

## <a href="https://github.com/cjabradshaw/AusIslBiogeogrTraits/tree/main/scripts">Scripts</a>
- <code>islbiogeogrtraits.R</code>: R code for all analyses

## <a href="https://github.com/cjabradshaw/AusIslBiogeogrTraits/tree/main/data">Data</a>
### GIS layers
GIS inputs are not distributed in this repository. The contents of <code>data/gis/</code>, including the island and mainland layers, ALA occurrence shapefiles, and QGIS intersection products, are excluded from Git and are available from the authors on request. These files are required for the complete ordered workflow because the QGIS intersection products provide the island-level species records used by the downstream analyses.

### <a href="https://github.com/cjabradshaw/AusIslBiogeogrTraits/tree/main/data/distance">Distance</a>
- <code>ausIslDist2mainlAlbers.csv</code>: shortest straight-line distance of all Australian islands to mainland.
- <code>d2ausislandscorr.csv</code>: shortest straight-line distance of processed (i.e., removing ~ 30% of islands; see main text) Australian islands to mainland.

### RDS
Due to file-size constraints in Github, the <code>*.rds</code> files mentioned in the script are also not distributed. The pre-processed GIS shapefiles required by the downstream analyses are available from the authors on request.

### <a href="https://github.com/cjabradshaw/AusIslBiogeogrTraits/tree/main/data/traits">Traits</a>
#### Birds
- <code>AVONET1_Birdlife.xlsx</code>: <a href="https://doi.org/10.1111/ele.13898"><em>AVONET</em></a> BirdLife bird 🐦‍⬛ traits dataset
- <code>AVONET2_eBird.xlsx</code>: <a href="https://doi.org/10.1111/ele.13898"><em>AVONET</em></a> eBird traits bird 🐦‍⬛ dataset
- <code>AVONET3_BirdTree.xlsx</code>: <a href="https://doi.org/10.1111/ele.13898"><em>AVONET</em></a> BirdTree bird 🐦‍⬛ traits dataset

#### Mammals
- <code>SahulTraitsMam.csv</code>: <em>SahulTraits</em> mammal 🦘 traits database

#### Reptiles and amphibians
- <code>ReptTraits_v1-2.xlsx</code>: <em>ReptTraits</em> reptile 🦎 ecological-trait database (<a href="https://doi.org/10.1038/s41597-024-03079-5">doi:10.1038/s41597-024-03079-5</a>)
- <code>amphibians/AmphiBIO_v1/AmphiBIO_v1.csv</code>: <em>AmphiBIO</em> amphibian 🐸 ecological traits (<a href="https://doi.org/10.1038/sdata.2017.123">doi:10.1038/sdata.2017.123</a>)
- <code>/amphibians/amphibian traits database/</code>: amphibian 🐸 morphological measurements from the amphibian traits database (<a href="https://doi.org/10.1111/geb.13656">doi:10.1111/geb.13656</a>)
- <code>TetrapodTraits_2.0.1.csv</code> (optional): harmonised tetrapod traits and phylogenetic predictions (<a href="https://zenodo.org/records/18926700">Zenodo 18926700</a>). Set <code>AUS_TETRAPODTRAITS_PATH</code> if the file is stored elsewhere.

The script writes trait-suite coverage, unmatched species, functional-diversity indices, and provenance tables to the configured output directory. In addition to the core and ecology suites, it now evaluates targeted reptile life-history and environmental suites, and amphibian SVL, life-history, and seasonal-ecology suites. ReptTraits variables include elevation, climate, longevity, clutch limits, clutch frequency, egg dimensions, thermal biology, colour/pattern, pupil shape, fangs, venom, and sex-determining mechanism where coverage permits. AmphiBIO variables include seasonal activity/habitat and diet-resource fields in addition to the existing body-size, habitat, activity, and reproductive variables.

When available, the in-memory <code>sq_trees_renamed</code> and <code>amph_trees_renamed</code> posterior-tree objects are used directly. Otherwise, trees can be supplied through the <code>AUS_REPTILE_PHYLOGENY</code> and <code>AUS_AMPHIBIAN_PHYLOGENY</code> environment variables. Multiple imputations cycle through the available posterior trees, preserve observed values, and write imputation provenance and summaries. The existing complete-case trait suites remain the default; set <code>AUS_USE_PHYLO_IMPUTED=1</code> to use the first completed draw for exploratory downstream analyses.

Primary-literature and SPRAT values should be added through an auditable species-level table with the scientific name, accepted-name/synonym used, trait, value, source citation, extraction type, and reviewer. This prevents statutory summaries or literature-derived values from being mixed indistinguishably with database and phylogenetic predictions.

Trait-index files can contain more islands than the corresponding FRic regression models. Regression models retain only islands with finite area, isolation distance, and positive functional richness; islands with undefined or zero FRic are excluded because the model uses `log10(FRic)`. The excluded FIDs and reasons are written to the suite-specific `*_model_exclusions.csv` file, and model outputs report index, model, and excluded sample sizes.

Islands without occurrence records are not treated as confirmed absences by default. To provide evidence-based confirmed-zero islands, set `AUS_CONFIRMED_ZERO_FID_FILE` to a CSV containing an `FID` column before running the ordered analysis. The script also writes richness-constrained functional-richness null-model outputs for each successfully fitted trait suite; these use the observed island richness as the fixed sample size and do not impute missing traits.

## Required R libraries
The script directly loads the following libraries:

<code>ape</code>, <code>betapart</code>, <code>boot</code>, <code>colorBlindness</code>, <code>cowplot</code>, <code>dismo</code>, <code>dplyr</code>, <code>galah</code>, <code>gawdis</code>, <code>gbm</code>, <code>geometry</code>, <code>ggforce</code>, <code>ggplot2</code>, <code>ggpubr</code>, <code>gridExtra</code>, <code>hypervolume</code>, <code>mFD</code>, <code>purrr</code>, <code>readr</code>, <code>readxl</code>, <code>reshape2</code>, <code>rgbif</code>, <code>sf</code>, <code>stringdist</code>, <code>stringr</code>, <code>terra</code>, <code>tibble</code>, and <code>tidyr</code>.

The workflow also uses the namespace-qualified packages <code>vegan</code> and <code>doParallel</code>, plus <code>parallel</code> for cluster management.
<br>
<br>
<p><a href="https://www.flinders.edu.au"><img align="bottom-left" src="www/Flinders_University_Logo_Horizontal_RGB_Master.png" alt="Flinders University logo" width="180" style="margin-top: 20px"></a> &nbsp; <a href="https://globalecologyflinders.com"><img align="bottom-left" src="www/GEL Logo Kaurna New Transp.png" alt="GEL logo" width="100" style="margin-top: 20px"></a>  &nbsp; &nbsp; <a href="https://ciehf.au"><img align="bottom-left" src="www/CIEHFlogoHorizTransp.png" alt="CIEHF logo" width="200" style="margin-top: 20px"></a>  &nbsp; &nbsp; &nbsp; <a href="https://www.epicaustralia.org.au"><img align="bottom-left" src="www/CabahFCL.jpg" alt="CABAH logo" width="180" style="margin-top: 20px"></a></p>
