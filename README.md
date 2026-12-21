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
### <a href="https://github.com/cjabradshaw/AusIslBiogeogrTraits/tree/main/data/gis">GIS layers</a>
- <code>ausislavala.zip</code>: <a href="https://www.ala.org.au">Atlas of Living Australia</a> data for bird 🦅 species (shapefile). Due to Github file-size constraints, we have broken the zip file into similar-sized chunks. Combine chunks aa to ah using the following Terminal (or equivalent) command: <code>cat ausislavalazip_chunk_* > ausislavala.zip</code>. Once chunks are recombined, unzip the corresponding shapefile.
- <code>reptislavala.zip</code>: <a href="https://www.ala.org.au">Atlas of Living Australia</a> data for reptile 🦎 species (shapefile).
- <code>mamaislavala.zip</code>: <a href="https://www.ala.org.au">Atlas of Living Australia</a> data for mammal 🦘 species (shapefile).
- <code>amphislavala.zip</code>: <a href="https://www.ala.org.au">Atlas of Living Australia</a> data for amphibians 🐸 species (shapefile).
- <code>ausislands.zip</code>: Australian islands shapefile (Australian Albers Equal Area projection). Derived from the <a href="http://www.abs.gov.au/statistics/standards/australian-statistical-geography-standard-asgs-edition-3/jul2021-jun2026/access-and-downloads/digital-boundary-files">Australian Bureau of Statistics</a>.
- <code>ausislandsAlbersGeom_corrected.zip</code>: Australian islands shapefile  (Australian Albers Equal Area projection) after removing ~ 30% of islands following criteria outlined in the main text.
- <code>mainlandsLL.zip</code>: mainlands (Australia and surrounding continents) in lat/lon datum.

### <a href="https://github.com/cjabradshaw/AusIslBiogeogrTraits/tree/main/data/distance">Distance</a>
- <code>ausIslDist2mainlAlbers.csv</code>: shortest straight-line distance of all Australian islands to mainland.
- <code>d2ausislandscorr.csv</code>: shortest straight-line distance of processed (i.e., removing ~ 30% of islands; see main text) Australian islands to mainland.

### RDS
Due to file-size constraints in Github, we do not provide the <code>*.rds</code> (serialised interface for single objects) files mentioned in the script. However, these files are not required to repeat the analyses because the pre-processed GIS shapefiles (<code>ausislavala.shp</code>, <code>ausislmamala.shp</code>, <code>ausislreptala.shp</code>, <code>ausislamphala.shp</code>) include the necessary information (code with *.rds files shown for understanding the workflow only).

### <a href="https://github.com/cjabradshaw/AusIslBiogeogrTraits/tree/main/data/traits">Traits</a>
#### Birds
- <code>AVONET1_Birdlife.xlsx</code>: <a href="https://doi.org/10.1111/ele.13898">AVONET</a> BirdLife bird 🐦‍⬛ traits dataset
- <code>AVONET2_eBird.xlsx</code>: <a href="https://doi.org/10.1111/ele.13898">AVONET</a> eBird traits bird 🐦‍⬛ dataset
- <code>AVONET3_BirdTree.xlsx</code>: <a href="https://doi.org/10.1111/ele.13898">AVONET</a> BirdTree bird 🐦‍⬛ traits dataset

#### Mammals
- <code>SahulTraitsMam.csv</code>: SahulTraits mammal 🦘 traits database

#### Reptiles and amphibians
- <code>ReptTraits_v1-2.xlsx</code>: <em>ReptTraits</em> reptile 🦎 ecological-trait database (<a href="https://doi.org/10.1038/s41597-024-03079-5">doi:10.1038/s41597-024-03079-5</a>)
- <code>amphibians/AmphiBIO_v1/AmphiBIO_v1.csv</code>: <em>AmphiBIO</em> amphibian 🐸 ecological traits (<a href="https://doi.org/10.1038/sdata.2017.123">doi:10.1038/sdata.2017.123</a>)
- <code>/amphibians/amphibian traits database/</code>: amphibian 🐸 morphological measurements from the amphibian traits database (<a href="https://doi.org/10.1111/geb.13656">doi:10.1111/geb.13656</a>)

The script writes trait-suite coverage, unmatched species, functional-diversity indices, and a provenance table to the configured output directory. Trait suites use complete-case species only; missing values are not silently imputed. The amphibian core suite prioritises adult body size and reproductive mode; body mass is retained in the source data but excluded from this core suite because its coverage is substantially lower. Its four core columns use grouped weights: body size receives 0.5 of the distance contribution and the three reproductive indicators jointly receive 0.5 (0.1667 each), preventing reproductive strategy from receiving three times the weight of body size. Because amphibian islands are species-poor, this core suite accepts two-species islands and calculates one-dimensional FRic as the PCoA1 trait-space range, together with FDis and FNND.

Trait-index files can contain more islands than the corresponding FRic regression models. Regression models retain only islands with finite area, isolation distance, and positive functional richness; islands with undefined or zero FRic are excluded because the model uses `log10(FRic)`. The excluded FIDs and reasons are written to the suite-specific `*_model_exclusions.csv` file, and model outputs report index, model, and excluded sample sizes.

Islands without occurrence records are not treated as confirmed absences by default. To provide evidence-based confirmed-zero islands, set `AUS_CONFIRMED_ZERO_FID_FILE` to a CSV containing an `FID` column before running the ordered analysis. The script also writes richness-constrained functional-richness null-model outputs for each successfully fitted trait suite; these use the observed island richness as the fixed sample size and do not impute missing traits.

## Required R libraries
<code>dismo</code>, <code>dplyr</code>, <code>galah</code>, <code>gawdis</code>, <code>gbm</code>, <code>ggplot2</code>, <code>gridExtra</code>, <code>mFD</code>, <code>readxl</code>,<code>sf</code>, <code>terra</code>
<br>
<br>
<p><a href="https://www.flinders.edu.au"><img align="bottom-left" src="www/Flinders_University_Logo_Horizontal_RGB_Master.png" alt="Flinders University logo" width="180" style="margin-top: 20px"></a> &nbsp; <a href="https://globalecologyflinders.com"><img align="bottom-left" src="www/GEL Logo Kaurna New Transp.png" alt="GEL logo" width="100" style="margin-top: 20px"></a>  &nbsp; &nbsp; <a href="https://ciehf.au"><img align="bottom-left" src="www/CIEHFlogoHorizTransp.png" alt="CIEHF logo" width="200" style="margin-top: 20px"></a>  &nbsp; &nbsp; &nbsp; <a href="https://www.epicaustralia.org.au"><img align="bottom-left" src="www/CabahFCL.jpg" alt="CABAH logo" width="180" style="margin-top: 20px"></a></p>
