## trait space & island biogeography
## Corey Bradshaw & John Llewelyn
## Global Ecology, Flinders University
## globalecologyflinders.com
## July 2025 / updated August 2026 / updated December 2026

library(ape)
library(betapart)
library(boot)
library(colorBlindness)
library(cowplot)
library(dismo)
library(dplyr)
library(galah)
library(gawdis)
library(gbm)
library(ggforce)
library(ggplot2)
library(ggpubr)
library(gridExtra)
library(hypervolume)
library(mFD)
library(purrr)
library(readr)
library(readxl)
library(reshape2)
library(rgbif)
library(sf)
library(stringr)
library(stringdist)
library(terra)
library(tibble)
library(tidyr)



repo_start_dir <- '/Users/brad0317/Documents/GitHub/AusIslBiogeogrTraits'

# functions
AICc <- function(...) {
  models <- list(...)
  num.mod <- length(models)
  AICcs <- numeric(num.mod)
  ns <- numeric(num.mod)
  ks <- numeric(num.mod)
  AICc.vec <- rep(0,num.mod)
  for (i in 1:num.mod) {
    if (length(models[[i]]$df.residual) == 0) n <- models[[i]]$dims$N else n <- length(models[[i]]$residuals)
    if (length(models[[i]]$df.residual) == 0) k <- sum(models[[i]]$dims$ncol) else k <- (length(models[[i]]$coeff))+1
    AICcs[i] <- (-2*logLik(models[[i]])) + ((2*k*n)/(n-k-1))
    ns[i] <- n
    ks[i] <- k
    AICc.vec[i] <- AICcs[i]
  }
  return(AICc.vec)
}

delta.AIC <- function(x) x - min(x) ## where x is a vector of AIC
weight.AIC <- function(x) (exp(-0.5*x))/sum(exp(-0.5*x)) ## Where x is a vector of dAIC
ch.dev <- function(x) ((( as.numeric(x$null.deviance) - as.numeric(x$deviance) )/ as.numeric(x$null.deviance))*100) ## % change in deviance, where x is glm object

linreg.ER <- function(x,y) { # where x and y are vectors of the same length; calls AICc, delta.AIC, weight.AIC functions
  fit.full <- lm(y ~ x); fit.null <- lm(y ~ 1)
  AIC.vec <- c(AICc(fit.full),AICc(fit.null))
  dAIC.vec <- delta.AIC(AIC.vec); wAIC.vec <- weight.AIC(dAIC.vec)
  ER <- wAIC.vec[1]/wAIC.vec[2]
  r.sq.adj <- as.numeric(summary(fit.full)[9])
  return(c(ER,r.sq.adj))
}

canonical_pair_key <- function(first_id, second_id) {
  paste(pmin(as.character(first_id), as.character(second_id)),
        pmax(as.character(first_id), as.character(second_id)),
        sep = "_")
}

add_pair_distances <- function(pair_data, distance_data) {
  distance_key <- paste(as.character(distance_data$InputID),
                        as.character(distance_data$TargetID),
                        sep = "_")
  if (anyDuplicated(distance_key)) {
    stop("Distance data contain duplicate directed island pairs.")
  }

  pair_key <- paste(as.character(pair_data$FID),
                    as.character(pair_data$TargetFID),
                    sep = "_")
  distance_index <- match(pair_key, distance_key)
  if (anyNA(distance_index)) {
    stop("Missing between-island distances for one or more island pairs.")
  }

  pair_data$distkm <- as.numeric(distance_data$Distance[distance_index]) / 1000
  pair_data
}

normalise_trait_species <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- gsub("\\s+", " ", x)
  x
}

numeric_trait <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", "na", "No", "no")] <- NA_character_
  suppressWarnings(as.numeric(x))
}

read_reptile_trait_source <- function(path) {
  if (!file.exists(path)) {
    stop("ReptTraits file not found: ", path)
  }
  rept_traits <- readxl::read_excel(
    path,
    sheet = "Data",
    na = c("", "NA", "N/A", "na")
  )
  rept_traits$scientific <- normalise_trait_species(rept_traits$Species)
  rept_traits$record_source <- "ReptTraits v1-2 (10.1038/s41597-024-03079-5)"
  rept_traits$value_source <- "secondary compilation"
  rept_traits
}

read_amphibian_trait_sources <- function(amphibian_dir) {
  ecological_path <- file.path(amphibian_dir, "AmphiBIO_v1", "AmphiBIO_v1.csv")
  morphology_dir <- file.path(amphibian_dir, "amphibian traits database ")
  morphology_paths <- file.path(morphology_dir, c("Anura.csv", "Caudata.csv", "Gymnophiona.csv"))

  if (!file.exists(ecological_path)) {
    stop("AmphiBIO file not found: ", ecological_path)
  }
  if (!all(file.exists(morphology_paths))) {
    stop("One or more amphibian morphology files are missing in: ", morphology_dir)
  }

  ecological <- read.csv(
    ecological_path,
    na.strings = c("", "NA", "N/A", "na"),
    fileEncoding = "latin1",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  ecological$scientific <- normalise_trait_species(ecological$Species)
  ecological$record_source <- "AmphiBIO v1 (10.1038/sdata.2017.123)"
  ecological$value_source <- "secondary compilation"

  morphology <- dplyr::bind_rows(
    lapply(morphology_paths, function(path) {
      dat <- read.csv(
        path,
        na.strings = c("", "NA", "N/A", "na"),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      dat$scientific <- normalise_trait_species(dat$Species)
      dat$record_source <- "Amphibian traits database (10.1111/geb.13656)"
      dat$value_source <- "measurements compiled from publications"
      dat
    })
  )

  list(ecological = ecological, morphology = morphology)
}

read_optional_trait_source <- function(path, source_label) {
  if (!nzchar(path) || !file.exists(path)) {
    return(NULL)
  }
  data <- if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    readxl::read_excel(path, na = c("", "NA", "N/A", "na"))
  } else {
    read.csv(
      path,
      na.strings = c("", "NA", "N/A", "na"),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }
  name_column <- intersect(
    c("scientific", "Scientific.Name", "Scientific name", "Species"),
    names(data)
  )[1]
  if (is.na(name_column)) {
    stop("No scientific-name column found in optional trait source: ", path)
  }
  data$scientific <- normalise_trait_species(data[[name_column]])
  data$record_source <- source_label
  data$value_source <- "optional external compilation"
  data
}

standardise_tetrapod_traits <- function(data) {
  if (is.null(data)) {
    return(NULL)
  }
  key <- tolower(gsub("[^a-z0-9]", "", names(data)))
  get_column <- function(candidates) {
    index <- match(candidates, key)
    index <- index[!is.na(index)][1]
    if (is.na(index)) NA_character_ else names(data)[index]
  }
  body_mass <- get_column(c("bodymass", "mass", "bodymassg"))
  body_size <- get_column(c("bodysize", "bodylength", "bodylengthmm"))
  output <- data.frame(scientific = data$scientific)
  if (!is.na(body_mass)) {
    output$log_body_mass <- log(as.numeric(data[[body_mass]]))
  }
  if (!is.na(body_size)) {
    output$log_body_size <- log(as.numeric(data[[body_size]]))
  }
  output
}

overlay_trait_source <- function(base, extra) {
  if (is.null(extra)) {
    return(base)
  }
  extra <- extra |>
    dplyr::filter(!is.na(scientific), scientific != "") |>
    dplyr::distinct(scientific, .keep_all = TRUE)
  common <- intersect(
    setdiff(names(extra), c("scientific", "record_source", "value_source")),
    names(base)
  )
  matches <- match(base$scientific, extra$scientific)
  for (column in common) {
    missing <- is.na(base[[column]])
    if (is.character(base[[column]])) {
      missing <- missing | trimws(base[[column]]) == ""
    }
    base[[column]][missing] <- extra[[column]][matches[missing]]
  }
  base
}

read_phylogeny <- function(path, taxon) {
  if (!nzchar(path) || !file.exists(path)) {
    return(NULL)
  }
  tree <- ape::read.tree(path)
  trees <- if (
    inherits(tree, "multiPhylo") ||
      (is.list(tree) &&
       length(tree) > 0 &&
       all(vapply(tree, inherits, logical(1), what = "phylo")))
  ) {
    tree
  } else {
    list(tree)
  }
  trees <- lapply(trees, function(x) {
    if (is.null(x$tip.label) || anyDuplicated(x$tip.label)) {
      stop("The ", taxon, " phylogeny must have unique tip labels.")
    }
    x$tip.label <- normalise_trait_species(x$tip.label)
    x
  })
  class(trees) <- "multiPhylo"
  attr(trees, "source_path") <- path
  trees
}

phylogenetic_impute_traits <- function(
    trait_data,
    tree,
    taxon,
    continuous_traits,
    binary_traits = character(),
    categorical_groups = list(),
    n_imputations = 20,
    output_dir,
    output_prefix,
    seed = 20261215
) {
  if (is.null(tree)) {
    return(NULL)
  }
  if (!"scientific" %in% names(trait_data)) {
    stop("trait_data must contain scientific.")
  }
  trait_data <- trait_data |>
    dplyr::filter(!is.na(scientific), scientific != "") |>
    dplyr::distinct(scientific, .keep_all = TRUE)
  trait_data <- as.data.frame(trait_data, stringsAsFactors = FALSE)
  trees <- if (
    inherits(tree, "multiPhylo") ||
      (is.list(tree) &&
       length(tree) > 0 &&
       all(vapply(tree, inherits, logical(1), what = "phylo")))
  ) {
    tree
  } else {
    list(tree)
  }
  trees <- lapply(trees, function(x) {
    x$tip.label <- normalise_trait_species(x$tip.label)
    x
  })
  reference_tree <- trees[[1]]
  matched_species <- intersect(reference_tree$tip.label, trait_data$scientific)
  if (length(matched_species) < 3) {
    stop("Fewer than three ", taxon, " species match the phylogeny.")
  }
  trees <- lapply(trees, function(x) {
    ape::keep.tip(x, intersect(x$tip.label, matched_species))
  })
  trait_data <- trait_data[match(matched_species, trait_data$scientific), ,
                           drop = FALSE]
  reference_tree <- trees[[1]]
  row.names(trait_data) <- trait_data$scientific

  model_columns <- unique(c(continuous_traits, binary_traits,
                             unlist(categorical_groups, use.names = FALSE)))
  model_columns <- intersect(model_columns, names(trait_data))
  if (length(model_columns) == 0) {
    stop("No requested traits are present for ", taxon, ".")
  }
  observed <- trait_data[, model_columns, drop = FALSE]
  observed[] <- lapply(observed, function(x) suppressWarnings(as.numeric(x)))

  fit_phylo <- function(columns, phylo_distance) {
    complete_columns <- columns[
      vapply(observed[, columns, drop = FALSE],
             function(x) sum(is.finite(x)) >= 2,
             logical(1))
    ]
    if (length(complete_columns) == 0) {
      return(NULL)
    }
    predicted <- variance <- matrix(
      NA_real_,
      nrow = nrow(observed),
      ncol = length(complete_columns),
      dimnames = list(row.names(observed), complete_columns)
    )
    for (column in complete_columns) {
      values <- observed[[column]]
      tree_species <- intersect(row.names(observed), row.names(phylo_distance))
      known <- which(is.finite(values) &
                       row.names(observed) %in% tree_species)
      for (i in seq_len(nrow(observed))) {
        if (!row.names(observed)[i] %in% tree_species) {
          next
        }
        if (is.finite(values[i])) {
          predicted[i, column] <- values[i]
          variance[i, column] <- 0
          next
        }
        distances <- phylo_distance[row.names(observed)[i],
                                    row.names(observed)[known]]
        scale <- median(distances[is.finite(distances) & distances > 0])
        if (!is.finite(scale) || scale <= 0) {
          scale <- 1
        }
        weights <- exp(-distances / scale)
        weights <- weights / sum(weights)
        predicted[i, column] <- sum(weights * values[known])
        variance[i, column] <- sum(
          weights * (values[known] - predicted[i, column])^2
        )
      }
    }
    list(columns = complete_columns, mean = predicted, variance = variance)
  }

  set.seed(seed)
  imputations <- lapply(seq_len(n_imputations), function(imputation) {
    tree_index <- ((imputation - 1) %% length(trees)) + 1
    phylo_distance <- ape::cophenetic.phylo(trees[[tree_index]])
    continuous_fit <- fit_phylo(continuous_traits, phylo_distance)
    binary_fit <- fit_phylo(binary_traits, phylo_distance)
    categorical_fits <- lapply(
      categorical_groups,
      fit_phylo,
      phylo_distance = phylo_distance
    )
    completed <- as.data.frame(trait_data, stringsAsFactors = FALSE)
    provenance <- data.frame(
      scientific = row.names(observed),
      taxon = taxon,
      imputation = imputation,
      stringsAsFactors = FALSE
    )
    for (column in model_columns) {
      provenance[[paste0(column, "_imputed")]] <- FALSE
    }

    apply_fit <- function(fit, columns, categorical = FALSE) {
      if (is.null(fit)) {
        return()
      }
      for (column in intersect(columns, fit$columns)) {
        missing <- (is.na(observed[[column]]) |
                      !is.finite(as.numeric(observed[[column]]))) &
          is.finite(fit$mean[, column])
        if (!any(missing)) {
          next
        }
        means <- fit$mean[, column]
        variances <- pmax(fit$variance[, column], 0)
        draws <- rnorm(sum(missing), means[missing],
                       sqrt(variances[missing]))
        if (categorical) {
          draws <- pmin(1, pmax(0, draws))
        }
        completed[[column]] <<- replace(completed[[column]], missing, draws)
        provenance[[paste0(column, "_imputed")]] <<- replace(
          provenance[[paste0(column, "_imputed")]],
          missing,
          TRUE
        )
      }
    }

    apply_fit(continuous_fit, continuous_traits)
    apply_fit(binary_fit, binary_traits, categorical = TRUE)

    for (group_name in names(categorical_groups)) {
      group <- intersect(categorical_groups[[group_name]], model_columns)
      fit <- categorical_fits[[group_name]]
      if (is.null(fit) || length(group) == 0) {
        next
      }
      probabilities <- vapply(group, function(column) {
        pmin(1, pmax(0, fit$mean[, column]))
      }, numeric(nrow(observed)))
      colnames(probabilities) <- group
      for (i in seq_len(nrow(observed))) {
        if (all(is.finite(unlist(observed[i, group])))) {
          next
        }
        probabilities[i, ] <- probabilities[i, ] /
          sum(probabilities[i, ])
        if (!all(is.finite(probabilities[i, ])) ||
            sum(probabilities[i, ]) <= 0) {
          probabilities[i, ] <- rep(1 / length(group), length(group))
        }
        selected <- sample(group, size = 1, prob = probabilities[i, ])
        completed[i, group] <- 0
        completed[i, selected] <- 1
        provenance[i, paste0(group, "_imputed")] <- TRUE
      }
    }

    completed$imputation <- imputation
    completed$tree_index <- tree_index
    completed$trait_provenance <- apply(
      provenance[, grep("_imputed$", names(provenance)), drop = FALSE],
      1,
      function(x) paste(names(x)[x], collapse = ";")
    )
    list(traits = completed, provenance = provenance)
  })

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    imputations,
    file.path(output_dir, paste0(output_prefix, "_multiple_imputations.rds"))
  )
  write.csv(
    do.call(rbind, lapply(imputations, `[[`, "provenance")),
    file.path(output_dir, paste0(output_prefix, "_imputation_provenance.csv")),
    row.names = FALSE
  )
  write.csv(
    data.frame(
      taxon = taxon,
      tree_species_n = length(reference_tree$tip.label),
      trait_species_n = nrow(trait_data),
      n_imputations = n_imputations,
      n_trees = length(trees),
      tree_path = if (is.null(attr(tree, "source_path"))) {
        NA_character_
      } else {
        attr(tree, "source_path")
      }
    ),
    file.path(output_dir, paste0(output_prefix, "_imputation_summary.csv")),
    row.names = FALSE
  )
  imputations
}

average_imputed_trait_values <- function(imputations, output_dir,
                                         output_prefix) {
  if (is.null(imputations) || length(imputations) == 0) {
    stop("At least one imputation is required to average trait values.")
  }
  trait_tables <- lapply(imputations, `[[`, "traits")
  metadata_columns <- c(
    "scientific", "record_source", "record_source.x", "record_source.y",
    "value_source", "value_source.x", "value_source.y", "imputation",
    "tree_index", "trait_provenance"
  )
  trait_columns <- setdiff(names(trait_tables[[1]]), metadata_columns)
  species <- sort(unique(unlist(lapply(
    trait_tables, function(x) as.character(x$scientific)
  ))))
  averaged <- data.frame(
    scientific = species,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  modal_value <- function(x) {
    x <- as.character(x)
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) == 0) {
      return(NA_character_)
    }
    names(sort(table(x), decreasing = TRUE))[1]
  }
  for (column in trait_columns) {
    values <- lapply(trait_tables, function(x) {
      if (!column %in% names(x)) {
        return(rep(NA, length(species)))
      }
      x[[column]][match(species, as.character(x$scientific))]
    })
    if (all(vapply(values, is.numeric, logical(1)))) {
      averaged[[column]] <- rowMeans(
        do.call(cbind, values),
        na.rm = TRUE
      )
      averaged[[column]][
        rowSums(!is.na(do.call(cbind, values))) == 0
      ] <- NA_real_
    } else {
      averaged[[column]] <- vapply(
        seq_along(species),
        function(i) modal_value(vapply(
          values, function(x) as.character(x[i]), character(1)
        )),
        character(1)
      )
    }
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(
    averaged,
    file.path(output_dir, paste0(output_prefix, "_averaged_species_traits.csv")),
    row.names = FALSE
  )
  averaged
}

run_herp_trait_suite <- function(
    taxon,
    island_species,
    trait_data,
    trait_columns,
    trait_types,
    output_dir,
    output_prefix,
    min_species = 3,
    trait_weights = NULL
) {
  if (!all(c("scientific", "FID") %in% names(island_species))) {
    stop("island_species must contain scientific and FID columns.")
  }
  if (!all(trait_columns %in% names(trait_data))) {
    stop("Missing trait columns for ", taxon, ": ",
         paste(setdiff(trait_columns, names(trait_data)), collapse = ", "))
  }
  if (length(trait_columns) != length(trait_types)) {
    stop("trait_columns and trait_types must have equal lengths.")
  }
  use_user_weights <- !is.null(trait_weights)
  if (is.null(trait_weights)) {
    trait_weights <- rep(1, length(trait_columns))
  }
  if (length(trait_weights) != length(trait_columns) ||
      any(!is.finite(trait_weights)) ||
      any(trait_weights <= 0)) {
    stop("trait_weights must contain one positive finite value per trait.")
  }

  island_species <- unique(island_species[, c("FID", "scientific")])
  matched <- merge(island_species, trait_data, by = "scientific", all.x = FALSE)
  unmatched <- setdiff(island_species$scientific, trait_data$scientific)
  write.csv(
    data.frame(scientific = unmatched),
    file.path(output_dir, paste0(output_prefix, "_unmatched_species.csv")),
    row.names = FALSE
  )

  species_traits <- unique(matched[, c("scientific", trait_columns)])
  complete <- complete.cases(species_traits[, trait_columns, drop = FALSE])
  coverage <- data.frame(
    taxon = taxon,
    trait = trait_columns,
    trait_type = trait_types,
    n_island_species = length(unique(island_species$scientific)),
    n_matched = length(unique(matched$scientific)),
    n_complete = sum(complete),
    coverage_complete = sum(complete) / length(unique(island_species$scientific)),
    stringsAsFactors = FALSE
  )
  write.csv(
    coverage,
    file.path(output_dir, paste0(output_prefix, "_coverage.csv")),
    row.names = FALSE
  )

  species_traits <- species_traits[complete, , drop = FALSE]
  if (nrow(species_traits) < 3) {
    warning("Fewer than three complete species are available for ",
            output_prefix, "; suite skipped.")
    return(NULL)
  }

  for (i in seq_along(trait_columns)) {
    if (trait_types[i] == "N") {
      species_traits[[trait_columns[i]]] <- as.factor(species_traits[[trait_columns[i]]])
    } else {
      species_traits[[trait_columns[i]]] <- as.numeric(species_traits[[trait_columns[i]]])
    }
  }
  variable_traits <- vapply(
    species_traits[, trait_columns, drop = FALSE],
    function(x) {
      x <- x[!is.na(x)]
      length(unique(x)) > 1
    },
    logical(1)
  )
  if (any(!variable_traits)) {
    dropped_traits <- trait_columns[!variable_traits]
    warning(
      "Constant complete-case trait(s) omitted from ",
      output_prefix, ": ", paste(dropped_traits, collapse = ", ")
    )
    trait_columns <- trait_columns[variable_traits]
    trait_types <- trait_types[variable_traits]
    trait_weights <- trait_weights[variable_traits]
    species_traits <- species_traits[, c("scientific", trait_columns),
                                     drop = FALSE]
  }
  if (length(trait_columns) == 0) {
    warning("No variable complete-case traits are available for ",
            output_prefix, "; suite skipped.")
    return(NULL)
  }
  row.names(species_traits) <- species_traits$scientific
  species_traits$scientific <- NULL

  trait_metadata <- data.frame(
    trait_name = trait_columns,
    trait_type = trait_types,
    trait_weight = trait_weights,
    fuzzy_name = NA_character_,
    stringsAsFactors = FALSE
  )
  trait_metadata$fuzzy_name[trait_metadata$trait_type == "F"] <- "functional_state"
  trait_metadata <- trait_metadata[match(names(species_traits), trait_metadata$trait_name), ]
  write.csv(
    trait_metadata,
    file.path(output_dir, paste0(output_prefix, "_trait_weights.csv")),
    row.names = FALSE
  )

  presence <- table(island_species$FID, island_species$scientific)
  presence <- presence[, intersect(colnames(presence), row.names(species_traits)), drop = FALSE]
  presence <- matrix(
    as.numeric(presence),
    nrow = nrow(presence),
    dimnames = dimnames(presence)
  )
  presence <- presence[, row.names(species_traits), drop = FALSE]
  presence <- presence[rowSums(presence) > 0, , drop = FALSE]
  row.names(presence) <- paste0("traits_", row.names(presence))
  complete_richness <- data.frame(
    FID = as.integer(sub("^traits_", "", row.names(presence))),
    complete_species_n = rowSums(presence)
  )
  write.csv(
    complete_richness,
    file.path(output_dir, paste0(output_prefix, "_island_complete_richness.csv")),
    row.names = FALSE
  )
  if (nrow(presence) < 2) {
    warning("Fewer than two islands contain complete ", output_prefix,
            " species; suite skipped.")
    return(NULL)
  }

  distance_trait_metadata <- trait_metadata
  distance_trait_metadata$trait_type[
    distance_trait_metadata$trait_type == "F"
  ] <- "Q"
  if (length(trait_columns) == 1 && trait_types[1] == "Q") {
    trait_values <- as.numeric(species_traits[[trait_columns]])
    trait_values <- as.numeric(scale(trait_values))
    coordinates <- matrix(
      trait_values,
      ncol = 1,
      dimnames = list(row.names(species_traits), "PC1")
    )
    distance <- stats::as.dist(abs(outer(trait_values, trait_values, "-")))
    dimnames(distance) <- list(row.names(species_traits),
                               row.names(species_traits))
    quality <- list(
      details_fspaces = list(sp_pc_coord = coordinates)
    )
  } else {
    distance <- mFD::funct.dist(
      sp_tr = species_traits,
      tr_cat = distance_trait_metadata,
      metric = if (all(trait_types == "Q")) "euclidean" else "gower",
      scale_euclid = "scale_center",
      ordinal_var = "classic",
      weight_type = if (use_user_weights) "user" else "equal",
      stop_if_NA = TRUE
    )
    quality <- quality.fspaces(
      sp_dist = distance,
      fdendro = "average",
      maxdim_pcoa = min(10, nrow(species_traits) - 1),
      deviation_weighting = c("absolute", "squared"),
      fdist_scaling = c(TRUE, FALSE)
    )
    coordinates <- quality$details_fspaces$sp_pc_coord
  }
  maximum_island_richness <- max(rowSums(presence))
  if (maximum_island_richness < min_species) {
    warning(
      "No island contains at least ", min_species,
      " complete species for ",
      output_prefix, " (maximum = ", maximum_island_richness,
      "); suite skipped."
    )
    return(NULL)
  }
  if (min_species == 2) {
    presence <- presence[rowSums(presence) >= min_species, , drop = FALSE]
    indices <- do.call(rbind, lapply(seq_len(nrow(presence)), function(i) {
      species <- colnames(presence)[presence[i, ] > 0]
      axis_values <- coordinates[species, "PC1"]
      pairwise_distances <- abs(outer(axis_values, axis_values, "-"))
      diag(pairwise_distances) <- Inf
      data.frame(
        FID = as.integer(sub("^traits_", "", row.names(presence)[i])),
        sp_richn = length(species),
        fric = diff(range(axis_values)),
        fdis = mean(abs(axis_values - mean(axis_values))),
        fnnd = mean(apply(pairwise_distances, 1, min))
      )
    }))
    row.names(indices) <- paste0("traits_", indices$FID)
  } else {
    n_axes <- min(3, ncol(coordinates), maximum_island_richness - 1)
    if (n_axes < 2) {
      warning(
        "No island contains enough complete species for ",
        n_axes, "-axis FRic in ", output_prefix,
        " (maximum = ", maximum_island_richness, "); suite skipped."
      )
      return(NULL)
    }
    presence <- presence[rowSums(presence) > n_axes, , drop = FALSE]
    axes <- paste0("PC", seq_len(n_axes))
    fd <- alpha.fd.multidim(
      sp_faxes_coord = coordinates[, axes, drop = FALSE],
      asb_sp_w       = presence
    )
    indices <- fd$functional_diversity_indices
  }
  indices$FID <- as.integer(sub("^traits_", "", row.names(indices)))
  indices <- merge(indices, ausisldatcorr, by = "FID", all.x = TRUE)
  indices$larea <- log10(indices$area_2 / 1e6)
  indices$ldistance <- log10(indices$distance / 1000)

  write.csv(
    species_traits,
    file.path(output_dir, paste0(output_prefix, "_species_traits.csv"))
  )
  write.csv(
    as.data.frame(presence),
    file.path(output_dir, paste0(output_prefix, "_island_presence.csv"))
  )
  write.csv(
    indices,
    file.path(output_dir, paste0(output_prefix, "_trait_indices.csv")),
    row.names = FALSE
  )

  model_keep <- is.finite(indices$fric) &
    indices$fric > 0 &
    is.finite(indices$larea) &
    is.finite(indices$ldistance)
  model_data <- indices[model_keep, , drop = FALSE]
  model_exclusions <- indices[!model_keep, c("FID", "fric", "area_2",
                                               "distance"), drop = FALSE]
  if (nrow(model_exclusions) > 0) {
    model_exclusions$reason <- "FRic, area, or distance was non-finite; FRic must be > 0"
    write.csv(
      model_exclusions,
      file.path(output_dir, paste0(output_prefix, "_model_exclusions.csv")),
      row.names = FALSE
    )
  }
  if (nrow(model_data) >= 3) {
    fric_fit <- lm(log10(fric) ~ larea + ldistance, data = model_data)
    coefficient_names <- names(coef(fric_fit))
    p_values <- rep(NA_real_, length(coefficient_names))
    p_table <- summary(fric_fit)$coefficients
    p_values[match(rownames(p_table), coefficient_names)] <- p_table[, 4]
    write.csv(
      data.frame(
        taxon = rep(taxon, length(coef(fric_fit))),
        suite = rep(output_prefix, length(coef(fric_fit))),
        metric = rep("functional richness", length(coef(fric_fit))),
        term = coefficient_names,
        estimate = coef(fric_fit),
        p_value = p_values,
        n_index = rep(nrow(indices), length(coef(fric_fit))),
        n_model = rep(nrow(model_data), length(coef(fric_fit))),
        n_excluded = rep(nrow(model_exclusions), length(coef(fric_fit)))
      ),
      file.path(output_dir, paste0(output_prefix, "_models.csv")),
      row.names = FALSE
    )
  }

  list(
    species_traits = species_traits,
    presence = presence,
    distance = distance,
    quality = quality,
    indices = indices,
    coverage = coverage
  )
}

functional_richness_from_coords <- function(species, sp_coords, axes) {
  species <- intersect(species, row.names(sp_coords))
  if (length(species) <= length(axes)) {
    return(NA_real_)
  }
  coords <- sp_coords[species, axes, drop = FALSE]
  if (length(axes) == 1) {
    return(diff(range(coords[, 1])))
  }
  if (qr(as.matrix(coords))$rank < length(axes)) {
    return(NA_real_)
  }
  hull <- geometry::convhulln(as.matrix(coords), options = "FA")
  as.numeric(hull$vol)
}

richness_constrained_fd_null <- function(
    sp_coords,
    presence,
    observed_indices,
    taxon,
    output_dir,
    output_prefix,
    n_iter = 999,
    seed = 20261215,
    axes = NULL
) {
  if (is.null(axes)) {
    axes <- paste0("PC", seq_len(min(3, ncol(sp_coords))))
  }
  axes <- intersect(axes, colnames(sp_coords))
  if (length(axes) < 1) {
    stop("At least one trait axis is required for the FRic null model.")
  }
  pool <- intersect(colnames(presence), row.names(sp_coords))
  if (length(pool) <= length(axes)) {
    stop("The regional trait pool is too small for the FRic null model.")
  }

  row.names(presence) <- sub("^traits_", "", row.names(presence))
  observed_indices <- observed_indices[observed_indices$FID %in%
                                         row.names(presence), , drop = FALSE]
  if (nrow(observed_indices) == 0) {
    stop("No observed trait indices match the presence matrix for ", taxon, ".")
  }

  set.seed(seed)
  null_results <- lapply(seq_len(nrow(observed_indices)), function(i) {
    fid <- as.character(observed_indices$FID[i])
    species <- pool[presence[fid, pool] > 0]
    richness <- length(species)
    if (richness <= length(axes)) {
      return(data.frame(
        FID = observed_indices$FID[i],
        sp_richn = richness,
        fric_observed_hull = NA_real_,
        fric_null_mean = NA_real_,
        fric_null_sd = NA_real_,
        fric_null_lower = NA_real_,
        fric_null_upper = NA_real_,
        fric_ses = NA_real_,
        p_lower = NA_real_,
        p_upper = NA_real_,
        n_null = 0
      ))
    }

    observed_fric <- functional_richness_from_coords(species, sp_coords, axes)
    null_fric <- replicate(
      n_iter,
      functional_richness_from_coords(
        sample(pool, size = richness, replace = FALSE),
        sp_coords,
        axes
      )
    )
    null_fric <- null_fric[is.finite(null_fric)]
    if (length(null_fric) == 0) {
      stop("All null FRic draws failed for ", taxon, " island FID ", fid, ".")
    }

    data.frame(
      FID = observed_indices$FID[i],
      sp_richn = richness,
      fric_observed_hull = observed_fric,
      fric_null_mean = mean(null_fric),
      fric_null_sd = sd(null_fric),
      fric_null_lower = unname(quantile(null_fric, 0.025)),
      fric_null_upper = unname(quantile(null_fric, 0.975)),
      fric_ses = (observed_fric - mean(null_fric)) / sd(null_fric),
      p_lower = mean(null_fric <= observed_fric),
      p_upper = mean(null_fric >= observed_fric),
      n_null = length(null_fric)
    )
  })
  null_results <- do.call(rbind, null_results)
  null_results$taxon <- taxon
  null_results$pool_species_n <- length(pool)
  null_results <- merge(
    null_results,
    observed_indices[, c("FID", "fric")],
    by = "FID",
    all.x = TRUE,
    suffixes = c("", "_mFD")
  )
  null_results$larea <- log10(
    ausisldatcorr$area_2[match(null_results$FID, ausisldatcorr$FID)] / 1e6
  )
  null_results$ldistance <- log10(
    ausisldatcorr$distance[match(null_results$FID, ausisldatcorr$FID)] / 1000
  )
  null_results$fric_excess <- null_results$fric_observed_hull -
    null_results$fric_null_mean

  write.csv(
    null_results,
    file.path(output_dir, paste0(output_prefix, "_richness_constrained_null.csv")),
    row.names = FALSE
  )

  model_data <- null_results[is.finite(null_results$fric_ses), ]
  if (nrow(model_data) >= 3) {
    model <- lm(fric_ses ~ larea + ldistance, data = model_data)
    coefficient_table <- coef(summary(model))
    write.csv(
      data.frame(
        taxon = taxon,
        term = row.names(coefficient_table),
        estimate = coefficient_table[, 1],
        p_value = coefficient_table[, 4],
        n = nrow(model_data)
      ),
      file.path(output_dir, paste0(output_prefix, "_richness_constrained_model.csv")),
      row.names = FALSE
    )
  }
  null_results
}

survey_completeness_sensitivity <- function(
    island_frame,
    occurrence_species,
    richness_column,
    taxon,
    confirmed_zero_fids,
    output_dir
) {
  counts <- as.data.frame(table(unique(occurrence_species)$FID))
  names(counts) <- c("FID", "recorded_richness")
  counts$FID <- as.character(counts$FID)
  island_data <- island_frame[, c("FID", "area_2", "distance")]
  island_data$FID <- as.character(island_data$FID)
  island_data <- merge(island_data, counts, by = "FID", all.x = TRUE)
  island_data$recorded_richness <- ifelse(
    is.na(island_data$recorded_richness),
    0,
    island_data$recorded_richness
  )
  island_data$richness_column <- richness_column
  island_data$taxon <- taxon
  island_data$status <- ifelse(
    island_data$recorded_richness > 0,
    "recorded_presence",
    ifelse(
      island_data$FID %in% as.character(confirmed_zero_fids),
      "confirmed_zero",
      "unknown_no_records"
    )
  )
  island_data$richness_all_zero <- island_data$recorded_richness
  island_data$richness_confirmed_only <- ifelse(
    island_data$status == "unknown_no_records",
    NA,
    island_data$recorded_richness
  )

  write.csv(
    island_data,
    file.path(output_dir, paste0("AUS_", taxon, "_survey_sensitivity.csv")),
    row.names = FALSE
  )

  scenarios <- list(
    recorded_presence = island_data$status == "recorded_presence",
    confirmed_zero_included = island_data$status != "unknown_no_records",
    all_no_records_as_zero = rep(TRUE, nrow(island_data))
  )
  model_data <- do.call(
    rbind,
    lapply(names(scenarios), function(scenario) {
      keep <- scenarios[[scenario]]
      dat <- island_data[keep, , drop = FALSE]
      model_data <- dat[
        is.finite(dat$recorded_richness) &
          is.finite(dat$area_2) &
          is.finite(dat$distance) &
          dat$area_2 > 0 &
          dat$distance > 0,
        ,
        drop = FALSE
      ]
      if (nrow(model_data) < 3) {
        return(NULL)
      }
      fit <- lm(
        log10(recorded_richness + 1) ~
          log10(area_2 / 1e6) + log10(distance / 1000),
        data = model_data
      )
      coefficient_table <- coef(summary(fit))
      data.frame(
        taxon = taxon,
        scenario = scenario,
        term = row.names(coefficient_table),
        estimate = coefficient_table[, 1],
        p_value = coefficient_table[, 4],
        n = nrow(model_data),
        excluded_nonfinite = nrow(dat) - nrow(model_data)
      )
    })
  )
  if (!is.null(model_data)) {
    write.csv(
      model_data,
      file.path(output_dir, paste0("AUS_", taxon, "_survey_models.csv")),
      row.names = FALSE
    )
  }
  island_data
}


############################
## all Australian islands
############################

## important all island data
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/data")
ausisldat <- read.csv("ausIslDist2mainlAlbers.csv", header=TRUE)
head(ausisldat)
dim(ausisldat)

## histograms
hist(log10(ausisldat$area), xlab="log10(island area)", ylab="frequency", main="") # area in metres squared
hist(log10(ausisldat$distance), xlab="log10(distance to mainland)", ylab="frequency", main="") # distance in metres

## plot spatial data
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/gis")
# AUS islands
ausisles <- vect("ausislands.shp")
ausisles
plot(ausisles, col="red", border=NULL, lwd=0.5)

## mainlands
mainl <- vect("mainlandsLL.shp")
mainl
plot(mainl, col="tan", alpha=0.5, border=NULL, lwd=0.5, add=TRUE)

## import corrected island data (removing Tasmania, its islands, islands in Torres Strait closer to PNG,
## some islands off Timor, and a few south of Kangaroo Island) — remove 'stepping stone' effect where possible
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
ausisldatcorr <- read.csv("d2ausislandscorr.csv", header=TRUE)
head(ausisldatcorr)
dim(ausisldatcorr)
range(ausisldatcorr$area_2/1e6)
range(ausisldatcorr$distance/1000)
sort(ausisldatcorr$distance/1000) # area)


## histograms
hist(log10(ausisldatcorr$area_2/1e6), xlab="log10 island area (km2)", ylab="frequency", main="") # area in metres squared
range(ausisldatcorr$area_2/1e6)
sort(ausisldatcorr$area_2/1e6, decreasing=TRUE)[1:10] # area in km2
hist(log10(ausisldatcorr$distance/1000), xlab="log10 distance to mainland (km))", ylab="frequency", main="") # distance in metres
sort(ausisldatcorr$distance/1000, decreasing=TRUE)[1:10] # area in km2

## AUS islands corrected as above
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/gis")
ausislescorr <- vect("ausislandsAlbersGeom_corrected.shp")
ausislescorr
plot(ausislescorr, col="red", border=NULL, lwd=0.5)

## mainlands
mainl <- vect("mainlandsLL.shp")
mainl
crsAlbersGeom <- "epsg:9473"
mainAlbersGeom <- terra::project(mainl, crsAlbersGeom)
plot(mainAlbersGeom, col="tan", alpha=0.5, border=NULL, lwd=0.5, add=TRUE)

## set bounding box for Aus islands
ausislescorrLL <- terra::project(ausislescorr, "epsg:4326")
ausisles.ext <- ext(ausislescorrLL)
minlon <- ausisles.ext[1]
maxlon <- ausisles.ext[2]
minlat <- ausisles.ext[3]
maxlat <- ausisles.ext[4]

# split in half for smaller packet downloads
minlon1 <- minlon
maxlon1 <- mean(c(ausisles.ext[1],ausisles.ext[2]))
minlon2 <- maxlon1
maxlon2 <- mean(c(minlon2,maxlon))
minlon3 <- maxlon2
maxlon3 <- maxlon

minlat1 <- minlat
maxlat1 <- -30
minlat2 <- -30
maxlat2 <- maxlat

sf_ausbbox <- c(minlon,minlat,maxlon,maxlat)
crs(ausisles)

sf_ausbbox <- st_bbox(sf_ausbbox, crs = 4326)
print(sf_ausbbox)

sf_ausbbox_polygon <- st_as_sfc(sf_ausbbox)

sf_ausbbox_df <- st_sf(geometry = sf_ausbbox_polygon)
print(sf_ausbbox_df)

sf_ausbbox1 <- c(minlon1,minlat,maxlon1,maxlat)
attr(sf_ausbbox1, "names")[3] <- "xmax"
sf_ausbbox1 <- st_bbox(sf_ausbbox1, crs = 4326)
print(sf_ausbbox1)
sf_ausbbox_polygon1 <- st_as_sfc(sf_ausbbox1)
sf_ausbbox_df1 <- st_sf(geometry = sf_ausbbox_polygon1)
print(sf_ausbbox_df1)

sf_ausbbox2 <- c(minlon2,minlat,maxlon2,maxlat)
attr(sf_ausbbox2, "names")[1] <- "xmin"
attr(sf_ausbbox2, "names")[3] <- "xmax"
sf_ausbbox2 <- st_bbox(sf_ausbbox2, crs = 4326)
print(sf_ausbbox2)
sf_ausbbox_polygon2 <- st_as_sfc(sf_ausbbox2)
sf_ausbbox_df2 <- st_sf(geometry = sf_ausbbox_polygon2)
print(sf_ausbbox_df2)

sf_ausbbox3 <- c(minlon3,minlat1,maxlon3,maxlat1)
attr(sf_ausbbox3, "names")[1] <- "xmin"
attr(sf_ausbbox3, "names")[4] <- "ymax"
sf_ausbbox3 <- st_bbox(sf_ausbbox3, crs = 4326)
print(sf_ausbbox3)
sf_ausbbox_polygon3 <- st_as_sfc(sf_ausbbox3)
sf_ausbbox_df3 <- st_sf(geometry = sf_ausbbox_polygon3)
print(sf_ausbbox_df3)

sf_ausbbox4 <- c(minlon3,minlat2,maxlon3,maxlat2)
attr(sf_ausbbox4, "names")[1] <- "xmin"
attr(sf_ausbbox4, "names")[2] <- "ymin"
sf_ausbbox4 <- st_bbox(sf_ausbbox4, crs = 4326)
print(sf_ausbbox4)
sf_ausbbox_polygon4 <- st_as_sfc(sf_ausbbox4)
sf_ausbbox_df4 <- st_sf(geometry = sf_ausbbox_polygon4)
print(sf_ausbbox_df4)


# get ALA data
# set configuration
galah_config(email = "cjabradshaw@gmail.com")
galah_config(caching = TRUE)
show_all(reasons)
galah_config(download_reason_id = 4)
galah_config(verbose = TRUE)

# mammals
ausmamala.dat1 <- galah_call(method = "data",
                         type = "occurrences") |>
  identify("Mammalia") |>
  geolocate(sf_ausbbox_polygon, type = "bbox") |>
  atlas_occurrences()
head(ausmamala.dat)

# save to RDS
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausmamala.dat1, file = "ausmamala1.rds")

# **********************************************
# skip step above for data downloaded 09.07.2025
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
ausmamala.dat1 <- readRDS("ausmamala1.rds")
# **********************************************

# birds
ausavala1.dat <- galah_call(method = "data",
                        type = "occurrences") |>
  identify("Aves") |>
  geolocate(sf_ausbbox_polygon1, type = "bbox") |>
  atlas_occurrences()
head(ausavala1.dat)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausavala1.dat, file = "ausavala1.rds")

ausavala2.dat <- galah_call(method = "data",
                            type = "occurrences") |>
  identify("Aves") |>
  geolocate(sf_ausbbox_polygon2, type = "bbox") |>
  atlas_occurrences()
head(ausavala2.dat)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausavala2.dat, file = "ausavala2.rds")

ausavala3.dat <- galah_call(method = "data",
                            type = "occurrences") |>
  identify("Aves") |>
  geolocate(sf_ausbbox_polygon3, type = "bbox") |>
  atlas_occurrences()

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausavala3.dat, file = "ausavala3.rds")

ausavala4.dat <- galah_call(method = "data",
                            type = "occurrences") |>
  identify("Aves") |>
  geolocate(sf_ausbbox_polygon4, type = "bbox") |>
  atlas_occurrences()

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausavala4.dat, file = "ausavala4.rds")

# **********************************************
# skip step above for data downloaded 09.07.2025
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
ausavala1.dat <- readRDS("ausavala1.rds")
ausavala2.dat <- readRDS("ausavala2.rds")
ausavala3.dat <- readRDS("ausavala3.rds")
ausavala4.dat <- readRDS("ausavala4.rds")
# **********************************************

# combine Aves datasets
ausavala.dat <- rbind(ausavala1.dat, ausavala2.dat, ausavala3.dat, ausavala4.dat)
dim(ausavala.dat)
rm(ausavala1.dat, ausavala2.dat, ausavala3.dat, ausavala4.dat)

## reptiles
ausreptala.dat <- galah_call(method = "data",
                          type = "occurrences") |>
  identify("Reptilia") |>
  geolocate(sf_ausbbox_polygon, type = "bbox") |>
  atlas_occurrences()
head(ausreptala.dat)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausreptala.dat, file = "ausreptala.rds")

# **********************************************
# skip step above for data downloaded 09.07.2025
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
ausreptala.dat <- readRDS("ausreptala.rds")
# **********************************************


## amphibians
ausamphala.dat <- galah_call(method = "data",
                             type = "occurrences") |>
  identify("Amphibia") |>
  geolocate(sf_ausbbox_polygon, type = "bbox") |>
  atlas_occurrences()
head(ausamphala.dat)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausamphala.dat, file = "ausamphala.rds")

# **********************************************
# skip step above for data downloaded 09.07.2025
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
ausamphala.dat <- readRDS("ausamphala.rds")
# **********************************************


## remove entries for most of mainland Australia (5 overlapping polygons)
rem.poly1.minlat <- -31.2
rem.poly1.maxlat <- -22.2
rem.poly1.minlon <- 116.7
rem.poly1.maxlon <- 148.6

rem.poly2.minlat <- -35.2
rem.poly2.maxlat <- -23.1
rem.poly2.minlon <- 138.8
rem.poly2.maxlon <- 150.3

rem.poly3.minlat <- -31.3
rem.poly3.maxlat <- -16.0
rem.poly3.minlon <- 125.2
rem.poly3.maxlon <- 136.7

rem.poly4.minlat <- -33.4
rem.poly4.maxlat <- -21.6
rem.poly4.minlon <- 116.0
rem.poly4.maxlon <- 123.7

rem.poly5.minlat <- -21.8
rem.poly5.maxlat <- -13.0
rem.poly5.minlon <- 130.6
rem.poly5.maxlon <- 135.2

rem.poly6.minlat <- -23.3
rem.poly6.maxlat <- -14.8
rem.poly6.minlon <- 141.8
rem.poly6.maxlon <- 144.8

rem.poly7.minlat <- -25.8
rem.poly7.maxlat <- -17.9
rem.poly7.minlon <- 122.5
rem.poly7.maxlon <- 145.9

rem.poly8.minlat <- -65.0
rem.poly8.maxlat <- -50.0
rem.poly8.minlon <- 90.0
rem.poly8.maxlon <- 150.0

rem.poly9.minlat <- -37.5
rem.poly9.maxlat <- -33.6
rem.poly9.minlon <- 140.2
rem.poly9.maxlon <- 149.8

# Mammalia
ausmamala.dat2 <- ausmamala.dat1[!(ausmamala.dat1$decimalLatitude >= rem.poly1.minlat & 
                                    ausmamala.dat1$decimalLatitude <= rem.poly1.maxlat &
                                    ausmamala.dat1$decimalLongitude >= rem.poly1.minlon &
                                    ausmamala.dat1$decimalLongitude <= rem.poly1.maxlon),]
ausmamala.dat3 <- ausmamala.dat2[!(ausmamala.dat2$decimalLatitude >= rem.poly2.minlat &
                                     ausmamala.dat2$decimalLatitude <= rem.poly2.maxlat &
                                    ausmamala.dat2$decimalLongitude >= rem.poly2.minlon &
                                    ausmamala.dat2$decimalLongitude <= rem.poly2.maxlon),]
ausmamala.dat4 <- ausmamala.dat3[!(ausmamala.dat3$decimalLatitude >= rem.poly3.minlat &
                                     ausmamala.dat3$decimalLatitude <= rem.poly3.maxlat &
                                     ausmamala.dat3$decimalLongitude >= rem.poly3.minlon &
                                     ausmamala.dat3$decimalLongitude <= rem.poly3.maxlon),]
ausmamala.dat5 <- ausmamala.dat4[!(ausmamala.dat4$decimalLatitude >= rem.poly4.minlat &
                                     ausmamala.dat4$decimalLatitude <= rem.poly4.maxlat &
                                     ausmamala.dat4$decimalLongitude >= rem.poly4.minlon &
                                     ausmamala.dat4$decimalLongitude <= rem.poly4.maxlon),]
ausmamala.dat6 <- ausmamala.dat5[!(ausmamala.dat5$decimalLatitude >= rem.poly5.minlat &
                                    ausmamala.dat5$decimalLatitude <= rem.poly5.maxlat &
                                    ausmamala.dat5$decimalLongitude >= rem.poly5.minlon &
                                    ausmamala.dat5$decimalLongitude <= rem.poly5.maxlon),]
ausmamala.dat7 <- ausmamala.dat6[!(ausmamala.dat6$decimalLatitude >= rem.poly6.minlat &
                                     ausmamala.dat6$decimalLatitude <= rem.poly6.maxlat &
                                     ausmamala.dat6$decimalLongitude >= rem.poly6.minlon &
                                     ausmamala.dat6$decimalLongitude <= rem.poly6.maxlon),]
ausmamala.dat8 <- ausmamala.dat7[!(ausmamala.dat7$decimalLatitude >= rem.poly7.minlat &
                                     ausmamala.dat7$decimalLatitude <= rem.poly7.maxlat &
                                     ausmamala.dat7$decimalLongitude >= rem.poly7.minlon &
                                     ausmamala.dat7$decimalLongitude <= rem.poly7.maxlon),]
ausmamala.dat9 <- ausmamala.dat8[!(ausmamala.dat8$decimalLatitude >= rem.poly8.minlat & 
                                    ausmamala.dat8$decimalLatitude <= rem.poly8.maxlat &
                                    ausmamala.dat8$decimalLongitude >= rem.poly8.minlon &
                                    ausmamala.dat8$decimalLongitude <= rem.poly8.maxlon),]
ausmamala.dat10 <- as.data.frame(ausmamala.dat9[!(ausmamala.dat9$decimalLatitude >= rem.poly9.minlat &
                                      ausmamala.dat9$decimalLatitude <= rem.poly9.maxlat &
                                     ausmamala.dat9$decimalLongitude >= rem.poly9.minlon &
                                     ausmamala.dat9$decimalLongitude <= rem.poly9.maxlon),])
dim(ausmamala.dat1)
dim(ausmamala.dat10)
paste("-",round((dim(ausmamala.dat1)[1] - dim(ausmamala.dat10)[1]) / dim(ausmamala.dat1)[1] * 100, 1), "%", sep="")
head(ausmamala.dat10)

# remove temporary datasets
rm(ausmamala.dat2, ausmamala.dat3, ausmamala.dat4, ausmamala.dat5, 
   ausmamala.dat6, ausmamala.dat7, ausmamala.dat8, ausmamala.dat9)

# Aves
ausavala.dat2 <- ausavala.dat[!(ausavala.dat$decimalLatitude >= rem.poly1.minlat & 
                                    ausavala.dat$decimalLatitude <= rem.poly1.maxlat &
                                    ausavala.dat$decimalLongitude >= rem.poly1.minlon &
                                    ausavala.dat$decimalLongitude <= rem.poly1.maxlon),]
ausavala.dat3 <- ausavala.dat2[!(ausavala.dat2$decimalLatitude >= rem.poly2.minlat &
                                     ausavala.dat2$decimalLatitude <= rem.poly2.maxlat &
                                     ausavala.dat2$decimalLongitude >= rem.poly2.minlon &
                                     ausavala.dat2$decimalLongitude <= rem.poly2.maxlon),]
ausavala.dat4 <- ausavala.dat3[!(ausavala.dat3$decimalLatitude >= rem.poly3.minlat &
                                     ausavala.dat3$decimalLatitude <= rem.poly3.maxlat &
                                     ausavala.dat3$decimalLongitude >= rem.poly3.minlon &
                                     ausavala.dat3$decimalLongitude <= rem.poly3.maxlon),]
ausavala.dat5 <- ausavala.dat4[!(ausavala.dat4$decimalLatitude >= rem.poly4.minlat &
                                    ausavala.dat4$decimalLatitude <= rem.poly4.maxlat &
                                    ausavala.dat4$decimalLongitude >= rem.poly4.minlon &
                                    ausavala.dat4$decimalLongitude <= rem.poly4.maxlon),]
ausavala.dat6 <- ausavala.dat5[!(ausavala.dat5$decimalLatitude >= rem.poly5.minlat &
                                    ausavala.dat5$decimalLatitude <= rem.poly5.maxlat &
                                    ausavala.dat5$decimalLongitude >= rem.poly5.minlon &
                                    ausavala.dat5$decimalLongitude <= rem.poly5.maxlon),]
ausavala.dat7 <- ausavala.dat6[!(ausavala.dat6$decimalLatitude >= rem.poly6.minlat &
                                     ausavala.dat6$decimalLatitude <= rem.poly6.maxlat &
                                     ausavala.dat6$decimalLongitude >= rem.poly6.minlon &
                                     ausavala.dat6$decimalLongitude <= rem.poly6.maxlon),]
ausavala.dat8 <- ausavala.dat7[!(ausavala.dat7$decimalLatitude >= rem.poly7.minlat &
                                     ausavala.dat7$decimalLatitude <= rem.poly7.maxlat &
                                     ausavala.dat7$decimalLongitude >= rem.poly7.minlon &
                                     ausavala.dat7$decimalLongitude <= rem.poly7.maxlon),]
ausavala.dat9 <- ausavala.dat8[!(ausavala.dat8$decimalLatitude >= rem.poly8.minlat &
                                    ausavala.dat8$decimalLatitude <= rem.poly8.maxlat &
                                    ausavala.dat8$decimalLongitude >= rem.poly8.minlon &
                                    ausavala.dat8$decimalLongitude <= rem.poly8.maxlon),]
ausavala.dat10 <- as.data.frame(ausavala.dat9[!(ausavala.dat9$decimalLatitude >= rem.poly9.minlat &
                                      ausavala.dat9$decimalLatitude <= rem.poly9.maxlat &
                                     ausavala.dat9$decimalLongitude >= rem.poly9.minlon &
                                     ausavala.dat9$decimalLongitude <= rem.poly9.maxlon),])
dim(ausavala.dat)
dim(ausavala.dat10)
paste("-",round((dim(ausavala.dat)[1] - dim(ausavala.dat10)[1]) / dim(ausavala.dat)[1] * 100, 1), "%", sep="")
head(ausavala.dat10)

# remove temporary datasets
rm(ausavala.dat2, ausavala.dat3, ausavala.dat4, ausavala.dat5,
   ausavala.dat6, ausavala.dat7, ausavala.dat8, ausavala.dat9)


# reptiles
ausreptala.dat2 <- ausreptala.dat[!(ausreptala.dat$decimalLatitude >= rem.poly1.minlat & 
                                  ausreptala.dat$decimalLatitude <= rem.poly1.maxlat &
                                  ausreptala.dat$decimalLongitude >= rem.poly1.minlon &
                                  ausreptala.dat$decimalLongitude <= rem.poly1.maxlon),]
ausreptala.dat3 <- ausreptala.dat2[!(ausreptala.dat2$decimalLatitude >= rem.poly2.minlat &
                                   ausreptala.dat2$decimalLatitude <= rem.poly2.maxlat &
                                   ausreptala.dat2$decimalLongitude >= rem.poly2.minlon &
                                   ausreptala.dat2$decimalLongitude <= rem.poly2.maxlon),]
ausreptala.dat4 <- ausreptala.dat3[!(ausreptala.dat3$decimalLatitude >= rem.poly3.minlat &
                                   ausreptala.dat3$decimalLatitude <= rem.poly3.maxlat &
                                   ausreptala.dat3$decimalLongitude >= rem.poly3.minlon &
                                   ausreptala.dat3$decimalLongitude <= rem.poly3.maxlon),]
ausreptala.dat5 <- ausreptala.dat4[!(ausreptala.dat4$decimalLatitude >= rem.poly4.minlat &
                                   ausreptala.dat4$decimalLatitude <= rem.poly4.maxlat &
                                   ausreptala.dat4$decimalLongitude >= rem.poly4.minlon &
                                   ausreptala.dat4$decimalLongitude <= rem.poly4.maxlon),]
ausreptala.dat6 <- ausreptala.dat5[!(ausreptala.dat5$decimalLatitude >= rem.poly5.minlat &
                                   ausreptala.dat5$decimalLatitude <= rem.poly5.maxlat &
                                   ausreptala.dat5$decimalLongitude >= rem.poly5.minlon &
                                   ausreptala.dat5$decimalLongitude <= rem.poly5.maxlon),]
ausreptala.dat7 <- ausreptala.dat6[!(ausreptala.dat6$decimalLatitude >= rem.poly6.minlat &
                                   ausreptala.dat6$decimalLatitude <= rem.poly6.maxlat &
                                   ausreptala.dat6$decimalLongitude >= rem.poly6.minlon &
                                   ausreptala.dat6$decimalLongitude <= rem.poly6.maxlon),]
ausreptala.dat8 <- ausreptala.dat7[!(ausreptala.dat7$decimalLatitude >= rem.poly7.minlat &
                                   ausreptala.dat7$decimalLatitude <= rem.poly7.maxlat &
                                   ausreptala.dat7$decimalLongitude >= rem.poly7.minlon &
                                   ausreptala.dat7$decimalLongitude <= rem.poly7.maxlon),]
ausreptala.dat9 <- ausreptala.dat8[!(ausreptala.dat8$decimalLatitude >= rem.poly8.minlat &
                                   ausreptala.dat8$decimalLatitude <= rem.poly8.maxlat &
                                   ausreptala.dat8$decimalLongitude >= rem.poly8.minlon &
                                   ausreptala.dat8$decimalLongitude <= rem.poly8.maxlon),]
ausreptala.dat10 <- as.data.frame(ausreptala.dat9[!(ausreptala.dat9$decimalLatitude >= rem.poly9.minlat &
                                                  ausreptala.dat9$decimalLatitude <= rem.poly9.maxlat &
                                                  ausreptala.dat9$decimalLongitude >= rem.poly9.minlon &
                                                  ausreptala.dat9$decimalLongitude <= rem.poly9.maxlon),])
dim(ausreptala.dat)
dim(ausreptala.dat10)
paste("-",round((dim(ausreptala.dat)[1] - dim(ausreptala.dat10)[1]) / dim(ausreptala.dat)[1] * 100, 1), "%", sep="")
head(ausreptala.dat10)

# remove temporary datasets
rm(ausreptala.dat2, ausreptala.dat3, ausreptala.dat4, ausreptala.dat5,
   ausreptala.dat6, ausreptala.dat7, ausreptala.dat8, ausreptala.dat9)



# amphibians
ausamphala.dat2 <- ausamphala.dat[!(ausamphala.dat$decimalLatitude >= rem.poly1.minlat & 
                                      ausamphala.dat$decimalLatitude <= rem.poly1.maxlat &
                                      ausamphala.dat$decimalLongitude >= rem.poly1.minlon &
                                      ausamphala.dat$decimalLongitude <= rem.poly1.maxlon),]
ausamphala.dat3 <- ausamphala.dat2[!(ausamphala.dat2$decimalLatitude >= rem.poly2.minlat &
                                       ausamphala.dat2$decimalLatitude <= rem.poly2.maxlat &
                                       ausamphala.dat2$decimalLongitude >= rem.poly2.minlon &
                                       ausamphala.dat2$decimalLongitude <= rem.poly2.maxlon),]
ausamphala.dat4 <- ausamphala.dat3[!(ausamphala.dat3$decimalLatitude >= rem.poly3.minlat &
                                       ausamphala.dat3$decimalLatitude <= rem.poly3.maxlat &
                                       ausamphala.dat3$decimalLongitude >= rem.poly3.minlon &
                                       ausamphala.dat3$decimalLongitude <= rem.poly3.maxlon),]
ausamphala.dat5 <- ausamphala.dat4[!(ausamphala.dat4$decimalLatitude >= rem.poly4.minlat &
                                       ausamphala.dat4$decimalLatitude <= rem.poly4.maxlat &
                                       ausamphala.dat4$decimalLongitude >= rem.poly4.minlon &
                                       ausamphala.dat4$decimalLongitude <= rem.poly4.maxlon),]
ausamphala.dat6 <- ausamphala.dat5[!(ausamphala.dat5$decimalLatitude >= rem.poly5.minlat &
                                       ausamphala.dat5$decimalLatitude <= rem.poly5.maxlat &
                                       ausamphala.dat5$decimalLongitude >= rem.poly5.minlon &
                                       ausamphala.dat5$decimalLongitude <= rem.poly5.maxlon),]
ausamphala.dat7 <- ausamphala.dat6[!(ausamphala.dat6$decimalLatitude >= rem.poly6.minlat &
                                       ausamphala.dat6$decimalLatitude <= rem.poly6.maxlat &
                                       ausamphala.dat6$decimalLongitude >= rem.poly6.minlon &
                                       ausamphala.dat6$decimalLongitude <= rem.poly6.maxlon),]
ausamphala.dat8 <- ausamphala.dat7[!(ausamphala.dat7$decimalLatitude >= rem.poly7.minlat &
                                       ausamphala.dat7$decimalLatitude <= rem.poly7.maxlat &
                                       ausamphala.dat7$decimalLongitude >= rem.poly7.minlon &
                                       ausamphala.dat7$decimalLongitude <= rem.poly7.maxlon),]
ausamphala.dat9 <- ausamphala.dat8[!(ausamphala.dat8$decimalLatitude >= rem.poly8.minlat &
                                       ausamphala.dat8$decimalLatitude <= rem.poly8.maxlat &
                                       ausamphala.dat8$decimalLongitude >= rem.poly8.minlon &
                                       ausamphala.dat8$decimalLongitude <= rem.poly8.maxlon),]
ausamphala.dat10 <- as.data.frame(ausamphala.dat9[!(ausamphala.dat9$decimalLatitude >= rem.poly9.minlat &
                                                      ausamphala.dat9$decimalLatitude <= rem.poly9.maxlat &
                                                      ausamphala.dat9$decimalLongitude >= rem.poly9.minlon &
                                                      ausamphala.dat9$decimalLongitude <= rem.poly9.maxlon),])
dim(ausamphala.dat)
dim(ausamphala.dat10)
paste("-",round((dim(ausamphala.dat)[1] - dim(ausamphala.dat10)[1]) / dim(ausamphala.dat)[1] * 100, 1), "%", sep="")
head(ausamphala.dat10)

# remove temporary datasets
rm(ausamphala.dat2, ausamphala.dat3, ausamphala.dat4, ausamphala.dat5,
   ausamphala.dat6, ausamphala.dat7, ausamphala.dat8, ausamphala.dat9)


# convert to terra vector point object
ausmamala.vect <- terra::vect(ausmamala.dat10, geom=c("decimalLongitude", "decimalLatitude"), crs="epsg:4326")
# keep only 'recordID', 'scientificName', 'eventDate' columns
ausmamala.vect2 <- ausmamala.vect[, -c(3,5,6)]
ausmamala.vect2
plot(ausmamala.vect2, col="blue", border=NULL, cex=0.3)
plot(mainl, col="tan", alpha=0.5, border=NULL, lwd=0.5, add=TRUE)

ausavala.vect <- vect(ausavala.dat10, geom=c("decimalLongitude", "decimalLatitude"), crs="epsg:4326")
# keep only 'recordID', 'scientificName', 'eventDate' columns
ausavala.vect2 <- ausavala.vect[, -c(3,5,6)]
ausavala.vect2
plot(ausavala.vect2, col="blue", border=NULL, cex=0.3)
plot(mainl, col="tan", alpha=0.5, border=NULL, lwd=0.5, add=TRUE)

ausreptala.vect <- vect(ausreptala.dat10, geom=c("decimalLongitude", "decimalLatitude"), crs="epsg:4326")
# keep only 'recordID', 'scientificName', 'eventDate' columns
ausreptala.vect2 <- ausreptala.vect[, -c(3,5,6)]
ausreptala.vect2
plot(ausreptala.vect2, col="blue", border=NULL, cex=0.3)
plot(mainl, col="tan", alpha=0.5, border=NULL, lwd=0.5, add=TRUE)

ausamphala.vect <- vect(ausamphala.dat10, geom=c("decimalLongitude", "decimalLatitude"), crs="epsg:4326")
# keep only 'recordID', 'scientificName', 'eventDate' columns
ausamphala.vect2 <- ausamphala.vect[, -c(3,5,6)]
ausamphala.vect2
plot(ausamphala.vect2, col="blue", border=NULL, cex=0.3)
plot(mainl, col="tan", alpha=0.5, border=NULL, lwd=0.5, add=TRUE)

# save vectors to .rds files
# save rasters to RDS
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/rds")
saveRDS(ausmamala.vect2, file = "ausmamalavect2.rds")
saveRDS(ausavala.vect2, file = "ausavalavect2.rds")
saveRDS(ausreptala.vect2, file = "ausreptalavect2.rds")
saveRDS(ausamphala.vect2, file = "ausamphalavect2.rds")
saveRDS(ausislescorr, file = "ausislescorr.rds")

# write to shapefiles for faster processing in QGIS
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/gis")
writeVector(ausmamala.vect2, filename = "ausmamala.shp", overwrite = TRUE)# export to shapefile
writeVector(ausavala.vect2, filename = "ausavala.shp", overwrite = TRUE)# export to shapefile
writeVector(ausreptala.vect2, filename = "ausreptala.shp", overwrite = TRUE)# export to shapefile
writeVector(ausamphala.vect2, filename = "ausamphala.shp", overwrite = TRUE)# export to shapefile

#***************************************
## re-read shapefiles for new session
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/gis")
ausmamala.vect2 <- vect("ausmamala.shp")
ausavala.vect2 <- vect("ausavala.shp")
ausreptala.vect2 <- vect("ausreptala.shp")
ausamphala.vect2 <- vect("ausamphala.shp")
#***************************************


# once processed in QGIS, import intersected shapefiles
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/gis")
ausisles.mamala <- vect("ausislmamala.shp")
ausisles.avala <- vect("ausislavala.shp")
ausisles.reptala <- vect("ausislreptala.shp")
ausisles.amphala <- vect("ausislamphala.shp")


## summarise species richness by island
# Mammalia
ausisles.mamala.df <- as.data.frame(ausisles.mamala)
head(ausisles.mamala.df)
table(ausisles.mamala.df$scientific)

# clean up
ausisles.mamala.df1 <- ausisles.mamala.df # if including non-native mammals
## remove invasives
ausisles.mamala.df1 <- ausisles.mamala.df[!(ausisles.mamala.df$scientific %in% c("Axis axis",
                                                             "ARTIODACTYLA",
                                                             "Axis porcinus",
                                                             "Bos",
                                                             "Bos (Bos) taurus",
                                                             "BOVIDAE",
                                                             "Bubalus bubalis",
                                                             "CAMELIDAE",
                                                             "Camelus",
                                                             "Camelus dromedarius",
                                                             "CANIDAE",
                                                             "Canis",
                                                             "Canis familiaris",
                                                             "Capra",
                                                             "Capra hircus",
                                                             "Cavia porcellus",
                                                             "CERVIDAE",
                                                             "Cervus",
                                                             "Cervus elaphus",
                                                             "Cervus timorensis",
                                                             "Cervus unicolor",
                                                             "Dama",
                                                             "Dama dama",
                                                             "Dama dama dama",
                                                             "Equus",
                                                             "Equus (Asinus) asinus",
                                                             "Equus (Equus) caballus",
                                                             "FELIDAE",
                                                             "Felis",
                                                             "Felis catus",
                                                             "LAGOMORPHA",
                                                             "Lepus",
                                                             "Lepus capensis",
                                                             "Lepus capensis occidentalis",
                                                             "Mus",
                                                             "Mus musculus",
                                                             "Mus musculus domesticus",
                                                             "Mustela",
                                                             "Mustela putorius",
                                                             "Oryctolagus",
                                                             "Oryctolagus cuniculus",
                                                             "Oryctolagus cuniculus cuniculus",
                                                             "Rattus norvegicus",
                                                             "Rattus rattus",
                                                             "Sus",
                                                             "Sus scrofa",
                                                             "Vulpes",
                                                             "Vulpes vulpes")),]

## remove marine mammals
ausisles.mamala.df2 <- ausisles.mamala.df1[!(ausisles.mamala.df1$scientific %in% c("Arctocephalus",
                                                               "Arctocephalus forsteri",
                                                               "Arctocephalus gazella",
                                                               "Arctocephalus pusillus",
                                                               "Arctocephalus pusillus doriferus",
                                                               "Arctocephalus tropicalis",
                                                               "Arctophoca",
                                                               "Arctophoca forsteri",
                                                               "BALAENIDAE",
                                                               "Balaenoptera",
                                                               "Balaenoptera acutorostrata",
                                                               "Balaenoptera bonaerensis",
                                                               "Balaenoptera edeni",
                                                               "Balaenoptera musculus",
                                                               "Balaenoptera musculus brevicauda",
                                                               "Balaenoptera musculus intermedia",
                                                               "Balaenoptera omurai",
                                                               "Balaenoptera physalus",
                                                               "BALAENOPTERIDAE",
                                                               "CETACEA",
                                                               "DELPHINIDAE",
                                                               "Delphinus",
                                                               "Delphinus delphis",
                                                               "Delphinus delphis delphis",
                                                               "Dugong",
                                                               "Dugong dugon",
                                                               "DUGONGIDAE",
                                                               "Eubalaena",
                                                               "Eubalaena australis",
                                                               "Globicephala",
                                                               "Globicephala macrorhynchus",
                                                               "Globicephala melas",
                                                               "Globicephala melas edwardii",
                                                               "Grampus griseus",
                                                               "Hydrurga",
                                                               "Hydrurga leptonyx",
                                                               "Hyperoodon planifrons",
                                                               "Kogia",
                                                               "Kogia breviceps",
                                                               "Kogia sima",
                                                               "Lagenodelphis hosei",
                                                               "Lagenorhynchus",
                                                               "Lobodon carcinophaga",
                                                               "Lagenorhynchus obscurus",
                                                               "Leptonychotes weddelli",
                                                               "Lissodelphis peronii",
                                                               "Megaptera",
                                                               "Megaptera novaeangliae",
                                                               "Mesoplodon bowdoini",
                                                               "Mesoplodon grayi",
                                                               "Mesoplodon hectori",
                                                               "Mesoplodon layardii",
                                                               "Mesoplodon",
                                                               "Mirounga",
                                                               "Mirounga leonina",
                                                               "Mesoplodon densirostris",
                                                               "MYSTICETI",
                                                               "Neophoca",
                                                               "Neophoca cinerea",
                                                               "ODONTOCETI",
                                                               "Orcinus orca",
                                                               "Ommatophoca rossi",
                                                               "Orcinus orca",
                                                               "OTARIIDAE",
                                                               "Phocoena phocoena",
                                                               "Phocoena dioptrica",
                                                               "Phocaena dioptrica",
                                                               "Physeter macrocephalus",
                                                               "Pseudorca crassidens",
                                                               "Physeter",
                                                               "Sousa",
                                                               "Sousa sahulensis",
                                                               "Stenella attenuata",
                                                               "Stenella coeruleoalba",
                                                               "Stenella longirostris",
                                                               "Stenella longirostris roseiventris",
                                                               "Stenella",
                                                               "Steno",
                                                               "Steno bredanensis",
                                                               "Tasmacetus shepherdi",
                                                               "Tursiops",
                                                               "Tursiops aduncus",
                                                               "Tursiops truncatus",
                                                               "Tursiops australis",
                                                               "ZIPHIIDAE",
                                                               "Ziphius cavirostris")),]

# remove higher-taxonomic level redundancies
ausisles.mamala.df3 <- ausisles.mamala.df2[!(ausisles.mamala.df2$scientific %in% c("BURRAMYIDAE",
                                                               "CARNIVORA",
                                                               "CHIROPTERA",
                                                               "DASYURIDAE",
                                                               "DIPROTODONTIA",
                                                               "LEPORIDAE",
                                                               "MACROPODIDAE",
                                                               "MACROPODINAE",
                                                               "MAMMALIA",
                                                               "MARSUPIALIA",
                                                               "MICROCHIROPTERA",
                                                               "MOLOSSIDAE",
                                                               "MONOTREMATA",
                                                               "MURIDAE",
                                                               "PERAMELEMORPHIA",
                                                               "PERAMELINAE",
                                                               "PERAMELIDAE",
                                                               "PETAURIDAE",
                                                               "PETAUROIDEA",
                                                               "PHALANGERIDAE",
                                                               "POTOROIDAE",
                                                               "PROTOTHERIA",
                                                               "PSEUDOCHEIRIDAE",
                                                               "PTEROPODIDAE",
                                                               "PTEROPODINAE",
                                                               "RATTUS GROUP",
                                                               "RHINOLOPHOIDEA",
                                                               "RODENTIA",
                                                               "VESPERTILIONIDAE",
                                                               "VESPERTILIONINAE",
                                                               "YANGOCHIROPTERA")),]

# remove single genera that cannot be definitively attributed to a single species
ausisles.mamala.df4 <- ausisles.mamala.df3[!(ausisles.mamala.df3$scientific %in% c("Antechinus",
                                                               "Bettongia",
                                                               "Cercartetus",
                                                               "Chalinolobus",
                                                               "Dasyurus",
                                                               "Hipposideros",
                                                               "Isoodon",
                                                               "Melomys",
                                                               "Macropus",
                                                               "Miniopterus",
                                                               "Myotis",
                                                               "Notomys",
                                                               "Notamacropus",
                                                               "Nyctophilus",
                                                               "Osphranter",
                                                               "Ozimops",
                                                               "Perameles",
                                                               "Petaurus",
                                                               "Petrogale",
                                                               "Phascogale",
                                                               "Pipistrellus",
                                                               "Planigale",
                                                               "Pseudomys",
                                                               "Potorous",
                                                               "Pteropus",
                                                               "Rattus",
                                                               "Scotorepens",
                                                               "Sminthopsis",
                                                               "Taphozous",
                                                               "Thylogale",
                                                               "Vespadelus",
                                                               "Zyzomys")),]

# remove extinct species
ausisles.mamala.df5 <- ausisles.mamala.df4[!(ausisles.mamala.df4$scientific %in% c("Thylacinus cynocephalus")),]

# combine taxonomic names (including subspecies) and rename into single species
ausisles.mamala.df6 <- ausisles.mamala.df5 %>%
  mutate(scientific = recode(scientific,
                                 "Antechinus flavipes flavipes" = "Antechinus flavipes",
                                 "Antechinus flavipes leucogaster" = "Antechinus flavipes",
                                 "Antechinus minimus maritimus" = "Antechinus minimus",
                                 "Antechinus mimetes mimetes" = "Antechinus mimetes",
                                 "Antechinus minimus minimus" = "Antechinus minimus",
                                 "Bettongia lesueur graii" = "Bettongia lesueur",
                                 "Bettongia lesueur lesueur" = "Bettongia lesueur",
                                 "Bettongia penicillata penicillata" = "Bettongia penicillata",
                                 "Bettongia gaimardi cuniculus" = "Bettongia gaimardi",
                                 "Cercartetus nanus nanus" = "Cercartetus nanus",
                                 "Chalinolobus nigrogriseus rogersi" = "Chalinolobus nigrogriseus",
                                 "Dasyurus maculatus maculatus" = "Dasyurus maculatus",
                                 "Hipposideros ater aruensis" = "Hipposideros ater",
                                 "Hipposideros ater gilberti" = "Hipposideros ater",
                                 "Hipposideros cervinus cervinus" = "Hipposideros cervinus",
                                 "Hipposideros diadema reginae" = "Hipposideros diadema",
                                 "Hydromys" = "Hydromys chrysogaster",
                                 "Isoodon auratus auratus" = "Isoodon auratus",
                                 "Isoodon auratus barrowensis" = "Isoodon auratus", 
                                 "Isoodon obesulus nauticus" = "Isoodon obesulus",
                                 "Isoodon obesulus obesulus" = "Isoodon obesulus",
                                 "Isoodon obesulus affinis" = "Isoodon obesulus",
                                 "Isoodon macrourus torosus" = "Isoodon macrourus",
                                 "Isoodon macrourus macrourus" = "Isoodon macrourus",
                                 "Lagorchestes" = "Lagorchestes hirsutus",
                                 "Lagorchestes hirsutus bernieri" = "Lagorchestes hirsutus",
                                 "Lagostrophus fasciatus fasciatus" = "Lagostrophus fasciatus",
                                 "Lagorchestes conspicillatus conspicillatus" = "Lagorchestes conspicillatus",
                                 "Lasiorhinus" = "Lasiorhinus latifrons",
                                 "Leporillus" = "Leporillus conditor",
                                 "Macropus fuliginosus fuliginosus" = "Macropus fuliginosus",
                                 "Macropus fuliginosus melanops" = "Macropus fuliginosus",
                                 "Macrotis" = "Macrotis lagotis",
                                 "Mastacomys" = "Mastacomys fuscus",
                                 "Mastacomys fuscus fuscus" = "Mastacomys fuscus",
                                 "Mastacomys fuscus mordicus" = "Mastacomys fuscus",
                                 "Mesembriomys gouldii melvillensis" = "Mesembriomys gouldii",
                                 "Miniopterus orianae orianae" = "Miniopterus orianae",
                                 "Miniopterus orianae oceanensis" = "Miniopterus orianae",
                                 "Myrmecobius fasciatus rufus" = "Myrmecobius fasciatus",
                                 "Ningaui" = "Ningaui yvonneae",
                                 "Notamacropus agilis agilis" = "Notamacropus agilis",
                                 "Notamacropus agilis jardinii" = "Notamacropus agilis",
                                 "Notamacropus agilis nigrescens" = "Notamacropus agilis",
                                 "Notamacropus eugenii eugenii" = "Notamacropus eugenii",
                                 "Notamacropus eugenii derbianus" = "Notamacropus eugenii",
                                 "Notamacropus rufogriseus banksianus" = "Notamacropus rufogriseus",
                                 "Notamacropus rufogriseus rufogriseus" = "Notamacropus rufogriseus",
                                 "Nyctimene" = "Nyctimene robinsoni",
                                 "Nyctophilus major tor" = "Nyctophilus major",
                                 "Nyctophilus geoffroyi pacificus" = "Nyctophilus geoffroyi",
                                 "Osphranter robustus erubescens" = "Osphranter robustus",
                                 "Osphranter robustus isabellinus" = "Osphranter robustus",
                                 "Osphranter robustus robustus" = "Osphranter robustus",
                                 "Perameles gunnii gunnii" = "Perameles gunnii", 
                                 "Petaurus breviceps breviceps" = "Petaurus breviceps",
                                 "Petrogale lateralis pearsoni" = "Petrogale lateralis",
                                 "Petrogale lateralis lateralis" = "Petrogale lateralis",
                                 "Petrogale concinna monastria" = "Petrogale concinna",
                                 "Petrogale xanthopus xanthopus" = "Petrogale xanthopus",
                                 "Phascogale tapoatafa tapoatafa" = "Phascogale tapoatafa",
                                 "PHASCOLARCTIDAE" = "Phascolarctos cinereus",
                                 "Phascolarctos" = "Phascolarctos cinereus",
                                 "Planigale maculata maculata" = "Planigale maculata",
                                 "Potorous tridactylus apicalis" = "Potorous tridactylus",
                                 "Potorous tridactylus tridactylus" = "Potorous tridactylus",
                                 "Potorous tridactylus trisulcatus" = "Potorous tridactylus",
                                 "Pseudocheirus" = "Pseudocheirus peregrinus",
                                 "Pseudocheirus peregrinus peregrinus" = "Pseudocheirus peregrinus",
                                 "Pseudocheirus peregrinus convolutor" = "Pseudocheirus peregrinus",
                                 "Pseudocheirus peregrinus cooki" = "Pseudocheirus peregrinus",
                                 "Pseudochirops" = "Pseudochirops archeri",
                                 "Pseudomys albocinereus squalorum" = "Pseudomys albocinereus",
                                 "Pteropus alecto gouldii" = "Pteropus alecto",
                                 "Rattus fuscipes assimilis" = "Rattus fuscipes",
                                 "Rattus fuscipes greyi" = "Rattus fuscipes",
                                 "Rattus fuscipes fuscipes" = "Rattus fuscipes",
                                 "Rattus lutreolus lutreolus" = "Rattus lutreolus",
                                 "Rattus lutreolus velutinus" = "Rattus lutreolus",
                                 "Rattus tunneyi culmorum" = "Rattus tunneyi",
                                 "Rattus tunneyi tunneyi" = "Rattus tunneyi",
                                 "Saccolaimus saccolaimus nudicluniatus" = "Saccolaimus saccolaimus",
                                 "Sarcophilus" = "Sarcophilus harrisii",
                                 "Sminthopsis crassicaudata crassicaudata" = "Sminthopsis crassicaudata",
                                 "Sminthopsis fuliginosa aitkeni" = "Sminthopsis fuliginosa",
                                 "Sminthopsis fuliginosa fuliginosa" = "Sminthopsis fuliginosa",
                                 "Sminthopsis fuliginosus aitkeni" = "Sminthopsis fuliginosa",
                                 "Sminthopsis leucopus leucopus" = "Sminthopsis leucopus",
                                 "Sminthopsis murina murina" = "Sminthopsis murina",
                                 "Syconycteris australis australis" = "Syconycteris australis",
                                 "TACHYGLOSSIDAE" = "Tachyglossus aculeatus",
                                 "Tachyglossus" = "Tachyglossus aculeatus",
                                 "Tachyglossus aculeatus acanthion" = "Tachyglossus aculeatus",
                                 "Tachyglossus aculeatus setosus" = "Tachyglossus aculeatus",
                                 "Tachyglossus aculeatus acanthion" = "Tachyglossus aculeatus",
                                 "Tachyglossus aculeatus aculeatus" = "Tachyglossus aculeatus",
                                 "Tachyglossus aculeatus multiaculeatus" = "Tachyglossus aculeatus",
                                 "Thylogale stigmatica wilcoxi" = "Thylogale stigmatica",
                                 "Trichosurus" = "Trichosurus vulpecula",
                                 "Trichosurus vulpecula vulpecula" = "Trichosurus vulpecula",
                                 "Trichosurus vulpecula arnhemensis" = "Trichosurus vulpecula",
                                 "Trichosurus vulpecula fuliginosus" = "Trichosurus vulpecula",
                                 "Trichosurus vulpecula hypoleucus" = "Trichosurus vulpecula",
                                 "Trichosurus vulpecula johnstoni" = "Trichosurus vulpecula",
                                 "Vombatus ursinus hirsutus" = "Vombatus ursinus",
                                 "Vombatus" = "Vombatus ursinus",
                                 "Vombatus ursinus ursinus" = "Vombatus ursinus",
                                 "Vombatus ursinus tasmaniensis" = "Vombatus ursinus",
                                 "VOMBATIDAE" = "Vombatus ursinus",
                                 "Wallabia" = "Wallabia bicolor",
                                 "Wallabia bicolor bicolor" = "Wallabia bicolor",
                                 "Wyulda" = "Wyulda squamicaudata"))

# check species
table(ausisles.mamala.df6$scientific)
mamspp <- table(ausisles.mamala.df6$scientific)
mamspp
mamspp.names <- attr(mamspp, "names")
mamspp.names
length(mamspp.names)



head(ausisles.mamala.df6)
ausisles.mamala.spp <- ausisles.mamala.df6[,c("scientific", "FID")]
head(ausisles.mamala.spp)
ausisles.mamala.spp.unique <- unique(ausisles.mamala.spp)
head(ausisles.mamala.spp.unique)
ausisles.mamala.spp.unique.tab <- as.data.frame(table(ausisles.mamala.spp.unique$FID)) # number of unique species per island)
ausisles.mamala.spp.unique.tab
head(ausisles.mamala.spp.unique.tab)
colnames(ausisles.mamala.spp.unique.tab) <- c("FID", "mamSR")
head(ausisles.mamala.spp.unique.tab)
dim(ausisles.mamala.spp.unique.tab)


# Aves
ausisles.avala.df <- as.data.frame(ausisles.avala)
head(ausisles.avala.df)
table(ausisles.avala.df$scientific)

## species list
avspp <- table(ausisles.avala.df$scientific)
avspp

avala.dat1 <- ausisles.avala.df# if keeping invasives
## remove invasives
avala.dat1 <- ausisles.avala.df[!(ausisles.avala.df$scientific %in% c("Agapornis",
                                                          "Agapornis roseicollis",
                                                          "Alauda",
                                                          "Alauda arvensis",
                                                          "Alauda arvensis arvensis",
                                                          "Acridotheres tristis",
                                                          "Acridotheres tristis tristis",
                                                          "Anas (Anas) platyrhynchos",
                                                          "Anas superciliosa X platyrhynchos",
                                                          "Branta canadensis",
                                                          "Branta canadensis maxima",
                                                          "Phasianus colchicus",
                                                          "Carduelis",
                                                          "Carduelis carduelis",
                                                          "Carduelis carduelis britannica",
                                                          "Columba (Columba) livia",
                                                          "Columba (Columba) livia livia",
                                                          "Gallus gallus",
                                                          "Passer (Passer) domesticus",
                                                          "Passer (Passer) domesticus domesticus",
                                                          "Passer (Passer) montanus",
                                                          "Streptopelia risoria",
                                                          "Streptopelia",
                                                          "Sturnus",
                                                          "Sturnus (Sturnus) vulgaris",
                                                          "Sturnus (Sturnus) vulgaris vulgaris")),]

## remove vagrants
avala.dat2 <- avala.dat1[!(avala.dat1$scientific %in% c("Eudyptes",
                                                            "Eudyptes chrysocome",
                                                            "Eudyptes chrysolophus",
                                                            "Eudyptes chrysolophus schlegeli",
                                                            "Eudyptes pachyrhynchus")),]

## remove higher-taxonomic level ambiguiies
avala.dat3 <- avala.dat2[!(avala.dat2$scientific %in% c("ACCIPITRIDAE",
                                                            "ACCIPITRIFORMES",
                                                            "Accipitrinae",
                                                            "ACANTHIZIDAE",
                                                            "ACROCEPHALIDAE",
                                                            "ALCEDINIDAE",
                                                            "ANATIDAE",
                                                            "ANSERIFORMES",
                                                            "APODIDAE",
                                                            "ARDEIDAE",
                                                            "Ardeinae",
                                                            "ARTAMIDAE",
                                                            "AVES",
                                                            "CACATUIDAE",
                                                            "CAMPEPHAGIDAE",
                                                            "CAPRIMULGIDAE",
                                                            "CHARADRIIDAE",
                                                            "CHARADRIIFORMES",
                                                            "CLIMACTERIDAE",
                                                            "COLUMBIDAE",
                                                            "COLUMBIFORMES",
                                                            "CORACIIFORMES",
                                                            "COLUMBIFORMES",
                                                            "COLUMBIDAE",
                                                            "CORCORACIDAE",
                                                            "CORVIDAE",
                                                            "CUCULIDAE",
                                                            "Cuculinae",
                                                            "CUCULIFORMES",
                                                            "DIOMEDEIDAE",
                                                            "ESTRILDIDAE",
                                                            "FALCONIDAE",
                                                            "FALCONIFORMES",
                                                            "FREGATIDAE",
                                                            "FRINGILLIDAE",
                                                            "GALLIFORMES",
                                                            "GRUIFORMES",
                                                            "HAEMATOPODIDAE",
                                                            "HIRUNDINIDAE",
                                                            "HYDROBATIDAE",
                                                            "LARIDAE",
                                                            "Larinae",
                                                            "LOCUSTELLIDAE",
                                                            "MALURIDAE",
                                                            "MELIPHAGIDAE",
                                                            "MONARCHIDAE",
                                                            "MOTACILLIDAE",
                                                            "NECTARINIIDAE",
                                                            "OCEANITIDAE",
                                                            "ORIOLIDAE",
                                                            "PARADISAEIDAE",
                                                            "PARDALOTIDAE",
                                                            "PASSERIFORMES",
                                                            "PELECANIDAE",
                                                            "PELECANIFORMES",
                                                            "PETROICIDAE",
                                                            "PHALACROCORACIDAE",
                                                            "PHASIANIDAE",
                                                            "PHYLLOSCOPIDAE",
                                                            "Platycercinae",
                                                            "Ploceidae",
                                                            "PODICIPEDIDAE",
                                                            "PODICIPEDIFORMES",
                                                            "POMATOSTOMIDAE",
                                                            "PROCELLARIIDAE",
                                                            "PROCELLARIIFORMES",
                                                            "PSITTACIDAE",
                                                            "PSITTACIFORMES",
                                                            "RALLIDAE",
                                                            "Rallinae",
                                                            "RHIPIDURIDAE",
                                                            "SCOLOPACIDAE",
                                                            "SPHENISCIDAE",
                                                            "STERCORARIIDAE",
                                                            "Sterninae",
                                                            "STRIGIFORMES",
                                                            "STURNIDAE",
                                                            "SULIDAE",
                                                            "THRESKIORNITHIDAE",
                                                            "Threskiornithinae",
                                                            "TURNICIDAE",
                                                            "TYTONIDAE",
                                                            "ZOSTEROPIDAE")),]

## simplify species names (& treat subspecies as species)
avala.dat4 <- avala.dat3 %>%
  mutate(scientific = recode(scientific,
                                 "Acanthiza (Acanthiza) apicalis" = "Acanthiza apicalis",
                                 "Acanthiza (Acanthiza) apicalis albiventris" = "Acanthiza apicalis",
                                 "Acanthiza (Acanthiza) apicalis apicalis" = "Acanthiza apicalis",
                                 "Acanthiza (Acanthiza) apicalis whitlocki" = "Acanthiza apicalis",
                                 "Acanthiza (Acanthiza) katherina" = "Acanthiza katherina",
                                 "Acanthiza (Acanthiza) pusilla" = "Acanthiza pusilla",
                                 "Acanthiza (Acanthiza) pusilla pusilla" = "Acanthiza pusilla",
                                 "Acanthiza (Acanthiza) pusilla samueli" = "Acanthiza pusilla",
                                 "Acanthiza (Acanthiza) pusilla zietzi" = "Acanthiza pusilla",
                                 "Acanthiza (Geobasileus) chrysorrhoa" = "Acanthiza chrysorrhoa",
                                 "Acanthiza (Geobasileus) chrysorrhoa leighi" = "Acanthiza chrysorrhoa",
                                 "Acanthiza (Geobasileus) inornata" = "Acanthiza inornata",
                                 "Acanthiza (Geobasileus) iredalei" = "Acanthiza iredalei",
                                 "Acanthiza (Geobasileus) iredalei hedleyi" = "Acanthiza iredalei",
                                 "Acanthiza (Geobasileus) iredalei iredalei" = "Acanthiza iredalei",
                                 "Acanthiza (Geobasileus) iredalei rosinae" = "Acanthiza iredalei",
                                 "Acanthiza (Geobasileus) reguloides" = "Acanthiza reguloides",
                                 "Acanthiza (Geobasileus) reguloides australis" = "Acanthiza reguloides",
                                 "Acanthiza (Geobasileus) reguloides reguloides" = "Acanthiza reguloides",
                                 "Acanthiza (Geobasileus) uropygialis" = "Acanthiza uropygialis",
                                 "Acanthiza (Subacanthiza) lineata" = "Acanthiza lineata",
                                 "Acanthiza (Subacanthiza) lineata alberti" = "Acanthiza lineata",
                                 "Acanthiza (Subacanthiza) lineata clelandi" = "Acanthiza lineata",
                                 "Acanthiza (Subacanthiza) lineata lineata" = "Acanthiza lineata",
                                 "Acanthiza (Subacanthiza) nana" = "Acanthiza nana",
                                 "Acanthiza (Subacanthiza) nana modesta" = "Acanthiza nana",
                                 "Acanthiza (Subacanthiza) nana nana" = "Acanthiza nana",
                                 'Acanthiza (Acanthiza) pusilla dawsonensis' = 'Acanthiza pusilla',
                                 "Acanthorhynchus tenuirostris halmaturinus" = "Acanthorhynchus tenuirostris",
                                 "Acanthorhynchus tenuirostris tenuirostris" = "Acanthorhynchus tenuirostris",
                                 "Accipiter (Leucospiza) fasciatus" = "Accipiter fasciatus",
                                 "Accipiter (Leucospiza) fasciatus didimus" = "Accipiter fasciatus",
                                 "Accipiter (Leucospiza) fasciatus fasciatus" = "Accipiter fasciatus",
                                 "Accipiter (Leucospiza) novaehollandiae" = "Accipiter novaehollandiae",
                                 "Accipiter (Paraspizias) cirrocephalus" = "Accipiter cirrocephalus",
                                 "Accipiter (Paraspizias) cirrocephalus cirrocephalus" = "Accipiter cirrocephalus",
                                 "Acrocephalus (Acrocephalus) australis" = "Acrocephalus australis",
                                 "Acrocephalus (Acrocephalus) australis australis" = "Acrocephalus australis",
                                 'Acrocephalus (Acrocephalus) orientalis' = 'Acrocephalus orientalis',
                                 "Aegotheles" = "Aegotheles cristatus",
                                 "Aegotheles (Aegotheles) cristatus" = "Aegotheles cristatus",
                                 "Aegotheles (Aegotheles) cristatus cristatus" = "Aegotheles cristatus",
                                 'Aerodramus' = 'Aerodramus terraereginae',
                                 'Aerodramus terraereginae terraereginae' = 'Aerodramus terraereginae',
                                 "Alectura lathami lathami" = "Alectura lathami",
                                 'Alectura lathami purpureicollis' = 'Alectura lathami',
                                 'Alisterus' = 'Alisterus scapularis',
                                 'Amaurornis moluccana ruficrissa' = 'Amaurornis ruficrissa',
                                 'Amytornis (Amytornis) housei' = 'Amytornis housei',
                                 "Amytornis (Amytornis) modestus" = "Amytornis modestus",
                                 "Amytornis (Amytornis) modestus curnamona" = "Amytornis modestus",
                                 "Amytornis (Amytornis) purnelli" = "Amytornis purnelli",
                                 "Amytornis (Amytornis) textilis" = "Amytornis textilis",
                                 "Amytornis (Amytornis) textilis myall" = "Amytornis textilis",
                                 "Amytornis (Amytornis) textilis textilis" = "Amytornis textilis",
                                 "Amytornis (Cryptamytis) merrotsyi" = "Amytornis merrotsyi",
                                 "Amytornis (Cryptamytis) merrotsyi merrotsyi" = "Amytornis merrotsyi",
                                 "Amytornis (Cryptamytis) merrotsyi pedleri" = "Amytornis merrotsyi",
                                 "Amytornis (Magnamytis) striatus" = "Amytornis striatus",
                                 "Amytornis (Magnamytis) striatus howei" = "Amytornis striatus",
                                 "Amytornis (Magnamytis) striatus striatus" = "Amytornis striatus",
                                 "Amytornis (Magnamytis) whitei aenigma" = "Amytornis whitei",
                                 'Anas (Dafila) eatoni' = 'Anas eatoni',
                                 "Anas (Anas) superciliosa" = "Anas superciliosa",
                                 "Anas (Anas) superciliosa superciliosa" = "Anas superciliosa",
                                 'Anas superciliosa X Anas platyrhynchos' = 'Anas superciliosa',
                                 "Anas (Nettion) castanea" = "Anas castanea",
                                 "Anas (Nettion) gracilis" = "Anas gracilis",
                                 "Anas (Nettion) gracilis gracilis" = "Anas gracilis",
                                 "Anhinga" = "Anhinga novaehollandiae",
                                 "Anhinga novaehollandiae novaehollandiae" = "Anhinga novaehollandiae",
                                 'Anous minutus minutus' = 'Anous minutus',
                                 'Anous stolidus pileatus' = 'Anous stolidus',
                                 "Anseranas" = "Anseranas semipalmata",
                                 "Anthochaera (Anellobia) chrysoptera" = "Anthochaera chrysoptera",
                                 "Anthochaera (Anellobia) chrysoptera chrysoptera" = "Anthochaera chrysoptera",
                                 "Anthochaera (Anellobia) chrysoptera halmaturina" = "Anthochaera chrysoptera",
                                 "Anthochaera (Anellobia) chrysoptera tasmanica" = "Anthochaera chrysoptera",
                                 "Anthochaera (Anellobia) lunulata" = "Anthochaera lunulata",
                                 "Anthochaera (Anthochaera) carunculata" = "Anthochaera carunculata",
                                 "Anthochaera (Anthochaera) carunculata carunculata" = "Anthochaera carunculata",
                                 "Anthochaera (Anthochaera) carunculata clelandi" = "Anthochaera carunculata",
                                 "Anthochaera (Anthochaera) carunculata woodwardi" = "Anthochaera carunculata",
                                 "Anthochaera (Anthochaera) paradoxa" = "Anthochaera paradoxa",
                                 "Anthochaera (Xanthomyza) phrygia" = "Anthochaera phrygia",
                                 "Anthus" = "Anthus novaeseelandiae",
                                 "Anthus (Anthus) novaeseelandiae" = "Anthus novaeseelandiae",
                                 "Anthus (Anthus) novaeseelandiae bilbali" = "Anthus novaeseelandiae",
                                 "Anthus (Anthus) novaeseelandiae novaeseelandiae" = "Anthus novaeseelandiae",
                                 "Aphelocephala leucopsis leucopsis" = "Aphelocephala leucopsis",
                                 'Aplonis (Aplonis) fusca hulliana' = 'Aplonis fusca',
                                 'Aplonis (Lamprocorax) metallica metallica' = 'Aplonis metallica',
                                 'Aplonis (Lamprocorax) metallica' = 'Aplonis metallica',
                                 'Aprosmictus erythropterus coccineopterus' = 'Aprosmictus erythropterus',
                                 "Apus" = "Apus pacificus",
                                 "Apus (Apus) pacificus" = "Apus pacificus",
                                 "Apus (Apus) pacificus pacificus" = "Apus pacificus",
                                 "Aquila" = "Aquila audax",
                                 "Aquila (Uroaetus) audax" = "Aquila audax",
                                 "Aquila (Uroaetus) audax audax" = "Aquila audax",
                                 "Ardea alba modesta" = "Ardea alba",
                                 "Ardea intermedia plumifera" = "Ardea intermedia",
                                 "Arenaria" = "Arenaria interpres",
                                 "Arenaria interpres interpres" = "Arenaria interpres",
                                 "Artamus (Angroyan) cinereus" = "Artamus cinereus",
                                 "Artamus (Angroyan) cinereus cinereus" = "Artamus cinereus",
                                 "Artamus (Angroyan) cinereus melanops" = "Artamus cinereus",
                                 "Artamus (Angroyan) cyanopterus" = "Artamus cyanopterus",
                                 "Artamus (Angroyan) cyanopterus cyanopterus" = "Artamus cyanopterus",
                                 "Artamus (Angroyan) cyanopterus perthi" = "Artamus cyanopterus",
                                 "Artamus (Angroyan) minor" = "Artamus minor",
                                 'Artamus (Angroyan) minor derbyi' = 'Artamus minor',
                                 'Artamus (Angroyan) minor minor' = 'Artamus minor',
                                 "Artamus (Artamus) leucorynchus" = "Artamus leucorynchus",
                                 'Artamus (Artamus) leucorynchus leucopygialis' = 'Artamus leucorynchus',
                                 "Artamus (Campbellornis) personatus" = "Artamus personatus",
                                 "Artamus (Campbellornis) superciliosus" = "Artamus superciliosus",
                                 'Aviceda (Aviceda) subcristata' = 'Aviceda subcristata',
                                 "Aythya (Nyroca) australis" = "Aythya australis",
                                 "Barnardius" = "Barnardius zonarius",
                                 "Barnardius zonarius barnardi" = "Barnardius zonarius",
                                 "Barnardius zonarius semitorquatus" = "Barnardius zonarius",
                                 "Barnardius zonarius zonarius" = "Barnardius zonarius",
                                 "Biziura lobata menziesi" = "Biziura lobata",
                                 "Botaurus" = "Botaurus poiciloptilus",
                                 "Bubulcus" = "Bubulcus ibis",
                                 "Bubulcus ibis coromandus" = "Bubulcus ibis",
                                 "Burhinus" = "Burhinus grallarius",
                                 "Burhinus (Burhinus)" = "Burhinus grallarius",
                                 "Burhinus (Burhinus) grallarius" = "Burhinus grallarius",
                                 'Butorides striata macrorhyncha' = 'Butorides striata',
                                 'Butorides striata rogersi' = 'Butorides striata',
                                 'Butorides striata stagnatilis' = 'Butorides striata',
                                 "Cacatua (Cacatua) galerita" = "Cacatua galerita",
                                 'Cacatua (Cacatua) galerita fitzroyi' = 'Cacatua galerita',
                                 "Cacatua (Cacatua) galerita galerita" = "Cacatua galerita",
                                 "Cacatua (Licmetis) sanguinea" = "Cacatua sanguinea",
                                 "Cacatua (Licmetis) sanguinea gymnopis" = "Cacatua sanguinea",
                                 "Cacatua (Licmetis) sanguinea sanguinea" = "Cacatua sanguinea",
                                 "Cacatua (Licmetis) sanguinea westralensis" = "Cacatua sanguinea",
                                 "Cacatua (Licmetis) tenuirostris" = "Cacatua tenuirostris",
                                 "Cacomantis (Cacomantis) variolosus" = "Cacomantis variolosus",
                                 "Cacomantis (Cacomantis) variolosus variolosus" = "Cacomantis variolosus",
                                 "Cacomantis (Vidgenia) castaneiventris" = "Cacomantis castaneiventris",
                                 "Cacomantis (Vidgenia) flabelliformis" = "Cacomantis flabelliformis",
                                 "Cacomantis (Vidgenia) flabelliformis flabelliformis" = "Cacomantis flabelliformis",
                                 'Cacomantis (Cacomantis) variolosus dumetorum' = 'Cacomantis variolosus',
                                 "Calamanthus campestris campestris" = "Calamanthus campestris",
                                 'Calamanthus campestris dorrie' = 'Calamanthus campestris',
                                 "Calamanthus campestris isabellinus" = "Calamanthus campestris",
                                 'Calamanthus campestris hartogi' = 'Calamanthus campestris',
                                 "Calamanthus campestris winiam" = "Calamanthus campestris",
                                 "Calamanthus fuliginosus bourneorum" = "Calamanthus fuliginosus",
                                 "Calidris (Calidris) canutus" = "Calidris canutus",
                                 "Calidris (Calidris) canutus rogersi" = "Calidris canutus",
                                 "Calidris (Calidris) falcinellus" = "Calidris falcinellus",
                                 "Calidris (Calidris) falcinellus sibirica" = "Calidris falcinellus",
                                 "Calidris (Calidris) tenuirostris" = "Calidris tenuirostris",
                                 "Calidris (Crocethia) alba" = "Calidris alba",
                                 "Calidris (Crocethia) alba alba" = "Calidris alba",
                                 "Calidris (Ereunetes) minuta" = "Calidris minuta",
                                 "Calidris (Ereunetes) subminuta" = "Calidris subminuta",
                                 "Calidris (Ereunetes) ruficollis" = "Calidris ruficollis",
                                 "Calidris (Erolia) acuminata" = "Calidris acuminata",
                                 "Calidris (Erolia) ferruginea" = "Calidris ferruginea",
                                 "Calidris (Erolia) melanotos" = "Calidris melanotos",
                                 "Caligavis chrysops chrysops" = "Caligavis chrysops",
                                 "Caligavis chrysops samueli" = "Caligavis chrysops",
                                 "Calyptorhynchus (Calyptorhynchus) banksii" = "Calyptorhynchus banksii",
                                 'Calyptorhynchus (Calyptorhynchus) banksii banksii' = 'Calyptorhynchus banksii',
                                 "Calyptorhynchus (Calyptorhynchus) banksii graptogyne" = "Calyptorhynchus banksii",
                                 "Calyptorhynchus (Calyptorhynchus) banksii naso" = "Calyptorhynchus banksii",
                                 "Calyptorhynchus (Calyptorhynchus) lathami" = "Calyptorhynchus lathami",
                                 'Calyptorhynchus (Calyptorhynchus) lathami erebus' = 'Calyptorhynchus lathami',
                                 "Calyptorhynchus (Calyptorhynchus) lathami halmaturinus" = "Calyptorhynchus lathami",
                                 'Calyptorhynchus (Calyptorhynchus) lathami lathami' = 'Calyptorhynchus lathami',
                                 "Casuarius" = "Casuarius casuarius",
                                 'Casuarius casuarius johnsonii (southern population)' = 'Casuarius casuarius',
                                 'Centropus' = 'Centropus phasianinus',
                                 'Centropus phasianinus melanurus' = 'Centropus phasianinus',
                                 'Centropus phasianinus phasianinus' = 'Centropus phasianinus',
                                 "Cereopsis" = "Cereopsis novaehollandiae",
                                 "Cereopsis novaehollandiae novaehollandiae" = "Cereopsis novaehollandiae",
                                 "Certhionyx" = "Certhionyx variegatus",
                                 "Certhionyx (Certhionyx) variegatus" = "Certhionyx variegatus",
                                 'Ceyx azureus azureus' = 'Ceyx azureus',
                                 'Ceyx azureus ruficollaris' = 'Ceyx azureus',
                                 "Chalcites lucidus plagosus" = "Chalcites lucidus",
                                 'Chalcites lucidus lucidus' = 'Chalcites lucidus',
                                 'Chalcites minutillus barnardi' = 'Chalcites minutillus',
                                 'Chalcites minutillus minutillus' = 'Chalcites minutillus',
                                 'Chalcites minutillus russatus' = 'Chalcites minutillus',
                                 'Chalcophaps longirostris longirostris' = 'Chalcophaps longirostris',
                                 'Chalcophaps longirostris rogersi' = 'Chalcophaps longirostris',
                                 "Charadrius (Charadrius) bicinctus" = "Charadrius bicinctus",
                                 "Charadrius (Charadrius) bicinctus bicinctus" = "Charadrius bicinctus",
                                 "Charadrius (Charadrius) dubius" = "Charadrius dubius",
                                 "Charadrius (Charadrius) dubius dubius" = "Charadrius dubius",
                                 "Charadrius (Charadrius) leschenaultii" = "Charadrius leschenaultii",
                                 "Charadrius (Charadrius) leschenaultii leschenaultii" = "Charadrius leschenaultii",
                                 "Charadrius (Charadrius) mongolus" = "Charadrius mongolus",
                                 "Charadrius (Charadrius) mongolus mongolus" = "Charadrius mongolus",
                                 "Charadrius (Charadrius) ruficapillus" = "Charadrius ruficapillus",
                                 "Charadrius (Eupoda) veredus" = "Charadrius veredus",
                                 "Chenonetta" = "Chenonetta jubata",
                                 "Chlamydera guttata guttata" = "Chlamydera guttata",
                                 'Chlamydera nuchalis nuchalis' = 'Chlamydera nuchalis',
                                 "Chlidonias (Chlidonias) leucopterus" = "Chlidonias leucopterus",
                                 "Chlidonias (Pelodes) hybrida" = "Chlidonias hybrida",
                                 "Chlidonias (Pelodes) hybrida javanicus" = "Chlidonias hybrida",
                                 "Chroicocephalus" = "Chroicocephalus novaehollandiae",
                                 "Chroicocephalus novaehollandiae novaehollandiae" = "Chroicocephalus novaehollandiae",
                                 "Cincloramphus (Cincloramphus) cruralis" = "Cincloramphus cruralis",
                                 "Cincloramphus (Maclennania) mathewsi" = "Cincloramphus mathewsi",
                                 "Cinclosoma (Cinclosoma) punctatum" = "Cinclosoma punctatum",
                                 "Cinclosoma (Cinclosoma) punctatum anachoreta" = "Cinclosoma punctatum",
                                 "Cinclosoma (Cinclosoma) punctatum punctatum" = "Cinclosoma punctatum",
                                 "Cinclosoma (Malleeavis) castanotum" = "Cinclosoma castanotum",
                                 "Cinclosoma (Malleeavis) castanotum castanotum" = "Cinclosoma castanotum",
                                 "Cinclosoma (Malleeavis) clarum" = "Cinclosoma clarum",
                                 "Cinclosoma (Samuela) cinnamomeum" = "Cinclosoma cinnamomeum",
                                 "Cinclosoma (Samuela) cinnamomeum cinnamomeum" = "Cinclosoma cinnamomeum",
                                 "Cisticola (Cisticola) exilis" = "Cisticola exilis",
                                 "Cisticola (Cisticola) exilis exilis" = "Cisticola exilis",
                                 'Cisticola (Cisticola) exilis diminuta' = 'Cisticola exilis',
                                 'Cisticola (Cisticola) exilis lineocapilla' = 'Cisticola exilis',
                                 "Cisticola (Cisticola) juncidis" = "Cisticola juncidis",
                                 'Cisticola (Cisticola) juncidis laveryi' = 'Cisticola juncidis',
                                 "Cladorhynchus" = "Cladorhynchus leucocephalus",
                                 'Climacteris (Climacterobates) erythrops' = 'Climacteris erythrops',
                                 'Climacteris (Climacteris) melanurus' = 'Climacteris melanurus',
                                 "Climacteris (Climacteris) melanurus melanurus" = "Climacteris melanurus",
                                 "Climacteris (Climacteris) picumnus" = "Climacteris picumnus",
                                 "Climacteris (Climacteris) picumnus picumnus" = "Climacteris picumnus",
                                 "Climacteris (Climacteris) rufus" = "Climacteris rufus",
                                 "Climacteris (Climacterobates) affinis" = "Climacteris affinis",
                                 "Climacteris (Climacterobates) affinis affinis" = "Climacteris affinis",
                                 "Climacteris (Climacterobates) affinis superciliosus" = "Climacteris affinis",
                                 'Collocalia' = 'Collocalia esculenta',
                                 'Colluricincla (Myiolestes) boweri' = 'Colluricincla boweri',
                                 "Colluricincla" = "Colluricincla harmonica",
                                 "Colluricincla (Colluricincla) harmonica" = "Colluricincla harmonica",
                                 'Colluricincla (Colluricincla) harmonica brunnea' = 'Colluricincla harmonica',
                                 "Colluricincla (Colluricincla) harmonica harmonica" = "Colluricincla harmonica",
                                 "Colluricincla (Colluricincla) harmonica rufiventris" = "Colluricincla harmonica",
                                 'Colluricincla (Colluricincla) harmonica superciliosa' = 'Colluricincla harmonica',
                                 'Colluricincla (Myiolestes) megarhyncha' = 'Colluricincla megarhyncha',
                                 'Colluricincla (Myiolestes) megarhyncha parvula' = 'Colluricincla megarhyncha',
                                 'Colluricincla (Myiolestes) rufogaster' = 'Colluricincla rufogaster',
                                 'Colluricincla (Myiolestes) rufogaster rufogaster' = 'Colluricincla rufogaster',
                                 'Colluricincla (Colluricincla) woodwardi' = 'Colluricincla woodwardi',
                                 "Columba (Janthoenas) leucomela" = "Columba leucomela",
                                 'Columba (Janthoenas) vitiensis godmanae' = 'Columba vitiensis',
                                 'Conopophila (Conopophila) albogularis' = 'Conopophila albogularis',
                                 'Conopophila (Conopophila) rufogularis' = 'Conopophila rufogularis',
                                 'Coracina (Paragraucalus) lineata' = 'Coracina lineata',
                                 "Coracina (Coracina) novaehollandiae" = "Coracina novaehollandiae",
                                 "Coracina (Coracina) novaehollandiae melanops" = "Coracina novaehollandiae",
                                 "Coracina (Coracina) novaehollandiae subpallida" = "Coracina novaehollandiae",
                                 'Coracina (Coracina) novaehollandiae novaehollandiae' = 'Coracina novaehollandiae',
                                 "Coracina (Coracina) papuensis" = "Coracina papuensis",
                                 'Coracina (Coracina) papuensis apsleyi' = 'Coracina papuensis',
                                 'Coracina (Coracina) papuensis hypoleuca' = 'Coracina papuensis',
                                 'Coracina (Coracina) papuensis oriomo' = 'Coracina papuensis',
                                 "Coracina (Coracina) papuensis robusta" = "Coracina papuensis",
                                 "Coracina (Pteropodocys) maxima" = "Coracina maxima",
                                 "Corcorax melanorhamphos melanorhamphos" = "Corcorax melanorhamphos",
                                 "Corcorax melanorhamphos whitei" = "Corcorax melanorhamphos",
                                 "Cormobates" = "Cormobates leucophaea",
                                 "Cormobates leucophaea grisescens" = "Cormobates leucophaea",
                                 "Cormobates leucophaea leucophaea" = "Cormobates leucophaea",
                                 'Cormobates leucophaea metastasis' = 'Cormobates leucophaea',
                                 "Corvus coronoides coronoides" = "Corvus coronoides",
                                 'Corvus coronoides perplexus' = 'Corvus coronoides',
                                 'Corvus orru cecilae' = 'Corvus orru',
                                 'Corvus orru orru' = 'Corvus orru',
                                 "Corvus tasmanicus tasmanicus" = "Corvus tasmanicus",
                                 "Coturnix (Coturnix) pectoralis" = "Coturnix pectoralis",
                                 "Coturnix ypsilophora australis" = "Coturnix ypsilophora", 
                                 "Cracticus nigrogularis nigrogularis" = "Cracticus nigrogularis",
                                 'Cracticus nigrogularis picatus' = 'Cracticus nigrogularis',
                                 "Cracticus torquatus leucopterus" = "Cracticus torquatus",
                                 "Cracticus torquatus torquatus" = "Cracticus torquatus",
                                 'Cyanoramphus novaezelandiae subflavescens' = 'Cyanoramphus novaezelandiae',
                                 'Cyclopsitta diophthalma macleayana' = 'Cyclopsitta diophthalma',
                                 "Cygnus" = "Cygnus atratus",
                                 "Cygnus (Chenopis) atratus" = "Cygnus atratus",
                                 "Dacelo (Dacelo) leachii" = "Dacelo leachii",
                                 "Dacelo (Dacelo) leachii leachii" = "Dacelo leachii",
                                 'Dacelo (Dacelo) leachii cervina' = 'Dacelo leachii',
                                 "Dacelo (Dacelo) novaeguineae" = "Dacelo novaeguineae",
                                 "Dacelo (Dacelo) novaeguineae novaeguineae" = "Dacelo novaeguineae",
                                 "Daphoenositta" = "Daphoenositta chrysoptera",
                                 "Daphoenositta (Neositta)" = "Daphoenositta chrysoptera",
                                 "Daphoenositta (Neositta) chrysoptera" = "Daphoenositta chrysoptera",
                                 "Daphoenositta (Neositta) chrysoptera pileata" = "Daphoenositta chrysoptera",
                                 'Daphoenositta (Neositta) chrysoptera leucoptera' = 'Daphoenositta chrysoptera',
                                 "Daption capense australe" = "Daption capense",
                                 "Daption capense capense" = "Daption capense",
                                 "Dasyornis (Maccoyornis) broadbenti" = "Dasyornis broadbenti",
                                 "Dasyornis (Maccoyornis) broadbenti broadbenti" = "Dasyornis broadbenti",
                                 'Dendrocygna arcuata australis' = 'Dendrocygna arcuata',
                                 'Dicaeum (Dicaeum) geelvinkianum' = 'Dicaeum geelvinkianum',
                                 'Dicaeum (Dicaeum) hirundinaceum' = 'Dicaeum hirundinaceum',
                                 'Dicaeum (Dicaeum) hirundinaceum hirundinaceum' = 'Dicaeum hirundinaceum',
                                 'Dicrurus bracteatus atrabectus' = 'Dicrurus bracteatus',
                                 'Dicrurus bracteatus baileyi' = 'Dicrurus bracteatus',
                                 'Dicrurus bracteatus bracteatus' = 'Dicrurus bracteatus',
                                 "Diomedea antipodensis antipodensis" = "Diomedea antipodensis",
                                 "Diomedea antipodensis gibsoni" = "Diomedea antipodensis",
                                 "Dromaius" = "Dromaius novaehollandiae",
                                 "Dromaius novaehollandiae baudinianus" = "Dromaius novaehollandiae",
                                 "Dromaius novaehollandiae diemenianus" = "Dromaius novaehollandiae",
                                 "Dromaius novaehollandiae novaehollandiae" = "Dromaius novaehollandiae",
                                 'Ducula (Myristicivora) bicolor' = 'Ducula bicolor',
                                 'Ducula (Myristicivora) spilorrhoa' = 'Ducula spilorrhoa',
                                 'Eclectus' = 'Eclectus polychloros',
                                 'Edolisoma' = 'Edolisoma tenuirostre',
                                 "Edolisoma tenuirostre tenuirostre" = "Edolisoma tenuirostre",
                                 'Edolisoma tenuirostre melvillensis' = 'Edolisoma tenuirostre',
                                 "Egretta garzetta nigripes" = "Egretta garzetta",
                                 "Egretta sacra sacra" = "Egretta sacra",
                                 "Elseyornis" = "Elseyornis melanops",
                                 "Emblema" = "Emblema pictum",
                                 "Entomyzon cyanotis cyanotis" = "Entomyzon cyanotis",
                                 "Eolophus roseicapilla albiceps" = "Eolophus roseicapilla",
                                 "Eolophus roseicapilla roseicapilla" = "Eolophus roseicapilla",
                                 'Eolophus roseicapilla kuhli' = 'Eolophus roseicapilla',
                                 "Eopsaltria (Eopsaltria) australis" = "Eopsaltria australis",
                                 'Eopsaltria (Eopsaltria) australis chrysorrhoa' = 'Eopsaltria australis',
                                 "Eopsaltria (Eopsaltria) australis australis" = "Eopsaltria australis",
                                 "Eopsaltria (Eopsaltria) griseogularis" = "Eopsaltria griseogularis",
                                 "Eopsaltria (Eopsaltria) griseogularis griseogularis" = "Eopsaltria griseogularis",
                                 "Eopsaltria (Eopsaltria) griseogularis rosinae" = "Eopsaltria griseogularis",
                                 "Ephippiorhynchus (Ephippiorhynchus) asiaticus" = "Ephippiorhynchus asiaticus",
                                 "Epthianura (Aurepthianura) aurifrons" = "Epthianura aurifrons",
                                 'Epthianura (Aurepthianura) crocea' = 'Epthianura crocea',
                                 "Epthianura (Aurepthianura) crocea crocea" = "Epthianura crocea",
                                 "Epthianura (Aurepthianura) crocea tunneyi" = "Epthianura crocea",
                                 "Epthianura (Epthianura) albifrons" = "Epthianura albifrons",
                                 "Epthianura (Parepthianura) tricolor" = "Epthianura tricolor",
                                 'Esacus' = 'Esacus magnirostris',
                                 "Eudynamys orientalis cyanocephalus" = "Eudynamys orientalis",
                                 'Eudynamys' = 'Eudynamys orientalis',
                                 "Eudyptula" = "Eudyptula minor",
                                 "Eudyptula minor novaehollandiae" = "Eudyptula minor",
                                 'Eulabeornis castaneoventris castaneoventris' = 'Eulabeornis castaneoventris',
                                 "Eurostopodus (Eurostopodus) argus" = "Eurostopodus argus",
                                 "Eurostopodus (Eurostopodus) mystacalis" = "Eurostopodus mystacalis",
                                 'Eurostopodus (Eurostopodus) mystacalis mystacalis' = 'Eurostopodus mystacalis',
                                 'Eurystomus orientalis pacificus' = 'Eurystomus orientalis',
                                 "Excalfactoria chinensis australis" = "Excalfactoria chinensis",
                                 'Falco (Ieracidea) berigora novaeguineae' = 'Falco berigora',
                                 "Falco (Falco) longipennis" = "Falco longipennis",
                                 "Falco (Falco) longipennis longipennis" = "Falco longipennis",
                                 "Falco (Falco) longipennis murchisonianus" = "Falco longipennis",
                                 "Falco (Hierofalco) hypoleucos" = "Falco hypoleucos",
                                 "Falco (Hierofalco) peregrinus" = "Falco peregrinus",
                                 "Falco (Hierofalco) peregrinus macropus" = "Falco peregrinus",
                                 "Falco (Hierofalco) subniger" = "Falco subniger",
                                 "Falco (Ieracidea) berigora" = "Falco berigora",
                                 "Falco (Ieracidea) berigora berigora" = "Falco berigora",
                                 "Falco (Ieracidea) berigora occidentalis" = "Falco berigora",
                                 "Falco (Tinnunculus) cenchroides" = "Falco cenchroides",
                                 "Falco (Tinnunculus) cenchroides cenchroides" = "Falco cenchroides",
                                 "Falcunculus frontatus frontatus" = "Falcunculus frontatus",
                                 'Fregata ariel ariel' = 'Fregata ariel',
                                 'Fregata minor palmerstoni' = 'Fregata minor',
                                 'Fregetta grallaria grallaria' = 'Fregetta grallaria', 
                                 "Fregetta tropica tropica" = "Fregetta tropica",
                                 "Fulica" = "Fulica atra",
                                 'Fulica atra australis' = 'Fulica atra',
                                 "Fulica (Fulica) australias" = "Fulica australis",
                                 "Gallinago (Gallinago) hardwickii" = "Gallinago hardwickii",
                                 'Gallinago (Gallinago) megala' = 'Gallinago megala',
                                 'Gallinago (Gallinago) stenura' = 'Gallinago stenura',
                                 "Gallinula" = "Gallinula tenebrosa",
                                 "Gallinula (Gallinula) tenebrosa tenebrosa" = "Gallinula tenebricosa",
                                 "Gallinula (Gallinula) tenebrosa" = "Gallinula tenebricosa",
                                 'Gavicalis versicolor versicolor' = 'Gavicalis versicolor',
                                 "Gavicalis virescens forresti" = "Gavicalis virescens",
                                 "Gavicalis virescens sonorus" = "Gavicalis virescens",
                                 "Gavicalis virescens virescens" = "Gavicalis virescens",
                                 "Gelochelidon nilotica affinis" = "Gelochelidon nilotica",
                                 "Gelochelidon nilotica macrotarsa" = "Gelochelidon nilotica",
                                 "Geopelia placida placida" = "Geopelia placida",
                                 'Geopelia humeralis headlandi' = 'Geopelia humeralis',
                                 'Geopelia humeralis humeralis' = 'Geopelia humeralis',
                                 'Geopelia humeralis inexpectata' = 'Geopelia humeralis',
                                 "Geophaps (Geophaps) scripta" = "Geophaps scripta",
                                 "Geophaps (Lophophaps) plumifera" = "Geophaps plumifera",
                                 "Geophaps (Lophophaps) plumifera ferruginea" = "Geophaps plumifera",
                                 "Geophaps (Lophophaps) plumifera leucogaster" = "Geophaps plumifera",
                                 'Geophaps (Geophaps) scripta peninsulae' = 'Geophaps scripta',
                                 'Geophaps (Geophaps) smithii' = 'Geophaps smithii',
                                 'Geophaps (Geophaps) smithii blaauwi' = 'Geophaps smithii',
                                 'Geophaps (Geophaps) smithii smithii' = 'Geophaps smithii',
                                 'Gerygone chloronota chloronota' = 'Gerygone chloronota',
                                 "Gerygone fusca fusca" = "Gerygone fusca",
                                 "Gerygone fusca mungi" = "Gerygone fusca",
                                 'Gerygone magnirostris brunneipectus' = 'Gerygone magnirostris',
                                 'Gerygone magnirostris cairnsensis' = 'Gerygone magnirostris',
                                 'Gerygone magnirostris magnirostris' = 'Gerygone magnirostris',
                                 "Gerygone olivacea olivacea" = "Gerygone olivacea",
                                 'Gerygone olivacea rogersi' = 'Gerygone olivacea',
                                 'Gerygone palpebrosa flavida' = 'Gerygone palpebrosa',
                                 "Glareola (Glareola) maldivarum" = "Glareola maldivarum",
                                 "Gliciphila melanops melanops" = "Gliciphila melanops",
                                 "Glossopsitta" = "Glossopsitta concinna",
                                 "Glossopsitta concinna concinna" = "Glossopsitta concinna",
                                 "Grallina cyanoleuca cyanoleuca" = "Grallina cyanoleuca",
                                 'Gygis alba candida' = 'Gygis alba',
                                 "Gymnorhina" = "Gymnorhina tibicen",
                                 "Gymnorhina tibicen dorsalis" = "Gymnorhina tibicen",
                                 "Gymnorhina tibicen hypoleuca" = "Gymnorhina tibicen",
                                 "Gymnorhina tibicen telonocua" = "Gymnorhina tibicen",
                                 "Gymnorhina tibicen tibicen" = "Gymnorhina tibicen",
                                 "Gymnorhina tibicen tyrannica" = "Gymnorhina tibicen",
                                 'Gymnorhina tibicen eylandtensis' = 'Gymnorhina tibicen',
                                 "Haematopus fuliginosus fuliginosus" = "Haematopus fuliginosus",
                                 'Haematopus fuliginosus opthalmicus' = 'Haematopus fuliginosus',
                                 "Haliaeetus (Pontoaetus) leucogaster" = "Haliaeetus leucoryphus",
                                 'Haliastur indus girrenera' = 'Haliastur indus',
                                 "Hieraaetus (Hieraaetus) morphnoides morphnoides" = "Hieraaetus morphnoides",
                                 "Hieraaetus (Hieraaetus) morphnoides" = "Hieraaetus morphnoides",
                                 "Himantopus himantopus leucocephalus" = "Himantopus himantopus",
                                 "Himantopus himantopus leucocephalus" = "Himantopus himantopus",
                                 "Himantopus" = "Himantopus himantopus",
                                 "Hirundapus caudacutus caudacutus" = "Hirundapus caudacutus",
                                 "Hirundo (Hirundo) neoxena" = "Hirundo neoxena",
                                 "Hirundo (Hirundo) neoxena neoxena" = "Hirundo neoxena",
                                 'Hirundo (Hirundo) neoxena carteri' = 'Hirundo neoxena',
                                 "Hirundo (Hirundo) rustica" = "Hirundo rustica",
                                 "Hirundo (Hirundo) tahitica" = "Hirundo tahitica",
                                 "Hylacola cauta cauta" = "Hylacola cauta",
                                 "Hylacola cauta halmaturina" = "Hylacola cauta",
                                 "Hylacola pyrrhopygia parkeri" = "Hylacola pyrrhopygia",
                                 "Hylacola pyrrhopygia pedleri" = "Hylacola pyrrhopygia",
                                 "Hypotaenidia philippensis mellori" = "Hypotaenidia philippensis",
                                 'Hypotaenidia philippensis tounelieri' = 'Hypotaenidia philippensis',
                                 'Irediparra gallinacea novaehollandiae' = 'Irediparra gallinacea',
                                 'Ixobrychus flavicollis australis' = 'Ixobrychus flavicollis',
                                 'Lalage (Karua) leucomela' = 'Lalage leucomela',
                                 'Lalage (Karua) leucomela yorki' = 'Lalage leucomela',
                                 'Lalage (Karua) leucomela leucomela' = 'Lalage leucomela',
                                 'Lalage (Karua) leucomela rufiventris' = 'Lalage leucomela',
                                 "Lalage (Lalage) tricolor" = "Lalage tricolor",
                                 "Larus dominicanus dominicanus" = "Larus dominicanus",
                                 "Larus pacificus georgii" = "Larus pacificus",
                                 "Larus pacificus pacificus" = "Larus pacificus",
                                 "Lewinia pectoralis pectoralis" = "Lewinia pectoralis",
                                 "Lichenostomus cratitius cratitius" = "Lichenostomus cratitius",
                                 "Lichenostomus cratitius occidentalis" = "Lichenostomus cratitius",
                                 'Lichmera' = 'Lichmera indistincta',
                                 "Lichmera (Lichmera) indistincta" = "Lichmera indistincta",
                                 "Lichmera (Lichmera) indistincta indistincta" = "Lichmera indistincta",
                                 'Lichmera (Lichmera) indistincta ocularis' = 'Lichmera indistincta',
                                 "Limosa lapponica baueri" = "Limosa lapponica",
                                 'Limosa lapponica menzbieri' = 'Limosa lapponica',
                                 "Limosa limosa melanuroides" = "Limosa limosa",
                                 'Lonchura (Munia) castaneothorax castaneothorax' = 'Lonchura castaneothorax',
                                 "Lonchura (Lonchura) punctulata" = "Lonchura punctulata",
                                 "Lonchura (Munia) castaneothorax" = "Lonchura castaneothorax",
                                 "Lophochroa leadbeateri leadbeateri" = "Lophochroa leadbeateri",
                                 "Lophochroa leadbeateri mollis" = "Lophochroa leadbeateri",
                                 "Lugensa" = "Lugensa brevirostris",
                                 'Macropygia' = 'Macropygia phasianella',
                                 'Macropygia (Macropygia) phasianella' = 'Macropygia phasianella',
                                 'Macropygia (Macropygia) phasianella phasianella' = 'Macropygia phasianella',
                                 "Malurus (Leggeornis) amabilis" = "Malurus amabilis",
                                 "Malurus (Leggeornis) assimilis" = "Malurus assimilis",
                                 'Malurus (Leggeornis) assimilis rogersi' = 'Malurus assimilis',
                                 "Malurus (Leggeornis) assimilis assimilis" = "Malurus assimilis",
                                 "Malurus (Leggeornis) elegans" = "Malurus elegans",
                                 "Malurus (Leggeornis) lamberti" = "Malurus lamberti",
                                 "Malurus (Leggeornis) pulcherrimus" = "Malurus pulcherrimus",
                                 "Malurus (Malurus) coronatus" = "Malurus coronatus",
                                 'Malurus (Malurus) coronatus coronatus' = 'Malurus coronatus',
                                 'Malurus (Malurus) coronatus macgillivrayi' = 'Malurus coronatus',
                                 "Malurus (Malurus) cyaneus" = "Malurus cyaneus",
                                 "Malurus (Malurus) cyaneus ashbyi" = "Malurus cyaneus",
                                 "Malurus (Malurus) cyaneus cyaneus" = "Malurus cyaneus",
                                 "Malurus (Malurus) cyaneus cyanochlamys" = "Malurus cyaneus",
                                 "Malurus (Malurus) cyaneus leggei" = "Malurus cyaneus",
                                 "Malurus (Malurus) splendens" = "Malurus splendens",
                                 "Malurus (Malurus) splendens melanotus" = "Malurus splendens",
                                 "Malurus (Malurus) splendens musgravi" = "Malurus splendens",
                                 "Malurus (Malurus) splendens splendens" = "Malurus splendens",
                                 "Malurus (Musciparus) leucopterus" = "Malurus leucopterus",
                                 "Malurus (Musciparus) leucopterus leuconotus" = "Malurus leucopterus",
                                 'Malurus (Musciparus) leucopterus edouardi' = 'Malurus leucopterus',
                                 "Malurus (Musciparus) leucopterus leucopterus" = "Malurus leucopterus",
                                 'Malurus (Musciparus) melanocephalus' = 'Malurus melanocephalus',
                                 'Malurus (Musciparus) melanocephalus cruentatus' = 'Malurus melanocephalus',
                                 'Malurus (Musciparus) melanocephalus melanocephalus' = 'Malurus melanocephalus',
                                 "Manorina (Manorina) melanophrys" = "Manorina melanophrys",
                                 "Manorina (Myzantha) flavigula" = "Manorina flavigula",
                                 "Manorina (Myzantha) flavigula flavigula" = "Manorina flavigula",
                                 'Manorina (Myzantha) flavigula melvillensis' = 'Manorina flavigula',
                                 "Manorina (Myzantha) flavigula wayensis" = "Manorina flavigula",
                                 "Manorina (Myzantha) melanocephala" = "Manorina melanocephala",
                                 "Manorina (Myzantha) melanocephala melanocephala" = "Manorina melanocephala",
                                 "Manorina (Myzantha) melanotis" = "Manorina melanotis",
                                 "Menura (Menura) novaehollandiae" = "Menura novaehollandiae",
                                 'Megapodius (Megapodius) reinwardt' = 'Megapodius reinwardt',
                                 'Megapodius (Megapodius) reinwardt castanonotus' = 'Megapodius reinwardt',
                                 'Megapodius (Megapodius) reinwardt tumulus' = 'Megapodius reinwardt',
                                 'Megapodius (Megapodius) reinwardt reinwardt' = 'Megapodius reinwardt',
                                 'Megapodius (Megapodius) reinwardt yorki' = 'Megapodius reinwardt',
                                 "Melanodryas (Amaurodryas) vittata" = "Melanodryas vittata",
                                 "Melanodryas (Melanodryas) cucullata" = "Melanodryas cucullata",
                                 'Melanodryas (Melanodryas) cucullata melvillensis' = 'Melanodryas cucullata',
                                 "Melanodryas (Melanodryas) cucullata cucullata" = "Melanodryas cucullata",
                                 "Melanodryas (Melanodryas) cucullata westralensis" = "Melanodryas cucullata",
                                 'Meliphaga (Microptilotis) albilineata' = 'Meliphaga albilineata',
                                 'Meliphaga (Microptilotis) fordiana' = 'Meliphaga fordiana',
                                 'Meliphaga (Microptilotis) gracilis' = 'Meliphaga gracilis',
                                 'Meliphaga (Microptilotis) gracilis gracilis' = 'Meliphaga gracilis',
                                 'Meliphaga (Meliphaga) lewinii' = 'Meliphaga lewinii',
                                 'Meliphaga (Meliphaga) lewinii lewinii' = 'Meliphaga lewinii',
                                 'Meliphaga (Meliphaga) notata' = 'Meliphaga notata',
                                 'Meliphaga (Meliphaga) notata notata' = 'Meliphaga notata',
                                 'Melithreptus (Melithreptus) affinis' = 'Melithreptus affinis',
                                 'Melithreptus (Melithreptus) albogularis' = 'Melithreptus albogularis',
                                 'Melithreptus (Melithreptus) albogularis albogularis' = 'Melithreptus albogularis',
                                 'Melithreptus' = 'Melithreptus brevirostris',
                                 'Melithreptus (Eidopsarus) brevirostris' = 'Melithreptus brevirostris',
                                 'Melithreptus (Eidopsarus) brevirostris brevirostris' = 'Melithreptus brevirostris',
                                 'Melithreptus (Melithreptus) chloropsis' = 'Melithreptus chloropsis',
                                 'Melithreptus (Eidopsarus) brevirostris leucogenys' = 'Melithreptus brevirostris',
                                 'Melithreptus (Eidopsarus) brevirostris magnirostris' = 'Melithreptus brevirostris',
                                 'Melithreptus (Eidopsarus) brevirostris pallidiceps' = 'Melithreptus brevirostris',
                                 'Melithreptus (Eidopsarus) gularis' = 'Melithreptus gularis',
                                 'Melithreptus (Eidopsarus) gularis gularis' = 'Melithreptus gularis',
                                 'Melithreptus (Melithreptus) lunatus' = 'Melithreptus lunatus',
                                 'Merops (Merops) ornatus' = 'Merops ornatus',
                                 'Microcarbo' = 'Microcarbo melanoleucos',
                                 'Microcarbo melanoleucos melanoleucos' = 'Microcarbo melanoleucos',
                                 'Microeca (Microeca) fascinans' = 'Microeca fascinans',
                                 'Microeca (Microeca) fascinans assimilis' = 'Microeca fascinans',
                                 'Microeca (Microeca) fascinans fascinans' = 'Microeca fascinans',
                                 'Microeca (Microeca) flavigaster' = 'Microeca flavigaster',
                                 'Microeca (Microeca) flavigaster flavigaster' = 'Microeca flavigaster',
                                 'Microeca (Microeca) flavigaster tormenti' = 'Microeca flavigaster',
                                 'Microeca (Kempiella) griseoceps' = 'Microeca griseoceps',
                                 'Milvus migrans affinis' = 'Milvus migrans',
                                 'Mirafra (Mirafra) javanica' = 'Mirafra javanica',
                                 'Mirafra (Mirafra) javanica melvillensis' = 'Mirafra javanica',
                                 'Mirafra (Mirafra) javanica horsfieldii' = 'Mirafra javanica',
                                 'Mirafra (Mirafra) javanica secunda' = 'Mirafra javanica',
                                 'Mirafra (Mirafra) javanica woodwardi' = 'Mirafra javanica',
                                 'Monarcha (Monarcha) frater' = 'Monarcha frater',
                                 'Monarcha (Monarcha) melanopsis' = 'Monarcha melanopsis',
                                 'Motacilla (Motacilla) alba' = 'Motacilla alba',
                                 'Motacilla (Calobates) cinerea' = 'Motacilla cinerea',
                                 'Motacilla (Budytes) tschutschensis' = 'Motacilla tschutschensis',
                                 'Motacilla (Budytes) tschutschensis tschutschensis' = 'Motacilla tschutschensis',
                                 'Myiagra (Piezorhynchus) alecto' = 'Myiagra alecto',
                                 'Myiagra (Piezorhynchus) alecto melvillensis' = 'Myiagra alecto',
                                 'Myiagra (Piezorhynchus) alecto wardelli' = 'Myiagra alecto',
                                 'Myiagra (Myiagra) cyanoleuca' = 'Myiagra cyanoleuca',
                                 'Myiagra (Seisura) inquieta' = 'Myiagra inquieta',
                                 'Myiagra (Seisura) nana' = 'Myiagra nana',
                                 'Myiagra (Myiagra) rubecula' = 'Myiagra rubecula',
                                 'Myiagra (Myiagra) rubecula concinna' = 'Myiagra rubecula',
                                 'Myiagra (Myiagra) rubecula okyri' = 'Myiagra rubecula',
                                 'Myiagra (Myiagra) rubecula rubecula' = 'Myiagra rubecula',
                                 'Myiagra (Myiagra) rubecula papuana' = 'Myiagra rubecula',
                                 'Myiagra (Myiagra) rubecula yorki' = 'Myiagra rubecula',
                                 'Myiagra (Myiagra) ruficollis' = 'Myiagra ruficollis',
                                 'Myiagra (Myiagra) ruficollis mimikae' = 'Myiagra ruficollis', 
                                 'Myzomela (Myzomela) erythrocephala' = 'Myzomela erythrocephala',
                                 'Myzomela (Myzomela) erythrocephala erythrocephala' = 'Myzomela erythrocephala',
                                 'Myzomela (Myzomela) erythrocephala infuscata' = 'Myzomela erythrocephala',
                                 'Myzomela (Cosmeteira) obscura' = 'Myzomela obscura',
                                 'Myzomela (Cosmeteira) obscura harterti' = 'Myzomela obscura',
                                 'Myzomela (Myzomela) sanguinolenta' = 'Myzomela sanguinolenta',
                                 'Myzomela (Myzomela) sanguinolenta sanguinolenta' = 'Myzomela sanguinolenta',
                                 'Nectarinia (Cyrtostomus) jugularis' = 'Nectarinia jugularis',
                                 'Nectarinia (Cyrtostomus) jugularis frenata' = 'Nectarinia jugularis',
                                 'Neochmia (Neochmia) phaeton' = 'Neochmia phaeton',
                                 'Neochmia (Neochmia) phaeton phaeton' = 'Neochmia phaeton',
                                 'Neochmia (Neochmia) ruficauda clarescens' = 'Neochmia ruficauda',
                                 'Neochmia (Aegintha) temporalis' = 'Neochmia temporalis',
                                 'Neochmia (Aegintha) temporalis temporalis' = 'Neochmia temporalis',
                                 'Neophema (Neonanodes) chrysogaster' = 'Neophema chrysogaster',
                                 'Neophema (Neonanodes) chrysostoma' = 'Neophema chrysostoma',
                                 'Neophema (Neonanodes) elegans' = 'Neophema elegans',
                                 'Neophema (Neonanodes) elegans elegans' = 'Neophema elegans',
                                 'Neophema (Neonanodes) petrophila' = 'Neophema petrophila',
                                 'Neophema (Neonanodes) petrophila zietzi' = 'Neophema petrophila',
                                 'Neophema (Neonanodes) petrophila petrophila' = 'Neophema petrophila',
                                 'Neophema (Neophema) pulchella' = 'Neophema pulchella',
                                 'Neophema (Neophema) splendida' = 'Neophema splendida',
                                 'Neosericornis citreogularis citreogularis' = 'Neosericornis citreogularis',
                                 'Nesoptilotis leucotis depauperata' = 'Nesoptilotis leucotis',
                                 'Nesoptilotis leucotis leucotis' = 'Nesoptilotis leucotis',
                                 'Nesoptilotis leucotis novaenorciae' = 'Nesoptilotis leucotis',
                                 'Nesoptilotis leucotis schoddei' = 'Nesoptilotis leucotis',
                                 'Nesoptilotis leucotis thomasi' = 'Nesoptilotis leucotis',
                                 'Nettapus (Cheniscus) coromandelianus' = 'Nettapus coromandelianus',
                                 'Nettapus (Cheniscus) pulchellus' = 'Nettapus pulchellus',
                                 'Ninox (Ninox) boobook' = 'Ninox boobook',
                                 'Ninox (Ninox) boobook boobook' = 'Ninox boobook',
                                 'Ninox (Ninox) boobook halmaturina' = 'Ninox boobook',
                                 'Ninox (Ninox) boobook ocellata' = 'Ninox boobook',
                                 'Ninox (Hieracoglaux) connivens' = 'Ninox connivens',
                                 'Ninox (Hieracoglaux) connivens connivens' = 'Ninox connivens',
                                 'Ninox (Hieracoglaux) connivens peninsularis' = 'Ninox connivens',
                                 'Ninox (Ninox) novaeseelandiae' = 'Ninox novaeseelandiae',
                                 'Ninox (Ninox) novaeseelandiae albaria' = 'Ninox novaeseelandiae',
                                 'Ninox (Rhabdoglaux) rufa' = 'Ninox rufa',
                                 'Ninox (Rhabdoglaux) rufa queenslandica' = 'Ninox rufa',
                                 'Ninox (Rhabdoglaux) strenua' = 'Ninox strenua',
                                 'Numenius (Numenius) madagascariensis' = 'Numenius madagascariensis',
                                 'Numenius (Mesoscolopax) minutus' = 'Numenius minutus',
                                 'Numenius (Phaeopus) phaeopus' = 'Numenius phaeopus',
                                 'Numenius (Phaeopus) phaeopus variegatus' = 'Numenius phaeopus',
                                 'Nycticorax caledonicus australasiae' = 'Nycticorax caledonicus',
                                 'Oceanites' = 'Oceanites oceanicus',
                                 'Oceanites oceanicus oceanicus' = 'Oceanites oceanicus',
                                 'Ocyphaps' = 'Ocyphaps lophotes',
                                 'Ocyphaps lophotes lophotes' = 'Ocyphaps lophotes',
                                 'Onychoprion anaethetus anaethetus' = 'Onychoprion anaethetus',
                                 'Onychoprion fuscatus serrata' = 'Onychoprion fuscatus',
                                 'Oreoica' = 'Oreoica gutturalis',
                                 'Oreoica gutturalis pallescens' = 'Oreoica gutturalis',
                                 'Oreoica gutturalis gutturalis' = 'Oreoica gutturalis',
                                 'Oriolus (Mimeta) flavocinctus' = 'Oriolus flavocinctus',
                                 'Oriolus (Mimeta) flavocinctus flavocinctus' = 'Oriolus flavocinctus',
                                 'Oriolus (Mimeta) flavocinctus tiwi' = 'Oriolus flavocinctus',
                                 'Oriolus (Mimeta) sagittatus' = 'Oriolus sagittatus',
                                 'Oriolus (Mimeta) sagittatus affinis' = 'Oriolus sagittatus',
                                 'Oriolus (Mimeta) sagittatus sagittatus' = 'Oriolus sagittatus',
                                 'Oriolus (Mimeta) sagittatus grisescens' = 'Oriolus sagittatus',
                                 'Pachycephala (Timixos) inornata' = 'Pachycephala inornata',
                                 'Pachycephala (Alisterornis) lanioides' = 'Pachycephala lanioides',
                                 'Pachycephala (Pachycephala) melanura' = 'Pachycephala melanura',
                                 'Pachycephala (Pachycephala) melanura melanura' = 'Pachycephala melanura',
                                 'Pachycephala (Pachycephala) melanura robusta' = 'Pachycephala melanura',
                                 'Pachycephala (Timixos) olivacea' = 'Pachycephala olivacea',
                                 'Pachycephala (Timixos) olivacea hesperus' = 'Pachycephala olivacea',
                                 'Pachycephala (Timixos) olivacea olivacea' = 'Pachycephala olivacea',
                                 'Pachycephala (Pachycephala) pectoralis' = 'Pachycephala pectoralis',
                                 'Pachycephala (Pachycephala) pectoralis fuliginosa' = 'Pachycephala pectoralis',
                                 'Pachycephala (Pachycephala) pectoralis contempta' = 'Pachycephala pectoralis',
                                 'Pachycephala (Pachycephala) pectoralis pectoralis' = 'Pachycephala pectoralis',
                                 'Pachycephala (Pachycephala) pectoralis youngi' = 'Pachycephala pectoralis',
                                 'Pachycephala (Alisterornis) rufiventris' = 'Pachycephala rufiventris',
                                 'Pachycephala (Alisterornis) rufiventris falcata' = 'Pachycephala rufiventris',
                                 'Pachycephala (Alisterornis) rufiventris rufiventris' = 'Pachycephala rufiventris',
                                 'Pachycephala (Alisterornis) rufiventris minor' = 'Pachycephala rufiventris',
                                 'Pachycephala (Alisterornis) rufiventris pallida' = 'Pachycephala rufiventris',
                                 'Pachycephala (Timixos) rufogularis' = 'Pachycephala rufogularis',
                                 'Pachycephala (Mattingleya) simplex' = 'Pachycephala simplex',
                                 'Pachycephala (Mattingleya) simplex peninsulae' = 'Pachycephala simplex',
                                 'Pachycephala (Mattingleya) simplex simplex' = 'Pachycephala simplex',
                                 'Pachyptila turtur turtur' = 'Pachyptila turtur',
                                 'Pandion haliaetus cristatus' = 'Pandion haliaetus',
                                 'Pardalotus (Pardalotus) punctatus' = 'Pardalotus punctatus',
                                 'Pardalotus (Pardalotus) punctatus punctatus' = 'Pardalotus punctatus',
                                 'Pardalotus (Pardalotus) punctatus xanthopyge' = 'Pardalotus punctatus',
                                 'Pardalotus (Pardalotinus) rubricatus' = 'Pardalotus rubricatus',
                                 'Pardalotus (Pardalotinus) striatus' = 'Pardalotus striatus',
                                 'Pardalotus (Pardalotinus) striatus melvillensis' = 'Pardalotus striatus',
                                 'Pardalotus (Pardalotinus) striatus ornatus' = 'Pardalotus striatus',
                                 'Pardalotus (Pardalotinus) striatus melanocephalus' = 'Pardalotus striatus',
                                 'Pardalotus (Pardalotinus) striatus uropygialis' = 'Pardalotus striatus',
                                 'Pardalotus (Pardalotinus) striatus striatus' = 'Pardalotus striatus',
                                 'Pardalotus (Pardalotinus) striatus substriatus' = 'Pardalotus striatus',
                                 'Peneothello (Peneoenanthe)' = 'Peneothello pulverulenta',
                                 'Peneothello (Peneoenanthe) pulverulenta' = 'Peneothello pulverulenta',
                                 'Pelagodroma marina dulciae' = 'Pelagodroma marina',
                                 'Pelecanoides urinatrix urinatrix' = 'Pelecanoides urinatrix',
                                 'Petrochelidon (Petrochelidon) ariel' = 'Petrochelidon ariel',
                                 'Petrochelidon (Hylochelidon) nigricans' = 'Petrochelidon nigricans',
                                 'Petrochelidon (Hylochelidon) nigricans neglecta' = 'Petrochelidon nigricans',
                                 'Petrochelidon (Hylochelidon) nigricans nigricans' = 'Petrochelidon nigricans',
                                 'Petroica (Petroica) boodang' = 'Petroica boodang',
                                 'Petroica (Petroica) boodang boodang' = 'Petroica boodang',
                                 'Petroica (Petroica) boodang campbelli' = 'Petroica boodang',
                                 'Petroica (Petroica) boodang leggii' = 'Petroica boodang',
                                 'Petroica (Petroica) goodenovii' = 'Petroica goodenovii',
                                 'Petroica (Petroica) multicolor' = 'Petroica multicolor',
                                 'Petroica (Littlera) phoenicea' = 'Petroica phoenicea',
                                 'Petroica (Erythrodryas) rodinogaster' = 'Petroica rodinogaster',
                                 'Petroica (Erythrodryas) rodinogaster inexpectata' = 'Petroica rodinogaster',
                                 'Petroica (Erythrodryas) rosea' = 'Petroica rosea',
                                 'Petrophassa albipennis albipennis' = 'Petrophassa albipennis',
                                 'Pezoporus wallicus wallicus' = 'Pezoporus wallicus',
                                 'Phaethon lepturus dorotheae' = 'Phaethon lepturus',
                                 'Phaethon rubricauda roseotinctus' = 'Phaethon rubricauda',
                                 'Phaethon rubricauda westralis' = 'Phaethon rubricauda',
                                 'Phalacrocorax (Phalacrocorax) carbo' = 'Phalacrocorax carbo',
                                 'Phalacrocorax (Phalacrocorax) carbo novaehollandiae' = 'Phalacrocorax carbo',
                                 'Phalacrocorax (Anacarbo) fuscescens' = 'Phalacrocorax fuscescens',
                                 'Phalacrocorax (Phalacrocorax) sulcirostris' = 'Phalacrocorax sulcirostris',
                                 'Phalacrocorax (Phalacrocorax) varius' = 'Phalacrocorax varius',
                                 'Phalacrocorax (Phalacrocorax) varius hypoleucos' = 'Phalacrocorax varius',
                                 'Phaps (Phaps) chalcoptera' = 'Phaps chalcoptera',
                                 'Phaps (Phaps) elegans' = 'Phaps elegans',
                                 'Phaps (Phaps) elegans occidentalis' = 'Phaps elegans',
                                 'Phaps (Phaps) elegans elegans' = 'Phaps elegans',
                                 'Phaps (Histriophaps) histrionica' = 'Phaps histrionica',
                                 'Philemon (Philemon) argenticeps' = 'Philemon argenticeps',
                                 'Philemon (Philemon) argenticeps argenticeps' = 'Philemon argenticeps',
                                 'Philemon (Philemon) buceroides gordoni' = 'Philemon buceroides',
                                 'Philemon (Philemon) buceroides' = 'Philemon buceroides',
                                 'Philemon (Philemon) buceroides yorki' = 'Philemon buceroides',
                                 'Philemon (Microphilemon) citreogularis sordidus' = 'Philemon citreogularis',
                                 'Philemon (Microphilemon) citreogularis' = 'Philemon citreogularis',
                                 'Philemon (Microphilemon) citreogularis citreogularis' = 'Philemon citreogularis',
                                 'Philemon (Tropidorhynchus) corniculatus' = 'Philemon corniculatus',
                                 'Philemon (Tropidorhynchus) corniculatus monachus' = 'Philemon corniculatus',
                                 'Philemon (Tropidorhynchus) corniculatus corniculatus' = 'Philemon corniculatus',
                                 'Phylidonyris (Meliornis) niger' = 'Phylidonyris niger',
                                 'Phylidonyris (Meliornis) novaehollandiae' = 'Phylidonyris novaehollandiae',
                                 'Phylidonyris (Meliornis) novaehollandiae campbelli' = 'Phylidonyris novaehollandiae',
                                 'Phylidonyris (Meliornis) niger niger' = 'Phylidonyris niger',
                                 'Phylidonyris (Meliornis) novaehollandiae novaehollandiae' = 'Phylidonyris novaehollandiae',
                                 'Phylidonyris (Phylidonyris)' = 'Phylidonyris pyrrhopterus',
                                 'Phylidonyris (Phylidonyris) pyrrhopterus' = 'Phylidonyris pyrrhopterus',
                                 'Phylidonyris (Phylidonyris) pyrrhopterus halmaturinus' = 'Phylidonyris pyrrhopterus',
                                 'Phylidonyris (Phylidonyris) pyrrhopterus pyrrhopterus' = 'Phylidonyris pyrrhopterus',
                                 'Phylloscopus' = 'Phylloscopus borealis',
                                 'Phylloscopus (Acanthopneuste) borealis' = 'Phylloscopus borealis',
                                 'Pitta (Erythropitta) erythrogaster' = 'Pitta erythrogaster',
                                 'Pitta (Pitta) iris' = 'Pitta iris',
                                 'Pitta (Pitta) iris johnstoneiana' = 'Pitta iris',
                                 'Pitta (Pitta) iris iris' = 'Pitta iris',
                                 'Pitta (Pitta) versicolor' = 'Pitta versicolor',
                                 'Pitta (Pitta) versicolor simillima' = 'Pitta versicolor',
                                 'Pitta (Pitta) versicolor versicolor' = 'Pitta versicolor',
                                 'Platalea (Platibis) flavipes' = 'Platalea flavipes',
                                 'Platalea (Platalea) regia' = 'Platalea regia',
                                 'Platycercus (Violania) adscitus' = 'Platycercus adscitus',
                                 'Platycercus (Violania) adscitus palliceps' = 'Platycercus adscitus',
                                 'Platycercus (Platycercus) caledonicus' = 'Platycercus caledonicus',
                                 'Platycercus (Platycercus) elegans' = 'Platycercus elegans',
                                 'Platycercus (Platycercus) elegans elegans' = 'Platycercus elegans',
                                 'Platycercus (Platycercus) elegans flaveolus' = 'Platycercus elegans',
                                 'Platycercus (Platycercus) elegans fleurieuensis' = 'Platycercus elegans',
                                 'Platycercus (Platycercus) elegans melanopterus' = 'Platycercus elegans',
                                 'Platycercus (Platycercus) elegans subadelaidae' = 'Platycercus elegans',
                                 'Platycercus (Violania) eximius' = 'Platycercus eximius',
                                 'Platycercus (Violania) eximius eximius' = 'Platycercus eximius',
                                 'Platycercus (Violania) icterotis' = 'Platycercus icterotis',
                                 'Platycercus (Violania) venustus' = 'Platycercus venustus',
                                 'Platycercus (Violania) venustus venustus' = 'Platycercus venustus',
                                 'Pluvialis squatarola squatarola' = 'Pluvialis squatarola',
                                 'Podargus ocellatus plumiferus' = 'Podargus ocellatus',
                                 'Podargus strigoides brachypterus' = 'Podargus strigoides',
                                 'Podargus strigoides strigoides' = 'Podargus strigoides',
                                 'Podargus strigoides phalaenoides' = 'Podargus strigoides',
                                 'Podiceps' = 'Podiceps cristatus',
                                 'Podiceps cristatus australis' = 'Podiceps cristatus',
                                 'Poecilodryas (Poecilodryas) cerviniventris' = 'Poecilodryas cerviniventris',
                                 'Poecilodryas (Poecilodryas) superciliosa' = 'Poecilodryas superciliosa',
                                 'Poephila (Poephila) acuticauda' = 'Poephila acuticauda',
                                 'Poephila (Neopoephila) personata' = 'Poephila personata',
                                 'Poephila (Neopoephila) personata personata' = 'Poephila personata',
                                 'Polytelis anthopeplus monarchoides' = 'Polytelis anthopeplus',
                                 'Pomatostomus (Morganornis) ruficeps' = 'Pomatostomus ruficeps',
                                 'Pomatostomus (Morganornis) superciliosus' = 'Pomatostomus superciliosus',
                                 'Pomatostomus (Morganornis) superciliosus ashbyi' = 'Pomatostomus superciliosus',
                                 'Pomatostomus (Morganornis) superciliosus centralis' = 'Pomatostomus superciliosus',
                                 'Pomatostomus (Morganornis) superciliosus gilgandra' = 'Pomatostomus superciliosus',
                                 'Pomatostomus (Morganornis) superciliosus superciliosus' = 'Pomatostomus superciliosus',
                                 'Pomatostomus (Pomatostomus) temporalis' = 'Pomatostomus temporalis',
                                 'Pomatostomus (Pomatostomus) temporalis temporalis' = 'Pomatostomus temporalis',
                                 'Pomatostomus (Pomatostomus) temporalis rubeculus' = 'Pomatostomus temporalis',
                                 'Poodytes gramineus goulburni' = 'Poodytes gramineus',
                                 'Porphyrio (Notornis) albus' = 'Porphyrio albus',
                                 'Porphyrio (Porphyrio) porphyrio' = 'Porphyrio porphyrio',
                                 'Porphyrio (Porphyrio) porphyrio melanotus' = 'Porphyrio porphyrio',
                                 'Porzana' = 'Porzana fluminea',
                                 'Porzana (Porzana)' = 'Porzana fluminea',
                                 'Porzana (Porzana) fluminea' = 'Porzana fluminea',
                                 'Probosciger' = 'Probosciger aterrimus',
                                 'Probosciger aterrimus macgillivrayi' = 'Probosciger aterrimus',
                                 'Procellaria (Procellaria) aequinoctialis' = 'Procellaria aequinoctialis',
                                 'Procellaria (Procellaria) aequinoctialis aequinoctialis' = 'Procellaria aequinoctialis',
                                 'Procellaria (Adamastor) cinerea' = 'Procellaria cinerea',
                                 'Procellaria (Procellaria) parkinsoni' = 'Procellaria parkinsoni',
                                 'Procellaria (Procellaria) westlandica' = 'Procellaria westlandica',
                                 'Psephotus' = 'Psephotus haematonotus',
                                 'Pseudobulweria rostrata rostrata' = 'Pseudobulweria rostrata',
                                 'Psephotus haematonotus haematonotus' = 'Psephotus haematonotus',
                                 'Psitteuteles' = 'Psitteuteles versicolor',
                                 'Psophodes (Sphenostoma) cristatus' = 'Psophodes cristatus',
                                 'Psophodes (Phodopses) leucogaster' = 'Psophodes leucogaster',
                                 'Psophodes (Phodopses) leucogaster lashmari' = 'Psophodes leucogaster',
                                 'Psophodes (Phodopses) leucogaster leucogaster' = 'Psophodes leucogaster',
                                 'Psophodes (Phodopses) nigrogularis' = 'Psophodes nigrogularis',
                                 'Psophodes (Phodopses) nigrogularis nigrogularis' = 'Psophodes nigrogularis',
                                 'Psophodes (Sphenostoma) occidentalis' = 'Psophodes occidentalis',
                                 'Psophodes (Psophodes) olivaceus' = 'Psophodes olivaceus',
                                 'Psophodes (Psophodes) olivaceus lateralis' = 'Psophodes olivaceus',
                                 'Pterodroma (Aestrelata) cervicalis' = 'Pterodroma cervicalis',
                                 'Pterodroma (Pterodroma) gouldi' = 'Pterodroma gouldi',
                                 'Pterodroma (Hallstroma) heraldica' = 'Pterodroma heraldica',
                                 'Pterodroma (Pterodroma) lessonii' = 'Pterodroma lessonii',
                                 'Pterodroma (Cookilaria) leucoptera' = 'Pterodroma leucoptera',
                                 'Pterodroma (Pterodroma) macroptera' = 'Pterodroma macroptera',
                                 'Pterodroma (Hallstroma) neglecta' = 'Pterodroma neglecta',
                                 'Pterodroma (Hallstroma) neglecta neglecta' = 'Pterodroma neglecta',
                                 'Pterodroma (Cookilaria) nigripennis' = 'Pterodroma nigripennis',
                                 'Pterodroma (Pterodroma) solandri' = 'Pterodroma solandri',
                                 'Ptilinopus magnificus assimilis' = 'Ptilinopus magnificus',
                                 'Ptilinopus regina ewingii' = 'Ptilinopus regina',
                                 'Ptilinopus regina regina' = 'Ptilinopus regina',
                                 'Ptilinopus superbus superbus' = 'Ptilinopus superbus',
                                 'Ptiloris (Craspedophora) magnificus' = 'Ptiloris magnificus',
                                 'Ptiloris (Ptiloris) paradiseus' = 'Ptiloris paradiseus',
                                 'Ptiloris (Ptiloris) victoriae' = 'Ptiloris victoriae',
                                 'Ptilotula penicillata leilavalensis' = 'Ptilotula penicillata',
                                 'Ptilotula penicillata penicillata' = 'Ptilotula penicillata',
                                 'Ptilotula plumula graingeri' = 'Ptilotula plumula',
                                 'Ptilotula plumula plumula' = 'Ptilotula plumula',
                                 'Puffinus (Puffinus) assimilis' = 'Puffinus assimilis',
                                 'Puffinus (Puffinus) assimilis assimilis' = 'Puffinus assimilis',
                                 'Puffinus (Puffinus) assimilis tunneyi' = 'Puffinus assimilis',
                                 'Puffinus (Puffinus) gavia' = 'Puffinus gavia',
                                 'Puffinus (Puffinus) huttoni' = 'Puffinus huttoni',
                                 'Pycnonotus (Pycnonotus) jocosus' = 'Pycnonotus jocosus',
                                 'Radjah radjah rufitergum' = 'Radjah radjah',
                                 'Rallina (Rallina) tricolor' = 'Rallina tricolor',
                                 'Recurvirostra' = 'Recurvirostra novaehollandiae',
                                 'Rhipidura (Rhipidura) albiscapa' = 'Rhipidura albiscapa',
                                 'Rhipidura (Rhipidura) albiscapa albiscapa' = 'Rhipidura albiscapa',
                                 'Rhipidura (Rhipidura) albiscapa alisteri' = 'Rhipidura albiscapa',
                                 'Rhipidura (Rhipidura) albiscapa preissi' = 'Rhipidura albiscapa',
                                 'Rhipidura (Howeavis) dryas' = 'Rhipidura dryas',
                                 'Rhipidura (Howeavis) dryas dryas' = 'Rhipidura dryas',
                                 'Rhipidura (Rhipidura) fuliginosa' = 'Rhipidura fuliginosa',
                                 'Rhipidura (Rhipidura) fuliginosa cervina' = 'Rhipidura fuliginosa',
                                 'Rhipidura (Sauloprocta) leucophrys' = 'Rhipidura leucophrys',
                                 'Rhipidura (Sauloprocta) leucophrys leucophrys' = 'Rhipidura leucophrys',
                                 'Rhipidura (Rhipidura) phasiana' = 'Rhipidura phasiana',
                                 'Rhipidura (Howeavis) rufifrons' = 'Rhipidura rufifrons',
                                 'Rhipidura (Howeavis) rufifrons intermedia' = 'Rhipidura rufifrons',
                                 'Rhipidura (Howeavis) rufifrons rufifrons' = 'Rhipidura rufifrons',
                                 'Rhipidura (Setosura) rufiventris' = 'Rhipidura rufiventris',
                                 'Rhipidura (Setosura) rufiventris isura' = 'Rhipidura rufiventris',
                                 'Scythrops novaehollandiae novaehollandiae' = 'Scythrops novaehollandiae',
                                 'Sericornis (Arfakornis) beccarii' = 'Sericornis beccarii',
                                 'Sericornis (Sericornis) frontalis' = 'Sericornis frontalis',
                                 'Sericornis (Sericornis) frontalis ashbyi' = 'Sericornis frontalis',
                                 'Sericornis (Sericornis) frontalis balstoni' = 'Sericornis frontalis',
                                 'Sericornis (Sericornis) frontalis frontalis' = 'Sericornis frontalis',
                                 'Sericornis (Sericornis) frontalis maculatus' = 'Sericornis frontalis',
                                 'Sericornis (Sericornis) frontalis mellori' = 'Sericornis frontalis',
                                 'Sericornis (Sericornis) frontalis rosinae' = 'Sericornis frontalis',
                                 'Sericornis (Arfakornis) magnirostra' = 'Sericornis magnirostra',
                                 'Sericornis (Arfakornis) magnirostra magnirostra' = 'Sericornis magnirostra',
                                 'Sericulus (Sericulus) chrysocephalus' = 'Sericulus chrysocephalus',
                                 'Smicrornis brevirostris brevirostris' = 'Smicrornis brevirostris',
                                 'Smicrornis brevirostris occidentalis' = 'Smicrornis brevirostris',
                                 'Smicrornis' = 'Smicrornis brevirostris',
                                 'Sphecotheres' = 'Sphecotheres vieilloti',
                                 'Sphecotheres vieilloti ashbyi' = 'Sphecotheres vieilloti',
                                 'Sphecotheres vieilloti flaviventris' = 'Sphecotheres vieilloti',
                                 'Sphecotheres vieilloti vieilloti' = 'Sphecotheres vieilloti',
                                 'Spilopelia chinensis tigrina' = 'Spilopelia chinensis',
                                 'Stagonopleura (Zonaeginthus) bella' = 'Stagonopleura bella',
                                 'Stagonopleura (Zonaeginthus) bella interposita' = 'Stagonopleura bella',
                                 'Stagonopleura (Zonaeginthus) bella samueli' = 'Stagonopleura bella',
                                 'Stagonopleura (Stagonopleura) guttata' = 'Stagonopleura guttata',
                                 'Stagonopleura (Zonaeginthus) oculata' = 'Stagonopleura oculata',
                                 'Stercorarius antarcticus lonnbergi' = 'Stercorarius antarcticus',
                                 'Sterna (Sterna) dougallii' = 'Sterna dougallii',
                                 'Sterna (Sterna) dougallii bangsi' = 'Sterna dougallii',
                                 'Sterna (Sterna) dougallii gracilis' = 'Sterna dougallii',
                                 'Sterna (Sterna) hirundo' = 'Sterna hirundo',
                                 'Sterna (Sterna) hirundo longipennis' = 'Sterna hirundo',
                                 'Sterna (Sterna) paradisaea' = 'Sterna paradisaea',
                                 'Sterna (Sterna) striata' = 'Sterna striata',
                                 'Sterna (Gygisterna) sumatrana' = 'Sterna sumatrana',
                                 'Sterna (Gygisterna) sumatrana sumatrana' = 'Sterna sumatrana',
                                 'Sterna (Sterna) vittata' = 'Sterna vittata',
                                 'Sternula' = 'Sternula albifrons',
                                 'Sternula albifrons sinensis' = 'Sternula albifrons',
                                 'Sternula nereis nereis' = 'Sternula nereis',
                                 'Sternula nereis exsul' = 'Sternula nereis',
                                 'Stipiturus malachurus halmaturinus' = 'Stipiturus malachurus',
                                 'Stipiturus malachurus intermedius' = 'Stipiturus malachurus',
                                 'Stipiturus malachurus parimeda' = 'Stipiturus malachurus',
                                 'Stipiturus malachurus polionotum' = 'Stipiturus malachurus',
                                 'Stipiturus malachurus hartogi' = 'Stipiturus malachurus',
                                 'Stizoptera bichenovii annulosa' = 'Stizoptera bichenovii',
                                 'Strepera (Strepera) fuliginosa' = 'Strepera fuliginosa',
                                 'Strepera (Strepera) graculina crissalis' = 'Strepera graculina',
                                 'Strepera (Strepera) graculina graculina' = 'Strepera graculina',
                                 'Strepera (Strepera) graculina' = 'Strepera graculina',
                                 'Strepera (Strepera) graculina robinsoni' = 'Strepera graculina',
                                 'Strepera (Neostrepera) versicolor' = 'Strepera versicolor',
                                 'Strepera (Neostrepera) versicolor halmaturina' = 'Strepera versicolor',
                                 'Strepera (Neostrepera) versicolor intermedia' = 'Strepera versicolor',
                                 'Strepera (Neostrepera) versicolor melanoptera' = 'Strepera versicolor',
                                 'Strepera (Neostrepera) versicolor versicolor' = 'Strepera versicolor',
                                 'Struthidea cinerea cinerea' = 'Struthidea cinerea',
                                 'Sula dactylatra personata' = 'Sula dactylatra',
                                 'Sula dactylatra tasmani' = 'Sula dactylatra',
                                 'Sula leucogaster plotus' = 'Sula leucogaster',
                                 'Sula sula rubripes' = 'Sula sula',
                                 'Symposiachrus' = 'Symposiachrus trivirgatus',
                                 'Symposiachrus trivirgatus albiventris' = 'Symposiachrus trivirgatus',
                                 'Synoicus chinensis victoriae' = 'Synoicus chinensis',
                                 'Synoicus ypsilophora australis' = 'Synoicus ypsilophora',
                                 'Synoicus ypsilophora ypsilophora' = 'Synoicus ypsilophora',
                                 'Tachybaptus' = 'Tachybaptus novaehollandiae',
                                 'Tachybaptus novaehollandiae novaehollandiae' = 'Tachybaptus novaehollandiae',
                                 'Tadorna (Casarca) tadornoides' = 'Tadorna tadornoides',
                                 'Taeniopygia' = 'Taeniopygia guttata',
                                 'Taeniopygia guttata castanotis' = 'Taeniopygia guttata',
                                 'Tanysiptera (Uralcyon) sylvia' = 'Tanysiptera sylvia',
                                 'Tanysiptera (Uralcyon) sylvia sylvia' = 'Tanysiptera sylvia',
                                 'Thalassarche bulleri bulleri' = 'Thalassarche bulleri',
                                 'Thalassarche cauta cauta' = 'Thalassarche cauta',
                                 'Thalasseus bengalensis torresii' = 'Thalasseus bengalensis',
                                 'Thalasseus bergii cristatus' = 'Thalasseus bergii',
                                 'Thinornis' = 'Thinornis cucullatus',
                                 'Thinornis cucullatus cucullatus' = 'Thinornis cucullatus',
                                 'Threskiornis moluccus moluccus' = 'Threskiornis moluccus',
                                 'Todiramphus (Todiramphus) chloris sordidus' = 'Todiramphus chloris',
                                 'Todiramphus (Todiramphus) chloris' = 'Todiramphus chloris',
                                 'Todiramphus (Lazulena) macleayii' = 'Todiramphus macleayii',
                                 'Todiramphus (Lazulena) macleayii incinctus' = 'Todiramphus macleayii',
                                 'Todiramphus (Cyanalcyon) pyrrhopygius' = 'Todiramphus pyrrhopygius',
                                 'Todiramphus (Todiramphus) sanctus' = 'Todiramphus sanctus',
                                 'Todiramphus (Todiramphus) sanctus sanctus' = 'Todiramphus sanctus',
                                 'Todiramphus (Todiramphus) sanctus vagans' = 'Todiramphus sanctus',
                                 'Tregellasia capito capito' = 'Tregellasia capito',
                                 "Trichoglossus" = 'Trichoglossus haematodus',
                                 'Trichoglossus haematodus moluccanus' = 'Trichoglossus haematodus',
                                 'Trichoglossus haematodus rubritorquis' = 'Trichoglossus haematodus',
                                 'Tringa (Heteroscelus) brevipes' = 'Tringa brevipes',
                                 'Tringa (Rhyacophilus) glareola' = 'Tringa glareola',
                                 'Tringa (Heteroscelus) incana' = 'Tringa incana',
                                 'Tringa (Glottis) nebularia' = 'Tringa nebularia',
                                 'Tringa (Rhyacophilus) stagnatilis' = 'Tringa stagnatilis',
                                 'Tringa (Totanus) totanus' = 'Tringa totanus',
                                 'Turdus merula merula' = 'Turdus merula',
                                 'Turdus poliocephalus poliocephalus' = 'Turdus poliocephalus',
                                 'Turdus poliocephalus vinitinctus' = 'Turdus poliocephalus',
                                 'Turnix (Austroturnix) castanotus' = 'Turnix castanotus',
                                 'Turnix (Ortygodes) maculosus' = 'Turnix maculosus',
                                 'Turnix (Austroturnix) melanogaster' = 'Turnix melanogaster',
                                 'Turnix (Ortygodes) maculosus melanotus' = 'Turnix maculosus',
                                 'Turnix (Austroturnix) varius' = 'Turnix varius',
                                 'Turnix (Austroturnix) varius varius' = 'Turnix varius',
                                 'Turnix (Alphaturnia) velox' = 'Turnix velox',
                                 'Tyto javanica delicatula' = 'Tyto javanica',
                                 'Tyto novaehollandiae castanops' = 'Tyto novaehollandiae',
                                 'Tyto novaehollandiae kimberli' = 'Tyto novaehollandiae',
                                 'Tyto novaehollandiae melvillensis' = 'Tyto novaehollandiae',
                                 'Tyto novaehollandiae novaehollandiae' = 'Tyto novaehollandiae',
                                 'Tyto tenebricosa tenebricosa' = 'Tyto tenebricosa',
                                 'Vanellus (Lobipluvia) miles' = 'Vanellus miles',
                                 'Vanellus (Lobipluvia) miles miles' = 'Vanellus miles',
                                 'Vanellus (Lobipluvia) miles novaehollandiae' = 'Vanellus miles',
                                 'Vanellus (Lobivanellus) tricolor' = 'Vanellus tricolor',
                                 'Xenus' = 'Xenus cinereus',
                                 'Zanda funerea whiteae' = 'Zanda funerea',
                                 'Zanda funerea xanthanota' = 'Zanda funerea',
                                 'Zapornia pusilla palustris' = 'Zapornia pusilla',
                                 'Zoothera (Zoothera) heinei' = 'Zoothera heinei',
                                 'Zoothera (Zoothera) lunulata' = 'Zoothera lunulata',
                                 'Zoothera (Zoothera) lunulata halmaturina' = 'Zoothera lunulata',
                                 'Zoothera (Zoothera) lunulata lunulata' = 'Zoothera lunulata',
                                 'Zosterops lateralis chloronotus' = 'Zosterops lateralis',
                                 'Zosterops lateralis chlorocephalus' = 'Zosterops lateralis',
                                 'Zosterops lateralis cornwalli' = 'Zosterops lateralis',
                                 'Zosterops lateralis tephropleurus' = 'Zosterops lateralis',
                                 'Zosterops lateralis lateralis' = 'Zosterops lateralis',
                                 'Zosterops lateralis vegetus' = 'Zosterops lateralis',
                                 'Zosterops lateralis westernensis' = 'Zosterops lateralis',
                                 'Zosterops luteus balstoni' = 'Zosterops luteus',
                                 'Zosterops luteus luteus' = 'Zosterops luteus',
                                 'Zosterops lateralis pinarochrous' = 'Zosterops lateralis'))

# remove genera unidentifiable to species
avala.dat5 <- avala.dat4[!(avala.dat4$scientific %in% c("Acanthiza",
                                                            "Accipiter",
                                                            "Acrocephalus",
                                                            "Amaurornis",
                                                            "Anas",
                                                            "Anas (Anas)",
                                                            "Anous",
                                                            "Anthochaera",
                                                            "Aphelocephala",
                                                            "Aplonis (Aplonis)",
                                                            "Ardea",
                                                            "Ardenna",
                                                            "Artamus",
                                                            "Cacatua",
                                                            'Cacatua (Cacatua)',
                                                            "Cacomantis",
                                                            "Calamanthus",
                                                            "Calidris",
                                                            "Calyptorhynchus",
                                                            "Chalcites",
                                                            "Charadrius",
                                                            "Chlidonias",
                                                            "Cincloramphus",
                                                            "Cinclosoma",
                                                            "Circus",
                                                            "Cisticola",
                                                            "Climacteris",
                                                            "Conopophila",
                                                            "Coracina",
                                                            "Corvus",
                                                            "Coturnix",
                                                            "Coturnix (Coturnix)",
                                                            "Cracticus",
                                                            "Dacelo",
                                                            "Diomedea",
                                                            "Ducula",
                                                            "Egretta",
                                                            "Elanus",
                                                            "Eopsaltria",
                                                            "Epthianura",
                                                            "Eurostopodus",
                                                            "Falco",
                                                            "Falco (Falco)",
                                                            "Fregata",
                                                            "Gallinago",
                                                            "Geopelia",
                                                            "Geophaps (Lophophaps)",
                                                            "Gerygone",
                                                            "Haematopus",
                                                            "Haliastur",
                                                            "Hirundo",
                                                            "Hirundo (Hirundo)",
                                                            "Hydrobates",
                                                            "Hydroprogne",
                                                            "Hylacola",
                                                            "Lalage",
                                                            "Larus",
                                                            "Lichenostomus",
                                                            "Limosa",
                                                            "Lonchura (Padda)",
                                                            "Macronectes",
                                                            "Malurus",
                                                            "Manorina",
                                                            "Meliphaga",
                                                            "Meliphaga (Microptilotis)",
                                                            "Microeca",
                                                            "Monarcha",
                                                            "Myiagra",
                                                            "Neochmia",
                                                            "Neochmia (Neochmia)",
                                                            "Neophema",
                                                            "Ninox",
                                                            "Numenius",
                                                            "Onychoprion",
                                                            "Pachycephala",
                                                            "Pachyptila",
                                                            "Pardalotus",
                                                            "Petrochelidon",
                                                            "Petroica",
                                                            "Phalacrocorax",
                                                            "Phaps",
                                                            "Phaps (Phaps)",
                                                            "Philemon",
                                                            "Phylidonyris",
                                                            "Pitta (Erythropitta)",
                                                            "Ptilinopus",
                                                            "Ptilotula",
                                                            "Platalea",
                                                            "Platycercus",
                                                            "Pluvialis",
                                                            "Poecilodryas",
                                                            "Poephila",
                                                            "Polytelis",
                                                            "Pomatostomus",
                                                            "Pterodroma",
                                                            "Puffinus",
                                                            "Rhipidura",
                                                            "Sericornis",
                                                            "Spilopelia",
                                                            "Stagonopleura",
                                                            "Stercorarius",
                                                            "Sterna",
                                                            "Sterna (Sterna)",
                                                            "Stipiturus",
                                                            "Strepera",
                                                            "Synoicus",
                                                            "Thalassarche",
                                                            "Thalasseus",
                                                            "Threskiornis",
                                                            "Todiramphus",
                                                            "Tringa",
                                                            "Tringa (Heteroscelus)",
                                                            "Turdus",
                                                            "Turnix",
                                                            "Tyto",
                                                            "Zanda",
                                                            "Zoothera",
                                                            "Zosterops")),]


avspp <- table(avala.dat5$scientific)
avspp
avspp.names <- attr(avspp, "names")
avspp.names
length(avspp.names)

ausisles.avala.df <- as.data.frame(avala.dat5)
head(ausisles.avala.df)
ausisles.avala.spp <- ausisles.avala.df[,c("scientific", "FID")]
head(ausisles.avala.spp)
ausisles.avala.spp.unique <- unique(ausisles.avala.spp)
head(ausisles.avala.spp.unique)
ausisles.avala.spp.unique.tab <- as.data.frame(table(ausisles.avala.spp.unique$FID)) # number of unique species per island)
ausisles.avala.spp.unique.tab
head(ausisles.avala.spp.unique.tab)
colnames(ausisles.avala.spp.unique.tab) <- c("FID", "avSR")
head(ausisles.avala.spp.unique.tab)
dim(ausisles.avala.spp.unique.tab)



# reptiles
ausisles.reptala.df <- as.data.frame(ausisles.reptala)
head(ausisles.reptala.df)
table(ausisles.reptala.df$scientific)

## species list
repspp <- table(ausisles.reptala.df$scientific)
repspp

## remove invasive/escapee species
reptala.dat1 <- ausisles.reptala.df[!(ausisles.reptala.df$scientific %in% c("Boa",
                                                                "Boa constrictor",
                                                                "Calotes",
                                                                "Chamaeleo",
                                                                "Gekko",
                                                                "Gekko gecko",
                                                                "Iguana iguana",
                                                                "Iguanidae",
                                                                "Testudo")),]

## remove higher-taxonomic level ambiguities
reptala.dat2 <- reptala.dat1[!(reptala.dat1$scientific %in% c("ARCHOSAURIA",
                                                                "AGAMIDAE",
                                                                "Boidae",
                                                                "CARETTOCHELYIDAE",
                                                                "CARPHODACTYLIDAE",
                                                                "CHELIDAE",
                                                                "CHELONIIDAE",
                                                                "COLUBRIDAE",
                                                                "CROCODYLIA",
                                                                "CROCODYLIDAE",
                                                                "DERMOCHELYIDAE",
                                                                "DIPLODACTYLIDAE",
                                                                "ELAPIDAE",
                                                                "EMYDIDAE",
                                                                "GEKKONIDAE",
                                                                "GEKKOTA",
                                                                "Geoemydidae",
                                                                "HOMALOPSIDAE",
                                                                "Hydrophiinae",
                                                                "LACERTILIA",
                                                                "LEPIDOSAURIA",
                                                                "PYGOPODIDAE",
                                                                "PYTHONIDAE",
                                                                "REPTILIA",
                                                                "SCINCIDAE",
                                                                "SERPENTES",
                                                                "SQUAMATA",
                                                                "TESTUDINES",
                                                                "Testudinidae",
                                                                "TYPHLOPIDAE",
                                                                "VARANIDAE",
                                                                "Viperidae")),]

reptala.dat3 <- reptala.dat2 %>%
  mutate(scientific = recode(scientific,
                                 "Acanthophis" = "Acanthophis antarcticus",
                                 "Anepischetosia" = "Anepischetosia maccoyi",
                                 "Antaresia maculosa maculosa" = "Antaresia maculosa",
                                 "Antaresia maculosa pensinsularis" = "Antaresia maculosa",
                                 "Boiga" = "Boiga irregularis",
                                 "Brachyurophis fasciolatus fasciatus" = "Brachyurophis fasciolatus",
                                 "Brachyurophis fasciolatus fasciolatus" = "Brachyurophis fasciolatus",
                                 "Candoia" = "Candoia carinata",
                                 "Caretta" = "Caretta caretta",
                                 "Caretta caretta gigas" = "Caretta caretta",
                                 "Cerberus" = "Cerberus australis",
                                 "Chelodina (Chelydera) burrungandjii" = "Chelodina burrungandjii",
                                 "Chelodina (Chelodina) canni" = "Chelodina canni",
                                 "Chelodina (Chelydera) kuchlingi" = "Chelodina kuchlingi",
                                 "Chelodina (Chelodina) longicollis" = "Chelodina longicollis",
                                 "Chelodina (Chelydera) expansa" = "Chelodina expansa",
                                 "Chelodina (Macrochelodina) oblonga" = "Chelodina oblonga",
                                 "Chelodina (Chelydera) rugosa" = "Chelodina rugosa",
                                 "Chelodina (Chelodina) steindachneri" = "Chelodina steindachneri",
                                 "Chelonia" = "Chelonia mydas",
                                 "Chelonia mydas japonica" = "Chelonia mydas",
                                 "Chlamydosaurus" = "Chlamydosaurus kingii",
                                 "Christinus" = "Christinus marmoratus",
                                 "Cryptoblepharus litoralis horneri" = "Cryptoblepharus litoralis",
                                 "Cryptoblepharus litoralis litoralis" = "Cryptoblepharus litoralis",
                                 "Cryptoblepharus pulcher clarus" = "Cryptoblepharus pulcher",
                                 "Cryptoblepharus pulcher pulcher" = "Cryptoblepharus pulcher",
                                 "Ctenophorus isolepis gularis" = "Ctenophorus isolepis",
                                 "Ctenophorus isolepis isolepis" = "Ctenophorus isolepis",
                                 "Ctenophorus isolepis citrinus" = "Ctenophorus isolepis",
                                 "Ctenophorus maculatus griseus" = "Ctenophorus maculatus",
                                 "Ctenophorus maculatus dualis" = "Ctenophorus maculatus",
                                 "Ctenophorus maculatus maculatus" = "Ctenophorus maculatus",
                                 "Ctenotus decaneurus yampiensis" = "Ctenotus decaneurus",
                                 "Ctenotus decaneurus decaneurus" = "Ctenotus decaneurus",
                                 "Ctenotus gemmula (Swan Coastal Plain subpopulation)" = "Ctenotus gemmula",
                                 "Ctenotus grandis grandis" = "Ctenotus grandis",
                                 "Ctenotus grandis titan" = "Ctenotus grandis",
                                 "Ctenotus hebetior hebetior" = "Ctenotus hebetior",
                                 "Ctenotus pantherinus ocellifer" = "Ctenotus pantherinus",
                                 "Ctenotus pantherinus acripes" = "Ctenotus pantherinus",
                                 "Ctenotus pantherinus calx" = "Ctenotus pantherinus",
                                 "Ctenotus pantherinus pantherinus" = "Ctenotus pantherinus",
                                 "Ctenotus rimacola camptris" = "Ctenotus rimacola",
                                 "Ctenotus rimacola rimacola" = "Ctenotus rimacola",
                                 "Ctenotus strauchii strauchii" = "Ctenotus strauchii",
                                 "Ctenotus uber uber" = "Ctenotus uber",
                                 "Ctenotus uber johnstonei" = "Ctenotus uber",
                                 "Cyclodomorphus melanops elongatus" = "Cyclodomorphus melanops",
                                 "Cyclodomorphus melanops melanops" = "Cyclodomorphus melanops",
                                 "Cyclodomorphus melanops siticulosus" = "Cyclodomorphus melanops",
                                 "Delma concinna concinna" = "Delma concinna",
                                 "Demansia reticulata cupreiceps" = "Demansia reticulata",
                                 "Dermochelys" = "Dermochelys coriacea",
                                 "Diplodactylus granariensis granariensis" = "Diplodactylus granariensis",
                                 "Diplodactylus granariensis rex" = "Diplodactylus granariensis",
                                 "Egernia saxatilis saxatilis" = "Egernia saxatilis",
                                 "Egernia saxatilis intermedia" = "Egernia saxatilis",
                                 "Egernia stokesii badia" = "Egernia stokesii",
                                 "Egernia stokesii zellingi" = "Egernia stokesii",
                                 "Egernia stokesii stokesii" = "Egernia stokesii",
                                 "Elseya (Pelocomastes) albagula" = "Elseya albagula",
                                 "Elseya (Elseya) dentata" = "Elseya dentata",
                                 "Elseya (Elseya) flaviventralis" = "Elseya flaviventralis",
                                 "Elseya (Pelocomastes) irwini" = "Elseya irwini",
                                 "Elseya (Pelocomastes) lavarackorum" = "Elseya lavarackorum",
                                 "Emoia atrocostata atrocostata" = "Emoia atrocostata",
                                 "Emoia atrocostata australis" = "Emoia atrocostata",
                                 "Emydura subglobosa subglobosa" = "Emydura subglobosa",
                                 "Emydura subglobosa angkibaanya" = "Emydura subglobosa",
                                 "Emydura subglobosa worrelli" = "Emydura subglobosa",
                                 "Eremiascincus pardalis pardalis" = "Eremiascincus pardalis",
                                 "Eretmochelys" = "Eretmochelys imbricata",
                                 "Eretmochelys imbricata bissa" = "Eretmochelys imbricata", 
                                 "Eretmochelys imbricata squamata" = "Eretmochelys imbricata",
                                 "Eulamprus tympanum marnieae" = "Eulamprus tympanum",
                                 "Eulamprus tympanum tympanum" = "Eulamprus tympanum",
                                 "Gowidon" = "Gowidon longirostris",
                                 "Harrisoniascincus" = "Harrisoniascincus zia",
                                 "Hemidactylus" = "Hemidactylus frenatus",
                                 "Hemiergis decresiensis continentis" = "Hemiergis decresiensis",
                                 "Hemiergis decresiensis decresiensis" = "Hemiergis decresiensis",
                                 "Hemiergis initialis brookeri" = "Hemiergis initialis",
                                 "Hemiergis initialis initialis" = "Hemiergis initialis",
                                 "Hemiergis talbingoensis talbingoensis" = "Hemiergis talbingoensis",
                                 "Hemiergis talbingoensis davisi" = "Hemiergis talbingoensis",
                                 "Hydrophis platurus platurus" = "Hydrophis platurus",
                                 "Intellagama" = "Intellagama lesueurii",
                                 "Intellagama lesueurii lesueurii" = "Intellagama lesueurii",
                                 "Intellagama lesueurii howitti" = "Intellagama lesueurii",
                                 "Lerista microtis schwaneri" = "Lerista microtis",
                                 "Lerista macropisthopus fusciceps" = "Lerista macropisthopus",
                                 "Lerista macropisthopus galea" = "Lerista macropisthopus",
                                 "Lerista macropisthopus remota" = "Lerista macropisthopus",
                                 "Lerista macropisthopus macropisthopus" = "Lerista macropisthopus",
                                 "Lerista microtis intermedia" = "Lerista microtis",
                                 "Lerista microtis microtis" = "Lerista microtis",
                                 "Lerista planiventralis decora" = "Lerista planiventralis",
                                 "Lerista planiventralis maryani" = "Lerista planiventralis",
                                 "Lerista planiventralis planiventralis" = "Lerista planiventralis",
                                 "Liasis olivaceus olivaceus" = "Liasis olivaceus",
                                 "Liasis olivaceus barroni" = "Liasis olivaceus",
                                 "Liopholis margaretae margaretae" = "Liopholis margaretae",
                                 "Liopholis pulchra longicauda" = "Liopholis pulchra",
                                 "Liopholis pulchra pulchra" = "Liopholis pulchra",
                                 "Liopholis slateri virgata" = "Liopholis slateri",
                                 "Liopholis slateri slateri" = "Liopholis slateri",
                                 "Menetia" = "Menetia greyii",
                                 "Menetia surda cresswelli" = "Menetia surda",
                                 "Menetia surda surda" = "Menetia surda",
                                 "Morelia spilota variegata" = "Morelia spilota",
                                 "Morelia spilota spilota" = "Morelia spilota",
                                 "Morethia ruficauda exquisita" = "Morethia ruficauda",
                                 "Morethia ruficauda ruficauda" = "Morethia ruficauda",
                                 "Nebulifera" = "Nebulifera robusta",
                                 "Nephrurus levis levis" = "Nephrurus levis",
                                 "Nephrurus levis occidentalis" = "Nephrurus levis",
                                 "Nephrurus levis pilbarensis" = "Nephrurus levis",
                                 "Nephrurus wheeleri wheeleri" = "Nephrurus wheeleri",
                                 "Notechis" = "Notechis scutatus",
                                 "Notoscincus ornatus ornatus" = "Notoscincus ornatus",
                                 "Notoscincus ornatus wotjulum"  = "Notoscincus ornatus",
                                 "Oligosoma" = "Oligosoma lichenigerum",
                                 "Orraya" = "Orraya occultus",
                                 "Oxyuranus scutellatus scutellatus" = "Oxyuranus scutellatus",
                                 "Phyllurus ossa hobsoni" = "Phyllurus ossa",
                                 "Phyllurus ossa tamoya" = "Phyllurus ossa",
                                 "Pletholax gracilis gracilis" = "Pletholax gracilis",
                                 "Pogona minor minor" = "Pogona minor",
                                 "Pogona minor minima" = "Pogona minor",
                                 "Pogona minor mitchelli" = "Pogona minor",
                                 "Pseudemydura" = "Pseudemydura umbrina",
                                 "Rankinia" = "Rankinia diemensis",
                                 "Rankinia diemensis (Grampians)" = "Rankinia diemensis",
                                 "Rheodytes" = "Rheodytes leukops",
                                 "Rhinoplocephalus" = "Rhinoplocephalus bicolor",
                                 "Saiphos" = "Saiphos equalis",
                                 "Simoselaps" = "Simoselaps bertholdi",
                                 "Strophurus ciliaris aberrans" = "Strophurus ciliaris",
                                 "Strophurus ciliaris ciliaris" = "Strophurus ciliaris",
                                 "Strophurus taenicauda taenicauda" = "Strophurus taenicauda",
                                 "Strophurus taenicauda albiocularis" = "Strophurus taenicauda",
                                 "Strophurus taenicauda triaureus" = "Strophurus taenicauda",
                                 "Strophurus spinigerus inornatus" = "Strophurus spinigerus",
                                 "Strophurus spinigerus spinigerus" = "Strophurus spinigerus",
                                 "Tiliqua rugosa aspera" = "Tiliqua rugosa",
                                 "Tiliqua rugosa konowi" = "Tiliqua rugosa",
                                 "Tiliqua rugosa rugosa" = "Tiliqua rugosa",
                                 "Tiliqua rugosa palarra" = "Tiliqua rugosa",
                                 "Tiliqua scincoides intermedia" = "Tiliqua scincoides",
                                 "Tiliqua scincoides scincoides" = "Tiliqua scincoides",
                                 "Trachemys scripta elegans" = "Trachemys scripta",
                                 "Tropicagama" = "Tropicagama temporalis",
                                 "Tropidechis" = "Tropidechis carinatus",
                                 "Tropidonophis mairii mairii" = "Tropidonophis mairii",
                                 "Varanus panoptes rubidus" = "Varanus panoptes",
                                 "Varanus panoptes panoptes" = "Varanus panoptes"))

reptala.dat4 <- reptala.dat3[!(reptala.dat3$scientific %in% c("Acritoscincus",
                                                                  "Acrochordus",
                                                                  "Aipysurus",
                                                                  "Amalosia",
                                                                  "Amphibolurus",
                                                                  "Anomalopus",
                                                                  "Anilios",
                                                                  "Antaresia",
                                                                  "Aprasia",
                                                                  "Aspidites",
                                                                  "Austrelaps",
                                                                  "Bellatorias",
                                                                  "Brachyurophis",
                                                                  "Cacophis",
                                                                  "Calyptotis",
                                                                  "Carinascincus",
                                                                  "Carlia",
                                                                  "Chelodina",
                                                                  "Chelodina (Chelodina)",
                                                                  "Chelodina (Macrochelodina)",
                                                                  "Concinnia",
                                                                  "Crocodylus",
                                                                  "Cryptoblepharus",
                                                                  "Cryptophis",
                                                                  "Ctenophorus",
                                                                  "Ctenotus",
                                                                  "Cyclodomorphus",
                                                                  "Cyrtodactylus",
                                                                  "Delma",
                                                                  "Demansia",
                                                                  "Denisonia",
                                                                  "Dendrelaphis",
                                                                  "Diporiphora",
                                                                  "Drysdalia",
                                                                  "Diplodactylus",
                                                                  "Egernia",
                                                                  "Elseya (Elseya)",
                                                                  "Elseya",
                                                                  "Emoia",
                                                                  "Emydocephalus",
                                                                  "Eremiascincus",
                                                                  "Eugongylus",
                                                                  "Eulamprus",
                                                                  "Furina",
                                                                  "Gehyra",
                                                                  "Glaphyromorphus",
                                                                  "Hemiaspis",
                                                                  "Hemiergis",
                                                                  "Heteronotia",
                                                                  "Hoplocephalus",
                                                                  "Hydrophis",
                                                                  "Indotyphlops",
                                                                  "Lampropeltis",
                                                                  "Lampropholis",
                                                                  "Lepidodactylus",
                                                                  "Lerista",
                                                                  "Lialis",
                                                                  "Liasis",
                                                                  "Liburnascincus",
                                                                  "Liopholis",
                                                                  "Lophognathus",
                                                                  "Lophosaurus",
                                                                  "Lucasium",
                                                                  "Lycodon",
                                                                  "Lygisaurus",
                                                                  "Morelia",
                                                                  "Morethia",
                                                                  "Myron",
                                                                  "Myuchelys",
                                                                  "Nactus",
                                                                  "Nephrurus",
                                                                  "Notoscincus",
                                                                  "Oedura",
                                                                  "Oxyuranus",
                                                                  "Phyllurus",
                                                                  "Pogona",
                                                                  "Proablepharus",
                                                                  "Pseudechis",
                                                                  "Pseudemoia",
                                                                  "Pseudonaja",
                                                                  "Pseudothecadactylus",
                                                                  "Pygopus",
                                                                  "Python",
                                                                  "Ramphotyphlops",
                                                                  "Rhynchoedura",
                                                                  "Saltuarius",
                                                                  "Saproscincus",
                                                                  "Silvascincus",
                                                                  "Simalia",
                                                                  "Species Inquirenda",
                                                                  "Stegonotus",
                                                                  "Strophurus",
                                                                  "Suta",
                                                                  "Tiliqua",
                                                                  "Tropidonophis",
                                                                  "Tympanocryptis",
                                                                  "Underwoodisaurus",
                                                                  "Varanus",
                                                                  "Vermicella")),]

## remove marine turtles
reptala.dat5 <- reptala.dat4[!(reptala.dat4$scientific %in% c("Chelonia mydas",
                                                              "Lepidochelys olivacea",
                                                              "Natator depressus",
                                                              "Eretmochelys imbricata",
                                                              "Dermochelys coriacea",
                                                              "Caretta caretta")),]

repspp <- table(reptala.dat5$scientific)
repspp
repspp.names <- attr(repspp, "names")
repspp.names
length(repspp.names)
repspp.names

ausisles.reptala.df <- as.data.frame(reptala.dat5)
head(ausisles.reptala.df)
ausisles.reptala.spp <- ausisles.reptala.df[,c("scientific", "FID")]
head(ausisles.reptala.spp)
ausisles.reptala.spp.unique <- unique(ausisles.reptala.spp)
head(ausisles.reptala.spp.unique)
ausisles.reptala.spp.unique.tab <- as.data.frame(table(ausisles.reptala.spp.unique$FID)) # number of unique species per island)
ausisles.reptala.spp.unique.tab
head(ausisles.reptala.spp.unique.tab)
colnames(ausisles.reptala.spp.unique.tab) <- c("FID", "reptSR")
head(ausisles.reptala.spp.unique.tab)
dim(ausisles.reptala.spp.unique.tab)

## amphibians
ausisles.amphala.df <- as.data.frame(ausisles.amphala)
head(ausisles.amphala.df)
table(ausisles.amphala.df$scientific)

## species list
amphspp <- table(ausisles.amphala.df$scientific)
amphspp

## remove higher-taxonomic level ambiguities & invasives
amphala.dat1 <- ausisles.amphala.df[!(ausisles.amphala.df$scientific %in% c("Rhinella marina",
                                                                "AMPHIBIA",
                                                                "ANURA",
                                                                "LIMNODYNASTIDAE",
                                                                "MICROHYLIDAE",
                                                                "MYOBATRACHIDAE",
                                                                "Rhinella")),]

amphala.dat2 <- amphala.dat1 %>%
  mutate(scientific = recode(scientific,
                                 "Limnodynastes dumerilii dumerilii" = "Limnodynastes dumerilii",
                                 "Limnodynastes dumerilii insularis" = "Limnodynastes dumerilii",
                                 "Limnodynastes dumerilii variegatus" = "Limnodynastes dumerilii",
                                 "Litoria verreauxii verreauxii" = "Litoria verreauxii",
                                 "Papurana" = "Papurana daemeli"))

amphala.dat3 <- amphala.dat2[!(amphala.dat2$scientific %in% c("Crinia",
                                                                  "Cophixalus",
                                                                  "Cyclorana",
                                                                  "Limnodynastes",
                                                                  "Litoria",
                                                                  "Litoria sp. cf. cooloolensis (North Stradbroke Is population)",
                                                                  "Neobatrachus",
                                                                  "Notaden",
                                                                  "Platyplectrum",
                                                                  "Pseudophryne",
                                                                  "Uperoleia")),]

amphspp <- table(amphala.dat3$scientific)
amphspp
amphspp.names <- attr(amphspp, "names")
amphspp.names
length(amphspp.names)
amphspp.names

ausisles.amphala.df <- as.data.frame(amphala.dat3)
head(ausisles.amphala.df)
ausisles.amphala.spp <- ausisles.amphala.df[,c("scientific", "FID")]
head(ausisles.amphala.spp)
ausisles.amphala.spp.unique <- unique(ausisles.amphala.spp)
head(ausisles.amphala.spp.unique)
ausisles.amphala.spp.unique.tab <- as.data.frame(table(ausisles.amphala.spp.unique$FID)) # number of unique species per island)
ausisles.amphala.spp.unique.tab
head(ausisles.amphala.spp.unique.tab)
colnames(ausisles.amphala.spp.unique.tab) <- c("FID", "amphSR")
head(ausisles.amphala.spp.unique.tab)
dim(ausisles.amphala.spp.unique.tab)



## merge with island data
mamausisl <- merge(ausisldatcorr, ausisles.mamala.spp.unique.tab, by="FID", all.x=TRUE)
head(mamausisl)
mamausisl$mamSR <- ifelse(is.na(mamausisl$mamSR), 0, mamausisl$mamSR) # bookkeeping zero; absence is assessed separately below
mamausislnoZero <- mamausisl[mamausisl$mamSR > 0,] # remove islands with no species
dim(mamausislnoZero)
mamausisl3spp <- mamausisl[mamausisl$mamSR > 2,] # remove islands with < 3 species
dim(mamausisl3spp)

median(mamausislnoZero$area_2/1e6, na.rm=T)
mad(mamausislnoZero$area_2/1e6, na.rm=T, constant=0.5)
sd(mamausislnoZero$area_2/1e6, na.rm=T)/sqrt(dim(mamausislnoZero)[1])

avausisl <- merge(ausisldatcorr, ausisles.avala.spp.unique.tab, by="FID", all.x=TRUE)
head(avausisl)
avausisl$avSR <- ifelse(is.na(avausisl$avSR), 0, avausisl$avSR) # bookkeeping zero; absence is assessed separately below
avausislnoZero <- avausisl[avausisl$avSR > 0,] # remove islands with no species
dim(avausislnoZero)
avausisl3spp <- avausisl[avausisl$avSR > 2,] # remove islands with < 3 species
dim(avausisl3spp)

median(avausislnoZero$area_2/1e6, na.rm=T)
mad(avausislnoZero$area_2/1e6, na.rm=T, constant=0.5)
sd(avausislnoZero$area_2/1e6, na.rm=T)/sqrt(dim(avausislnoZero)[1])

reptausisl <- merge(ausisldatcorr, ausisles.reptala.spp.unique.tab, by="FID", all.x=TRUE)
head(reptausisl)
reptausisl$reptSR <- ifelse(is.na(reptausisl$reptSR), 0, reptausisl$reptSR) # bookkeeping zero; absence is assessed separately below
reptausislnoZero <- reptausisl[reptausisl$reptSR > 0,] # remove islands with no species
dim(reptausislnoZero)
reptausisl3spp <- reptausisl[reptausisl$reptSR > 2,] # remove islands with < 3 species
dim(reptausisl3spp)

median(reptausislnoZero$area_2/1e6, na.rm=T)
mad(reptausislnoZero$area_2/1e6, na.rm=T, constant=0.5)
sd(reptausislnoZero$area_2/1e6, na.rm=T)/sqrt(dim(reptausislnoZero)[1])

median(reptausislnoZero$distance/1000, na.rm=T)

amphausisl <- merge(ausisldatcorr, ausisles.amphala.spp.unique.tab, by="FID", all.x=TRUE)
head(amphausisl)
amphausisl$amphSR <- ifelse(is.na(amphausisl$amphSR), 0, amphausisl$amphSR) # bookkeeping zero; absence is assessed separately below
amphausislnoZero <- amphausisl[amphausisl$amphSR > 0,] # remove islands with no species
dim(amphausislnoZero)
amphausisl3spp <- amphausisl[amphausisl$amphSR > 2,] # remove islands with < 3 species
dim(amphausisl3spp)

median(amphausislnoZero$area_2/1e6, na.rm=T)
mad(amphausislnoZero$area_2/1e6, na.rm=T, constant=0.5)
sd(amphausislnoZero$area_2/1e6, na.rm=T)/sqrt(dim(amphausislnoZero)[1])

## survey-completeness sensitivity
## no-record islands are not confirmed absences unless their FIDs are supplied
## in a separate evidence-based file.
confirmed_zero_file <- Sys.getenv("AUS_CONFIRMED_ZERO_FID_FILE", unset = "")
confirmed_zero_fids <- integer(0)
if (nzchar(confirmed_zero_file)) {
  if (!file.exists(confirmed_zero_file)) {
    stop("confirmed-zero FID file not found: ", confirmed_zero_file)
  }
  confirmed_zero_data <- read.csv(
    confirmed_zero_file,
    stringsAsFactors = FALSE
  )
  if (!"FID" %in% names(confirmed_zero_data)) {
    stop("confirmed-zero FID file must contain an FID column: ",
         confirmed_zero_file)
  }
  confirmed_zero_fids <- confirmed_zero_data$FID
}

sensitivity_output_dir <- getwd()
mammal_survey_sensitivity <- survey_completeness_sensitivity(
  island_frame = ausisldatcorr,
  occurrence_species = ausisles.mamala.spp.unique,
  richness_column = "mamSR",
  taxon = "mammals",
  confirmed_zero_fids = confirmed_zero_fids,
  output_dir = sensitivity_output_dir
)
bird_survey_sensitivity <- survey_completeness_sensitivity(
  island_frame = ausisldatcorr,
  occurrence_species = ausisles.avala.spp.unique,
  richness_column = "avSR",
  taxon = "birds",
  confirmed_zero_fids = confirmed_zero_fids,
  output_dir = sensitivity_output_dir
)
reptile_survey_sensitivity <- survey_completeness_sensitivity(
  island_frame = ausisldatcorr,
  occurrence_species = ausisles.reptala.spp.unique,
  richness_column = "reptSR",
  taxon = "reptiles",
  confirmed_zero_fids = confirmed_zero_fids,
  output_dir = sensitivity_output_dir
)
amphibian_survey_sensitivity <- survey_completeness_sensitivity(
  island_frame = ausisldatcorr,
  occurrence_species = ausisles.amphala.spp.unique,
  richness_column = "amphSR",
  taxon = "amphibians",
  confirmed_zero_fids = confirmed_zero_fids,
  output_dir = sensitivity_output_dir
)


## plot species richness by area and distance with ggplot2
# Mammalia
mamausSARplot <- ggplot(mamausislnoZero, aes(x=area, y=mamSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("species richness") +
  ggtitle("species richness vs island area") +
  theme_minimal()

mamausSDplot <- ggplot(mamausislnoZero, aes(x=distance, y=mamSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("distance to mainland (m)") +
  ylab("species richness") +
  ggtitle("species richness vs distance to mainland") +
  theme_minimal()

grid.arrange(mamausSARplot, mamausSDplot, ncol=2)

# z coefficients
mamausSARlm <- lm(log10(mamSR) ~ log10(area_2/1e6), data=mamausislnoZero)
summary(mamausSARlm)

mamausislnoZero$lmamSR <- log10(mamausislnoZero$mamSR)
mamausislnoZero$larea <- log10(mamausislnoZero$area_2/1e6)
mamausislSARlinfit <- lm(lmamSR ~ larea, data=mamausislnoZero)
mamausislSARlinfit.slope <- mamausislSARlinfit$coefficients[2]
mamausislSARlinfit.intercept <- mamausislSARlinfit$coefficients[1]
mamausislSARlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
mamausislSARlinfit.slope.se <- summary(mamausislSARlinfit)$coefficients[4]
mamausislSARlinfit.slope.se
mamausislSARlinfit.intercept
10^mamausislSARlinfit.intercept
mamausislSARlinfit.intercept.se <- summary(mamausislSARlinfit)$coefficients[3]


# Aves
avausSARplot <- ggplot(avausislnoZero, aes(x=area_2, y=avSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("species richness") +
  ggtitle("species richness vs island area") +
  theme_minimal()

avausSDplot <- ggplot(avausislnoZero, aes(x=distance, y=avSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("distance to mainland (m)") +
  ylab("species richness") +
  ggtitle("species richness vs distance to mainland") +
  theme_minimal()

grid.arrange(avausSARplot, avausSDplot, ncol=2)

# z coefficients
avausSARlm <- lm(log10(avSR) ~ log10(area_2/1e6), data=avausislnoZero)
summary(avausSARlm)

head(avausislnoZero)
avausislSARlinfit <- lm(log10(avSR) ~ log10(area_2/1e6), data=avausislnoZero)
summary(avausislSARlinfit)
avausislSARlinfit.slope <- avausislSARlinfit$coefficients[2]
avausislSARlinfit.intercept <- avausislSARlinfit$coefficients[1]
avausislSARlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
avausislSARlinfit.slope.se <- summary(avausislSARlinfit)$coefficients[4]
avausislSARlinfit.slope.se
avausislSARlinfit.intercept
10^avausislSARlinfit.intercept
avausislSARlinfit.intercept.se <- summary(avausislSARlinfit)$coefficients[3]


# reptiles
reptausSARplot <- ggplot(reptausislnoZero, aes(x=area_2, y=reptSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("species richness") +
  ggtitle("species richness vs island area") +
  theme_minimal()

reptausSDplot <- ggplot(reptausislnoZero, aes(x=distance, y=reptSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("distance to mainland (m)") +
  ylab("species richness") +
  ggtitle("species richness vs distance to mainland") +
  theme_minimal()

grid.arrange(reptausSARplot, reptausSDplot, ncol=2)

# z coefficients
reptausSARlm <- lm(log10(reptSR) ~ log10(area_2/1e6), data=reptausislnoZero)
summary(reptausSARlm)

head(reptausislnoZero)
# remove islands with < 3 spp
reptausislnoZero$larea <- log10(reptausislnoZero$area_2/1e6)
reptausislnoZero$ldistance <- log10(reptausislnoZero$distance/1000)
reptausislnoZero$lreptSR <- log10(reptausislnoZero$reptSR)
head(reptausislnoZero)

## export
write.csv(reptausislnoZero, "reptausislnoZero.csv", row.names=F)


reptausislSARlinfit <- lm(lreptSR ~ larea, data=reptausislnoZero)
summary(reptausislSARlinfit)
reptausislSARlinfit.slope <- reptausislSARlinfit$coefficients[2]
reptausislSARlinfit.intercept <- reptausislSARlinfit$coefficients[1]
reptausislSARlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
reptausislSARlinfit.slope.se <- summary(reptausislSARlinfit)$coefficients[4]
reptausislSARlinfit.slope.se
reptausislSARlinfit.intercept
10^reptausislSARlinfit.intercept
reptausislSARlinfit.intercept.se <- summary(reptausislSARlinfit)$coefficients[3]




# amphibians
amphausSARplot <- ggplot(amphausislnoZero, aes(x=area_2, y=amphSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("species richness") +
  ggtitle("species richness vs island area") +
  theme_minimal()

amphausSDplot <- ggplot(amphausislnoZero, aes(x=distance, y=amphSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("distance to mainland (m)") +
  ylab("species richness") +
  ggtitle("species richness vs distance to mainland") +
  theme_minimal()

grid.arrange(amphausSARplot, amphausSDplot, ncol=2)

# z coefficients
amphausSARlm <- lm(log10(amphSR) ~ log10(area_2/1e6), data=amphausislnoZero)
summary(amphausSARlm)

head(amphausislnoZero)
amphausislnoZero$larea <- log10(amphausislnoZero$area_2/1e6)
amphausislnoZero$ldistance <- log10(amphausislnoZero$distance/1000)
amphausislnoZero$lamphSR <- log10(amphausislnoZero$amphSR)
head(amphausislnoZero)

amphausislSARlinfit <- lm(lamphSR ~ larea, data=amphausislnoZero)
summary(amphausislSARlinfit)
amphausislSARlinfit.slope <- amphausislSARlinfit$coefficients[2]
amphausislSARlinfit.intercept <- amphausislSARlinfit$coefficients[1]
amphausislSARlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
amphausislSARlinfit.slope.se <- summary(amphausislSARlinfit)$coefficients[4]
amphausislSARlinfit.slope.se
amphausislSARlinfit.intercept
10^amphausislSARlinfit.intercept
amphausislSARlinfit.intercept.se <- summary(amphausislSARlinfit)$coefficients[3]


## boosted regression tree to test relative influence of area and distance to mainland
# import coordinates of island centroids
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
islcentroids <- read.csv("ausislcorrlatloncrds.csv", header=T, stringsAsFactors=F)
hist(islcentroids$lat, breaks=100, main="", xlab="latitude")

# merge with islcentroids to examine latitudinal trends in SR/taxon
ausislalaNoZero.NoDups <- read.csv("AusIslalaNoZero.NoDups.csv", header=T, stringsAsFactors=F)
ausIslalaNoZero.NoDupsLL <- merge(ausislalaNoZero.NoDups, islcentroids, by="FID", all.x=F)
head(ausIslalaNoZero.NoDupsLL)
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(ausIslalaNoZero.NoDupsLL, "ausIslalaNoZeroNoDupsLL.csv")

# birds
birdSRlat.dat <- na.omit(data.frame(lat=ausIslalaNoZero.NoDupsLL$lat, lSR=log10(ausIslalaNoZero.NoDupsLL$avSR)))
birdSRlat.dat <- birdSRlat.dat[is.finite(birdSRlat.dat$lSR),]
birdSRlat.fit <- lm(lSR ~ lat, data=birdSRlat.dat)
summary(birdSRlat.fit)
plot(birdSRlat.dat$lat, birdSRlat.dat$lSR, data=birdSRlat.dat, cex=0.7, col="pink",
     pch=19, ylab="log10 SR", xlab="latitude")
abline(birdSRlat.fit, lty=2, lwd=3, col="red")

# reptiles
reptSRlat.dat <- na.omit(data.frame(lat=ausIslalaNoZero.NoDupsLL$lat, lSR=log10(ausIslalaNoZero.NoDupsLL$reptSR)))
reptSRlat.dat <- reptSRlat.dat[is.finite(reptSRlat.dat$lSR),]
reptSRlat.fit <- lm(lSR ~ lat, data=reptSRlat.dat)
summary(reptSRlat.fit)
plot(reptSRlat.dat$lat, reptSRlat.dat$lSR, data=reptSRlat.dat, cex=0.7, col="lightgreen",
     pch=19, ylab="log10 SR", xlab="latitude")
abline(reptSRlat.fit, lty=2, lwd=3, col="green")

# mammals
mamaSRlat.dat <- na.omit(data.frame(lat=ausIslalaNoZero.NoDupsLL$lat, lSR=log10(ausIslalaNoZero.NoDupsLL$mamSR)))
mamaSRlat.dat <- mamaSRlat.dat[is.finite(mamaSRlat.dat$lSR),]
mamaSRlat.fit <- lm(lSR ~ lat, data=mamaSRlat.dat)
summary(mamaSRlat.fit)
plot(mamaSRlat.dat$lat, mamaSRlat.dat$lSR, data=mamaSRlat.dat, cex=0.7, col="lightblue",
     pch=19, ylab="log10 SR", xlab="latitude")
abline(mamaSRlat.fit, lty=2, lwd=3, col="blue")

# amphibians
amphSRlat.dat <- na.omit(data.frame(lat=ausIslalaNoZero.NoDupsLL$lat, lSR=log10(ausIslalaNoZero.NoDupsLL$amphSR)))
amphSRlat.dat <- amphSRlat.dat[is.finite(amphSRlat.dat$lSR),]
amphSRlat.fit <- lm(lSR ~ lat, data=amphSRlat.dat)
summary(amphSRlat.fit)
plot(amphSRlat.dat$lat, amphSRlat.dat$lSR, data=amphSRlat.dat, cex=0.7, col="tan",
     pch=19, ylab="log10 SR", xlab="latitude")
abline(amphSRlat.fit, lty=2, lwd=3, col="brown")




# Mammalia
# merge with centroids data
head(mamausislnoZero)
mamausislnoZero.centrcrds <- merge(mamausislnoZero, islcentroids, by="FID", all.x=TRUE)
head(mamausislnoZero.centrcrds)

mamausislnoZero$ldistance <- log10(mamausislnoZero$distance/1000)
mamausislnoZero$larea <- log10(mamausislnoZero$area_2/1e6)
head(mamausislnoZero)

which(colnames(mamausislnoZero)=="larea")
which(colnames(mamausislnoZero)=="ldistance")
which(colnames(mamausislnoZero.centrcrds)=="lat") # no real effect for mammals, so ignore
which(colnames(mamausislnoZero)=="lmamSR")

ausmamIB.brt <- gbm.step(mamausislnoZero, gbm.x = attr(mamausislnoZero, "names")[c(12,13)],
                         gbm.y = attr(mamausislnoZero, "names")[11], family="gaussian", max.trees=100000,
                         tolerance = 0.0002, learning.rate = 0.0005, bag.fraction=0.75,
                         tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(ausmamIB.brt)
barplot(summary(ausmamIB.brt)$rel.inf, names.arg = summary(ausmamIB.brt)$var, xlab="relative influence", ylab="", col="blue")
ausmamIB.brt.summ <- summary(ausmamIB.brt)

ausmamIB.brt.plot <- ggplot(ausmamIB.brt.summ, aes(x = reorder(var, rel.inf), y = rel.inf)) +
  geom_bar(stat='identity', fill = "steelblue") +
  labs(x = "", y = "relative influence") +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    
    # Axis text (values)
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
ausmamIB.brt.plot.flip <- ausmamIB.brt.plot + coord_flip()
ausmamIB.brt.plot.flip

ausmamIB.brt.CV.cor <- 100 * ausmamIB.brt$cv.statistics$correlation.mean
ausmamIB.brt.CV.cor.se <- 100 * ausmamIB.brt$cv.statistics$correlation.se
print(c(ausmamIB.brt.CV.cor, ausmamIB.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(ausmamIB.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="log10 mammal species richness", x.label="log10 area (km2)", plot.layout=c(1,1))
gbm.plot(ausmamIB.brt, variable.no=2, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
         y.label="log10 mammal species richness", x.label="log10 distance to mainland (km)", plot.layout=c(1,1))
#gbm.plot(ausmamIB.brt, variable.no=3, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
#         y.label="log10 mammal species richness", x.label="latitude", plot.layout=c(1,1))

## export partial dependency values
mam.brt.partial.deps <- list()
mam.pred.names <- ausmamIB.brt$var.names
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
for(i in seq_along(mam.pred.names)) {
  # Use gbm.plot to get partial dependency values
  # Set plot.layout = c(1,1) to prevent automatic plotting
  pd_data <- plot.gbm(ausmamIB.brt, i.var=i, continuous.resolution = eq.sp.pts, return.grid=T)
  mam.brt.partial.deps[[mam.pred.names[i]]] <- pd_data
  write.csv(mam.brt.partial.deps[[i]], file = paste0("mam_", mam.pred.names[i], "_partial_deps.csv"))
}

# Aves
head(avausislnoZero)
avausislnoZero.centrcrds <- merge(avausislnoZero, islcentroids, by="FID", all.x=TRUE)
head(avausislnoZero.centrcrds)

avausislnoZero$larea <- log10(avausislnoZero$area_2/1e6)
avausislnoZero$ldistance <- log10(avausislnoZero$distance/1000)
avausislnoZero$lavSR <- log10(avausislnoZero$avSR)
head(avausislnoZero)

which(colnames(avausislnoZero)=="larea")
which(colnames(avausislnoZero)=="ldistance")
which(colnames(avausislnoZero.centrcrds)=="lat") # small effect, but no obvious trend; ignore
which(colnames(avausislnoZero)=="lavSR")

ausavIB.brt <- gbm.step(avausislnoZero, gbm.x = attr(avausislnoZero, "names")[c(11,12)],
                        gbm.y = attr(avausislnoZero, "names")[13], family="gaussian", max.trees=100000,
                        tolerance = 0.0002, learning.rate = 0.0005, bag.fraction=0.75,
                        tree.complexity = 2, silent=F, tolerance.method = "auto")

summary(ausavIB.brt)
barplot(summary(ausavIB.brt)$rel.inf, names.arg = summary(ausavIB.brt)$var, xlab="relative influence", ylab="", col="blue")
ausavIB.brt.summ <- summary(ausavIB.brt)

ausavIB.brt.plot <- ggplot(ausavIB.brt.summ, aes(x = reorder(var, rel.inf), y = rel.inf)) +
  geom_bar(stat='identity', fill = "steelblue") +
  labs(x = "", y = "relative influence") +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    
    # Axis text (values)
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
ausavIB.brt.plot.flip <- ausavIB.brt.plot + coord_flip()
ausavIB.brt.plot.flip

ausavIB.brt.CV.cor <- 100 * ausavIB.brt$cv.statistics$correlation.mean
ausavIB.brt.CV.cor.se <- 100 * ausavIB.brt$cv.statistics$correlation.se
print(c(ausavIB.brt.CV.cor, ausavIB.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(ausavIB.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="log10 bird species richness", x.label="log10 area (km2)", plot.layout=c(1,1))
gbm.plot(ausavIB.brt, variable.no=2, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
         y.label="log10 bird species richness", x.label="log10 distance to mainland (km)", plot.layout=c(1,1))
#gbm.plot(ausavIB.brt, variable.no=3, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
#         y.label="log10 bird species richness", x.label="latitude", plot.layout=c(1,1))

## export partial dependency values
av.brt.partial.deps <- list()
av.pred.names <- ausavIB.brt$var.names
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
for(i in seq_along(av.pred.names)) {
  # Use gbm.plot to get partial dependency values
  # Set plot.layout = c(1,1) to prevent automatic plotting
  pd_data <- plot.gbm(ausavIB.brt, i.var=i, continuous.resolution = eq.sp.pts, return.grid=T)
  av.brt.partial.deps[[av.pred.names[i]]] <- pd_data
  write.csv(av.brt.partial.deps[[i]], file = paste0("av_", av.pred.names[i], "_partial_deps.csv"))
}


# reptiles
head(reptausislnoZero)
reptausislnoZero.centrcrds <- merge(reptausislnoZero, islcentroids, by="FID", all.x=TRUE)
head(reptausislnoZero.centrcrds)

reptausislnoZero$larea <- log10(reptausislnoZero$area_2/1e6)
reptausislnoZero$ldistance <- log10(reptausislnoZero$distance/1000)
reptausislnoZero$lreptSR <- log10(reptausislnoZero$reptSR)
head(reptausislnoZero)

which(colnames(reptausislnoZero)=="larea")
which(colnames(reptausislnoZero)=="ldistance")
which(colnames(reptausislnoZero.centrcrds)=="lat") # no effect; ignore
which(colnames(reptausislnoZero)=="lreptSR")

ausreptIB.brt <- gbm.step(reptausislnoZero, gbm.x = attr(reptausislnoZero, "names")[c(11,12)],
                        gbm.y = attr(reptausislnoZero, "names")[13], family="gaussian", max.trees=100000,
                        tolerance = 0.0002, learning.rate = 0.0005, bag.fraction=0.75,
                        tree.complexity = 2, silent=F, tolerance.method = "auto")

summary(ausreptIB.brt)
barplot(summary(ausreptIB.brt)$rel.inf, names.arg = summary(ausreptIB.brt)$var, xlab="relative influence", ylab="", col="blue")
ausreptIB.brt.summ <- summary(ausreptIB.brt)

ausreptIB.brt.plot <- ggplot(ausreptIB.brt.summ, aes(x = reorder(var, rel.inf), y = rel.inf)) +
  geom_bar(stat='identity', fill = "steelblue") +
  labs(x = "", y = "relative influence") +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    
    # Axis text (values)
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
ausreptIB.brt.plot.flip <- ausreptIB.brt.plot + coord_flip()
ausreptIB.brt.plot.flip

ausreptIB.brt.CV.cor <- 100 * ausreptIB.brt$cv.statistics$correlation.mean
ausreptIB.brt.CV.cor.se <- 100 * ausreptIB.brt$cv.statistics$correlation.se
print(c(ausreptIB.brt.CV.cor, ausreptIB.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(ausreptIB.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="log10 reptile species richness", x.label="log10 area (km2)", plot.layout=c(1,1))
gbm.plot(ausreptIB.brt, variable.no=2, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
         y.label="log10 reptile species richness", x.label="log10 distance to mainland (km)", plot.layout=c(1,1))
#gbm.plot(ausreptIB.brt, variable.no=3, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
#         y.label="log10 reptile species richness", x.label="latitude", plot.layout=c(1,1))

## export partial dependency values
rept.brt.partial.deps <- list()
rept.pred.names <- ausreptIB.brt$var.names
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
for(i in seq_along(rept.pred.names)) {
  # Use gbm.plot to get partial dependency values
  # Set plot.layout = c(1,1) to prevent automatic plotting
  pd_data <- plot.gbm(ausreptIB.brt, i.var=i, continuous.resolution = eq.sp.pts, return.grid=T)
  rept.brt.partial.deps[[rept.pred.names[i]]] <- pd_data
  write.csv(rept.brt.partial.deps[[i]], file = paste0("rept_", rept.pred.names[i], "_partial_deps.csv"))
}


# amphibians
head(amphausislnoZero)
amphausislnoZero.centrcrds <- merge(amphausislnoZero, islcentroids, by="FID", all.x=TRUE)
head(amphausislnoZero.centrcrds)

amphausislnoZero$larea <- log10(amphausislnoZero$area_2/1e6)
amphausislnoZero$ldistance <- log10(amphausislnoZero$distance/1000)
amphausislnoZero$lamphSR <- log10(amphausislnoZero$amphSR)
head(amphausislnoZero)

which(colnames(amphausislnoZero)=="larea")
which(colnames(amphausislnoZero)=="ldistance")
which(colnames(amphausislnoZero.centrcrds)=="lat") # no effect; ignore
which(colnames(amphausislnoZero)=="lamphSR")

ausamphIB.brt <- gbm.step(amphausislnoZero, gbm.x = attr(amphausislnoZero, "names")[c(11,12)],
                          gbm.y = attr(amphausislnoZero, "names")[13], family="gaussian", max.trees=100000,
                          tolerance = 0.0002, learning.rate = 0.0001, bag.fraction=0.75,
                          tree.complexity = 2, silent=F, tolerance.method = "auto")

summary(ausamphIB.brt)
barplot(summary(ausamphIB.brt)$rel.inf, names.arg = summary(ausamphIB.brt)$var, xlab="relative influence", ylab="", col="blue")
ausamphIB.brt.summ <- summary(ausamphIB.brt)

ausamphIB.brt.plot <- ggplot(ausamphIB.brt.summ, aes(x = reorder(var, rel.inf), y = rel.inf)) +
  geom_bar(stat='identity', fill = "steelblue") +
  labs(x = "", y = "relative influence") +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    
    # Axis text (values)
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
ausamphIB.brt.plot.flip <- ausamphIB.brt.plot + coord_flip()
ausamphIB.brt.plot.flip

ausamphIB.brt.CV.cor <- 100 * ausamphIB.brt$cv.statistics$correlation.mean
ausamphIB.brt.CV.cor.se <- 100 * ausamphIB.brt$cv.statistics$correlation.se
print(c(ausamphIB.brt.CV.cor, ausamphIB.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(ausamphIB.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="log10 amphibian species richness", x.label="log10 area (km2)", plot.layout=c(1,1))
gbm.plot(ausamphIB.brt, variable.no=2, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
         y.label="log10 amphibian species richness", x.label="log10 distance to mainland (km)", plot.layout=c(1,1))
#gbm.plot(ausamphIB.brt, variable.no=3, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
#         y.label="log10 amphibian species richness", x.label="latitude", plot.layout=c(1,1))

## export partial dependency values
amph.brt.partial.deps <- list()
amph.pred.names <- ausamphIB.brt$var.names
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
for(i in seq_along(amph.pred.names)) {
  # Use gbm.plot to get partial dependency values
  # Set plot.layout = c(1,1) to prevent automatic plotting
  pd_data <- plot.gbm(ausamphIB.brt, i.var=i, continuous.resolution = eq.sp.pts, return.grid=T)
  amph.brt.partial.deps[[amph.pred.names[i]]] <- pd_data
  write.csv(amph.brt.partial.deps[[i]], file = paste0("amph_", amph.pred.names[i], "_partial_deps.csv"))
}



## combine taxonomic datasets
head(mamausisl)
ausislala.mrg1 <- merge(mamausisl, avausisl, by="FID", all.x=TRUE, all.y=TRUE)
head(ausislala.mrg1)
ausislala.mrg2 <- merge(ausislala.mrg1, reptausisl, by="FID", all.x=TRUE, all.y=TRUE)
head(ausislala.mrg2)
ausislala.mrg3 <- merge(ausislala.mrg2, amphausisl, by="FID", all.x=TRUE, all.y=TRUE)
head(ausislala.mrg3)

# remove duplicate columns
ausislala.mrg3 <- ausislala.mrg3[, !duplicated(as.list(ausislala.mrg3))]
head(ausislala.mrg3)



# combine species richness columns
ausislala.mrg3$totSR <- rowSums(ausislala.mrg3[,c("mamSR", "avSR", "reptSR", "amphSR")], na.rm=TRUE)
ausislala.mrg3$totSR <- ifelse(ausislala.mrg3$totSR > 0, ausislala.mrg3$totSR, NA) # replace 0 with NA
ausislalaNoZero <- ausislala.mrg3[ausislala.mrg3$totSR > 0,] # remove islands with no species
head(ausislalaNoZero)
median(ausislalaNoZero$area_2.x/1e6, na.rm=T)
range(ausislalaNoZero$area_2.x/1e6, na.rm=T)
quantile(ausislalaNoZero$area_2.x/1e6, probs=0.875, na.rm=T)
quantile(ausislalaNoZero$area_2.x/1e6, probs=0.125, na.rm=T)

median(ausislalaNoZero$distance/1000, na.rm=T)
range(ausislalaNoZero$distance/1000, na.rm=T)
quantile(ausislalaNoZero$distance/1000, probs=0.875, na.rm=T)
quantile(ausislalaNoZero$distance/1000, probs=0.125, na.rm=T)


## remove duplicate columns
ausislalaNoZero.NoDups <- ausislalaNoZero[, !duplicated(as.list(ausislalaNoZero))]
head(ausislalaNoZero.NoDups)

# export .csv
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(ausislalaNoZero.NoDups, "AusIslalaNoZero.NoDups.csv", row.names=FALSE)

# plot with ggplot2
ausSARplot <- ggplot(ausislalaNoZero.NoDups, aes(x=area_2.x/1e6, y=totSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (km^2)") +
  ylab("total species richness") +
  ggtitle("species richness vs island area") +
  theme_minimal()

ausSDplot <- ggplot(ausislalaNoZero.NoDups, aes(x=distance.x/1000, y=totSR)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("distance to mainland (km)") +
  ylab("total species richness") +
  ggtitle("species richness vs distance to mainland") +
  theme_minimal()

grid.arrange(ausSARplot, ausSDplot, ncol=2)

# boosted regression tree
head(ausislalaNoZero.NoDups)
ausislalaNoZero.NoDups$larea <- log10(ausislalaNoZero.NoDups$area_2.x/1e6)
ausislalaNoZero.NoDups$ldistance <- log10(ausislalaNoZero.NoDups$distance.x/1000)
ausislalaNoZero.NoDups$ltotSR <- log10(ausislalaNoZero.NoDups$totSR)
head(ausislalaNoZero.NoDups)
colnames(ausislalaNoZero.NoDups)
ausislalaNoNA <- ausislalaNoZero.NoDups[!is.na(ausislalaNoZero.NoDups$totSR),] # remove NAs
ausisl3spp <- ausislalaNoZero.NoDups[ausislalaNoZero.NoDups$totSR > 2,] # remove islands with < 3 species
dim(ausisl3spp)
head(ausisl3spp)

# z coefficients
vertausSARlm <- lm(log10(totSR) ~ log10(area_2.x/1e6), data=ausislalaNoNA)
summary(vertausSARlm)

head(ausislalaNoNA)
vertausislSARlinfit <- lm(log10(totSR) ~ log10(area_2.x/1e6), data=ausislalaNoNA)
summary(vertausislSARlinfit)
vertausislSARlinfit.slope <- vertausislSARlinfit$coefficients[2]
vertausislSARlinfit.intercept <- vertausislSARlinfit$coefficients[1]
vertausislSARlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
vertausislSARlinfit.slope.se <- summary(vertausislSARlinfit)$coefficients[4]
vertausislSARlinfit.slope.se
vertausislSARlinfit.intercept
10^vertausislSARlinfit.intercept
vertausislSARlinfit.intercept.se <- summary(vertausislSARlinfit)$coefficients[3]


which(colnames(ausislalaNoNA)=="larea")
which(colnames(ausislalaNoNA)=="ldistance")
which(colnames(ausislalaNoNA)=="ltotSR")

ausIBtot.brt <- gbm.step(ausislalaNoNA, gbm.x = attr(ausislalaNoNA, "names")[c(15:16)],
                         gbm.y = attr(ausislalaNoNA, "names")[17], family="gaussian", max.trees=100000,
                         tolerance = 0.002, learning.rate = 0.001, bag.fraction=0.75,
                         tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(ausIBtot.brt)
barplot(summary(ausIBtot.brt)$rel.inf, names.arg = summary(ausIBtot.brt)$var, xlab="relative influence", ylab="", col="blue")
ausIBtot.brt.summ <- summary(ausIBtot.brt)
ausIBtot.brt.plot <- ggplot(ausIBtot.brt.summ, aes(x = reorder(var, rel.inf), y = rel.inf)) +
  geom_bar(stat='identity', fill = "steelblue") +
  labs(x = "", y = "relative influence") +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
ausIBtot.brt.plot.flip <- ausIBtot.brt.plot + coord_flip()
ausIBtot.brt.plot.flip

ausIBtot.brt.CV.cor <- 100 * ausIBtot.brt$cv.statistics$correlation.mean
ausIBtot.brt.CV.cor.se <- 100 * ausIBtot.brt$cv.statistics$correlation.se
print(c(ausIBtot.brt.CV.cor, ausIBtot.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(ausIBtot.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="log10 total species richness", x.label="log10 area (m2)", plot.layout=c(1,1))
gbm.plot(ausIBtot.brt, variable.no=2, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T,
         y.label="log10 total species richness", x.label="log10 distance to mainland (m)", plot.layout=c(1,1))



## generate fits using slope and intercept values + SEs
# mammals
lareakm2.vec <- as.numeric(na.omit(log10(ausislalaNoZero.NoDups$area_2.x/1e6)))

iter <- 10000
predMamlSR.mat <- matrix(data=NA, nrow=iter, ncol=length(lareakm2.vec)) # storage matrix
for (i in 1:iter) {
  # resample slope
  slope.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(mamausislSARlinfit.slope), 
                      sd=as.numeric(mamausislSARlinfit.slope.se))
  # resample intercept
  int.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(mamausislSARlinfit.intercept), 
                    sd=as.numeric(mamausislSARlinfit.intercept.se)) 
  # predict log SR
  predMamlSR.mat[i,] <- int.rsmp + lareakm2.vec*slope.rsmp
}
predMamlSR.mn <- apply(predMamlSR.mat, MARGIN=2, median, na.rm=T)
predMamlSR.up <- apply(predMamlSR.mat, MARGIN=2, quantile, probs=0.975, na.rm=T)
predMamlSR.lo <- apply(predMamlSR.mat, MARGIN=2, quantile, probs=0.025, na.rm=T)

predMamSR.dat <- data.frame(areakm2=10^lareakm2.vec,
                              predMamSR.mn=10^predMamlSR.mn,
                              predMamSR.up=10^predMamlSR.up,
                              predMamSR.lo=10^predMamlSR.lo)
predMamSR.sort <- predMamSR.dat[order(predMamSR.dat$areakm2, decreasing=T),]
head(predMamSR.sort)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(predMamSR.sort, "predMamSRsort.csv", row.names=FALSE)


# birds
predAvlSR.mat <- matrix(data=NA, nrow=iter, ncol=length(lareakm2.vec)) # storage matrix
for (i in 1:iter) {
  # resample slope
  slope.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(avausislSARlinfit.slope), 
                      sd=as.numeric(avausislSARlinfit.slope.se))
  # resample intercept
  int.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(avausislSARlinfit.intercept), 
                    sd=as.numeric(avausislSARlinfit.intercept.se)) 
  # predict log SR
  predAvlSR.mat[i,] <- int.rsmp + lareakm2.vec*slope.rsmp
}
predAvlSR.mn <- apply(predAvlSR.mat, MARGIN=2, median, na.rm=T)
predAvlSR.up <- apply(predAvlSR.mat, MARGIN=2, quantile, probs=0.975, na.rm=T)
predAvlSR.lo <- apply(predAvlSR.mat, MARGIN=2, quantile, probs=0.025, na.rm=T)

predAvSR.dat <- data.frame(areakm2=10^lareakm2.vec,
                            predAvSR.mn=10^predAvlSR.mn,
                            predAvSR.up=10^predAvlSR.up,
                            predAvSR.lo=10^predAvlSR.lo)
predAvSR.sort <- predAvSR.dat[order(predAvSR.dat$areakm2, decreasing=T),]
head(predAvSR.sort)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(predAvSR.sort, "predAvSRsort.csv", row.names=FALSE)

# reptiles
predReptlSR.mat <- matrix(data=NA, nrow=iter, ncol=length(lareakm2.vec)) # storage matrix
for (i in 1:iter) {
  # resample slope
  slope.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(reptausislSARlinfit.slope), 
                      sd=as.numeric(reptausislSARlinfit.slope.se))
  # resample intercept
  int.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(reptausislSARlinfit.intercept), 
                    sd=as.numeric(reptausislSARlinfit.intercept.se)) 
  # predict log SR
  predReptlSR.mat[i,] <- int.rsmp + lareakm2.vec*slope.rsmp
}
predReptlSR.mn <- apply(predReptlSR.mat, MARGIN=2, median, na.rm=T)
predReptlSR.up <- apply(predReptlSR.mat, MARGIN=2, quantile, probs=0.975, na.rm=T)
predReptlSR.lo <- apply(predReptlSR.mat, MARGIN=2, quantile, probs=0.025, na.rm=T)

predReptSR.dat <- data.frame(areakm2=10^lareakm2.vec,
                           predReptSR.mn=10^predReptlSR.mn,
                           predReptSR.up=10^predReptlSR.up,
                           predReptSR.lo=10^predReptlSR.lo)
predReptSR.sort <- predReptSR.dat[order(predReptSR.dat$areakm2, decreasing=T),]
head(predReptSR.sort)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(predReptSR.sort, "predReptSRsort.csv", row.names=FALSE)

# amphibians
predAmphlSR.mat <- matrix(data=NA, nrow=iter, ncol=length(lareakm2.vec)) # storage matrix
for (i in 1:iter) {
  # resample slope
  slope.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(amphausislSARlinfit.slope), 
                      sd=as.numeric(amphausislSARlinfit.slope.se))
  # resample intercept
  int.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(amphausislSARlinfit.intercept), 
                    sd=as.numeric(amphausislSARlinfit.intercept.se)) 
  # predict log SR
  predAmphlSR.mat[i,] <- int.rsmp + lareakm2.vec*slope.rsmp
}
predAmphlSR.mn <- apply(predAmphlSR.mat, MARGIN=2, median, na.rm=T)
predAmphlSR.up <- apply(predAmphlSR.mat, MARGIN=2, quantile, probs=0.975, na.rm=T)
predAmphlSR.lo <- apply(predAmphlSR.mat, MARGIN=2, quantile, probs=0.025, na.rm=T)

predAmphSR.dat <- data.frame(areakm2=10^lareakm2.vec,
                             predAmphSR.mn=10^predAmphlSR.mn,
                             predAmphSR.up=10^predAmphlSR.up,
                             predAmphSR.lo=10^predAmphlSR.lo)
predAmphSR.sort <- predAmphSR.dat[order(predAmphSR.dat$areakm2, decreasing=T),]
head(predAmphSR.sort)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(predAmphSR.sort, "predAmphSRsort.csv", row.names=FALSE)

# vertebrates (mammals + birds + amphibians + reptiles)
predVertlSR.mat <- matrix(data=NA, nrow=iter, ncol=length(lareakm2.vec)) # storage matrix
for (i in 1:iter) {
  # resample slope
  slope.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(vertausislSARlinfit.slope), 
                      sd=as.numeric(vertausislSARlinfit.slope.se))
  # resample intercept
  int.rsmp <- rnorm(n=length(lareakm2.vec), mean=as.numeric(vertausislSARlinfit.intercept), 
                    sd=as.numeric(vertausislSARlinfit.intercept.se)) 
  # predict log SR
  predVertlSR.mat[i,] <- int.rsmp + lareakm2.vec*slope.rsmp
}
predVertlSR.mn <- apply(predVertlSR.mat, MARGIN=2, median, na.rm=T)
predVertlSR.up <- apply(predVertlSR.mat, MARGIN=2, quantile, probs=0.975, na.rm=T)
predVertlSR.lo <- apply(predVertlSR.mat, MARGIN=2, quantile, probs=0.025, na.rm=T)

predVertSR.dat <- data.frame(areakm2=10^lareakm2.vec,
                             predVertSR.mn=10^predVertlSR.mn,
                             predVertSR.up=10^predVertlSR.up,
                             predVertSR.lo=10^predVertlSR.lo)
predVertSR.sort <- predVertSR.dat[order(predVertSR.dat$areakm2, decreasing=T),]
head(predVertSR.sort)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(predVertSR.sort, "predVertSRsort.csv", row.names=FALSE)


## determine variation in z with incrementally removing islands with the fewest species
head(ausislalaNoZero.NoDups)

## mammals
mamdat <- ausislalaNoZero.NoDups[,c("FID", "mamSR", "larea")]
mamdat <- subset(mamdat, mamSR > 0)
head(mamdat)

# max number of total species per island to remove
rem.max.spp <- 10
z.val <- z.se <- rep(NA, rem.max.spp)
dat.sim <- mamdat
colnames(dat.sim)[2] <- "SR"
for (r in 1:rem.max.spp) {
 dat.incr <- subset(dat.sim, SR >= r)
 fit.larea <- lm(log10(SR) ~ larea, data=dat.incr)
 z.val[r] <- fit.larea$coefficients[2]
 z.se[r] <- summary(fit.larea)$coefficients[4]
}
rem.spp.vec <- 0:(rem.max.spp-1)

## plot z and its se in ggplot2
mam.z.dat <- data.frame(rem.spp=rem.spp.vec, z=z.val, z.se=z.se)
mam.z.plot <- ggplot(mam.z.dat, aes(x=rem.spp, y=z)) +
  geom_point(col="blue") +
  geom_line(col="blue") +
  geom_errorbar(aes(ymin=z-z.se, ymax=z+z.se), width=0.2, col="blue") +
  xlab("number of minimum species removed") +
  ylab("z") +
  theme_minimal()
mam.z.plot


## birds
avdat <- ausislalaNoZero.NoDups[,c("FID", "avSR", "larea")]
avdat <- subset(avdat, avSR > 0)
head(avdat)

# max number of total species per island to remove
rem.max.spp <- 10
z.val <- z.se <- rep(NA, rem.max.spp)
dat.sim <- avdat
colnames(dat.sim)[2] <- "SR"
for (r in 1:rem.max.spp) {
  dat.incr <- subset(dat.sim, SR >= r)
  fit.larea <- lm(log10(SR) ~ larea, data=dat.incr)
  z.val[r] <- fit.larea$coefficients[2]
  z.se[r] <- summary(fit.larea)$coefficients[4]
}
rem.spp.vec <- 0:(rem.max.spp-1)

## plot z and its se in ggplot2
av.z.dat <- data.frame(rem.spp=rem.spp.vec, z=z.val, z.se=z.se)
av.z.plot <- ggplot(av.z.dat, aes(x=rem.spp, y=z)) +
  geom_point(col="red") +
  geom_line(col="red") +
  geom_errorbar(aes(ymin=z-z.se, ymax=z+z.se), width=0.2, col="red") +
  xlab("number of minimum species removed") +
  ylab("z") +
  theme_minimal()
av.z.plot


## reptiles
reptdat <- ausislalaNoZero.NoDups[,c("FID", "reptSR", "larea")]
reptdat <- subset(reptdat, reptSR > 0)
head(reptdat)

# max number of total species per island to remove
rem.max.spp <- 10
z.val <- z.se <- rep(NA, rem.max.spp)
dat.sim <- reptdat
colnames(dat.sim)[2] <- "SR"
for (r in 1:rem.max.spp) {
  dat.incr <- subset(dat.sim, SR >= r)
  fit.larea <- lm(log10(SR) ~ larea, data=dat.incr)
  z.val[r] <- fit.larea$coefficients[2]
  z.se[r] <- summary(fit.larea)$coefficients[4]
}
rem.spp.vec <- 0:(rem.max.spp-1)

## plot z and its se in ggplot2
rept.z.dat <- data.frame(rem.spp=rem.spp.vec, z=z.val, z.se=z.se)
rept.z.plot <- ggplot(rept.z.dat, aes(x=rem.spp, y=z)) +
  geom_point(col="green") +
  geom_line(col="green") +
  geom_errorbar(aes(ymin=z-z.se, ymax=z+z.se), width=0.2, col="green") +
  xlab("number of minimum species removed") +
  ylab("z") +
  theme_minimal()
rept.z.plot


## amphibians
amphdat <- ausislalaNoZero.NoDups[,c("FID", "amphSR", "larea")]
amphdat <- subset(amphdat, amphSR > 0)
head(amphdat)

# max number of total species per island to remove
rem.max.spp <- 10
z.val <- z.se <- rep(NA, rem.max.spp)
dat.sim <- amphdat
colnames(dat.sim)[2] <- "SR"
for (r in 1:rem.max.spp) {
  dat.incr <- subset(dat.sim, SR >= r)
  fit.larea <- lm(log10(SR) ~ larea, data=dat.incr)
  z.val[r] <- fit.larea$coefficients[2]
  z.se[r] <- summary(fit.larea)$coefficients[4]
}
rem.spp.vec <- 0:(rem.max.spp-1)

## plot z and its se in ggplot2
amph.z.dat <- data.frame(rem.spp=rem.spp.vec, z=z.val, z.se=z.se)
amph.z.plot <- ggplot(amph.z.dat, aes(x=rem.spp, y=z)) +
  geom_point(col="brown") +
  geom_line(col="brown") +
  geom_errorbar(aes(ymin=z-z.se, ymax=z+z.se), width=0.2, col="brown") +
  xlab("number of minimum species removed") +
  ylab("z") +
  theme_minimal()
amph.z.plot

# combine all z plots
z.plots <- grid.arrange(mam.z.plot, av.z.plot, rept.z.plot, amph.z.plot, ncol=2)

vert.z.dat <- data.frame(rem.spp=rem.spp.vec, 
                      mam.z=mam.z.dat$z, mam.z.se=mam.z.dat$z.se,
                      av.z=av.z.dat$z, av.z.se=av.z.dat$z.se,
                      rept.z=rept.z.dat$z, rept.z.se=rept.z.dat$z.se,
                      amph.z=amph.z.dat$z, amph.z.se=amph.z.dat$z.se)
# export
head(vert.z.dat)
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(vert.z.dat, "vertZdat.csv", row.names=FALSE)



###########################
###########################
## trait analyses
###########################
###########################

## SahulTraits
## mammals

# import trait data
mamtraits <- read.csv(
  file.path(repo_start_dir, "data", "traits", "SahulTraitsMAM.csv"),
  header = TRUE
)
head(mamtraits)

# create concatenated 'scientificName' column to match ALA data
# there is whitespace after some names. Trim it first
mamtraits$Genus <- trimws(mamtraits$Genus)
mamtraits$Species <- trimws(mamtraits$Species)
mamtraits$scientific <- paste(mamtraits$Genus, mamtraits$Species, sep=" ")
head(mamtraits)

# fix one name to match island data
mamtraits$scientific[mamtraits$scientific == "Rattus lutreola"] <- "Rattus lutreolus"
mamtraits$scientific

# merge with island ALA dataset
head(ausisles.mamala.df6)

## unique species only
ausisles.mamala.df.unique <- unique(ausisles.mamala.df6[,c("FID", "scientific")])
dim(ausisles.mamala.df.unique)
ausisles.mamala.traits <- merge(ausisles.mamala.df.unique, mamtraits, by="scientific", all.x=F)
head(ausisles.mamala.traits)
dim(ausisles.mamala.traits)
table(ausisles.mamala.traits$FID)

# which don't have any matches?
unique(ausisles.mamala.traits$scientific[is.na(ausisles.mamala.traits$Body.mass_Mean..g.)]) # all good now

# make a list of unique species and traits
sp_traits <- ausisles.mamala.traits
sp_traits <- sp_traits[,!names(sp_traits) %in% c("FID","X","Family","Genus","Species","Introduced..y.n.")]
sp_traits <- unique(sp_traits)

# check distributions of the traits being used - transform if skewed
hist(sp_traits$Body.mass_Mean..g.) # needs to be log transformed (skewed) and renamed logBodyMass (or something like that)
sp_traits$Log_Body_mass <- log(sp_traits$Body.mass_Mean..g.)
hist(sp_traits$Log_Body_mass)
sp_traits$Body.mass_Mean..g. <- NULL

hist(sp_traits$Total.body.Length_Mean..mm.) # needs to be log transformed (skewed) and renamed log...
sp_traits$Log_TL <- log(sp_traits$Total.body.Length_Mean..mm.)
hist(sp_traits$Log_TL)
sp_traits$Total.body.Length_Mean..mm. <- NULL

hist(sp_traits$SVL_Mean..mm.)
sp_traits$Log_SVL <- log(sp_traits$SVL_Mean..mm.)
hist(sp_traits$Log_SVL)
sp_traits$SVL_Mean..mm. <- NULL

hist(sp_traits$Longevity..days.)
sp_traits$Log_longevity <- log((sp_traits$Longevity..days.))
hist(sp_traits$Log_longevity)
sp_traits$Longevity..days. <- NULL

hist(sp_traits$Gestation.length..days.)
sp_traits$Log_Gestation_length <- log(sp_traits$Gestation.length..days.)
hist(sp_traits$Log_Gestation_length)
sp_traits$Gestation.length..days. <- NULL

hist(sp_traits$Litter.clutch.size)
hist(log(sp_traits$Litter.clutch.size)) #still skewed but a slight improvement
sp_traits$Log_clutch_size <- log(sp_traits$Litter.clutch.size)
sp_traits$Litter.clutch.size <- NULL

hist(sp_traits$Litters.clutches.per.year)
hist(log(sp_traits$Litters.clutches.per.year))
sp_traits$Log_litters_yr <- log(sp_traits$Litters.clutches.per.year)
sp_traits$Litters.clutches.per.year <- NULL

hist(sp_traits$Weaning.age..days..)
hist(log(sp_traits$Weaning.age..days..))
sp_traits$Log_weaning_age <- log(sp_traits$Weaning.age..days..)
sp_traits$Weaning.age..days.. <- NULL

hist(sp_traits$trophic_level)

# Log transform days to sexual maturity because it shows a log/log relationship with body size
hist(sp_traits$Sexual.maturity..days..)
sp_traits$Log_Sexual_maturity_days <- log(sp_traits$Sexual.maturity..days..)
sp_traits$Sexual.maturity..days.. <- NULL

hist(sp_traits$brain_mass_g)
hist(log(sp_traits$brain_mass_g))
sp_traits$Log_brain_mass <- log(sp_traits$brain_mass_g)
sp_traits$brain_mass_g <- NULL

colnames(sp_traits)
str(sp_traits)

# factors to factor format
sp_traits$Sociality <- as.factor(sp_traits$Sociality)
sp_traits$Plant..0.1. <- as.factor(sp_traits$Plant..0.1.)
sp_traits$Terrestrial.vertebrate..0.1. <- as.factor(sp_traits$Terrestrial.vertebrate..0.1.)
sp_traits$Fish..0.1. <- as.factor(sp_traits$Fish..0.1.)
sp_traits$Invertebrate..0.1. <- as.factor(sp_traits$Invertebrate..0.1.)
sp_traits$Carrion..0.1. <- as.factor(sp_traits$Carrion..0.1.)
sp_traits$DigitsWebbed <- as.factor(sp_traits$DigitsWebbed)
sp_traits$DigitsClaws <- as.factor(sp_traits$DigitsClaws)
sp_traits$DigitsFlippers <- as.factor(sp_traits$DigitsFlippers)
sp_traits$DigitsHooves <- as.factor(sp_traits$DigitsHooves)
sp_traits$LocoAquatic <- as.factor(sp_traits$LocoAquatic)
sp_traits$LocoArboreal <- as.factor(sp_traits$LocoArboreal)
sp_traits$LocoFossorial <- as.factor(sp_traits$LocoFossorial)
sp_traits$LocoGliding <- as.factor(sp_traits$LocoGliding)
sp_traits$LocoCursorial <- as.factor(sp_traits$LocoCursorial)
sp_traits$LocoSaltation <- as.factor(sp_traits$LocoSaltation)
sp_traits$LocoTerrestrial <- as.factor(sp_traits$LocoTerrestrial)
sp_traits$day_active <- as.factor(sp_traits$day_active)
sp_traits$night_active <- as.factor(sp_traits$night_active)
sp_traits$crepuscular_active <- as.factor(sp_traits$crepuscular_active)
sp_traits$niche_aerial <- as.factor(sp_traits$niche_aerial)
sp_traits$niche_arboreal <- as.factor(sp_traits$niche_arboreal)
sp_traits$niche_ground <- as.factor(sp_traits$niche_ground)
sp_traits$niche_marine <- as.factor(sp_traits$niche_marine)
sp_traits$niche_scansorial <- as.factor(sp_traits$niche_scansorial)
str(sp_traits)

dim(sp_traits)

sp_traits$scientific

# check for NAs
na_counts <- sapply(sp_traits, function(x) sum(is.na(x)))
na_counts

## make list of mammal communities by island (FID)
ausisles.mamala.traits.list <- split(ausisles.mamala.traits, ausisles.mamala.traits$FID)
# View(ausisles.mamala.traits.list[[which.max(sapply(ausisles.mamala.traits.list, nrow))]]) # view the island with the most records

# make a presence absence matrix with row = FID and colname = species
combined_unique <- unique(ausisles.mamala.traits[, c("FID", "scientific")])
island_pres <- table(combined_unique$FID, combined_unique$scientific)

# convert table to a data frame with species as columns
island_pres_df <- as.data.frame.matrix(island_pres)

# add FID as its own column (from row names)
island_pres_df$FID <- rownames(island_pres_df)

# move FID to the first column
island_pres_df <- island_pres_df[, c("FID", setdiff(names(island_pres_df), "FID"))]

# reset row names
rownames(island_pres_df) <- NULL

# trait type data frame
tt <- data.frame(trait_name = names(sp_traits), trait_type=NA)

# fix the trait_type column
tt$trait_type[tt$trait_name %in% c("Sociality")] <- "N"
tt$trait_type[tt$trait_name %in% c("Plant..0.1.","Terrestrial.vertebrate..0.1.","Fish..0.1.",
                                   "Invertebrate..0.1.","Carrion..0.1.",
                                   "DigitsWebbed","DigitsClaws","DigitsFlippers","DigitsHooves",
                                   "LocoAquatic","LocoArboreal","LocoFossorial","LocoGliding",
                                   "LocoCursorial","LocoSaltation","LocoTerrestrial",
                                   "day_active","night_active","crepuscular_active",
                                   "niche_aerial","niche_arboreal","niche_ground","niche_marine",
                                   "niche_scansorial")] <- "F"
tt$trait_type[tt$trait_name %in% c("Total.body.Length_Mean..mm.","Log_Sexual_maturity_days","trophic_level",
                                   "Log_Body_mass","Log_TL","Log_SVL","Log_longevity","Log_Gestation_length",
                                   "Log_clutch_size","Log_litters_yr","Log_weaning_age","Log_brain_mass")] <- "Q"
# add the fuzzy column
tt$fuzzy_name[tt$trait_name %in% c("Plant..0.1.","Terrestrial.vertebrate..0.1.","Fish..0.1.",
                                   "Invertebrate..0.1.","Carrion..0.1.")] <- "diet"
tt$fuzzy_name[tt$trait_name %in% c("DigitsWebbed","DigitsClaws","DigitsFlippers","DigitsHooves")] <- "digits"
tt$fuzzy_name[tt$trait_name %in% c("LocoAquatic","LocoArboreal","LocoFossorial","LocoGliding",
                                   "LocoCursorial","LocoSaltation","LocoTerrestrial")] <- "locomotion"
tt$fuzzy_name[tt$trait_name %in% c("day_active","night_active","crepuscular_active")] <- "activity_time"
tt$fuzzy_name[tt$trait_name %in% c("niche_aerial","niche_arboreal","niche_ground","niche_marine",
                                   "niche_scansorial")] <- "niche"
tt$fuzzy_name <- ifelse(is.na(tt$fuzzy_name), tt$trait_name, tt$fuzzy_name)

# remove non-trait rows  
tt <- tt[!tt$trait_name %in% c("scientific", "Limbs"),]

# species as row name in sp_traits
row.names(sp_traits) <- sp_traits$scientific
sp_traits$scientific <- NULL

# remove limbs column - they all have four
sp_traits$Limbs <- NULL

# format data in sp_traits. mFD required particular formatting
# loop over each trait defined in tt
for (i in seq_len(nrow(tt))) {
  trait <- tt$trait_name[i]
  type <- tt$trait_type[i]
  
  if (trait %in% colnames(sp_traits)) {
    if (type == "N") {
      sp_traits[[trait]] <- as.factor(sp_traits[[trait]])
    } else if (type == "Q" || type == "F") {
      sp_traits[[trait]] <- as.numeric(sp_traits[[trait]])
    } else {
      warning(paste("unknown trait type for", trait))
    }
  } else {
    warning(paste("Trait", trait, "not found in sp_traits"))
  }
}

# remove fuzzy name for non-fuzzy columns
tt$fuzzy_name <- ifelse(tt$fuzzy_name%in%c("diet","digits","locomotion","activity_time","niche"),tt$fuzzy_name, NA )

# species traits summary:
traits_summ <- mFD::sp.tr.summary(
  tr_cat     = tt,   
  sp_tr      = sp_traits, 
  stop_if_NA = TRUE)

#traits_summ$"tr_types" 
#traits_summ$"mod_list"

# summary of the assemblages * species dataframe:
island_pres_mat <- island_pres_df
row.names(island_pres_mat) <- island_pres_mat$FID
island_pres_mat$FID <- NULL
island_pres_mat[] <- lapply(island_pres_mat, as.numeric)
island_pres_mat <- as.matrix(island_pres_mat)

isl_summ <- mFD::asb.sp.summary(asb_sp_w = island_pres_mat)
isl_summ$"asb_sp_richn" # sp richness by island (non-zero only)

# remove variables with no variation
sp_traits$DigitsFlippers <- NULL
sp_traits$DigitsHooves <- NULL  # can change this if invasives are added
sp_traits$LocoGliding <- NULL
sp_traits$LocoSaltation <- NULL
sp_traits$niche_marine <- NULL
sp_traits$niche_scansorial <- NULL

#remove redundant variable
sp_traits$Log_SVL <- NULL

# Check which are highly correlate with body mass
nums <- c("Log_Sexual_maturity_days", "trophic_level", "Log_Body_mass", "Log_TL",  "Log_longevity",
          "Log_Gestation_length", "Log_clutch_size", "Log_litters_yr", "Log_weaning_age", "Log_brain_mass")

# for (col in nums) {
#   # Calculate correlation (use complete.obs to ignore NAs)
#   corr <- cor(sp_traits[[col]], sp_traits[["Log_Body_mass"]], use = "complete.obs")
#   corr_text <- paste0("r = ", round(corr, 2))
#   
#   # Create the scatter plot
#   plot(sp_traits[[col]], sp_traits[["Log_Body_mass"]],
#        xlab = col, ylab = "Log mass",
#        main = paste(corr_text))
#   
#   # Optional pause
#   readline(prompt = "Press [Enter] to continue...")
# }

# TL, longevity, weaning age, and brain mass are all highly correlated (>0.6) with mass. Use residuals.
sp_traits$Log_TLResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_TL))
sp_traits$Log_TL <- NULL
sp_traits$Log_LongevityResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_longevity))
sp_traits$Log_longevity <- NULL
sp_traits$Log_WeaningAgeResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_weaning_age))
sp_traits$Log_weaning_age <- NULL
sp_traits$Log_BrainMassResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_brain_mass))
sp_traits$Log_brain_mass <- NULL

# fix some names in tt
tt <- tt[!tt$trait_name%in%c("DigitsFlippers","DigitsHooves","LocoGliding","LocoSaltation","niche_marine","niche_scansorial","Log_SVL"),]
tt$trait_name[tt$trait_name=="Log_TL"] <- "Log_TLResid"
tt$trait_name[tt$trait_name=="Log_longevity"] <- "Log_LongevityResid"
tt$trait_name[tt$trait_name=="Log_weaning_age"] <- "Log_WeaningAgeResid"
tt$trait_name[tt$trait_name=="Log_brain_mass"] <- "Log_BrainMassResid"

# cut trait type df back to traits in sp_traits
tt <- tt[tt$trait_name%in%names(sp_traits),]

# reorder rows to match cols in sp_traits
tt <- tt[match(names(sp_traits), tt$trait_name), ]

sp_dist <- mFD::funct.dist(  # might want to change w.type
  sp_tr         = sp_traits,
  tr_cat        = tt,
  metric        = "gower",
  scale_euclid  = "scale_center",
  ordinal_var   = "classic",
  weight_type   = "equal",
  stop_if_NA    = TRUE)

# above appears to work but check with gawdis
# calculate functional distances
gaw.groups <- gawdis(sp_traits, w.type = "equal", 
                     groups = c(1,2,2,2,2,2,3,4,4,5,5,5,5,5,6,6,6,7,7,7,8,9,10,11,12,13,14,15,16),
                     fuzzy=c(3,5,6,7,8))   # warning about unbalanced distribution of some traits 
# (traits where most species belong to one category) 

# remove the unbalanced traits
traits_to_remove <- c(
  "Terrestrial.vertebrate..0.1.", "Fish..0.1.", "Carrion..0.1.",
  "DigitsClaws", "LocoAquatic", "LocoFossorial", "LocoCursorial",
  "day_active", "niche_aerial", "niche_arboreal"
)
sp_traits_clean <- sp_traits[, !(names(sp_traits) %in% traits_to_remove)]
tt_clean <- tt[!(tt$trait_name %in% traits_to_remove), ]

summary(sp_traits_clean)
head(sp_traits_clean)

# rerun to calculate distances
# calculate functional distances
gdist <- gawdis(sp_traits_clean,w.type = "equal", 
                groups = c(1,2,2,3,4,5,5,6,6,7,8,9,10,11,12,13,14,15,16),
                fuzzy=c(3,6,7))      

attr(gdist,"correls") # some traits contribute more to variation in trait space
attr(gdist,"weights") # all have positive weights

# compute multidimensional functional spaces (PCoA) and assess their quality
qual <- quality.fspaces(sp_dist = gdist, fdendro = "average",maxdim_pcoa = 19,
                        deviation_weighting = c("absolute", "squared"),fdist_scaling = c(TRUE, FALSE)) 

# how much variation explained by each PCoA?
round(qual$"quality_fspaces", 3)
eigs <- qual$details_fspaces$pc_eigenvalues
Esum <- sum(eigs$Eigenvalues)
eigs$perc <- eigs$Eigenvalues/Esum
cbind(rownames(eigs),cumsum(eigs$perc))
plot(rownames(eigs),cumsum(eigs$perc))
print(cumsum(eigs$perc)[2]) # 2 eigs explain 61% of variation
print(cumsum(eigs$perc)[3]) # 3 eigs explain xx% of variation
print(cumsum(eigs$perc)[4]) # 4 eigs  explain 78% of variation

# position of species on PCoA axes
sp_coords <- qual$details_fspaces$sp_pc_coord

# calculate functional diversity indices
# need matrix of 1s and 0s where row = community and column = species -> the presence_matrix
# cut matrix to islands with 3 or more species
rs <- which(rowSums(island_pres_mat) > 3)
enough <- island_pres_mat[rs,]

dim(sp_coords)
dim(enough)

# correlations between traits and axes
Tcorrs1 <- traits.faxes.cor(sp_tr = sp_traits, sp_faxes_coord = sp_coords[,paste("PC",1:3, sep="")])
Tcorrs1 <- Tcorrs1[order(Tcorrs1$axis, Tcorrs1$value), ]

## details
alpha_FD3 <- alpha.fd.multidim(
  sp_faxes_coord = sp_coords[, paste("PC", 1:3, sep = "")],
  asb_sp_w       = as.matrix(enough)
)
dets3 <- alpha_FD3$details

## centroids (no need to sub-sample)
cr <- function(x, n_coords) {
  coords <- x$asb_G_coord
  
  # dynamically bind the specified number of coords
  cents_list <- lapply(1:n_coords, function(i) coords[[i]])
  cents <- do.call(rbind, cents_list)
  cents <- data.frame(cents)
  cents$FID <- names(coords)[1:n_coords]
  cents$FID <- gsub("traits_", "", cents$FID)
  return(cents)
}
centroids3 <- cr(dets3, dim(enough)[1])

# merge centroids with island data
head(ausisldatcorr)
ausisles.mamala.centroids <- merge(centroids3, ausisldatcorr, by="FID", all.x=TRUE)
ausisles.mamala.centroids$larea <- log10(ausisles.mamala.centroids$area_2/1e6)
ausisles.mamala.centroids$ldistance <- log10(ausisles.mamala.centroids$distance/1e3)
head(ausisles.mamala.centroids)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(ausisles.mamala.centroids, file="AUS_mamala_centroids.csv", row.names=FALSE)


## plot PC1 by area_2 in ggplot2
pc1centroidarea <- ggplot(ausisles.mamala.centroids, aes(x=(area_2/1e6), y=PC1)) +
  geom_point() +
  scale_x_log10() +
  geom_smooth(method="lm", se=TRUE, col="blue") +
  xlab("island area (km2)") +
  ylab("PC1 centroid") +
  theme_minimal()
pc1centroidarea

## linear fit
pc1centroidarea.fit <- lm(PC1 ~ log10(area_2/1e6), data=ausisles.mamala.centroids)
summary(pc1centroidarea.fit)

## plot PC2 by area_2 in ggplot2
pc2centroidarea <- ggplot(ausisles.mamala.centroids, aes(x=(area_2/1e6), y=PC2)) +
  geom_point() +
  geom_smooth(method="lm", se=TRUE, col="blue") +
  scale_x_log10() +
  xlab("island area (km2)") +
  ylab("PC2 centroid") +
  theme_minimal()
pc2centroidarea

pc2centroidarea.fit <- lm(PC2 ~ log10(area_2/1e6), data=ausisles.mamala.centroids)
summary(pc2centroidarea.fit)

## plot PC3 by area_2 in ggplot2
pc3centroidarea <- ggplot(ausisles.mamala.centroids, aes(x=(area_2/1e6), y=PC3)) +
  geom_point() +
  scale_x_log10() +
  geom_smooth(method="lm", se=TRUE, col="blue") +
  xlab("island area (km2)") +
  ylab("PC3 centroid") +
  theme_minimal()
pc3centroidarea

pc3centroidarea.fit <- lm(PC3 ~ log10(area_2/1e6), data=ausisles.mamala.centroids)
summary(pc3centroidarea.fit)



FD <- alpha.fd.multidim(sp_faxes_coord = sp_coords[,paste("PC",1:3, sep="")], asb_sp_w = as.matrix(enough)) # cut to islands with 3 or more species, can only use 2 PCoAs
inds <- FD$functional_diversity_indices  
inds$FID <- as.numeric(rownames(inds)) # add FID to indices

# merge with island data
head(inds)
head(ausisldatcorr)
ausisles.mamala.traitIndices <- merge(inds, ausisldatcorr, by="FID", all.x=TRUE)
head(ausisles.mamala.traitIndices)

# trait diversity by island area
plot(log10(ausisles.mamala.traitIndices$area_2/1e6), log10(ausisles.mamala.traitIndices$fric), pch=19)

head(ausisles.mamala.traitIndices)
ausisles.mamala.traitIndices$larea <- log10(ausisles.mamala.traitIndices$area_2/1e6)
ausisles.mamala.traitIndices$lfric <- log10(ausisles.mamala.traitIndices$fric) 
ausisles.mamala.traitIndices$lSR <- log10(ausisles.mamala.traitIndices$sp_richn) 

# SAR
## power-law values
SARlinfit2 <- lm(lSR ~ larea, data=ausisles.mamala.traitIndices) # with fewer islands in this dataset
summary(SARlinfit2)

SARlinfit.slope <- SARlinfit2$coefficients[2]
SARlinfit.intercept <- SARlinfit2$coefficients[1]
SARlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
SARlinfit.slope.se <- summary(SARlinfit2)$coefficients[4]
SARlinfit.slope.se
SARlinfit.intercept
10^SARlinfit.intercept

SARlinpred <- predict(SARlinfit2, newdata=data.frame(larea=ausisles.mamala.traitIndices$larea), interval = "confidence", level = 0.95)
SARlinpred.out <- data.frame(larea = ausisles.mamala.traitIndices$larea, SARlinpred)
head(SARlinpred.out)
SARlinpred.out$sarpred <- 10^SARlinpred.out$fit
SARlinpred.out$sarpredlo <- 10^SARlinpred.out$lwr
SARlinpred.out$sarpredup <- 10^SARlinpred.out$upr
SARlinpred.out$areakm2 <- 10^(SARlinpred.out$larea)
head(SARlinpred.out)

SARlinpred.sort <- SARlinpred.out[order(SARlinpred.out$areakm2),]
head(SARlinpred.sort)
dim(SARlinpred.sort)
head(ausisles.mamala.traitIndices)

# output data for outside graphing
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(SARlinpred.sort, file="AUS_SARlinpredmam.csv", row.names=FALSE)

# trait diversity by island area
plot(log10(ausisles.mamala.traitIndices$distance/1000), logit(ausisles.mamala.traitIndices$fric), pch=19)
d2mmamfric.fit <- lm(logit(fric) ~ log10(distance/1000), data=ausisles.mamala.traitIndices)
summary(d2mmamfric.fit)

## export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(ausisles.mamala.traitIndices, file="AUSmamala_traitIndices.csv", row.names=FALSE)
head(ausisles.mamala.traitIndices)

## functional richness
FRIClinfit <- lm(lfric ~ larea, data=ausisles.mamala.traitIndices)
summary(FRIClinfit)
FRIClinfit.slope <- FRIClinfit$coefficients[2]
FRIClinfit.intercept <- FRIClinfit$coefficients[1]
FRIClinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
FRIClinfit.slope.se <- summary(FRIClinfit)$coefficients[4]
FRIClinfit.slope.se
FRIClinfit.intercept
10^FRIClinfit.intercept

FRIClinpred <- predict(FRIClinfit, newdata=data.frame(larea=ausisles.mamala.traitIndices$larea), interval = "confidence", level = 0.95)
FRIClinpred.out <- data.frame(larea = ausisles.mamala.traitIndices$larea, FRIClinpred)
head(FRIClinpred.out)
FRIClinpred.out$fricpred <- 10^FRIClinpred.out$fit
FRIClinpred.out$fricpredlo <- 10^FRIClinpred.out$lwr
FRIClinpred.out$fricpredup <- 10^FRIClinpred.out$upr
FRIClinpred.out$areakm2 <- 10^(FRIClinpred.out$larea)
head(FRIClinpred.out)

FRIClinpred.sort <- FRIClinpred.out[order(FRIClinpred.out$areakm2),]
head(FRIClinpred.sort)
dim(FRIClinpred.sort)
head(ausisles.mamala.traitIndices)

# output data for outside graphing
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(FRIClinpred.sort, file="AUS_FRIClinpredmam.csv", row.names=FALSE)

## functional nearest-neighbour distance
head(ausisles.mamala.traitIndices)
ausisles.mamala.traitIndices$lfnnd <- log10(ausisles.mamala.traitIndices$fnnd) # log transform
head(ausisles.mamala.traitIndices)

FNNDlinfit <- lm(lfnnd ~ larea, data=ausisles.mamala.traitIndices)
summary(FNNDlinfit)
FNNDlinfit.slope <- FNNDlinfit$coefficients[2]
FNNDlinfit.intercept <- FNNDlinfit$coefficients[1]
FNNDlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
FNNDlinfit.slope.se <- summary(FNNDlinfit)$coefficients[4]
FNNDlinfit.slope.se
FNNDlinfit.intercept
10^FNNDlinfit.intercept

FNNDlinpred <- predict(FNNDlinfit, newdata=data.frame(larea=ausisles.mamala.traitIndices$larea), interval = "confidence", level = 0.95)
FNNDlinpred.out <- data.frame(larea = ausisles.mamala.traitIndices$larea, FNNDlinpred)
head(FNNDlinpred.out)
FNNDlinpred.out$fricpred <- 10^FNNDlinpred.out$fit
FNNDlinpred.out$fricpredlo <- 10^FNNDlinpred.out$lwr
FNNDlinpred.out$fricpredup <- 10^FNNDlinpred.out$upr
FNNDlinpred.out$areakm2 <- 10^(FNNDlinpred.out$larea)
head(FNNDlinpred.out)

FNNDlinpred.sort <- FNNDlinpred.out[order(FNNDlinpred.out$areakm2),]
head(FNNDlinpred.sort)
dim(FNNDlinpred.sort)
head(ausisles.mamala.traitIndices)

# output data for outside graphing
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(FNNDlinpred.sort, file="AUS_FNNDlinpredmam.csv", row.names=FALSE)



# island area versus species richness
FD.SR.area.plot <- ggplot(ausisles.mamala.traitIndices, aes(x=area, y=sp_richn)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("mammal species richness") +
  ggtitle("species richness vs. island area") +
  theme_minimal()
FD.SR.area.plot

# plot functional trait index relationships to island area
FD.fric.plot <- ggplot(ausisles.mamala.traitIndices, aes(x=area, y=fric)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("mammal species functional richness") +
  ggtitle("functional richness vs. island area") +
  theme_minimal()
FD.fric.plot

FD.fnnd.plot <- ggplot(ausisles.mamala.traitIndices, aes(x=area, y=fnnd)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("mammal functional nearest neighbour distance") +
  ggtitle("functional nearest neighbour distance vs. island area") +
  theme_minimal()
FD.fnnd.plot

grid.arrange(FD.SR.area.plot, FD.fric.plot, FD.fnnd.plot, ncol=3, nrow=1)




# species richness vs. functional diversity
FD.SR.fdis.plot <- ggplot(ausisles.mamala.traitIndices, aes(x=sp_richn, y=fdis)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("mammal species richness") +
  ylab("functional dispersion") +
  ggtitle("functional dispersion vs. species richness") +
  theme_minimal()
FD.SR.fdis.plot


FD.SR.fnnd.plot <- ggplot(ausisles.mamala.traitIndices, aes(x=sp_richn, y=fnnd)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("mammal species richness") +
  ylab("functional nearest neighbour distance") +
  ggtitle("functional nearest neighbour distance vs. species richness") +
  theme_minimal()
FD.SR.fnnd.plot


## merge islSRnoZero & for export
mamTraitSRout <- merge(mamausislnoZero, ausisles.mamala.traitIndices, by="FID", all.x=F)
head(mamTraitSRout)
dim(mamTraitSRout)
setwd("/Users/brad0317/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(mamTraitSRout, file="AUSislmamTraitSR.csv", row.names=FALSE)


# scale SR & FR data to examine z on same scale
head(mamTraitSRout)
mamTraitSRout$lSR.sc <- scale(mamTraitSRout$lSR, center = TRUE, scale = TRUE)
mamTraitSRout$lfric.sc <- scale(logit(mamTraitSRout$fric), center = TRUE, scale = TRUE)

SARlinfit.sc <- lm(lSR.sc ~ log10(area_2.x/1e6), data=mamTraitSRout)
summary(SARlinfit.sc)

FRIClinfit.sc <- lm(lfric.sc ~ log10(area_2.x/1e6), data=mamTraitSRout)
summary(FRIClinfit.sc)
plot(log10(mamTraitSRout$area_2.x/1e6), mamTraitSRout$lfric.sc, xlab="island area (km2)",
     ylab="scaled logit functional richness", cex=0.8, col="lightblue")
abline(FRIClinfit.sc, col="blue", lwd=2, lty=2)

mammal_fd_richness_null <- richness_constrained_fd_null(
  sp_coords = sp_coords,
  presence = island_pres_mat,
  observed_indices = ausisles.mamala.traitIndices,
  taxon = "mammals",
  output_dir = getwd(),
  output_prefix = "AUS_mammal",
  n_iter = 999
)


#############################
#############################
## bird traits (AVONET)
#############################
#############################

# read in 3 versions (different taxonomy used in each)
bl <- read_excel(
  file.path(repo_start_dir, "data", "traits", "AVONET1_Birdlife.xlsx"),
  sheet = "AVONET1_BirdLife"
)
eb <- read_excel(
  file.path(repo_start_dir, "data", "traits", "AVONET2_eBird.xlsx"),
  sheet = "AVONET2_eBird"
)
bt <- read_excel(
  file.path(repo_start_dir, "data", "traits", "AVONET3_BirdTree.xlsx"),
  sheet = "AVONET3_BirdTree"
)

# missing data appears to have been imputed
dim(bl)
colnames(bl)
table(bl$Beak.Length_Culmen > 0)
table(bl$Mass > 0)

# colnames differ among datasets - seems to just be taxonomic and distribution information
#View(cbind(names(bl),(names(bl) %in% names(eb))))
#View(cbind(names(bl),(names(bl) %in% names(bt))))
#View(cbind(names(bt),(names(bt) %in% names(bl))))

names(bl)
keep <- c("Species1","Beak.Length_Culmen", "Beak.Length_Nares", "Beak.Width", "Beak.Depth", "Tarsus.Length","Wing.Length",
          "Kipps.Distance","Secondary1", "Hand-Wing.Index", "Tail.Length", "Mass","Mass.Source", "Mass.Refs.Other",
          "Inference", "Traits.inferred", "Reference.species",  "Habitat", "Habitat.Density", "Migration", "Trophic.Level",
          "Trophic.Niche", "Primary.Lifestyle", "Min.Latitude", "Max.Latitude", "Centroid.Latitude", "Centroid.Longitude",
          "Range.Size")

rm_keep <- c("Beak.Length_Culmen", "Secondary1","Kipps.Distance", "Mass.Source", "Mass.Refs.Other","Inference", 
             "Traits.inferred", "Reference.species", "Habitat", "Trophic.Niche", "Min.Latitude", "Max.Latitude",
             "Centroid.Latitude",  "Centroid.Longitude", "Range.Size") 
# removed "Habitat" and"Trophic.Niche" because there are similar variables with broader categories
# (less problematic when calculating Gower distances)
# removed distribution data to keep the island analyses independent of species distribution

# make the selection adjustment
keep <- keep[!keep%in%rm_keep]

bl_traits <- bl[,names(bl) %in% keep]
colnames(bl_traits)

# remove the kiwis - the wing lengths and tail lengths are off
bl_traits <- bl_traits[bl_traits$Wing.Length>0.1,]

# check for correlations with mass
# select only numeric columns
numeric_data <- bl_traits[sapply(bl_traits, is.numeric)]

# remove Mass and non-numeric column from set of predictors
other_vars <- setdiff(names(numeric_data), "Mass")

# remove rows with NA or non-positive values (log requires positive numbers)
filtered_data <- numeric_data[complete.cases(numeric_data[, c("Mass", other_vars)]), ]
filtered_data <- filtered_data[apply(filtered_data[, c("Mass", other_vars)], 1, function(x) all(x > 0)), ]

# log-transform data
log_data <- log10(filtered_data)

# compute correlations between log(Mass) and log(other variables)
sapply(other_vars, function(col) cor(log_data[[col]], log_data$Mass))

# Set up plotting area: adjust number of rows/columns based on number of traits
par(mfrow = c(3, 3))  # e.g., 3 rows and 3 columns = 9 plots

# Loop through each trait
for (trait in other_vars) {
  plot(log_data[[trait]], log_data$Mass,
       xlab = paste("log(", trait, ")", sep = ""),
       ylab = "log(Mass)",
       #main = paste("log(Mass) vs.", trait),
       pch = 16, col = "darkgreen")
}



# some are correlated with mass.
# consider using residuals against mass for beak length, beak width,
# beak depth, tarsus length, wing length, and tail length
logresids <- function (x,y) { LogResid <- resid(lm(log(x)~log(y))) }
bl_traits$BeakLengthResids <- logresids(bl_traits$Mass,bl_traits$Beak.Length_Nares)
bl_traits$Beak.Length_Nares <- NULL
bl_traits$BeakWidthResids <- logresids(bl_traits$Mass,bl_traits$Beak.Width)
bl_traits$Beak.Width <- NULL
bl_traits$BeakDepthResids <- logresids(bl_traits$Mass,bl_traits$Beak.Depth)
bl_traits$Beak.Depth <- NULL
bl_traits$TarsusLengthResids <- logresids(bl_traits$Mass,bl_traits$Tarsus.Length)
bl_traits$Tarsus.Length <- NULL
bl_traits$WingLengthResids <- logresids(bl_traits$Mass,bl_traits$Wing.Length)
bl_traits$Wing.Length <- NULL
bl_traits$TailLengthResids <- logresids(bl_traits$Mass,bl_traits$Tail.Length)
bl_traits$Tail.Length <- NULL

# examine data
colnames(bl_traits)
str(bl_traits)
bl_traits$Species1

# any NAs?
na_counts <- sapply(bl_traits, function(x) sum(is.na(x)))
na_counts

# merge with island ALA dataset
head(ausisles.avala.df)

# unique species only
ausisles.avala.df.unique <- unique(ausisles.avala.df[,c("FID", "scientific")])
head(ausisles.avala.df.unique)
colnames(ausisles.avala.df.unique)[2] <- 'Species1' # rename to match AVONET

# any NAs?
na_counts2 <- sapply(ausisles.avala.df.unique, function(x) sum(is.na(x)))
na_counts2

ausisles.avala.traits <- merge(ausisles.avala.df.unique, bl_traits, by="Species1", all.x=F)
head(ausisles.avala.traits)
dim(ausisles.avala.traits)
table(ausisles.avala.traits$FID)

# any NAs?
na_counts3 <- sapply(ausisles.avala.traits, function(x) sum(is.na(x)))
na_counts3

# which don't have any matches?
colnames(bl_traits)
unique(ausisles.avala.traits$Species1[is.na(ausisles.avala.traits$Mass)]) # all good now

# make a list of unique species and traits
avsp_traits <- ausisles.avala.traits
head(avsp_traits)
avsp_traits <- avsp_traits[,!names(avsp_traits) %in% c("FID")]
avsp_traits <- unique(avsp_traits)

# any NAs?
na_counts4 <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts4

# check distributions of the traits being used - transform if skewed
hist(avsp_traits$Mass) # needs to be log transformed (skewed) and renamed logBodyMass (or something like that)
avsp_traits$Log_Body_mass <- log(avsp_traits$Mass)
hist(avsp_traits$Log_Body_mass)
avsp_traits$Mass <- NULL

table(avsp_traits$Migration)
# str(avsp_traits$Migration)
# avsp_traits$Migration <- as.integer(avsp_traits$Migration) # change to integer
# str(avsp_traits$Migration)
# hist(avsp_traits$Migration)
avsp_traits$Migration <- as.factor(avsp_traits$Migration)
avsp_traits$Habitat.Density <- as.factor(avsp_traits$Habitat.Density)
avsp_traits$Primary.Lifestyle <- as.factor(avsp_traits$Primary.Lifestyle)

table(avsp_traits$Trophic.Level)

# check trophic level from mammals for recoding birds
mamtraits$scientific
mamtraits[which(mamtraits$scientific == "Sarcophilus harrisii"),"trophic_level"] # carnivore trophic level = 3
mamtraits[which(mamtraits$scientific == "Wallabia bicolor"),"trophic_level"] # herbivore trophic level = 1

avsp_traits$trophic_level <- as.factor(ifelse(avsp_traits$Trophic.Level == "Carnivore", 3,
                                               ifelse(avsp_traits$Trophic.Level == "Herbivore", 1,
                                                      ifelse(avsp_traits$Trophic.Level == "Omnivore", 2, NA))))
table(avsp_traits$trophic_level)
avsp_traits$Trophic.Level <- NULL

table(avsp_traits$Habitat.Density)

table(avsp_traits$Primary.Lifestyle)

# any NAs?
na_counts4 <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts4

dim(avsp_traits)
avsp_traits$Species1

# check for NAs
na_counts <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts

# check structure
str(avsp_traits)

## make list of bird communities by island (FID)
ausisles.avala.traits.list <- split(ausisles.avala.traits, ausisles.avala.traits$FID)
#View(ausisles.avala.traits.list[[which.max(sapply(ausisles.avala.traits.list, nrow))]]) # view the island with the most records

# make a presence absence matrix with row = FID and colname = species
combined_unique <- unique(ausisles.avala.traits[, c("FID", "Species1")])
island_pres <- table(combined_unique$FID, combined_unique$Species1)

# convert table to a data frame with species as columns
island_pres_df <- as.data.frame.matrix(island_pres)

# any NAs?
na_counts5 <- sapply(island_pres_df, function(x) sum(is.na(x)))
na_counts5

# add FID as its own column (from row names)
island_pres_df$FID <- rownames(island_pres_df)

# move FID to the first column
island_pres_df <- island_pres_df[, c("FID", setdiff(names(island_pres_df), "FID"))]

# reset row names
rownames(island_pres_df) <- NULL
head(island_pres_df)

# trait type data frame
avtt <- data.frame(trait_name = names(avsp_traits), trait_type=NA)

# fix the trait_type column
avtt$trait_name
avtt$trait_type[avtt$trait_name %in% c("Primary.Lifestyle")] <- "N"
avtt$trait_type[avtt$trait_name %in% c("Habitat.Density","Migration","trophic_level")] <- "O"
avtt$trait_type[avtt$trait_name %in% c("Hand-Wing.Index","BeakLengthResids","BeakWidthResids","BeakDepthResids","TarsusLengthResids", 
                                       "WingLengthResids", "TailLengthResids", "Log_Body_mass")] <- "Q"
avtt$trait_type

# add the fuzzy column
# tt$fuzzy_name[tt$trait_name %in% c("Plant..0.1.","Terrestrial.vertebrate..0.1.","Fish..0.1.",
#                                    "Invertebrate..0.1.","Carrion..0.1.")] <- "diet"
# tt$fuzzy_name[tt$trait_name %in% c("DigitsWebbed","DigitsClaws","DigitsFlippers","DigitsHooves")] <- "digits"
# tt$fuzzy_name[tt$trait_name %in% c("LocoAquatic","LocoArboreal","LocoFossorial","LocoGliding",
#                                    "LocoCursorial","LocoSaltation","LocoTerrestrial")] <- "locomotion"
# tt$fuzzy_name[tt$trait_name %in% c("day_active","night_active","crepuscular_active")] <- "activity_time"
# tt$fuzzy_name[tt$trait_name%in%c("niche_aerial","niche_arboreal","niche_ground","niche_marine",
#                                  "niche_scansorial")] <- "niche"
#tt$fuzzy_name <- ifelse(is.na(tt$fuzzy_name), tt$trait_name, tt$fuzzy_name)

# remove non-trait rows  
avtt <- avtt[!avtt$trait_name %in% c("Species1","FID"),]

# species as row name in avsp_traits
row.names(avsp_traits) <- avsp_traits$Species1
avsp_traits$Species1 <- NULL
head(avsp_traits)

# format data in avsp_traits. mFD required particular formatting
# loop over each trait defined in tt
for (i in seq_len(nrow(avtt))) {
  trait <- avtt$trait_name[i]
  type <- avtt$trait_type[i]
  
  if (trait %in% colnames(avsp_traits)) {
    if (type == "N") {
      avsp_traits[[trait]] <- as.factor(avsp_traits[[trait]])
    } else if (type == "Q" || type == "F") {
      avsp_traits[[trait]] <- as.numeric(avsp_traits[[trait]])
    } else if (type == "O") {
      avsp_traits[[trait]] <- as.ordered(avsp_traits[[trait]])
    } else {
      warning(paste("unknown trait type for", trait))
    }
  } else {
    warning(paste("trait", trait, "not found in avsp_traits"))
  }
}

# any NAs?
na_counts6 <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts6

# species traits summary:
traits_summ <- mFD::sp.tr.summary(
  tr_cat     = avtt,   
  sp_tr      = avsp_traits, 
  stop_if_NA = TRUE)

traits_summ$"tr_types" 
traits_summ$"mod_list"

# summary of the assemblages * species dataframe:
island_pres_mat <- island_pres_df
row.names(island_pres_mat) <- island_pres_mat$FID
island_pres_mat$FID <- NULL
island_pres_mat[] <- lapply(island_pres_mat, as.numeric)
island_pres_mat <- as.matrix(island_pres_mat)

isl_summ <- mFD::asb.sp.summary(asb_sp_w = island_pres_mat)
isl_summ$"asb_sp_richn" # sp richness by island (non-zero only)

# remove variables with no variation
#avsp_traits$DigitsFlippers <- NULL
#avsp_traits$DigitsHooves <- NULL  # can change this if invasives are added
#avsp_traits$LocoGliding <- NULL
#avsp_traits$LocoSaltation <- NULL
#avsp_traits$niche_marine <- NULL
#avsp_traits$niche_scansorial <- NULL

# cut trait type df back to traits in sp_traits
avtt <- avtt[avtt$trait_name %in% names(avsp_traits),]

# calculate Gower distances using funct.dist()
sp_dist <- mFD::funct.dist(  # can use funct.dist (here) or gawdis (below) to calculate Gower distances
  sp_tr         = avsp_traits,
  tr_cat        = avtt,
  metric        = "gower",
  scale_euclid  = "scale_center",
  ordinal_var   = "classic",
  weight_type   = "equal",
  stop_if_NA    = TRUE)

# calculate Gower distances using gawdis
gdist <- gawdis(avsp_traits, w.type = "equal") 

attr(gdist,"correls") # similar contribution from all traits
attr(gdist,"weights") # all have positive weights

# compute multidimensional functional spaces (PCoA) and assess their quality
qual <- quality.fspaces(sp_dist = gdist, fdendro = "average", maxdim_pcoa = 12,
                        deviation_weighting = c("absolute", "squared"), fdist_scaling = c(TRUE, FALSE)) 


# how much variation explained by each PCoA?
round(qual$"quality_fspaces", 3)
eigs <- qual$details_fspaces$pc_eigenvalues
Esum <- sum(eigs$Eigenvalues)
eigs$perc <- eigs$Eigenvalues/Esum
cbind(rownames(eigs),cumsum(eigs$perc))
plot(rownames(eigs),cumsum(eigs$perc))
print(cumsum(eigs$perc)[2]) # 56%
print(cumsum(eigs$perc)[3]) # 67%
print(cumsum(eigs$perc)[4]) # 76%

# position of species on PCoA axes
sp_coords <- qual$details_fspaces$sp_pc_coord

# calculate functional diversity indices
# need matrix of 1s and 0s where row = community and column = species -> the presence_matrix
# cut matrix to islands with 3 or more species
rs <- which(rowSums(island_pres_mat) > 3)
enough <- island_pres_mat[rs,]

dim(sp_coords)
dim(enough)

# correlations between traits and axes
Tcorrs2 <- traits.faxes.cor(sp_tr = avsp_traits, sp_faxes_coord = sp_coords[,paste("PC",1:3, sep="")])
Tcorrs2 <- Tcorrs2[order(Tcorrs2$axis, Tcorrs2$value), ]

## details
alpha_FD3_av <- alpha.fd.multidim(
  sp_faxes_coord = sp_coords[, paste("PC", 1:3, sep = "")],
  asb_sp_w       = as.matrix(enough)
)
dets3_av <- alpha_FD3_av$details

## centroids (no need to sub-sample)
cr <- function(x, n_coords) {
  coords <- x$asb_G_coord
  
  # dynamically bind the specified number of coords
  cents_list <- lapply(1:n_coords, function(i) coords[[i]])
  cents <- do.call(rbind, cents_list)
  cents <- data.frame(cents)
  cents$FID <- names(coords)[1:n_coords]
  cents$FID <- gsub("traits_", "", cents$FID)
  return(cents)
}
centroids3_av <- cr(dets3_av, dim(enough)[1])

# merge centroids with island data
head(ausisldatcorr)
dim(ausisldatcorr)
ausisles.avala.centroids <- merge(centroids3_av, ausisldatcorr, by="FID", all.x=TRUE)
ausisles.avala.centroids$larea <- log10(ausisles.avala.centroids$area_2/1e6)
ausisles.avala.centroids$ldistance <- log10(ausisles.avala.centroids$distance/1e3)
head(ausisles.avala.centroids)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(ausisles.avala.centroids, file="AUS_avala_centroids.csv", row.names=FALSE)


## plot PC1 by area_2 in ggplot2
pc1centroidarea <- ggplot(ausisles.avala.centroids, aes(x=(area_2/1e6), y=PC1)) +
  geom_point() +
  scale_x_log10() +
  geom_smooth(method="lm", se=TRUE, col="blue") +
  xlab("island area (km2)") +
  ylab("PC1 centroid") +
  theme_minimal()
pc1centroidarea

## linear fit
pc1centroidarea.fit <- lm(PC1 ~ log10(area_2/1e6), data=ausisles.avala.centroids)
summary(pc1centroidarea.fit)

## plot PC2 by area_2 in ggplot2
pc2centroidarea <- ggplot(ausisles.avala.centroids, aes(x=(area_2/1e6), y=PC2)) +
  geom_point() +
  geom_smooth(method="lm", se=TRUE, col="blue") +
  scale_x_log10() +
  xlab("island area (km2)") +
  ylab("PC2 centroid") +
  theme_minimal()
pc2centroidarea

pc2centroidarea.fit <- lm(PC2 ~ log10(area_2/1e6), data=ausisles.avala.centroids)
summary(pc2centroidarea.fit)

## plot PC3 by area_2 in ggplot2
pc3centroidarea <- ggplot(ausisles.avala.centroids, aes(x=(area_2/1e6), y=PC3)) +
  geom_point() +
  scale_x_log10() +
  geom_smooth(method="lm", se=TRUE, col="blue") +
  xlab("island area (km2)") +
  ylab("PC3 centroid") +
  theme_minimal()
pc3centroidarea

pc3centroidarea.fit <- lm(PC3 ~ log10(area_2/1e6), data=ausisles.avala.centroids)
summary(pc3centroidarea.fit)



FD <- alpha.fd.multidim(sp_faxes_coord = sp_coords[,paste("PC",1:3, sep="")],
                        asb_sp_w = as.matrix(enough)) # cut to islands with 3 or more species,
# can only use 2 PCoAs
avinds <- FD$functional_diversity_indices  
avinds$FID <- as.numeric(rownames(avinds)) # add FID to indices

# merge with island data
head(avinds)
head(ausisldatcorr)
ausisles.avala.traitIndices <- merge(avinds, ausisldatcorr, by="FID", all.x=TRUE)
head(ausisles.avala.traitIndices)

# trait diversity by island area
plot(log10(ausisles.avala.traitIndices$area_2/1e6), log10(ausisles.avala.traitIndices$fric), pch=19)

head(ausisles.avala.traitIndices)
ausisles.avala.traitIndices$larea <- log10(ausisles.avala.traitIndices$area_2/1e6)
ausisles.avala.traitIndices$lfric <- log10(ausisles.avala.traitIndices$fric) 
ausisles.avala.traitIndices$lSR <- log10(ausisles.avala.traitIndices$sp_richn) 

# SAR
## power-law values
SARlinfit2 <- lm(lSR ~ larea, data=ausisles.avala.traitIndices) # with fewer islands in this dataset
summary(SARlinfit2)

SARlinfit.slope <- SARlinfit2$coefficients[2]
SARlinfit.intercept <- SARlinfit2$coefficients[1]
SARlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
SARlinfit.slope.se <- summary(SARlinfit2)$coefficients[4]
SARlinfit.slope.se
SARlinfit.intercept
10^SARlinfit.intercept

SARlinpred <- predict(SARlinfit2, newdata=data.frame(larea=ausisles.avala.traitIndices$larea), 
                      interval = "confidence", level = 0.95)
SARlinpred.out <- data.frame(larea = ausisles.avala.traitIndices$larea, SARlinpred)
head(SARlinpred.out)
SARlinpred.out$sarpred <- 10^SARlinpred.out$fit
SARlinpred.out$sarpredlo <- 10^SARlinpred.out$lwr
SARlinpred.out$sarpredup <- 10^SARlinpred.out$upr
SARlinpred.out$areakm2 <- 10^(SARlinpred.out$larea)
head(SARlinpred.out)

SARlinpred.sort <- SARlinpred.out[order(SARlinpred.out$areakm2),]
head(SARlinpred.sort)
dim(SARlinpred.sort)
head(ausisles.avala.traitIndices)

# output data for outside graphing
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(SARlinpred.sort, file="AUS_SARlinpredav.csv", row.names=FALSE)

# trait diversity by distance to mainland
plot(log10(ausisles.avala.traitIndices$distance/1000), logit(ausisles.avala.traitIndices$fric), pch=19)
d2mavfric.fit <- lm(logit(fric) ~ log10(distance/1000), data=ausisles.avala.traitIndices)
summary(d2mavfric.fit)

## export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(ausisles.avala.traitIndices, file="AUSavala_traitIndices.csv", row.names=FALSE)



## functional richness
FRIClinfit <- lm(lfric ~ larea, data=ausisles.avala.traitIndices)
summary(FRIClinfit)
FRIClinfit.slope <- FRIClinfit$coefficients[2]
FRIClinfitl.intercept <- FRIClinfit$coefficients[1]
FRIClinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
FRIClinfit.slope.se <- summary(FRIClinfit)$coefficients[4]
FRIClinfit.slope.se
FRIClinfit.intercept
10^FRIClinfit.intercept

FRIClinpred <- predict(FRIClinfit, newdata=data.frame(larea=ausisles.avala.traitIndices$larea), interval = "confidence", level = 0.95)
FRIClinpred.out <- data.frame(larea = ausisles.avala.traitIndices$larea, FRIClinpred)
head(FRIClinpred.out)
FRIClinpred.out$fricpred <- 10^FRIClinpred.out$fit
FRIClinpred.out$fricpredlo <- 10^FRIClinpred.out$lwr
FRIClinpred.out$fricpredup <- 10^FRIClinpred.out$upr
FRIClinpred.out$areakm2 <- 10^(FRIClinpred.out$larea)
head(FRIClinpred.out)

FRIClinpred.sort <- FRIClinpred.out[order(FRIClinpred.out$areakm2),]
head(FRIClinpred.sort)
dim(FRIClinpred.sort)
head(ausisles.mamala.traitIndices)

# output data for outside graphing
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(FRIClinpred.sort, file="AUS_FRIClinpredav.csv", row.names=FALSE)

## functional nearest-neighbour distance
head(ausisles.avala.traitIndices)
ausisles.avala.traitIndices$lfnnd <- log10(ausisles.avala.traitIndices$fnnd) # log transform
head(ausisles.avala.traitIndices)

FNNDlinfit <- lm(lfnnd ~ larea, data=ausisles.avala.traitIndices)
summary(FNNDlinfit)
FNNDlinfit.slope <- FNNDlinfit$coefficients[2]
FNNDlinfit.intercept <- FNNDlinfit$coefficients[1]
FNNDlinfit.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
FNNDlinfit.slope.se <- summary(FNNDlinfit)$coefficients[4]
FNNDlinfit.slope.se
FNNDlinfit.intercept
10^FNNDlinfit.intercept

FNNDlinpred <- predict(FNNDlinfit, newdata=data.frame(larea=ausisles.avala.traitIndices$larea), interval = "confidence", level = 0.95)
FNNDlinpred.out <- data.frame(larea = ausisles.avala.traitIndices$larea, FNNDlinpred)
head(FNNDlinpred.out)
FNNDlinpred.out$fricpred <- 10^FNNDlinpred.out$fit
FNNDlinpred.out$fricpredlo <- 10^FNNDlinpred.out$lwr
FNNDlinpred.out$fricpredup <- 10^FNNDlinpred.out$upr
FNNDlinpred.out$areakm2 <- 10^(FNNDlinpred.out$larea)
head(FNNDlinpred.out)

FNNDlinpred.sort <- FNNDlinpred.out[order(FNNDlinpred.out$areakm2),]
head(FNNDlinpred.sort)
dim(FNNDlinpred.sort)
head(ausisles.mamala.traitIndices)

# output data for outside graphing
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(FNNDlinpred.sort, file="AUS_FNNDlinpredav.csv", row.names=FALSE)



# island area versus species richness
FD.SR.area.plot <- ggplot(ausisles.avala.traitIndices, aes(x=area, y=sp_richn)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("avian species richness") +
  ggtitle("species richness vs. island area") +
  theme_minimal()
FD.SR.area.plot

# plot functional trait index relationships to island area
FD.fric.plot <- ggplot(ausisles.avala.traitIndices, aes(x=area, y=fric)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("avian species functional richness") +
  ggtitle("functional richness vs. island area") +
  theme_minimal()
FD.fric.plot

FD.fric.logit.plot <- ggplot(ausisles.avala.traitIndices, aes(x=area, y=logit(fric))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  #scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("logit avian species functional richness") +
  ggtitle("logit functional richness vs. island area") +
  theme_minimal()
FD.fric.logit.plot
FRIClogitfit <- lm(logit(fric) ~ larea, data=ausisles.avala.traitIndices)
summary(FRIClogitfit)


FD.fnnd.plot <- ggplot(ausisles.avala.traitIndices, aes(x=area, y=fnnd)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("island area (m^2)") +
  ylab("avian functional nearest neighbour distance") +
  ggtitle("functional nearest neighbour distance vs. island area") +
  theme_minimal()
FD.fnnd.plot

grid.arrange(FD.SR.area.plot, FD.fric.plot, FD.fnnd.plot, ncol=3, nrow=1)


# species richness vs. functional diversity
FD.SR.fdis.plot <- ggplot(ausisles.avala.traitIndices, aes(x=sp_richn, y=fdis)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("avian species richness") +
  ylab("functional dispersion") +
  ggtitle("functional dispersion vs. species richness") +
  theme_minimal()
FD.SR.fdis.plot


FD.SR.fnnd.plot <- ggplot(ausisles.avala.traitIndices, aes(x=sp_richn, y=fnnd)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  scale_y_log10() +
  xlab("avian species richness") +
  ylab("functional nearest neighbour distance") +
  ggtitle("functional nearest neighbour distance vs. species richness") +
  theme_minimal()
FD.SR.fnnd.plot


## merge islSRnoZero & for export
avTraitSRout <- merge(avausislnoZero, ausisles.avala.traitIndices, by="FID", all.x=F)
head(avTraitSRout)
dim(avTraitSRout)
setwd("/Users/brad0317/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(avTraitSRout, file="AUSislavTraitSR.csv", row.names=FALSE)

hist(logit(avTraitSRout$fric))


# scale SR & FR data to examine z on same scale
head(avTraitSRout)
avTraitSRout$lSR.sc <- scale(avTraitSRout$lSR, center = TRUE, scale = TRUE)
avTraitSRout$lfric.sc <- scale(logit(avTraitSRout$fric), center = TRUE, scale = TRUE)

SARlinfit.sc <- lm(lSR.sc ~ log10(area_2.x/1e6), data=avTraitSRout)
summary(SARlinfit.sc)

FRIClinfit.sc <- lm(lfric.sc ~ log10(area_2.x/1e6), data=avTraitSRout)
summary(FRIClinfit.sc)
plot(log10(avTraitSRout$area_2.x/1e6), avTraitSRout$lfric.sc, xlab="island area (km2)",
     ylab="scaled logit functional richness", pch=19, cex=0.8, col="pink")
abline(FRIClinfit.sc, col="red", lwd=2, lty=2)

bird_fd_richness_null <- richness_constrained_fd_null(
  sp_coords = sp_coords,
  presence = island_pres_mat,
  observed_indices = ausisles.avala.traitIndices,
  taxon = "birds",
  output_dir = getwd(),
  output_prefix = "AUS_bird",
  n_iter = 999
)

########################################
## reptile and amphibian trait analyses ##
########################################

## phylogeny taxon matching

# ============================================================
# VERTLIFE TAXONOMIC MATCHING AND PHYLOGENY
# ============================================================

##################
# reptiles
# input files
vertlife_squam <- read_csv(
  paste(repo_start_dir, "/data/phylogeny/squamata/squamata_names.csv", sep=""),
  show_col_types = FALSE
)

rep_spp <- as_tibble(reptile_island_species[,c("scientific")])
colnames(rep_spp) <- "scientific"

# output directory
out_dir <- paste(repo_start_dir, "/data/phylogeny/squamata", sep="")

# standardise names
clean_name <- function(x) {
  x |>
    str_replace_all("_", " ") |>
    str_squish()
}

rep_spp <- rep_spp |>
  mutate(
    original_name = scientific,
    clean_name = clean_name(scientific)
  ) |>
  distinct(clean_name, .keep_all = TRUE)

vertlife_squam <- vertlife_squam |>
  mutate(
    vertlife_name = scientific,
    clean_name = clean_name(scientific)
  ) |>
  distinct(clean_name, .keep_all = TRUE)

# 1. exact matches
exact <- rep_spp |>
  left_join(
    vertlife_squam |> select(vertlife_name, clean_name),
    by = "clean_name"
  ) |>
  mutate(
    match_type = if_else(
      !is.na(vertlife_name),
      "exact",
      "unmatched"
    )
  )

# 2. GBIF taxonomic resolution for unmatched species
unmatched <- exact |>
  filter(is.na(vertlife_name))

# use legacy GBIF Backbone for numeric taxon keys
gbif_checklist <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"

# helper for extracting columns safely
get_value <- function(x, column) {
  if (!column %in% names(x) || nrow(x) == 0)
    return(NA)
  x[[column]][1]
}

resolve_gbif <- function(name) {
  
  tryCatch({
    
    result <- rgbif::name_backbone(
      name = name,
      kingdom = "Animalia",
      class = "Reptilia",
      rank = "SPECIES",
      strict = TRUE,
      checklistKey = gbif_checklist
    )
    
    if (nrow(result) == 0)
      stop("No GBIF match")
    
    match_type <- as.character(
      get_value(result, "matchType")
    )
    
    rank <- as.character(
      get_value(result, "rank")
    )
    
    if (is.na(match_type) ||
        match_type %in% c("NONE", "HIGHERRANK") ||
        is.na(rank) ||
        rank != "SPECIES") {
      stop("No species-level GBIF match")
    }
    
    accepted_name <- get_value(result, "canonicalName")
    
    if (is.na(accepted_name))
      accepted_name <- get_value(result, "scientificName")
    
    # prefer the accepted taxon key
    accepted_key <- get_value(result, "acceptedUsageKey")
    
    if (is.na(accepted_key))
      accepted_key <- get_value(result, "usageKey")
    
    tibble(
      original_name = name,
      accepted_name = clean_name(accepted_name),
      gbif_key = as.character(accepted_key),
      gbif_confidence = as.numeric(
        get_value(result, "confidence")
      ),
      gbif_match_type = match_type
    )
    
  }, error = function(e) {
    
    tibble(
      original_name = name,
      accepted_name = NA_character_,
      gbif_key = NA_character_,
      gbif_confidence = NA_real_,
      gbif_match_type = "UNRESOLVED"
    )
    
  })
}

# query GBIF once per unmatched species
gbif_results <- map_dfr(
  unmatched$clean_name,
  function(x) {
    result <- resolve_gbif(x)
    Sys.sleep(0.2)
    result
  }
)

# 3. match GBIF accepted names to VertLife
gbif_matches <- gbif_results |>
  mutate(
    accepted_clean = clean_name(accepted_name)
  ) |>
  left_join(
    vertlife_squam |>
      select(
        accepted_clean = clean_name,
        vertlife_name
      ),
    by = "accepted_clean"
  ) |>
  filter(!is.na(vertlife_name)) |>
  transmute(
    original_name,
    vertlife_name,
    match_type = "gbif_accepted",
    gbif_confidence,
    gbif_match_type
  )

# 4. retrieve synonyms for remaining unmatched species
still_unmatched <- gbif_results |>
  filter(
    !original_name %in% gbif_matches$original_name,
    !is.na(gbif_key)
  )

get_synonyms <- function(key, original_name) {
  
  tryCatch({
    
    result <- rgbif::name_usage(
      key = key,
      data = "synonyms"
    )
    
    if (is.null(result$data) ||
        nrow(result$data) == 0)
      return(tibble())
    
    result$data |>
      transmute(
        original_name = original_name,
        synonym = clean_name(
          if ("canonicalName" %in% names(result$data))
            canonicalName
          else
            scientificName
        )
      ) |>
      filter(!is.na(synonym))
    
  }, error = function(e) tibble())
}

synonym_results <- map2_dfr(
  still_unmatched$gbif_key,
  still_unmatched$original_name,
  function(key, name) {
    result <- get_synonyms(key, name)
    Sys.sleep(0.2)
    result
  }
)

synonym_matches <- synonym_results |>
  inner_join(
    vertlife_squam |>
      select(
        synonym = clean_name,
        vertlife_name
      ),
    by = "synonym"
  ) |>
  transmute(
    original_name,
    vertlife_name,
    match_type = "gbif_synonym"
  ) |>
  distinct()

# 5. combine exact, accepted-name and synonym matches
exact_matches <- exact |>
  filter(match_type == "exact") |>
  transmute(
    original_name,
    vertlife_name,
    match_type
  )

all_matches <- bind_rows(
  exact_matches,
  gbif_matches |>
    select(original_name, vertlife_name, match_type),
  synonym_matches
) |>
  distinct()

# identify ambiguous matches
match_summary <- all_matches |>
  group_by(original_name) |>
  mutate(
    n_candidates = n_distinct(vertlife_name)
  ) |>
  ungroup()

ambiguous <- match_summary |>
  filter(n_candidates > 1)

# exact matches are automatically confirmed
confirmed <- match_summary |>
  filter(
    n_candidates == 1,
    match_type == "exact"
  ) |>
  distinct(original_name, .keep_all = TRUE)

# synonym-derived matches require review
synonym_review <- match_summary |>
  filter(
    n_candidates == 1,
    match_type != "exact"
  ) |>
  distinct()

# 6. fuzzy matching for species without taxonomic matches
unmatched <- rep_spp |>
  filter(
    !clean_name %in% all_matches$original_name
  )

suggest_match <- function(name, candidates) {
  
  if (length(candidates) == 0) {
    return(tibble(
      suggested_name = NA_character_,
      distance = NA_real_
    ))
  }
  
  distances <- stringdist(
    name,
    candidates,
    method = "jw"
  )
  
  best <- which.min(distances)
  
  tibble(
    suggested_name = candidates[best],
    distance = distances[best]
  )
}

suggestions <- bind_rows(
  lapply(
    unmatched$clean_name,
    suggest_match,
    candidates = vertlife_squam$clean_name
  )
)

review <- bind_cols(
  unmatched,
  suggestions
) |>
  mutate(
    match_quality = case_when(
      is.na(distance) ~ "unresolved",
      distance < 0.05 ~ "high",
      distance < 0.10 ~ "moderate",
      TRUE ~ "low"
    )
  )

# 7. export results
write_csv(
  confirmed,
  paste(out_dir, "/vertlife_matched.csv", sep="")
)

write_csv(
  synonym_review,
  paste(out_dir, "/vertlife_synonym_review.csv", sep="")
)

write_csv(
  ambiguous,
  paste(out_dir, "/vertlife_ambiguous.csv", sep="")
)

write_csv(
  review,
  paste(out_dir, "/vertlife_review.csv", sep="")
)

write_csv(
  gbif_results,
  paste(out_dir, "/vertlife_gbif_resolution.csv", sep="")
)

# 8. create VertLife submission list
submission <- confirmed |>
  pull(vertlife_name) |>
  unique()

write_lines(
  submission,
  paste(out_dir, "/vertlife_species_for_submission.txt", sep="")
)

# summary
cat("species:", nrow(rep_spp), "\n")

cat("exact matches:",
    nrow(confirmed), "\n")

cat("GBIF accepted-name candidates:",
    nrow(gbif_matches), "\n")

cat("GBIF synonym candidates:",
    nrow(synonym_matches), "\n")

cat("ambiguous matches:",
    n_distinct(ambiguous$original_name), "\n")

cat("synonym matches requiring review:",
    n_distinct(synonym_review$original_name), "\n")

cat("unmatched species requiring review:",
    nrow(review), "\n")

cat("VertLife submission species:",
    length(submission), "\n")

# create taxonomic crosswalk
crosswalk <- bind_rows(
  confirmed |>
    transmute(
      original_name,
      vertlife_name,
      match_type,
      verified = TRUE
    ),
  
  synonym_review |>
    transmute(
      original_name,
      vertlife_name,
      match_type,
      verified = FALSE
    ),
  
  ambiguous |>
    transmute(
      original_name,
      vertlife_name,
      match_type,
      verified = FALSE
    ),
  
  review |>
    transmute(
      original_name,
      vertlife_name = NA_character_,
      match_type = "unresolved",
      verified = FALSE
    )
) |>
  distinct()

write_csv(
  crosswalk,
  paste(
    repo_start_dir,
    "/data/phylogeny/squamata/vertlife_taxonomic_crosswalk.csv",
    sep = ""
  )
)

## after manually checking ambiguous matches & synonym matches requiring review
## in vertlife_taxonomic_crosswalk.csv
## e.g.,  original_name	        vertlife_name         match_type      verified
##        Pseudechis collettii  Pseudechis colletti	  gbif_accepted	  TRUE

# automatically generate VertLife submission list
crosswalk <- read_csv(
  paste(
    repo_start_dir,
    "/data/phylogeny/squamata/vertlife_taxonomic_crosswalk.csv",
    sep = ""
  ),
  show_col_types = FALSE
)

submission <- crosswalk |>
  filter(
    verified,
    !is.na(vertlife_name)
  ) |>
  pull(vertlife_name) |>
  unique()

write_lines(
  submission,
  paste(
    repo_start_dir,
    "/data/phylogeny/squamata/vertlife_species_for_submission.txt",
    sep = ""
  )
)

cat("species ready for VertLife:", length(submission), "\n")


## after downloading VertLife trees ...
sq_trees <- read.tree(
  paste(
    repo_start_dir,
    "/data/phylogeny/squamata/trees/squam_shl_new_Posterior_9755.10000.trees",
    sep = ""
  )
)

# map from VertLife names to original names
name_map <- crosswalk |>
  filter(verified) |>
  mutate(
    vertlife_tip = gsub(" ", "_", vertlife_name),
    original_tip = gsub(" ", "_", original_name)
  ) |>
  select(vertlife_tip, original_tip)

# rename tips
rename_tips <- function(sq_trees, name_map) {
  
  idx <- match(
    sq_trees$tip.label,
    name_map$vertlife_tip
  )
  
  matched <- !is.na(idx)
  
  sq_trees$tip.label[matched] <-
    name_map$original_tip[idx[matched]]
  
  sq_trees
}

sq_trees_renamed <- lapply(
  sq_trees,
  rename_tips,
  name_map = name_map
)

stopifnot(
  all(vapply(
    sq_trees_renamed,
    function(x) !anyDuplicated(x$tip.label),
    logical(1)
  ))
)

#######################
# amphibians
# input files
vertlife_amph <- read_csv(
  paste(repo_start_dir,
        "/data/phylogeny/amphibia/amphibia_names.csv",
        sep = ""),
  show_col_types = FALSE
)

names(vertlife_amph)
head(vertlife_amph)

vertlife_amph <- vertlife_amph |>
  rename(scientific = 'Scientific Name')

amph_spp <- as_tibble(amphibian_island_species[,c("scientific")])
colnames(amph_spp) <- "scientific"


# output directory
out_dir <- paste(repo_start_dir, "/data/phylogeny/amphibia", sep="")

# standardise names
clean_name <- function(x) {
  x |>
    str_replace_all("_", " ") |>
    str_squish()
}

amph_spp <- amph_spp |>
  mutate(
    original_name = scientific,
    clean_name = clean_name(scientific)
  ) |>
  distinct(clean_name, .keep_all = TRUE)

vertlife_amph <- vertlife_amph |>
  mutate(
    vertlife_name = scientific,
    clean_name = clean_name(scientific)
  ) |>
  distinct(clean_name, .keep_all = TRUE)

# ------------------------------------------------------------
# 1. exact matches
# ------------------------------------------------------------

exact <- amph_spp |>
  left_join(
    vertlife_amph |> select(vertlife_name, clean_name),
    by = "clean_name"
  ) |>
  mutate(
    match_type = if_else(
      !is.na(vertlife_name),
      "exact",
      "unmatched"
    )
  )

# ------------------------------------------------------------
# 2. GBIF taxonomic resolution for unmatched species
# ------------------------------------------------------------

unmatched <- exact |>
  filter(is.na(vertlife_name))

# use legacy GBIF Backbone for numeric taxon keys
gbif_checklist <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"

# helper for extracting columns safely
get_value <- function(x, column) {
  if (!column %in% names(x) || nrow(x) == 0)
    return(NA)
  
  x[[column]][1]
}

resolve_gbif <- function(name) {
  
  tryCatch({
    
    result <- rgbif::name_backbone(
      name = name,
      kingdom = "Animalia",
      class = "Amphibia",
      rank = "SPECIES",
      strict = TRUE,
      checklistKey = gbif_checklist
    )
    
    if (nrow(result) == 0)
      stop("No GBIF match")
    
    match_type <- as.character(
      get_value(result, "matchType")
    )
    
    rank <- as.character(
      get_value(result, "rank")
    )
    
    if (is.na(match_type) ||
        match_type %in% c("NONE", "HIGHERRANK") ||
        is.na(rank) ||
        rank != "SPECIES") {
      stop("No species-level GBIF match")
    }
    
    accepted_name <- get_value(result, "canonicalName")
    
    if (is.na(accepted_name))
      accepted_name <- get_value(result, "scientificName")
    
    # prefer the accepted taxon key
    accepted_key <- get_value(result, "acceptedUsageKey")
    
    if (is.na(accepted_key))
      accepted_key <- get_value(result, "usageKey")
    
    tibble(
      original_name = name,
      accepted_name = clean_name(accepted_name),
      gbif_key = as.character(accepted_key),
      gbif_confidence = as.numeric(
        get_value(result, "confidence")
      ),
      gbif_match_type = match_type
    )
    
  }, error = function(e) {
    
    tibble(
      original_name = name,
      accepted_name = NA_character_,
      gbif_key = NA_character_,
      gbif_confidence = NA_real_,
      gbif_match_type = "UNRESOLVED"
    )
    
  })
}

# query GBIF once per unmatched species
gbif_results <- map_dfr(
  unmatched$clean_name,
  function(x) {
    result <- resolve_gbif(x)
    Sys.sleep(0.2)
    result
  }
)

# ------------------------------------------------------------
# 3. match GBIF accepted names to VertLife
# ------------------------------------------------------------

gbif_matches <- gbif_results |>
  mutate(
    accepted_clean = clean_name(accepted_name)
  ) |>
  left_join(
    vertlife_amph |>
      select(
        accepted_clean = clean_name,
        vertlife_name
      ),
    by = "accepted_clean"
  ) |>
  filter(!is.na(vertlife_name)) |>
  transmute(
    original_name,
    vertlife_name,
    match_type = "gbif_accepted",
    gbif_confidence,
    gbif_match_type
  )

# ------------------------------------------------------------
# 4. retrieve synonyms for remaining unmatched species
# ------------------------------------------------------------

still_unmatched <- gbif_results |>
  filter(
    !original_name %in% gbif_matches$original_name,
    !is.na(gbif_key)
  )

get_synonyms <- function(key, original_name) {
  
  tryCatch({
    
    result <- rgbif::name_usage(
      key = key,
      data = "synonyms"
    )
    
    if (is.null(result$data) ||
        nrow(result$data) == 0)
      return(tibble())
    
    result$data |>
      transmute(
        original_name = original_name,
        synonym = clean_name(
          if ("canonicalName" %in% names(result$data))
            canonicalName
          else
            scientificName
        )
      ) |>
      filter(!is.na(synonym))
    
  }, error = function(e) tibble())
}

synonym_results <- map2_dfr(
  still_unmatched$gbif_key,
  still_unmatched$original_name,
  function(key, name) {
    result <- get_synonyms(key, name)
    Sys.sleep(0.2)
    result
  }
)

synonym_matches <- synonym_results |>
  inner_join(
    vertlife_amph |>
      select(
        synonym = clean_name,
        vertlife_name
      ),
    by = "synonym"
  ) |>
  transmute(
    original_name,
    vertlife_name,
    match_type = "gbif_synonym"
  ) |>
  distinct()

# ------------------------------------------------------------
# 5. combine exact, accepted-name and synonym matches
# ------------------------------------------------------------

exact_matches <- exact |>
  filter(match_type == "exact") |>
  transmute(
    original_name,
    vertlife_name,
    match_type
  )

all_matches <- bind_rows(
  exact_matches,
  gbif_matches |>
    select(original_name, vertlife_name, match_type),
  synonym_matches
) |>
  distinct()

# identify ambiguous matches
match_summary <- all_matches |>
  group_by(original_name) |>
  mutate(
    n_candidates = n_distinct(vertlife_name)
  ) |>
  ungroup()

ambiguous <- match_summary |>
  filter(n_candidates > 1)

# exact matches are automatically confirmed
confirmed <- match_summary |>
  filter(
    n_candidates == 1,
    match_type == "exact"
  ) |>
  distinct(original_name, .keep_all = TRUE)

# synonym-derived matches require review
synonym_review <- match_summary |>
  filter(
    n_candidates == 1,
    match_type != "exact"
  ) |>
  distinct()

# ------------------------------------------------------------
# 6. fuzzy matching for species without taxonomic matches
# ------------------------------------------------------------

unmatched <- amph_spp |>
  filter(
    !clean_name %in% all_matches$original_name
  )

suggest_match <- function(name, candidates) {
  
  if (length(candidates) == 0) {
    return(tibble(
      suggested_name = NA_character_,
      distance = NA_real_
    ))
  }
  
  distances <- stringdist(
    name,
    candidates,
    method = "jw"
  )
  
  best <- which.min(distances)
  
  tibble(
    suggested_name = candidates[best],
    distance = distances[best]
  )
}

suggestions <- bind_rows(
  lapply(
    unmatched$clean_name,
    suggest_match,
    candidates = vertlife_amph$clean_name
  )
)

review <- bind_cols(
  unmatched,
  suggestions
) |>
  mutate(
    match_quality = case_when(
      is.na(distance) ~ "unresolved",
      distance < 0.05 ~ "high",
      distance < 0.10 ~ "moderate",
      TRUE ~ "low"
    )
  )

# ------------------------------------------------------------
# 7. export results
# ------------------------------------------------------------

write_csv(
  confirmed,
  paste(out_dir, "/vertlife_matched.csv", sep="")
)

write_csv(
  synonym_review,
  paste(out_dir, "/vertlife_synonym_review.csv", sep="")
)

write_csv(
  ambiguous,
  paste(out_dir, "/vertlife_ambiguous.csv", sep="")
)

write_csv(
  review,
  paste(out_dir, "/vertlife_review.csv", sep="")
)

write_csv(
  gbif_results,
  paste(out_dir, "/vertlife_gbif_resolution.csv", sep="")
)

# ------------------------------------------------------------
# 8. create initial VertLife submission list
# ------------------------------------------------------------

submission <- confirmed |>
  pull(vertlife_name) |>
  unique()

write_lines(
  submission,
  paste(out_dir, "/vertlife_species_for_submission.txt", sep="")
)

# summary
cat("species:", nrow(amph_spp), "\n")

cat("exact matches:",
    nrow(confirmed), "\n")

cat("GBIF accepted-name candidates:",
    nrow(gbif_matches), "\n")

cat("GBIF synonym candidates:",
    nrow(synonym_matches), "\n")

cat("ambiguous matches:",
    n_distinct(ambiguous$original_name), "\n")

cat("synonym matches requiring review:",
    n_distinct(synonym_review$original_name), "\n")

cat("unmatched species requiring review:",
    nrow(review), "\n")

cat("VertLife submission species:",
    length(submission), "\n")

# ------------------------------------------------------------
# 9. create taxonomic crosswalk
# ------------------------------------------------------------

crosswalk_file <- paste(
  repo_start_dir,
  "/data/phylogeny/amphibia/vertlife_taxonomic_crosswalk.csv",
  sep = ""
)

crosswalk <- bind_rows(
  confirmed |>
    transmute(
      original_name,
      vertlife_name,
      match_type,
      verified = TRUE
    ),
  
  synonym_review |>
    transmute(
      original_name,
      vertlife_name,
      match_type,
      verified = FALSE
    ),
  
  ambiguous |>
    transmute(
      original_name,
      vertlife_name,
      match_type,
      verified = FALSE
    ),
  
  review |>
    transmute(
      original_name,
      vertlife_name = NA_character_,
      match_type = "unresolved",
      verified = FALSE
    )
) |>
  distinct()

# do not overwrite manually verified decisions
if (!file.exists(crosswalk_file)) {
  
  write_csv(
    crosswalk,
    crosswalk_file
  )
  
  cat("created amphibian taxonomic crosswalk\n")
  
} else {
  
  cat("existing amphibian crosswalk preserved\n")
  
}

# ============================================================
# AFTER MANUALLY VERIFYING TAXONOMIC MATCHES
# ============================================================

# edit vertlife_taxonomic_crosswalk.csv:
#
# original_name       vertlife_name        match_type       verified
# Original species    VertLife species     gbif_synonym     TRUE
#
# remove incorrect candidate rows.
# retain one verified VertLife name per original species.

crosswalk <- read_csv(
  crosswalk_file,
  show_col_types = FALSE
)

# check for multiple verified matches per original species
duplicate_original <- crosswalk |>
  filter(verified) |>
  count(original_name) |>
  filter(n > 1)

if (nrow(duplicate_original) > 0) {
  stop("multiple verified VertLife matches for an original species")
}

# check for multiple original species assigned to one VertLife tip
duplicate_vertlife <- crosswalk |>
  filter(verified, !is.na(vertlife_name)) |>
  count(vertlife_name) |>
  filter(n > 1)

if (nrow(duplicate_vertlife) > 0) {
  stop("multiple original species assigned to the same VertLife tip")
}

# automatically generate VertLife submission list
submission <- crosswalk |>
  filter(
    verified,
    !is.na(vertlife_name)
  ) |>
  pull(vertlife_name) |>
  unique()

write_lines(
  submission,
  paste(
    out_dir,
    "/vertlife_species_for_submission.txt",
    sep = ""
  )
)

cat("amphibian species ready for VertLife:",
    length(submission), "\n")

# ============================================================
# AFTER DOWNLOADING VERTLIFE AMPHIBIAN TREES
# ============================================================

amph_trees <- read.tree(
  paste(
    repo_start_dir,
    "/data/phylogeny/amphibia/trees/amph_shl_new_Posterior_7238.10000.trees",
    sep = ""
  )
)

# handle either one tree or multiple trees
if (inherits(amph_trees, "phylo")) {
  amph_trees <- structure(
    list(amph_trees),
    class = "multiPhylo"
  )
}

# map VertLife names to original names
name_map <- crosswalk |>
  filter(
    verified,
    !is.na(vertlife_name)
  ) |>
  mutate(
    vertlife_tip = gsub(" ", "_", vertlife_name),
    original_tip = gsub(" ", "_", original_name)
  ) |>
  select(vertlife_tip, original_tip)

# rename tips
rename_tips <- function(tree, name_map) {
  
  idx <- match(
    tree$tip.label,
    name_map$vertlife_tip
  )
  
  matched <- !is.na(idx)
  
  tree$tip.label[matched] <-
    name_map$original_tip[idx[matched]]
  
  tree
}

amph_trees_renamed <- lapply(
  amph_trees,
  rename_tips,
  name_map = name_map
)

class(amph_trees_renamed) <- "multiPhylo"

# validate uniqueness of renamed tips
stopifnot(
  all(vapply(
    amph_trees_renamed,
    function(x) !anyDuplicated(x$tip.label),
    logical(1)
  ))
)

# verify all original species have been recovered
expected_species <- name_map$original_tip

tree_coverage <- tibble(
  tree = seq_along(amph_trees_renamed),
  n_tips = vapply(
    amph_trees_renamed,
    function(x) length(x$tip.label),
    integer(1)
  ),
  n_expected_present = vapply(
    amph_trees_renamed,
    function(x) sum(expected_species %in% x$tip.label),
    integer(1)
  )
)

print(tree_coverage)

# save renamed trees
write.tree(
  amph_trees_renamed,
  file = paste(
    out_dir,
    "/vertlife_trees_renamed.tre",
    sep = ""
  )
)

saveRDS(
  amph_trees_renamed,
  file = paste(
    out_dir,
    "/vertlife_trees_renamed.rds",
    sep = ""
  )
)


## trait values kept separate from occurrence data and not imputed
## ReptTraits and AmphiBIO are secondary compilations; amphibian
## morphology files retain measurements compiled from their cited literature
Sys.setenv(AUS_USE_PHYLO_IMPUTED = "1")

trait_output_dir <- Sys.getenv(
  "AUS_ISL_TRAIT_OUTPUT_DIR",
  unset = file.path(repo_start_dir, "out")
)
dir.create(trait_output_dir, recursive = TRUE, showWarnings = FALSE)

reptile_trait_path <- file.path(repo_start_dir, "data", "traits", "ReptTraits_v1-2.xlsx")
reptile_source <- read_reptile_trait_source(reptile_trait_path)

reptile_length_columns <- c(
  "Maximum length (\"SVL\", mm)/straight carapace length for turtles (\"SCL\", mm)",
  "Maximum female length (\"SVL\", mm)/straight carapace length for turtles (\"SCL\", mm)",
  "Maximum male length (\"SVL\", mm)/straight carapace length for turtles (\"SCL\", mm)"
)
if (!exists("numeric_trait", mode = "function")) {
  numeric_trait <- function(x) {
    x <- trimws(as.character(x))
    x[x %in% c("", "NA", "N/A", "na", "No", "no")] <- NA_character_
    suppressWarnings(as.numeric(x))
  }
}
reptile_source$body_length_mm <- apply(
  reptile_source[, reptile_length_columns, drop = FALSE],
  1,
  function(x) {
    x <- numeric_trait(x)
    if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  }
)
reptile_traits <- reptile_source |>
  dplyr::transmute(
    scientific,
    log_body_mass = log(as.numeric(`Maximum body mass (g)`)),
    log_body_length = log(body_length_mm),
    log_juvenile_length = log(as.numeric(
      `Maximum juvenile length ("SVL", mm)/straight carapace length for turtles ("SCL", mm)`
    )),
    diet = as.character(Diet),
    microhabitat = as.character(Microhabitat),
    habitat = as.character(`Habitat type`),
    elevation_min = as.numeric(`Minimal elevation (m)`),
    elevation_max = as.numeric(`Maximum elevation (m)`),
    temperature_mean = as.numeric(`Mean Annual Temperature (°C)`),
    temperature_seasonality = as.numeric(
      `Temperature Seasonality (standard deviation*100)`
    ),
    precipitation_seasonality = as.numeric(
      `Seasonality Precipitation (coefficient of variation × 100)`
    ),
    insular_endemic = as.character(`Insular/endemic (yes or no)`),
    venomous = as.character(`Venomous (yes or no)`),
    activity_period = as.character(`Active time`),
    foraging_mode = as.character(`Foraging mode`),
    dorsal_colour = as.character(`Dorsal colour`),
    dorsal_pattern = as.character(`Dorsal pattern`),
    pupil_shape = as.character(`Pupil Shape`),
    fangs = as.character(Fangs),
    log_longevity = log(as.numeric(`Maximum Longevity (years)`)),
    reproductive_mode = as.character(`Reproductive mode`),
    sex_determining_mechanism = as.character(
      `Sex-determining mechanism (GSD or TSD)`
    ),
    log_clutch_size = log(as.numeric(
      `Mean number of offspring per litter or number of eggs per clutch`
    )),
    log_clutch_min = log(as.numeric(`Smallest clutch size`)),
    log_clutch_max = log(as.numeric(`Largest clutch size`)),
    log_clutches_per_year = log(as.numeric(
      `Number of litters or clutches produced per year`
    )),
    log_egg_length = log(numeric_trait(`Egg length (mm)`)),
    log_egg_width = log(numeric_trait(`Egg width (mm)`)),
    body_temperature_mean = as.numeric(`Mean Tb`),
    body_temperature_min = as.numeric(`Minimum Tb`),
    body_temperature_max = as.numeric(`Maximum Tb`),
    record_source,
    value_source
  ) |>
  dplyr::mutate(
    reproductive_oviparous = as.numeric(
      grepl("ovip", tolower(reproductive_mode)) &
        !grepl("ovoviv", tolower(reproductive_mode))
    ),
    reproductive_ovoviviparous = as.numeric(
      grepl("ovoviv", tolower(reproductive_mode))
    ),
    reproductive_viviparous = as.numeric(
      grepl("vivip", tolower(reproductive_mode)) &
        !grepl("ovoviv", tolower(reproductive_mode))
    )
  ) |>
  dplyr::distinct(scientific, .keep_all = TRUE)

tetrapod_traits_path <- Sys.getenv(
  "AUS_TETRAPODTRAITS_PATH",
  unset = file.path(repo_start_dir, "data", "traits",
                     "TetrapodTraits_2.0.1.csv")
)
tetrapod_traits <- read_optional_trait_source(
  tetrapod_traits_path,
  "TetrapodTraits 2.0.1 (10.5281/zenodo.18926700)"
)
reptile_traits <- overlay_trait_source(
  reptile_traits,
  standardise_tetrapod_traits(tetrapod_traits)
)

reptile_tree <- if (exists("sq_trees_renamed", inherits = TRUE)) {
  get("sq_trees_renamed", inherits = TRUE)
} else {
  read_phylogeny(
    Sys.getenv(
      "AUS_REPTILE_PHYLOGENY",
      unset = file.path(repo_start_dir, "data", "phylogeny",
                         "squamates_consensus.tre")
    ),
    "reptile"
  )
}
reptile_imputations <- phylogenetic_impute_traits(
  trait_data = reptile_traits,
  tree = reptile_tree,
  taxon = "reptiles",
  continuous_traits = c(
    "log_body_mass", "log_body_length", "log_juvenile_length",
    "elevation_min", "elevation_max", "temperature_mean",
    "temperature_seasonality", "precipitation_seasonality",
    "log_longevity", "log_clutch_size", "log_clutch_min",
    "log_clutch_max", "log_clutches_per_year", "log_egg_length",
    "log_egg_width", "body_temperature_mean", "body_temperature_min",
    "body_temperature_max"
  ),
  categorical_groups = list(reproductive_mode = c(
    "reproductive_oviparous", "reproductive_ovoviviparous",
    "reproductive_viviparous"
  )),
  output_dir = trait_output_dir,
  output_prefix = "AUS_reptile",
  n_imputations = 20
)
if (!is.null(reptile_imputations) &&
    identical(Sys.getenv("AUS_USE_PHYLO_IMPUTED", "0"), "1")) {
  imputed <- reptile_imputations[[1]]$traits
  for (column in intersect(names(imputed), names(reptile_traits))) {
    reptile_traits[[column]][match(imputed$scientific,
                                   reptile_traits$scientific)] <- imputed[[column]]
  }
  mode_columns <- c("reproductive_oviparous",
                    "reproductive_ovoviviparous",
                    "reproductive_viviparous")
  mode_labels <- c("oviparous", "ovoviviparous", "viviparous")
  mode_index <- max.col(
    as.matrix(imputed[, mode_columns, drop = FALSE]),
    ties.method = "first"
  )
  mode_match <- match(imputed$scientific, reptile_traits$scientific)
  reptile_traits$reproductive_mode[mode_match] <- mode_labels[mode_index]
}
reptile_traits_average <- average_imputed_trait_values(
  reptile_imputations,
  trait_output_dir,
  "AUS_reptile"
)

reptile_island_species <- unique(ausisles.reptala.spp[, c("FID", "scientific")])
reptile_core <- run_herp_trait_suite(
  taxon = "reptiles",
  island_species = reptile_island_species,
  trait_data = reptile_traits,
  trait_columns = c("log_body_mass", "log_body_length",
                    "reproductive_mode", "log_clutch_size"),
  trait_types = c("Q", "Q", "N", "Q"),
  output_dir = trait_output_dir,
  output_prefix = "AUS_reptile_traits_core"
)
reptile_ecology <- run_herp_trait_suite(
  taxon = "reptiles",
  island_species = reptile_island_species,
  trait_data = reptile_traits,
  trait_columns = c("diet", "microhabitat", "habitat",
                    "activity_period", "foraging_mode"),
  trait_types = c("N", "N", "N", "N", "N"),
  output_dir = trait_output_dir,
  output_prefix = "AUS_reptile_traits_ecology"
)
reptile_all <- run_herp_trait_suite(
  taxon = "reptiles",
  island_species = reptile_island_species,
  trait_data = reptile_traits_average,
  trait_columns = c(
    "log_body_mass", "log_body_length", "reproductive_mode",
    "log_clutch_size", "diet", "microhabitat", "habitat",
    "activity_period", "foraging_mode"
  ),
  trait_types = c("Q", "Q", "N", "Q", rep("N", 5)),
  output_dir = trait_output_dir,
  output_prefix = "AUS_reptile_traits_all"
)
reptile_life_history <- run_herp_trait_suite(
  taxon = "reptiles",
  island_species = reptile_island_species,
  trait_data = reptile_traits,
  trait_columns = c("log_longevity", "log_clutch_min",
                    "log_clutch_max", "log_clutches_per_year",
                    "sex_determining_mechanism"),
  trait_types = c("Q", "Q", "Q", "Q", "N"),
  output_dir = trait_output_dir,
  output_prefix = "AUS_reptile_traits_life_history"
)
reptile_environment <- run_herp_trait_suite(
  taxon = "reptiles",
  island_species = reptile_island_species,
  trait_data = reptile_traits,
  trait_columns = c("elevation_min", "elevation_max",
                    "temperature_mean", "temperature_seasonality",
                    "precipitation_seasonality"),
  trait_types = rep("Q", 5),
  output_dir = trait_output_dir,
  output_prefix = "AUS_reptile_traits_environment"
)

# amphibians
amphibian_trait_dir <- file.path(
  repo_start_dir, "data", "traits", "amphibians"
)
amphibian_sources <- read_amphibian_trait_sources(amphibian_trait_dir)

amphibian_ecology <- amphibian_sources$ecological |>
  dplyr::transmute(
    scientific,
    log_body_mass = log(as.numeric(Body_mass_g)),
    log_body_size = log(as.numeric(Body_size_mm)),
    habitat_fossorial = as.numeric(Fos),
    habitat_terrestrial = as.numeric(Ter),
    habitat_aquatic = as.numeric(Aqu),
    habitat_arboreal = as.numeric(Arb),
    habitat_leaves = as.numeric(Leaves),
    habitat_flowers = as.numeric(Flowers),
    habitat_seeds = as.numeric(Seeds),
    habitat_fruits = as.numeric(Fruits),
    diet_arthropods = as.numeric(Arthro),
    diet_vertebrates = as.numeric(Vert),
    activity_diurnal = as.numeric(Diu),
    activity_nocturnal = as.numeric(Noc),
    activity_crepuscular = as.numeric(Crepu),
    season_wet_warm = as.numeric(Wet_warm),
    season_wet_cold = as.numeric(Wet_cold),
    season_dry_warm = as.numeric(Dry_warm),
    season_dry_cold = as.numeric(Dry_cold),
    age_maturity_min = as.numeric(Age_at_maturity_min_y),
    age_maturity_max = as.numeric(Age_at_maturity_max_y),
    longevity_max = as.numeric(Longevity_max_y),
    litter_size_min = as.numeric(Litter_size_min_n),
    litter_size_max = as.numeric(Litter_size_max_n),
    reproductive_output = as.numeric(Reproductive_output_y),
    offspring_size_min = as.numeric(Offspring_size_min_mm),
    offspring_size_max = as.numeric(Offspring_size_max_mm),
    reproductive_direct = as.numeric(Dir),
    reproductive_larval = as.numeric(Lar),
    reproductive_viviparous = as.numeric(Viv),
    record_source,
    value_source
  ) |>
  dplyr::distinct(scientific, .keep_all = TRUE)

amphibian_morphology <- amphibian_sources$morphology |>
  dplyr::group_by(scientific) |>
  dplyr::summarise(
    svl_mm = median(as.numeric(SVL), na.rm = TRUE),
    hindlimb_mm = median(as.numeric(HLL), na.rm = TRUE),
    forelimb_mm = median(as.numeric(FLL), na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    svl_mm = ifelse(is.infinite(svl_mm), NA, svl_mm),
    hindlimb_mm = ifelse(is.infinite(hindlimb_mm), NA, hindlimb_mm),
    forelimb_mm = ifelse(is.infinite(forelimb_mm), NA, forelimb_mm),
    log_svl = log(ifelse(is.finite(svl_mm) & svl_mm > 0,
                         svl_mm, NA_real_)),
    hindlimb_relative = log(ifelse(
      is.finite(hindlimb_mm) & hindlimb_mm > 0 &
        is.finite(svl_mm) & svl_mm > 0,
      hindlimb_mm / svl_mm,
      NA_real_
    )),
    forelimb_relative = log(ifelse(
      is.finite(forelimb_mm) & forelimb_mm > 0 &
        is.finite(svl_mm) & svl_mm > 0,
      forelimb_mm / svl_mm,
      NA_real_
    )),
    record_source = "amphibian traits database (10.1111/geb.13656)",
    value_source = "measurements compiled from publications"
  )

amphibian_traits <- merge(
  amphibian_ecology,
  amphibian_morphology,
  by = "scientific",
  all = TRUE
)
amphibian_traits <- overlay_trait_source(
  amphibian_traits,
  standardise_tetrapod_traits(tetrapod_traits)
)
amphibian_island_species <- unique(ausisles.amphala.spp[, c("FID", "scientific")])

write.csv(
  data.frame(
    taxon = c("reptiles", "amphibians", "amphibians"),
    source = c(
      "ReptTraits v1-2 (10.1038/s41597-024-03079-5)",
      "AmphiBIO v1 (10.1038/sdata.2017.123)",
      "Amphibian traits database (10.1111/geb.13656)"
    ),
    value_source = c(
      "secondary compilation",
      "secondary compilation",
      "measurements compiled from publications"
    ),
    stringsAsFactors = FALSE
  ),
  file.path(trait_output_dir, "AUS_herp_trait_provenance.csv"),
  row.names = FALSE
)

amphibian_tree <- if (exists("amph_trees_renamed", inherits = TRUE)) {
  get("amph_trees_renamed", inherits = TRUE)
} else {
  read_phylogeny(
    Sys.getenv(
      "AUS_AMPHIBIAN_PHYLOGENY",
      unset = file.path(repo_start_dir, "data", "phylogeny",
                         "amphibians_consensus.tre")
    ),
    "amphibian"
  )
}
amphibian_imputations <- phylogenetic_impute_traits(
  trait_data = amphibian_traits,
  tree = amphibian_tree,
  taxon = "amphibians",
  continuous_traits = c(
    "log_body_mass", "log_body_size", "log_svl",
    "hindlimb_relative", "forelimb_relative", "age_maturity_min",
    "age_maturity_max", "longevity_max", "litter_size_min",
    "litter_size_max", "reproductive_output", "offspring_size_min",
    "offspring_size_max"
  ),
  binary_traits = c(
    "habitat_fossorial", "habitat_terrestrial", "habitat_aquatic",
    "habitat_arboreal", "habitat_leaves", "habitat_flowers",
    "habitat_seeds", "habitat_fruits", "diet_arthropods",
    "diet_vertebrates",
    "activity_diurnal", "activity_nocturnal", "activity_crepuscular"
    , "season_wet_warm", "season_wet_cold", "season_dry_warm",
    "season_dry_cold"
  ),
  categorical_groups = list(reproductive_mode = c(
    "reproductive_direct", "reproductive_larval",
    "reproductive_viviparous"
  )),
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian",
  n_imputations = 20
)
if (!is.null(amphibian_imputations) &&
    identical(Sys.getenv("AUS_USE_PHYLO_IMPUTED", "0"), "1")) {
  imputed <- amphibian_imputations[[1]]$traits
  for (column in intersect(names(imputed), names(amphibian_traits))) {
    amphibian_traits[[column]][match(imputed$scientific,
                                     amphibian_traits$scientific)] <- imputed[[column]]
  }
}
amphibian_traits_average <- average_imputed_trait_values(
  amphibian_imputations,
  trait_output_dir,
  "AUS_amphibian"
)

amphibian_core <- run_herp_trait_suite(
  taxon = "amphibians",
  island_species = amphibian_island_species,
  trait_data = amphibian_traits,
  trait_columns = c("log_body_size",
                    "reproductive_direct", "reproductive_larval",
                    "reproductive_viviparous"),
  trait_types = c("Q", "F", "F", "F"),
  trait_weights = c(0.5, 1 / 6, 1 / 6, 1 / 6),
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian_traits_core",
  min_species = 2
)
amphibian_ecology_suite <- run_herp_trait_suite(
  taxon = "amphibians",
  island_species = amphibian_island_species,
  trait_data = amphibian_traits,
  trait_columns = c("habitat_fossorial", "habitat_terrestrial",
                    "habitat_aquatic", "habitat_arboreal",
                    "diet_arthropods", "diet_vertebrates",
                    "activity_diurnal", "activity_nocturnal",
                    "activity_crepuscular"),
  trait_types = rep("F", 9),
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian_traits_ecology"
)

## direct measurement candidates analysed separately because coverage
## differs strongly among orders and morphology table is measurement-based
amphibian_morphology_suite <- run_herp_trait_suite(
  taxon = "amphibians",
  island_species = amphibian_island_species,
  trait_data = amphibian_traits,
  trait_columns = c("log_svl", "hindlimb_relative", "forelimb_relative"),
  trait_types = c("Q", "Q", "Q"),
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian_traits_morphology"
)
amphibian_all <- run_herp_trait_suite(
  taxon = "amphibians",
  island_species = amphibian_island_species,
  trait_data = amphibian_traits_average,
  trait_columns = c(
    "log_body_size", "reproductive_direct",
    "reproductive_larval", "reproductive_viviparous",
    "habitat_fossorial", "habitat_terrestrial",
    "habitat_aquatic", "habitat_arboreal",
    "diet_arthropods", "diet_vertebrates",
    "activity_diurnal", "activity_nocturnal",
    "activity_crepuscular", "log_svl",
    "hindlimb_relative", "forelimb_relative"
  ),
  trait_types = c("Q", rep("F", 12), rep("Q", 3)),
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian_traits_all"
)
amphibian_svl_suite <- run_herp_trait_suite(
  taxon = "amphibians",
  island_species = amphibian_island_species,
  trait_data = amphibian_traits,
  trait_columns = "log_svl",
  trait_types = "Q",
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian_traits_svl",
  min_species = 2
)
amphibian_life_history_suite <- run_herp_trait_suite(
  taxon = "amphibians",
  island_species = amphibian_island_species,
  trait_data = amphibian_traits,
  trait_columns = c("age_maturity_min", "age_maturity_max",
                    "longevity_max", "litter_size_min",
                    "litter_size_max", "reproductive_output",
                    "offspring_size_min", "offspring_size_max"),
  trait_types = rep("Q", 8),
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian_traits_life_history"
)
amphibian_seasonal_ecology_suite <- run_herp_trait_suite(
  taxon = "amphibians",
  island_species = amphibian_island_species,
  trait_data = amphibian_traits,
  trait_columns = c("habitat_leaves", "habitat_flowers",
                    "habitat_seeds", "habitat_fruits",
                    "season_wet_warm", "season_wet_cold",
                    "season_dry_warm", "season_dry_cold"),
  trait_types = rep("F", 8),
  output_dir = trait_output_dir,
  output_prefix = "AUS_amphibian_traits_seasonal_ecology"
)

export_herp_trait_indices <- function(suite, output_file) {
  if (is.null(suite) || is.null(suite$indices)) {
    return(NULL)
  }
  indices <- suite$indices
  if (!"area_2" %in% names(indices)) {
    indices <- merge(
      indices,
      ausisldatcorr,
      by = "FID",
      all.x = TRUE
    )
  }
  if (!"area_2" %in% names(indices) && "area_2.x" %in% names(indices)) {
    indices$area_2 <- indices$area_2.x
  }
  indices$larea <- log10(indices$area_2 / 1e6)
  indices$lfric <- NA_real_
  valid_fric <- is.finite(indices$fric) & indices$fric > 0
  indices$lfric[valid_fric] <- log10(indices$fric[valid_fric])
  indices$lSR <- NA_real_
  valid_richness <- is.finite(indices$sp_richn) & indices$sp_richn > 0
  indices$lSR[valid_richness] <- log10(indices$sp_richn[valid_richness])
  write.csv(
    indices,
    file.path(trait_output_dir, output_file),
    row.names = FALSE
  )
  indices
}

ausisles.reptala.traitIndices <- export_herp_trait_indices(
  reptile_all,
  "AUSreptala_traitIndices.csv"
)
ausisles.amphala.traitIndices <- export_herp_trait_indices(
  amphibian_all,
  "AUSamphala_traitIndices.csv"
)

write_herp_area_predictions <- function(indices, taxon_prefix) {
  if (is.null(indices)) {
    return(NULL)
  }
  sar_data <- indices[
    is.finite(indices$larea) &
      is.finite(indices$lSR),
    ,
    drop = FALSE
  ]
  fric_data <- indices[
    is.finite(indices$larea) &
      is.finite(indices$lfric),
    ,
    drop = FALSE
  ]
  if (nrow(sar_data) < 3 ||
      length(unique(sar_data$larea)) < 2) {
    warning("Insufficient SAR data for ", taxon_prefix, ".")
    sar_sorted <- NULL
  } else {
    sar_fit <- lm(lSR ~ larea, data = sar_data)
    sar_pred <- predict(
      sar_fit,
      newdata = data.frame(larea = sar_data$larea),
      interval = "confidence",
      level = 0.95
    )
    sar_sorted <- data.frame(
      larea = sar_data$larea,
      sar_pred
    )
    sar_sorted$sarpred <- 10^sar_sorted$fit
    sar_sorted$sarpredlo <- 10^sar_sorted$lwr
    sar_sorted$sarpredup <- 10^sar_sorted$upr
    sar_sorted$areakm2 <- 10^sar_sorted$larea
    sar_sorted <- sar_sorted[order(sar_sorted$areakm2), , drop = FALSE]
    write.csv(
      sar_sorted,
      file.path(
        trait_output_dir,
        paste0("AUS_SARlinpred", taxon_prefix, ".csv")
      ),
      row.names = FALSE
    )
  }
  if (nrow(fric_data) < 3 ||
      length(unique(fric_data$larea)) < 2) {
    warning("Insufficient functional-richness data for ", taxon_prefix, ".")
    fric_sorted <- NULL
  } else {
    fric_fit <- lm(lfric ~ larea, data = fric_data)
    fric_pred <- predict(
      fric_fit,
      newdata = data.frame(larea = fric_data$larea),
      interval = "confidence",
      level = 0.95
    )
    fric_sorted <- data.frame(
      larea = fric_data$larea,
      fric_pred
    )
    fric_sorted$fricpred <- 10^fric_sorted$fit
    fric_sorted$fricpredlo <- 10^fric_sorted$lwr
    fric_sorted$fricpredup <- 10^fric_sorted$upr
    fric_sorted$areakm2 <- 10^fric_sorted$larea
    fric_sorted <- fric_sorted[
      order(fric_sorted$areakm2),
      ,
      drop = FALSE
    ]
    write.csv(
      fric_sorted,
      file.path(
        trait_output_dir,
        paste0("AUS_FRIClinpred", taxon_prefix, ".csv")
      ),
      row.names = FALSE
    )
  }
  list(SARlinpred.sort = sar_sorted, FRIClinpred.sort = fric_sorted)
}

reptile_area_predictions <- write_herp_area_predictions(
  ausisles.reptala.traitIndices,
  "rept"
)
amphibian_area_predictions <- write_herp_area_predictions(
  ausisles.amphala.traitIndices,
  "amph"
)
if (!is.null(reptile_area_predictions)) {
  reptile.SARlinpred.sort <- reptile_area_predictions$SARlinpred.sort
  reptile.FRIClinpred.sort <- reptile_area_predictions$FRIClinpred.sort
}
if (!is.null(amphibian_area_predictions)) {
  amphibian.SARlinpred.sort <- amphibian_area_predictions$SARlinpred.sort
  amphibian.FRIClinpred.sort <- amphibian_area_predictions$FRIClinpred.sort
}

summarise_herp_sar_fricar <- function(indices, taxon_prefix) {
  if (is.null(indices)) {
    return(NULL)
  }
  fit_relationship <- function(response, response_name, scaled = FALSE) {
    keep <- is.finite(indices$larea) & is.finite(indices[[response]])
    model_data <- indices[keep, c("larea", response), drop = FALSE]
    names(model_data) <- c("larea", "response")
    if (scaled) {
      model_data$larea <- as.numeric(scale(model_data$larea))
      model_data$response <- as.numeric(scale(model_data$response))
    }
    if (nrow(model_data) < 3 ||
        length(unique(model_data$larea)) < 2 ||
        length(unique(model_data$response)) < 2) {
      warning("Insufficient ", response_name, " data for ", taxon_prefix, ".")
      return(NULL)
    }
    fit <- lm(response ~ larea, data = model_data)
    coefficients <- summary(fit)$coefficients
    data.frame(
      taxon = taxon_prefix,
      relationship = response_name,
      scaling = if (scaled) "scaled" else "log10",
      slope = coefficients["larea", "Estimate"],
      slope_se = coefficients["larea", "Std. Error"],
      intercept = coefficients["(Intercept)", "Estimate"],
      intercept_se = coefficients["(Intercept)", "Std. Error"],
      n = nrow(model_data),
      stringsAsFactors = FALSE
    )
  }
  statistics <- do.call(
    rbind,
    Filter(
      Negate(is.null),
      list(
        fit_relationship("lSR", "SAR", scaled = FALSE),
        fit_relationship("lfric", "FRICAR", scaled = FALSE),
        fit_relationship("lSR", "SAR", scaled = TRUE),
        fit_relationship("lfric", "FRICAR", scaled = TRUE)
      )
    )
  )
  if (is.null(statistics)) {
    return(NULL)
  }
  write.csv(
    statistics,
    file.path(
      trait_output_dir,
      paste0("AUS_", taxon_prefix, "_SAR_FRICAR_statistics.csv")
    ),
    row.names = FALSE
  )
  statistics
}

reptile.SAR_FRICAR_statistics <- summarise_herp_sar_fricar(
  ausisles.reptala.traitIndices,
  "reptiles"
)
amphibian.SAR_FRICAR_statistics <- summarise_herp_sar_fricar(
  ausisles.amphala.traitIndices,
  "amphibians"
)
herp_statistics <- Filter(
  Negate(is.null),
  list(reptile.SAR_FRICAR_statistics,
       amphibian.SAR_FRICAR_statistics)
)
if (length(herp_statistics) > 0) {
  herp.SAR_FRICAR_statistics <- do.call(rbind, herp_statistics)
  write.csv(
    herp.SAR_FRICAR_statistics,
    file.path(
      trait_output_dir,
      "AUS_herp_SAR_FRICAR_statistics.csv"
    ),
    row.names = FALSE
  )
}

if (!is.null(reptile_core)) {
  reptile_fd_richness_null <- richness_constrained_fd_null(
    sp_coords = reptile_core$quality$details_fspaces$sp_pc_coord,
    presence = reptile_core$presence,
    observed_indices = reptile_core$indices,
    taxon = "reptiles",
    output_dir = trait_output_dir,
    output_prefix = "AUS_reptile_core",
    n_iter = 999
  )
}
if (!is.null(amphibian_core)) {
  amphibian_fd_richness_null <- richness_constrained_fd_null(
    sp_coords = amphibian_core$quality$details_fspaces$sp_pc_coord,
    presence = amphibian_core$presence,
    observed_indices = amphibian_core$indices,
    taxon = "amphibians",
    output_dir = trait_output_dir,
    output_prefix = "AUS_amphibian_core",
    n_iter = 999,
    axes = "PC1"
  )
}

# SAR
# reptiles
## power-law values
colnames(ausisles.reptala.traitIndices)
SARlinfit_rep <- lm(lSR ~ larea, data=ausisles.reptala.traitIndices)
summary(SARlinfit_rep)
SARlinfit_rep.slope <- SARlinfit_rep$coefficients[2]
SARlinfit_rep.intercept <- SARlinfit_rep$coefficients[1]
SARlinfit_rep.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
SARlinfit_rep.slope.se <- summary(SARlinfit_rep)$coefficients[4]
SARlinfit_rep.slope.se
SARlinfit_rep.intercept
10^SARlinfit_rep.intercept

# amphibians
## power-law values
colnames(ausisles.amphala.traitIndices)
SARlinfit_amph <- lm(lSR ~ larea, data=ausisles.amphala.traitIndices)
summary(SARlinfit_amph)
SARlinfit_amph.slope <- SARlinfit_amph$coefficients[2]
SARlinfit_amph.intercept <- SARlinfit_amph$coefficients[1]
SARlinfit_amph.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
SARlinfit_amph.slope.se <- summary(SARlinfit_amph)$coefficients[4]
SARlinfit_amph.slope.se
SARlinfit_amph.intercept
10^SARlinfit_amph.intercept

## functional richness
# reptiles
colnames(ausisles.reptala.traitIndices)
FRIClinfit_rep <- lm(lfric ~ larea, data=ausisles.reptala.traitIndices)
summary(FRIClinfit_rep)
FRIClinfit_rep.slope <- FRIClinfit_rep$coefficients[2]
FRIClinfit_rep.intercept <- FRIClinfit_rep$coefficients[1]
FRIClinfit_rep.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
FRIClinfit_rep.slope.se <- summary(FRIClinfit_rep)$coefficients[4]
FRIClinfit_rep.slope.se
FRIClinfit_rep.intercept
10^FRIClinfit_rep.intercept

# amphibians
colnames(ausisles.amphala.traitIndices)
FRIClinfit_amph <- lm(lfric ~ larea, data=ausisles.amphala.traitIndices)
summary(FRIClinfit_amph)
FRIClinfit_amph.slope <- FRIClinfit_amph$coefficients[2]
FRIClinfit_amph.intercept <- FRIClinfit_amph$coefficients[1]
FRIClinfit_amph.slope # most frequent z = 0.2–0.4 https://www.pnas.org/doi/10.1073/pnas.0510605103
FRIClinfit_amph.slope.se <- summary(FRIClinfit_amph)$coefficients[4]
FRIClinfit_amph.slope.se
FRIClinfit_amph.intercept
10^FRIClinfit_amph.intercept


## scale to compare slopes
# reptiles
head(ausisles.reptala.traitIndices)
ausisles.reptala.traitIndices$lSR.sc <- scale(ausisles.reptala.traitIndices$lSR, center = TRUE, scale = TRUE)
ausisles.reptala.traitIndices$lfric.sc <- scale(logit(ausisles.reptala.traitIndices$fric), center = TRUE, scale = TRUE)
SARlinfit_rep.sc <- lm(lSR.sc ~ log10(area_2/1e6), data=ausisles.reptala.traitIndices)
summary(SARlinfit_rep.sc)
FRIClinfit_rep.sc <- lm(lfric.sc ~ log10(area_2/1e6), data=ausisles.reptala.traitIndices)
summary(FRIClinfit_rep.sc)

plot(log10(ausisles.reptala.traitIndices$area_2/1e6), ausisles.reptala.traitIndices$lfric.sc, 
     xlab="island area (km2)", ylab="scaled logit functional richness", cex=0.8, col="green")
abline(FRIClinfit_rep.sc, col="darkgreen", lwd=2, lty=2)

# amphibians
head(ausisles.amphala.traitIndices)
ausisles.amphala.traitIndices$lSR.sc <- scale(ausisles.amphala.traitIndices$lSR, center = TRUE, scale = TRUE)
ausisles.amphala.traitIndices$lfric.sc <- scale(logit(ausisles.amphala.traitIndices$fric), center = TRUE, scale = TRUE)
SARlinfit_amph.sc <- lm(lSR.sc ~ log10(area_2/1e6), data=ausisles.amphala.traitIndices)
summary(SARlinfit_amph.sc)
FRIClinfit_amph.sc <- lm(lfric.sc ~ log10(area_2/1e6), data=ausisles.amphala.traitIndices)
summary(FRIClinfit_amph.sc)

plot(log10(ausisles.amphala.traitIndices$area_2/1e6), ausisles.amphala.traitIndices$lfric.sc, 
     xlab="island area (km2)", ylab="scaled logit functional richness", cex=0.8, col="brown")
abline(FRIClinfit_amph.sc, col="black", lwd=2, lty=2)



## save workspace
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/R images")
save.image(file="AUS_Isl_traits.RData")



##################################
## community and trait turnover ##
##################################
## import straight-line distance between all islands dataset
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out/")
isldistbtw <- read.csv("ausislands_centroid_distMat.csv", header=T, stringsAsFactors=F)
head(isldistbtw)
dim(isldistbtw)

## mammals
head(ausisles.mamala.spp)

mam.sp.vec <- attr(table(ausisles.mamala.spp$scientific), "names")
length(mam.sp.vec)

# make a matrix of species presence/absence
mam_pres_mat <- table(ausisles.mamala.spp$FID, ausisles.mamala.spp$scientific)

# convert table to a data frame with species as columns
mam_pres_mat_df <- as.data.frame.matrix(mam_pres_mat)

# add FID as its own column (from row names)
mam_pres_mat_df$FID <- rownames(mam_pres_mat_df)

# move FID to the first column
mam_pres_mat_df <- mam_pres_mat_df[, c("FID", setdiff(names(mam_pres_mat_df), "FID"))]

# reset row names
rownames(mam_pres_mat_df) <- NULL

head(mam_pres_mat_df)
dim(mam_pres_mat_df)

## remove islands with 0 species
mam_pres_mat_df_noZero <- mam_pres_mat_df[rowSums(mam_pres_mat_df[, -1]) > 0, ]
head(mam_pres_mat_df_noZero)
dim(mam_pres_mat_df_noZero)

## Jaccard's index of dissimilarity
mam.Jacc <- vegan::vegdist(mam_pres_mat_df_noZero[, -1], method = "jaccard", binary = TRUE, upper=T, na.rm=T)
str(mam.Jacc)

# sanity check
mat <- as.matrix(mam_pres_mat_df_noZero[, -1])
mat <- (mat > 0) * 1

j <- 1
k <- 2

x <- mat[j, ]
y <- mat[k, ]

a <- sum(x == 1 & y == 1)
b <- sum(x == 1 & y == 0)
c <- sum(x == 0 & y == 1)

manual_jaccard <- (b + c) / (a + b + c)

vegan_jaccard <- as.matrix(mam.Jacc)[j, k]

c(
  shared_a = a,
  unique_j_b = b,
  unique_k_c = c,
  manual_jaccard = manual_jaccard,
  vegan_jaccard = vegan_jaccard
)

all.equal(manual_jaccard, vegan_jaccard)

# convert to a data frame
mam.Jacc.df <- as.data.frame(as.matrix(mam.Jacc))

# add FID as its own column (from row names)
mam.Jacc.df$FID <- mam_pres_mat_df_noZero$FID
head(mam.Jacc.df)

# move FID to the first column
mam.Jacc.df <- mam.Jacc.df[, c("FID", setdiff(names(mam.Jacc.df), "FID"))]
head(mam.Jacc.df)

# reset row names
rownames(mam.Jacc.df) <- NULL

## add island name to column title
colnames(mam.Jacc.df) <- c("FID", mam_pres_mat_df_noZero$FID)
head(mam.Jacc.df)
dim(mam.Jacc.df)

## melt to create a long format data frame
mam.Jacc.melt <- reshape2::melt(mam.Jacc.df, id.vars = "FID", variable.name = "TargetFID", value.name = "jacc")
head(mam.Jacc.melt)
str(mam.Jacc.melt)

## remove FIDs that are the same
mam.Jacc.melt <- mam.Jacc.melt[mam.Jacc.melt$FID != mam.Jacc.melt$TargetFID, ]
head(mam.Jacc.melt)

# change FIDs and TargetIDs to integer
mam.Jacc.melt$FID <- as.integer(mam.Jacc.melt$FID)
mam.Jacc.melt$TargetFID <- as.integer(as.character(mam.Jacc.melt$TargetFID))
str(mam.Jacc.melt)
dim(mam.Jacc.melt)

## remove identical pairs
mam.Jacc.melt <- mam.Jacc.melt[
  !duplicated(canonical_pair_key(mam.Jacc.melt$FID, mam.Jacc.melt$TargetFID)),
]
dim(mam.Jacc.melt)

## add physical distance to each island pair
mam.Jacc.melt <- add_pair_distances(mam.Jacc.melt, isldistbtw)
head(mam.Jacc.melt)
dim(mam.Jacc.melt)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(mam.Jacc.melt, file="AUSmamJaccDist.csv", row.names=FALSE)

## import from previous run
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam.Jacc.melt <- read.csv("AUSmamJaccDist.csv", header=T, stringsAsFactors=F)
head(mam.Jacc.melt)

## add number of species for each island in the pair
head(mam_pres_mat_df_noZero)
colnames(mam_pres_mat_df_noZero)

# binary presence/absence
mam_pres_mat_df_noZeroBin <- mam_pres_mat_df_noZero
mam_pres_mat_df_noZeroBin[mam_pres_mat_df_noZeroBin > 0] <- 1
head(mam_pres_mat_df_noZeroBin)

SR <- apply(mam_pres_mat_df_noZeroBin[, -1], 1, sum) # species richness by island)
SRdf <- data.frame(FID = mam_pres_mat_df_noZero$FID, SR = SR)
head(SRdf)

# merge to mam.Jacc.melt
mam.Jacc.melt.SR <- merge(mam.Jacc.melt, SRdf, by.x="FID", by.y="FID", all.x=TRUE)
mam.Jacc.melt.SR <- merge(mam.Jacc.melt.SR, SRdf, by.x="TargetFID", by.y="FID", all.x=TRUE, suffixes=c(".is1", ".is2"))
head(mam.Jacc.melt.SR)

## absolute ratio of SRs
mam.Jacc.melt.SR$SRratio <- apply(mam.Jacc.melt.SR[,c("SR.is1","SR.is2")], MARGIN=1,
                                  function(x) max(c(x[1],x[2])) / min(c(x[1],x[2])))
head(mam.Jacc.melt.SR)

## recalculate logit Jaccard's correcting for 0s and 1s
mam.Jacc.melt.SR$ljacc <- ifelse(mam.Jacc.melt.SR$jacc ==0, logit(0.01), mam.Jacc.melt.SR$ljacc)
mam.Jacc.melt.SR$ljacc <- ifelse(mam.Jacc.melt.SR$jacc ==1, logit(0.99), mam.Jacc.melt.SR$ljacc)
head(mam.Jacc.melt.SR)

## plot Jaccard's index of dissimilarity against species richness ratio
mam.Jacc.SR.plot <- ggplot(mam.Jacc.melt.SR, aes(x=SRratio, y=jacc)) +
  geom_point() +
  #geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("absolute species richness ratio") +
  ylab("Jaccard's index of species dissimilarity") +
  theme_minimal()
mam.Jacc.SR.plot


## plot Jaccard's index of dissimilarity against distance with ggplot2
mam.Jacc.dist.plot <- ggplot(mam.Jacc.melt, aes(x=distkm, y=logit(jacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit Jaccard's index of species dissimilarity") +
  theme_minimal()
mam.Jacc.dist.plot

mam.Jacc.melt$ljacc <- logit(mam.Jacc.melt$jacc)
mam.Jacc.melt.noNA <- na.omit(mam.Jacc.melt) # remove NAs)

# remove infinite values
mam.Jacc.melt.noNA <- mam.Jacc.melt.noNA[is.finite(mam.Jacc.melt.noNA$ljacc) & 
                                           is.finite(mam.Jacc.melt.noNA$distkm), ]
mam.Jacc.dist.fit <- lm(ljacc ~ distkm, data=mam.Jacc.melt.noNA)
summary(mam.Jacc.dist.fit)
head(mam.Jacc.melt.noNA)

## scaled values to compare taxa
mam.Jacc.melt.noNA$lJacc.sc <- scale(mam.Jacc.melt.noNA$ljacc, center = TRUE, scale = TRUE)
mam.Jacc.melt.noNA$lDist.sc <- scale(mam.Jacc.melt.noNA$distkm, center = TRUE, scale = TRUE)
mam.Jacc.dist.fit.sc <- lm(lJacc.sc ~ lDist.sc, data=mam.Jacc.melt.noNA)
summary(mam.Jacc.dist.fit.sc)
mam.Jacc.dist.fit.sc.summ <- summary(mam.Jacc.dist.fit.sc)
mam.Jacc.dist.slope.sc <- coefficients(mam.Jacc.dist.fit.sc)[2]
mam.Jacc.dist.slopeSE.sc <- mam.Jacc.dist.fit.sc.summ$coefficients[2, 2]


## birds
head(ausisles.avala.spp)

av.sp.vec <- attr(table(ausisles.avala.spp$scientific), "names")
length(av.sp.vec)

# make a matrix of species presence/absence
av_pres_mat <- table(ausisles.avala.spp$FID, ausisles.avala.spp$scientific)

# convert table to a data frame with species as columns
av_pres_mat_df <- as.data.frame.matrix(av_pres_mat)

# add FID as its own column (from row names)
av_pres_mat_df$FID <- rownames(av_pres_mat_df)

# move FID to the first column
av_pres_mat_df <- av_pres_mat_df[, c("FID", setdiff(names(av_pres_mat_df), "FID"))]

# reset row names
rownames(av_pres_mat_df) <- NULL

head(av_pres_mat_df)
dim(av_pres_mat_df)

## remove islands with 0 species
av_pres_mat_df_noZero <- av_pres_mat_df[rowSums(av_pres_mat_df[, -1]) > 0, ]
dim(av_pres_mat_df_noZero)

## Jaccard's index of dissimilarity
av.Jacc <- vegan::vegdist(av_pres_mat_df_noZero[, -1], method = "jaccard", binary = TRUE, upper=T, na.rm=T)

# convert to a data frame
av.Jacc.df <- as.data.frame(as.matrix(av.Jacc))

# add FID as its own column (from row names)
av.Jacc.df$FID <- av_pres_mat_df_noZero$FID
head(av.Jacc.df)

# move FID to the first column
av.Jacc.df <- av.Jacc.df[, c("FID", setdiff(names(av.Jacc.df), "FID"))]
head(av.Jacc.df)

# reset row names
rownames(av.Jacc.df) <- NULL

## add island name to column title
colnames(av.Jacc.df) <- c("FID", av_pres_mat_df_noZero$FID)
head(av.Jacc.df)
dim(av.Jacc.df)

## melt to create a long format data frame
av.Jacc.melt <- reshape2::melt(av.Jacc.df, id.vars = "FID", variable.name = "TargetFID", value.name = "jacc")
head(av.Jacc.melt)
str(av.Jacc.melt)

## remove FIDs that are the same
av.Jacc.melt <- av.Jacc.melt[av.Jacc.melt$FID != av.Jacc.melt$TargetFID, ]
head(av.Jacc.melt)

# change FIDs and TargetIDs to integer
av.Jacc.melt$FID <- as.integer(av.Jacc.melt$FID)
av.Jacc.melt$TargetFID <- as.integer(as.character(av.Jacc.melt$TargetFID))
str(av.Jacc.melt)
dim(av.Jacc.melt)

## remove identical pairs
av.Jacc.melt <- av.Jacc.melt[
  !duplicated(canonical_pair_key(av.Jacc.melt$FID, av.Jacc.melt$TargetFID)),
]
dim(av.Jacc.melt)

## add physical distance to each island pair
av.Jacc.melt <- add_pair_distances(av.Jacc.melt, isldistbtw)
head(av.Jacc.melt)
dim(av.Jacc.melt)

## plot Jaccard's index of dissimilarity against distance with ggplot2
av.Jacc.dist.plot <- ggplot(av.Jacc.melt, aes(x=distkm, y=logit(jacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit Jaccard's index of species dissimilarity") +
  theme_minimal()
av.Jacc.dist.plot

av.Jacc.melt$ljacc <- logit(av.Jacc.melt$jacc)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(av.Jacc.melt, file="AUSavJaccDist.csv", row.names=FALSE)

## import from previous run
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.Jacc.melt <- read.csv("AUSavJaccDist.csv", header=T, stringsAsFactors=F)
head(av.Jacc.melt)

## add number of species for each island in the pair
head(av_pres_mat_df_noZero)
colnames(av_pres_mat_df_noZero)

# binary presence/absence
av_pres_mat_df_noZeroBin <- av_pres_mat_df_noZero
av_pres_mat_df_noZeroBin[av_pres_mat_df_noZeroBin > 0] <- 1
head(av_pres_mat_df_noZeroBin)

SR <- apply(av_pres_mat_df_noZeroBin[, -1], 1, sum) # species richness by island)
SRdf <- data.frame(FID = av_pres_mat_df_noZero$FID, SR = SR)
head(SRdf)

# merge to mam.Jacc.melt
av.Jacc.melt.SR <- merge(av.Jacc.melt, SRdf, by.x="FID", by.y="FID", all.x=TRUE)
av.Jacc.melt.SR <- merge(av.Jacc.melt.SR, SRdf, by.x="TargetFID", by.y="FID", all.x=TRUE, suffixes=c(".is1", ".is2"))
head(av.Jacc.melt.SR)

## absolute ratio of SRs
av.Jacc.melt.SR$SRratio <- apply(av.Jacc.melt.SR[,c("SR.is1","SR.is2")], MARGIN=1,
                                  function(x) max(c(x[1],x[2])) / min(c(x[1],x[2])))
head(av.Jacc.melt.SR)

## recalculate logit Jaccard's correcting for 0s and 1s
av.Jacc.melt.SR$ljacc <- ifelse(av.Jacc.melt.SR$jacc ==0, logit(0.01), av.Jacc.melt.SR$ljacc)
av.Jacc.melt.SR$ljacc <- ifelse(av.Jacc.melt.SR$jacc ==1, logit(0.99), av.Jacc.melt.SR$ljacc)
head(av.Jacc.melt.SR)

## plot Jaccard's index of dissimilarity against species richness ratio
av.Jacc.SR.plot <- ggplot(av.Jacc.melt.SR, aes(x=SRratio, y=jacc)) +
  geom_point() +
  #geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("absolute species richness ratio") +
  ylab("Jaccard's index of species dissimilarity") +
  theme_minimal()
av.Jacc.SR.plot

## plot Jaccard's index of dissimilarity against distance with ggplot2
av.Jacc.dist.plot <- ggplot(av.Jacc.melt, aes(x=distkm, y=logit(jacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit Jaccard's index of species dissimilarity") +
  theme_minimal()
av.Jacc.dist.plot

av.Jacc.melt$ljacc <- logit(av.Jacc.melt$jacc)
av.Jacc.melt.noNA <- na.omit(av.Jacc.melt) # remove NAs

av.Jacc.melt.noNA <- na.omit(av.Jacc.melt) # remove NAs
summary(av.Jacc.melt.noNA)

# remove infinite values
av.Jacc.melt.noNA <- av.Jacc.melt.noNA[is.finite(av.Jacc.melt.noNA$ljacc) & 
                                             is.finite(av.Jacc.melt.noNA$distkm), ]
av.Jacc.dist.fit <- lm(ljacc ~ distkm, data=av.Jacc.melt.noNA)
summary(av.Jacc.dist.fit)
head(av.Jacc.melt.noNA)

## scaled values to compare taxa
av.Jacc.melt.noNA$lJacc.sc <- scale(av.Jacc.melt.noNA$ljacc, center = TRUE, scale = TRUE)
av.Jacc.melt.noNA$lDist.sc <- scale(av.Jacc.melt.noNA$distkm, center = TRUE, scale = TRUE)
av.Jacc.dist.fit.sc <- lm(lJacc.sc ~ lDist.sc, data=av.Jacc.melt.noNA)
summary(av.Jacc.dist.fit.sc)
av.Jacc.dist.fit.sc.summ <- summary(av.Jacc.dist.fit.sc)
av.Jacc.dist.slope.sc <- coefficients(av.Jacc.dist.fit.sc)[2]
av.Jacc.dist.slopeSE.sc <- av.Jacc.dist.fit.sc.summ$coefficients[2, 2]



## reptiles
head(ausisles.reptala.spp)

rept.sp.vec <- attr(table(ausisles.reptala.spp$scientific), "names")
length(rept.sp.vec)

# make a matrix of species presence/absence
rept_pres_mat <- table(ausisles.reptala.spp$FID, ausisles.reptala.spp$scientific)

# convert table to a data frame with species as columns
rept_pres_mat_df <- as.data.frame.matrix(rept_pres_mat)

# add FID as its own column (from row names)
rept_pres_mat_df$FID <- rownames(rept_pres_mat_df)

# move FID to the first column
rept_pres_mat_df <- rept_pres_mat_df[, c("FID", setdiff(names(rept_pres_mat_df), "FID"))]

# reset row names
rownames(rept_pres_mat_df) <- NULL

head(rept_pres_mat_df)
dim(rept_pres_mat_df)

## remove islands with 0 species
rept_pres_mat_df_noZero <- rept_pres_mat_df[rowSums(rept_pres_mat_df[, -1]) > 0, ]
dim(rept_pres_mat_df_noZero)

## Jaccard's index of dissimilarity
rept.Jacc <- vegan::vegdist(rept_pres_mat_df_noZero[, -1], method = "jaccard", binary = TRUE, upper=T, na.rm=T)

# convert to a data frame
rept.Jacc.df <- as.data.frame(as.matrix(rept.Jacc))

# add FID as its own column (from row names)
rept.Jacc.df$FID <- rept_pres_mat_df_noZero$FID
head(rept.Jacc.df)

# move FID to the first column
rept.Jacc.df <- rept.Jacc.df[, c("FID", setdiff(names(rept.Jacc.df), "FID"))]
head(rept.Jacc.df)

# reset row names
rownames(rept.Jacc.df) <- NULL

## add island name to column title
colnames(rept.Jacc.df) <- c("FID", rept_pres_mat_df_noZero$FID)
head(rept.Jacc.df)
dim(rept.Jacc.df)

## melt to create a long format data frame
rept.Jacc.melt <- reshape2::melt(rept.Jacc.df, id.vars = "FID", variable.name = "TargetFID", value.name = "jacc")
head(rept.Jacc.melt)
str(rept.Jacc.melt)

## remove FIDs that are the same
rept.Jacc.melt <- rept.Jacc.melt[rept.Jacc.melt$FID != rept.Jacc.melt$TargetFID, ]
head(rept.Jacc.melt)

# change FIDs and TargetIDs to integer
rept.Jacc.melt$FID <- as.integer(rept.Jacc.melt$FID)
rept.Jacc.melt$TargetFID <- as.integer(as.character(rept.Jacc.melt$TargetFID))
str(rept.Jacc.melt)
dim(rept.Jacc.melt)

## remove identical pairs
rept.Jacc.melt <- rept.Jacc.melt[
  !duplicated(canonical_pair_key(rept.Jacc.melt$FID, rept.Jacc.melt$TargetFID)),
]
dim(rept.Jacc.melt)

## add physical distance to each island pair
rept.Jacc.melt <- add_pair_distances(rept.Jacc.melt, isldistbtw)
head(rept.Jacc.melt)
dim(rept.Jacc.melt)

## plot Jaccard's index of dissimilarity against distance with ggplot2
rept.Jacc.dist.plot <- ggplot(rept.Jacc.melt, aes(x=distkm, y=logit(jacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit Jaccard's index of species dissimilarity") +
  theme_minimal()
rept.Jacc.dist.plot

rept.Jacc.melt$ljacc <- logit(rept.Jacc.melt$jacc)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(rept.Jacc.melt, file="AUSreptJaccDist.csv", row.names=FALSE)

## import from previous run
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
rept.Jacc.melt <- read.csv("AUSreptJaccDist.csv", header=T, stringsAsFactors=F)
head(rept.Jacc.melt)

## add number of species for each island in the pair
head(rept_pres_mat_df_noZero)
colnames(rept_pres_mat_df_noZero)

# binary presence/absence
rept_pres_mat_df_noZeroBin <- rept_pres_mat_df_noZero
rept_pres_mat_df_noZeroBin[rept_pres_mat_df_noZeroBin > 0] <- 1
head(rept_pres_mat_df_noZeroBin)

SR <- apply(rept_pres_mat_df_noZeroBin[, -1], 1, sum) # species richness by island)
SRdf <- data.frame(FID = rept_pres_mat_df_noZero$FID, SR = SR)
head(SRdf)

# merge to mam.Jacc.melt
rept.Jacc.melt.SR <- merge(rept.Jacc.melt, SRdf, by.x="FID", by.y="FID", all.x=TRUE)
rept.Jacc.melt.SR <- merge(rept.Jacc.melt.SR, SRdf, by.x="TargetFID", by.y="FID", all.x=TRUE, suffixes=c(".is1", ".is2"))
head(rept.Jacc.melt.SR)

## absolute ratio of SRs
rept.Jacc.melt.SR$SRratio <- apply(rept.Jacc.melt.SR[,c("SR.is1","SR.is2")], MARGIN=1,
                                 function(x) max(c(x[1],x[2])) / min(c(x[1],x[2])))
head(rept.Jacc.melt.SR)

## recalculate logit Jaccard's correcting for 0s and 1s
rept.Jacc.melt.SR$ljacc <- ifelse(rept.Jacc.melt.SR$jacc ==0, logit(0.01), rept.Jacc.melt.SR$ljacc)
rept.Jacc.melt.SR$ljacc <- ifelse(rept.Jacc.melt.SR$jacc ==1, logit(0.99), rept.Jacc.melt.SR$ljacc)
head(rept.Jacc.melt.SR)

## plot Jaccard's index of dissimilarity against species richness ratio
rept.Jacc.SR.plot <- ggplot(rept.Jacc.melt.SR, aes(x=SRratio, y=jacc)) +
  geom_point() +
  #geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("absolute species richness ratio") +
  ylab("Jaccard's index of species dissimilarity") +
  theme_minimal()
rept.Jacc.SR.plot

## plot Jaccard's index of dissimilarity against distance with ggplot2
rept.Jacc.dist.plot <- ggplot(rept.Jacc.melt, aes(x=distkm, y=logit(jacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit Jaccard's index of species dissimilarity") +
  theme_minimal()
rept.Jacc.dist.plot

rept.Jacc.melt$ljacc <- logit(rept.Jacc.melt$jacc)
rept.Jacc.melt.noNA <- na.omit(rept.Jacc.melt) # remove NAs)

rept.Jacc.melt.noNA <- na.omit(rept.Jacc.melt) # remove NAs)

# remove infinite values
rept.Jacc.melt.noNA <- rept.Jacc.melt.noNA[is.finite(rept.Jacc.melt.noNA$ljacc) & 
                                             is.finite(rept.Jacc.melt.noNA$distkm), ]
rept.Jacc.dist.fit <- lm(ljacc ~ distkm, data=rept.Jacc.melt.noNA)
summary(rept.Jacc.dist.fit)
head(rept.Jacc.melt.noNA)

## scaled values to compare taxa
rept.Jacc.melt.noNA$lJacc.sc <- scale(rept.Jacc.melt.noNA$ljacc, center = TRUE, scale = TRUE)
rept.Jacc.melt.noNA$lDist.sc <- scale(rept.Jacc.melt.noNA$distkm, center = TRUE, scale = TRUE)
rept.Jacc.dist.fit.sc <- lm(lJacc.sc ~ lDist.sc, data=rept.Jacc.melt.noNA)
summary(rept.Jacc.dist.fit.sc)
rept.Jacc.dist.fit.sc.summ <- summary(rept.Jacc.dist.fit.sc)
rept.Jacc.dist.slope.sc <- coefficients(rept.Jacc.dist.fit.sc)[2]
rept.Jacc.dist.slopeSE.sc <- rept.Jacc.dist.fit.sc.summ$coefficients[2, 2]



## amphibians
head(ausisles.amphala.spp)

amph.sp.vec <- attr(table(ausisles.amphala.spp$scientific), "names")
length(amph.sp.vec)

# make a matrix of species presence/absence
amph_pres_mat <- table(ausisles.amphala.spp$FID, ausisles.amphala.spp$scientific)

# convert table to a data frame with species as columns
amph_pres_mat_df <- as.data.frame.matrix(amph_pres_mat)

# add FID as its own column (from row names)
amph_pres_mat_df$FID <- rownames(amph_pres_mat_df)

# move FID to the first column
amph_pres_mat_df <- amph_pres_mat_df[, c("FID", setdiff(names(amph_pres_mat_df), "FID"))]

# reset row names
rownames(amph_pres_mat_df) <- NULL

head(amph_pres_mat_df)
dim(amph_pres_mat_df)

## remove islands with 0 species
amph_pres_mat_df_noZero <- amph_pres_mat_df[rowSums(amph_pres_mat_df[, -1]) > 0, ]
dim(amph_pres_mat_df_noZero)

## Jaccard's index of dissimilarity
amph.Jacc <- vegan::vegdist(amph_pres_mat_df_noZero[, -1], method = "jaccard", binary = TRUE, upper=T, na.rm=T)

# convert to a data frame
amph.Jacc.df <- as.data.frame(as.matrix(amph.Jacc))

# add FID as its own column (from row names)
amph.Jacc.df$FID <- amph_pres_mat_df_noZero$FID
head(amph.Jacc.df)

# move FID to the first column
amph.Jacc.df <- amph.Jacc.df[, c("FID", setdiff(names(amph.Jacc.df), "FID"))]
head(amph.Jacc.df)

# reset row names
rownames(amph.Jacc.df) <- NULL

## add island name to column title
colnames(amph.Jacc.df) <- c("FID", amph_pres_mat_df_noZero$FID)
head(amph.Jacc.df)
dim(amph.Jacc.df)

## melt to create a long format data frame
amph.Jacc.melt <- reshape2::melt(amph.Jacc.df, id.vars = "FID", variable.name = "TargetFID", value.name = "jacc")
head(amph.Jacc.melt)
str(amph.Jacc.melt)

## remove FIDs that are the same
amph.Jacc.melt <- amph.Jacc.melt[amph.Jacc.melt$FID != amph.Jacc.melt$TargetFID, ]
head(amph.Jacc.melt)

# change FIDs and TargetIDs to integer
amph.Jacc.melt$FID <- as.integer(amph.Jacc.melt$FID)
amph.Jacc.melt$TargetFID <- as.integer(as.character(amph.Jacc.melt$TargetFID))
str(amph.Jacc.melt)
dim(amph.Jacc.melt)

## remove identical pairs
amph.Jacc.melt <- amph.Jacc.melt[
  !duplicated(canonical_pair_key(amph.Jacc.melt$FID, amph.Jacc.melt$TargetFID)),
]
dim(amph.Jacc.melt)

## add physical distance to each island pair
amph.Jacc.melt <- add_pair_distances(amph.Jacc.melt, isldistbtw)
head(amph.Jacc.melt)
dim(amph.Jacc.melt)

## plot Jaccard's index of dissimilarity against distance with ggplot2
amph.Jacc.dist.plot <- ggplot(amph.Jacc.melt, aes(x=distkm, y=logit(jacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit Jaccard's index of species dissimilarity") +
  theme_minimal()
amph.Jacc.dist.plot

amph.Jacc.melt$ljacc <- logit(amph.Jacc.melt$jacc)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(amph.Jacc.melt, file="AUSamphJaccDist.csv", row.names=FALSE)

## import from previous run
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
amph.Jacc.melt <- read.csv("AUSamphJaccDist.csv", header=T, stringsAsFactors=F)
head(amph.Jacc.melt)

## add number of species for each island in the pair
head(amph_pres_mat_df_noZero)
colnames(amph_pres_mat_df_noZero)

# binary presence/absence
amph_pres_mat_df_noZeroBin <- amph_pres_mat_df_noZero
amph_pres_mat_df_noZeroBin[amph_pres_mat_df_noZeroBin > 0] <- 1
head(amph_pres_mat_df_noZeroBin)

SR <- apply(amph_pres_mat_df_noZeroBin[, -1], 1, sum) # species richness by island)
SRdf <- data.frame(FID = amph_pres_mat_df_noZero$FID, SR = SR)
head(SRdf)

# merge to mam.Jacc.melt
amph.Jacc.melt.SR <- merge(amph.Jacc.melt, SRdf, by.x="FID", by.y="FID", all.x=TRUE)
amph.Jacc.melt.SR <- merge(amph.Jacc.melt.SR, SRdf, by.x="TargetFID", by.y="FID", all.x=TRUE, suffixes=c(".is1", ".is2"))
head(amph.Jacc.melt.SR)

## absolute ratio of SRs
amph.Jacc.melt.SR$SRratio <- apply(amph.Jacc.melt.SR[,c("SR.is1","SR.is2")], MARGIN=1,
                                   function(x) max(c(x[1],x[2])) / min(c(x[1],x[2])))
head(amph.Jacc.melt.SR)

## recalculate logit Jaccard's correcting for 0s and 1s
amph.Jacc.melt.SR$ljacc <- ifelse(amph.Jacc.melt.SR$jacc ==0, logit(0.01), amph.Jacc.melt.SR$ljacc)
amph.Jacc.melt.SR$ljacc <- ifelse(amph.Jacc.melt.SR$jacc ==1, logit(0.99), amph.Jacc.melt.SR$ljacc)
head(amph.Jacc.melt.SR)

## plot Jaccard's index of dissimilarity against species richness ratio
amph.Jacc.SR.plot <- ggplot(amph.Jacc.melt.SR, aes(x=SRratio, y=jacc)) +
  geom_point() +
  #geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("absolute species richness ratio") +
  ylab("Jaccard's index of species dissimilarity") +
  theme_minimal()
amph.Jacc.SR.plot

## plot Jaccard's index of dissimilarity against distance with ggplot2
amph.Jacc.dist.plot <- ggplot(amph.Jacc.melt, aes(x=distkm, y=logit(jacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit Jaccard's index of species dissimilarity") +
  theme_minimal()
amph.Jacc.dist.plot

amph.Jacc.melt$ljacc <- logit(amph.Jacc.melt$jacc)
amph.Jacc.melt.noNA <- na.omit(amph.Jacc.melt) # remove NAs)

# remove infinite values
amph.Jacc.melt.noNA <- amph.Jacc.melt.noNA[is.finite(amph.Jacc.melt.noNA$ljacc) & 
                                           is.finite(amph.Jacc.melt.noNA$distkm), ]
amph.Jacc.dist.fit <- lm(ljacc ~ distkm, data=amph.Jacc.melt.noNA)
summary(amph.Jacc.dist.fit)
head(amph.Jacc.melt.noNA)

## scaled values to compare taxa
amph.Jacc.melt.noNA$lJacc.sc <- scale(amph.Jacc.melt.noNA$ljacc, center = TRUE, scale = TRUE)
amph.Jacc.melt.noNA$lDist.sc <- scale(amph.Jacc.melt.noNA$distkm, center = TRUE, scale = TRUE)
amph.Jacc.dist.fit.sc <- lm(lJacc.sc ~ lDist.sc, data=amph.Jacc.melt.noNA)
summary(amph.Jacc.dist.fit.sc)
amph.Jacc.dist.fit.sc.summ <- summary(amph.Jacc.dist.fit.sc)
amph.Jacc.dist.slope.sc <- coefficients(amph.Jacc.dist.fit.sc)[2]
amph.Jacc.dist.slopeSE.sc <- amph.Jacc.dist.fit.sc.summ$coefficients[2, 2]


## compare standardised slopes per taxon
tax.slopes.sc <- c(mam.Jacc.dist.slope.sc, av.Jacc.dist.slope.sc,
                   rept.Jacc.dist.slope.sc, amph.Jacc.dist.slope.sc)
tax.slopesSE.sc <- c(mam.Jacc.dist.slopeSE.sc, av.Jacc.dist.slopeSE.sc,
                   rept.Jacc.dist.slopeSE.sc, amph.Jacc.dist.slopeSE.sc)
tax.n <- c(dim(mam.Jacc.melt)[1], dim(av.Jacc.melt)[1],
           dim(rept.Jacc.melt)[1], dim(amph.Jacc.melt)[1])
tax.slopes.df <- data.frame(taxon=c("mammals", "birds", "reptiles", "amphibians"),
                            n=tax.n,
                            slope=tax.slopes.sc,
                            slopeSE=tax.slopesSE.sc)
head(tax.slopes.df)

# plot
tax.slopes.plot <- ggplot(tax.slopes.df, aes(x=taxon, y=slope)) +
  geom_bar(stat="identity", fill="lightblue") +
  geom_errorbar(aes(ymin=slope-slopeSE, ymax=slope+slopeSE), width=0.2) +
  xlab("taxon") +
  ylab("standardised slope of Jaccard's index vs. distance") +
  theme_minimal()
tax.slopes.plot


##################################
## trait diversity and turnover ##
##################################

## mammals

# make a list of unique species and traits
sp_traits <- ausisles.mamala.traits
sp_traits <- sp_traits[,!names(sp_traits) %in% c("FID","X","Family","Genus","Species","Introduced..y.n.")]
sp_traits <- unique(sp_traits)

# check distributions of the traits being used - transform if skewed
hist(sp_traits$Body.mass_Mean..g.) # needs to be log transformed (skewed) and renamed logBodyMass (or something like that)
sp_traits$Log_Body_mass <- log(sp_traits$Body.mass_Mean..g.)
hist(sp_traits$Log_Body_mass)
sp_traits$Body.mass_Mean..g. <- NULL

hist(sp_traits$Total.body.Length_Mean..mm.) # needs to be log transformed (skewed) and renamed log...
sp_traits$Log_TL <- log(sp_traits$Total.body.Length_Mean..mm.)
hist(sp_traits$Log_TL)
sp_traits$Total.body.Length_Mean..mm. <- NULL

hist(sp_traits$SVL_Mean..mm.)
sp_traits$Log_SVL <- log(sp_traits$SVL_Mean..mm.)
hist(sp_traits$Log_SVL)
sp_traits$SVL_Mean..mm. <- NULL

hist(sp_traits$Longevity..days.)
sp_traits$Log_longevity <- log((sp_traits$Longevity..days.))
hist(sp_traits$Log_longevity)
sp_traits$Longevity..days. <- NULL

hist(sp_traits$Gestation.length..days.)
sp_traits$Log_Gestation_length <- log(sp_traits$Gestation.length..days.)
hist(sp_traits$Log_Gestation_length)
sp_traits$Gestation.length..days. <- NULL

hist(sp_traits$Litter.clutch.size)
hist(log(sp_traits$Litter.clutch.size)) #still skewed but a slight improvement
sp_traits$Log_clutch_size <- log(sp_traits$Litter.clutch.size)
sp_traits$Litter.clutch.size <- NULL

hist(sp_traits$Litters.clutches.per.year)
hist(log(sp_traits$Litters.clutches.per.year))
sp_traits$Log_litters_yr <- log(sp_traits$Litters.clutches.per.year)
sp_traits$Litters.clutches.per.year <- NULL

hist(sp_traits$Weaning.age..days..)
hist(log(sp_traits$Weaning.age..days..))
sp_traits$Log_weaning_age <- log(sp_traits$Weaning.age..days..)
sp_traits$Weaning.age..days.. <- NULL

hist(sp_traits$trophic_level)

# log transform days to sexual maturity because it shows a log/log relationship with body size
hist(sp_traits$Sexual.maturity..days..)
sp_traits$Log_Sexual_maturity_days <- log(sp_traits$Sexual.maturity..days..)
sp_traits$Sexual.maturity..days.. <- NULL

hist(sp_traits$brain_mass_g)
hist(log(sp_traits$brain_mass_g))
sp_traits$Log_brain_mass <- log(sp_traits$brain_mass_g)
sp_traits$brain_mass_g <- NULL

colnames(sp_traits)
str(sp_traits)

# factors to factor format
sp_traits$Sociality <- as.factor(sp_traits$Sociality)
sp_traits$Plant..0.1. <- as.factor(sp_traits$Plant..0.1.)
sp_traits$Terrestrial.vertebrate..0.1. <- as.factor(sp_traits$Terrestrial.vertebrate..0.1.)
sp_traits$Fish..0.1. <- as.factor(sp_traits$Fish..0.1.)
sp_traits$Invertebrate..0.1. <- as.factor(sp_traits$Invertebrate..0.1.)
sp_traits$Carrion..0.1. <- as.factor(sp_traits$Carrion..0.1.)
sp_traits$DigitsWebbed <- as.factor(sp_traits$DigitsWebbed)
sp_traits$DigitsClaws <- as.factor(sp_traits$DigitsClaws)
sp_traits$DigitsFlippers <- as.factor(sp_traits$DigitsFlippers)
sp_traits$DigitsHooves <- as.factor(sp_traits$DigitsHooves)
sp_traits$LocoAquatic <- as.factor(sp_traits$LocoAquatic)
sp_traits$LocoArboreal <- as.factor(sp_traits$LocoArboreal)
sp_traits$LocoFossorial <- as.factor(sp_traits$LocoFossorial)
sp_traits$LocoGliding <- as.factor(sp_traits$LocoGliding)
sp_traits$LocoCursorial <- as.factor(sp_traits$LocoCursorial)
sp_traits$LocoSaltation <- as.factor(sp_traits$LocoSaltation)
sp_traits$LocoTerrestrial <- as.factor(sp_traits$LocoTerrestrial)
sp_traits$day_active <- as.factor(sp_traits$day_active)
sp_traits$night_active <- as.factor(sp_traits$night_active)
sp_traits$crepuscular_active <- as.factor(sp_traits$crepuscular_active)
sp_traits$niche_aerial <- as.factor(sp_traits$niche_aerial)
sp_traits$niche_arboreal <- as.factor(sp_traits$niche_arboreal)
sp_traits$niche_ground <- as.factor(sp_traits$niche_ground)
sp_traits$niche_marine <- as.factor(sp_traits$niche_marine)
sp_traits$niche_scansorial <- as.factor(sp_traits$niche_scansorial)
str(sp_traits)

dim(sp_traits)

sp_traits$scientific

# check for NAs
na_counts <- sapply(sp_traits, function(x) sum(is.na(x)))
na_counts

# trait type data frame
tt <- data.frame(trait_name = names(sp_traits), trait_type=NA)

# fix the trait_type column
tt$trait_type[tt$trait_name %in% c("Sociality")] <- "N"
tt$trait_type[tt$trait_name %in% c("Plant..0.1.","Terrestrial.vertebrate..0.1.","Fish..0.1.",
                                   "Invertebrate..0.1.","Carrion..0.1.",
                                   "DigitsWebbed","DigitsClaws","DigitsFlippers","DigitsHooves",
                                   "LocoAquatic","LocoArboreal","LocoFossorial","LocoGliding",
                                   "LocoCursorial","LocoSaltation","LocoTerrestrial",
                                   "day_active","night_active","crepuscular_active",
                                   "niche_aerial","niche_arboreal","niche_ground","niche_marine",
                                   "niche_scansorial")] <- "F"
tt$trait_type[tt$trait_name %in% c("Total.body.Length_Mean..mm.","Log_Sexual_maturity_days","trophic_level",
                                   "Log_Body_mass","Log_TL","Log_SVL","Log_longevity","Log_Gestation_length",
                                   "Log_clutch_size","Log_litters_yr","Log_weaning_age","Log_brain_mass")] <- "Q"
# add the fuzzy column
tt$fuzzy_name[tt$trait_name %in% c("Plant..0.1.","Terrestrial.vertebrate..0.1.","Fish..0.1.",
                                   "Invertebrate..0.1.","Carrion..0.1.")] <- "diet"
tt$fuzzy_name[tt$trait_name %in% c("DigitsWebbed","DigitsClaws","DigitsFlippers","DigitsHooves")] <- "digits"
tt$fuzzy_name[tt$trait_name %in% c("LocoAquatic","LocoArboreal","LocoFossorial","LocoGliding",
                                   "LocoCursorial","LocoSaltation","LocoTerrestrial")] <- "locomotion"
tt$fuzzy_name[tt$trait_name %in% c("day_active","night_active","crepuscular_active")] <- "activity_time"
tt$fuzzy_name[tt$trait_name %in% c("niche_aerial","niche_arboreal","niche_ground","niche_marine",
                                   "niche_scansorial")] <- "niche"
tt$fuzzy_name <- ifelse(is.na(tt$fuzzy_name), tt$trait_name, tt$fuzzy_name)

# remove non-trait rows  
tt <- tt[!tt$trait_name %in% c("scientific", "Limbs"),]

# species as row name in sp_traits
row.names(sp_traits) <- sp_traits$scientific
sp_traits$scientific <- NULL

# remove limbs column - they all have four
sp_traits$Limbs <- NULL

# format data in sp_traits. mFD required particular formatting
# loop over each trait defined in tt
for (i in seq_len(nrow(tt))) {
  trait <- tt$trait_name[i]
  type <- tt$trait_type[i]
  
  if (trait %in% colnames(sp_traits)) {
    if (type == "N") {
      sp_traits[[trait]] <- as.factor(sp_traits[[trait]])
    } else if (type == "Q" || type == "F") {
      sp_traits[[trait]] <- as.numeric(sp_traits[[trait]])
    } else {
      warning(paste("unknown trait type for", trait))
    }
  } else {
    warning(paste("Trait", trait, "not found in sp_traits"))
  }
}

# remove fuzzy name for non-fuzzy columns
tt$fuzzy_name <- ifelse(tt$fuzzy_name%in%c("diet","digits","locomotion","activity_time","niche"),tt$fuzzy_name, NA )

# species traits summary:
traits_summ <- mFD::sp.tr.summary(
  tr_cat     = tt,   
  sp_tr      = sp_traits, 
  stop_if_NA = TRUE)
traits_summ

## make list of mammal communities by island (FID)
ausisles.mamala.traits.list <- split(ausisles.mamala.traits, ausisles.mamala.traits$FID)
# View(ausisles.mamala.traits.list[[which.max(sapply(ausisles.mamala.traits.list, nrow))]]) # view the island with the most records

# make a presence absence matrix with row = FID and colname = species
combined_unique <- unique(ausisles.mamala.traits[, c("FID", "scientific")])
island_pres <- table(combined_unique$FID, combined_unique$scientific)

# convert table to a data frame with species as columns
island_pres_df <- as.data.frame.matrix(island_pres)

# add FID as its own column (from row names)
island_pres_df$FID <- rownames(island_pres_df)

# move FID to the first column
island_pres_df <- island_pres_df[, c("FID", setdiff(names(island_pres_df), "FID"))]

# reset row names
rownames(island_pres_df) <- NULL
head(island_pres_df)

# summary of the assemblages * species dataframe:
island_pres_mat <- island_pres_df
row.names(island_pres_mat) <- island_pres_mat$FID
island_pres_mat$FID <- NULL
island_pres_mat[] <- lapply(island_pres_mat, as.numeric)
island_pres_mat <- as.matrix(island_pres_mat)

isl_summ <- mFD::asb.sp.summary(asb_sp_w = island_pres_mat)
isl_summ$"asb_sp_richn" # sp richness by island (non-zero only)

# remove variables with no variation
sp_traits$DigitsFlippers <- NULL
sp_traits$DigitsHooves <- NULL  # can change this if invasives are added
sp_traits$LocoGliding <- NULL
sp_traits$LocoSaltation <- NULL
sp_traits$niche_marine <- NULL
sp_traits$niche_scansorial <- NULL

#remove redundant variable
sp_traits$Log_SVL <- NULL

# Check which are highly correlate with body mass
nums <- c("Log_Sexual_maturity_days", "trophic_level", "Log_Body_mass", "Log_TL",  "Log_longevity",
          "Log_Gestation_length", "Log_clutch_size", "Log_litters_yr", "Log_weaning_age", "Log_brain_mass")

# TL, longevity, weaning age, and brain mass are all highly correlated (>0.6) with mass. Use residuals.
sp_traits$Log_TLResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_TL))
sp_traits$Log_TL <- NULL
sp_traits$Log_LongevityResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_longevity))
sp_traits$Log_longevity <- NULL
sp_traits$Log_WeaningAgeResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_weaning_age))
sp_traits$Log_weaning_age <- NULL
sp_traits$Log_BrainMassResid <- resid(lm(sp_traits$Log_Body_mass~sp_traits$Log_brain_mass))
sp_traits$Log_brain_mass <- NULL

# fix some names in tt
tt <- tt[!tt$trait_name%in%c("DigitsFlippers","DigitsHooves","LocoGliding","LocoSaltation","niche_marine","niche_scansorial","Log_SVL"),]
tt$trait_name[tt$trait_name=="Log_TL"] <- "Log_TLResid"
tt$trait_name[tt$trait_name=="Log_longevity"] <- "Log_LongevityResid"
tt$trait_name[tt$trait_name=="Log_weaning_age"] <- "Log_WeaningAgeResid"
tt$trait_name[tt$trait_name=="Log_brain_mass"] <- "Log_BrainMassResid"

# cut trait type df back to traits in sp_traits
tt <- tt[tt$trait_name%in%names(sp_traits),]

# reorder rows to match cols in sp_traits
tt <- tt[match(names(sp_traits), tt$trait_name), ]

sp_dist <- mFD::funct.dist(  # might want to change w.type
  sp_tr         = sp_traits,
  tr_cat        = tt,
  metric        = "gower",
  scale_euclid  = "scale_center",
  ordinal_var   = "classic",
  weight_type   = "equal",
  stop_if_NA    = TRUE)

tt$trait_name
sp_traits

## reformat trait matrix to a data.frame where islands are repeated in rows, and species composition listed in rows
island_pres_df_t <- island_pres_mat %>%
  as.data.frame() %>%
  rownames_to_column("FID") %>%
  pivot_longer(cols = -FID, 
               names_to = "species", 
               values_to = "presence")
head(island_pres_df_t)

# filter to only present species
island_pres_df_t1 <- island_pres_df_t[island_pres_df_t$presence == 1, ]
head(island_pres_df_t1)

# transform into wide format
presence_matrix <- island_pres_df[,-1]
row.names(presence_matrix) <- island_pres_df$FID
head(presence_matrix)

## remove islands (FID) with < 4 species
presence_matge4 <- presence_matrix[rowSums(presence_matrix) >= 4, ]

trait_det <- tt
tt$trait_weight <- 1
trait_det
traits <- lapply(sp_traits, function(x) if(class(x) == "character") as.factor(x) else x)
traits <- as.data.frame(traits)
rownames(traits) <- rownames(sp_traits)
head(traits)

# check content of the data frames
sp.tr.summary(sp_tr = traits, tr_cat = trait_det)

## get distances using gawdis
GD_all <- gawdis(traits, w.type='optimized') # no issue with negative weights, but still have unbalanced distributions for some traits
attr(GD_all,"correls") # contributions are equal
attr(GD_all,"weights")

# compute mPCoA and assess quality
# compute multidimensional functional spaces (PCoA) 
qual <- quality.fspaces(sp_dist = GD_all, fdendro = "average", maxdim_pcoa = 11,
                        deviation_weighting = c("absolute", "squared"), fdist_scaling = c(TRUE, FALSE)) 

# position of species
sp_coords <- qual$details_fspaces$sp_pc_coord

# pull rows out for each assemblage using presence_matrix & sp_coords or spco
# initialise empty list to store data frames for each FID
FID_data_frames1 <- list()

# loop through each FID in presence matrix
for (FID in rownames(presence_matge4)) {
  
  # identify species present at this FID
  species_present <- colnames(presence_matge4)[presence_matge4[FID, ] == 1]
  
  # extract rows for these species from spco1
  FID_df <- sp_coords[species_present, ]
  
  # add new data frame to list, named by FID
  FID_data_frames1[[FID]] <- FID_df
}

# use first 3 PCoAs to build hypervolumes, get average bandwidths for each axis
# and then set as fixed bandwidths (so same are used for each assemblage)
# PCoA axes roughly Normally distributed, so use Guassian method
nPCoA <- 3
start_time <- Sys.time()
hvsprep <- lapply(FID_data_frames1, function(x){x <- x[,1:nPCoA]})
hvs1 <- lapply(hvsprep, hypervolume_gaussian)
end_time <- Sys.time()
end_time - start_time

# compare hypervolumes
# initialise an empty data frame
rdf <- data.frame(FID=character(), vol=numeric(), stringsAsFactors=FALSE)

# loop through each hypervolume in hvs
for(i in 1:length(hvs1)) {
  
  # append new row to rdf
  rdf <- rbind(rdf, data.frame(FID=names(hvs1)[i], vol=hvs1[[i]]@Volume, stringsAsFactors=FALSE))
  
} # dissimilar because different bandwidths used
head(rdf)

# loop through each hypervolume in hvs
bandw <- data.frame(FID=character(), bw1=numeric(), bw2=numeric(), bw3=numeric(), stringsAsFactors=FALSE)

for(i in 1:length(hvs1)) {
  
  # append a new row to rdf
  bandw <- rbind(bandw, data.frame(FID=names(hvs1)[i], bw1=hvs1[[i]]@Parameters$kde.bandwidth[1],
                                   bw2=hvs1[[i]]@Parameters$kde.bandwidth[2], bw3=hvs1[[i]]@Parameters$kde.bandwidth[3],
                                   stringsAsFactors=FALSE))
}
head(bandw)
mns <- colSums(bandw[,2:4])/dim(bandw)[1]

# recalculate hvs with specified bandwidths
bandwidths_fixed <- estimate_bandwidth(hvsprep[[1]], method="fixed", value=mns)
hvs <- hypervolume_gaussian(hvsprep[[1]], kde.bandwidth=bandwidths_fixed)

start_time <- Sys.time()
hvsprep <- lapply(FID_data_frames1, function(x){x <- x[, 1:nPCoA]})
bandwidths_fixed <- lapply(hvsprep, function(x) {x <- estimate_bandwidth(x, method="fixed", value=mns)})

hvs <- list()
for(i in 1:length(hvsprep)){
  hvs[[i]] <- hypervolume_gaussian(hvsprep[[i]], kde.bandwidth=bandwidths_fixed[[i]])
}
names(hvs) <- names(hvsprep)
end_time <- Sys.time()
end_time - start_time

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(hvs, "mamhvs.rds")
saveRDS(hvsprep, "mamhvsprep.rds")

hvs <- readRDS("mamhvs.rds")
hvsprep <- readRDS("mamhvsprep.rds")

# loop through each hypervolume in hvs
vols <- data.frame(FID=character(), vol=numeric(), stringsAsFactors=FALSE)

for(i in 1:length(hvs)) {
  # append a new row to rdf
  vols <- rbind(vols, data.frame(FID=names(hvsprep)[i], vol=hvs[[i]]@Volume, stringsAsFactors=FALSE))
}

# distances between all centroids
hv_centroid_distances <- combn(names(hvs), 2, function(pairNames) {
  hv1 <- hvs[[pairNames[1]]]
  hv2 <- hvs[[pairNames[2]]]
  distance <- hypervolume::hypervolume_distance(hv1, hv2, type="centroid")
  list(pair = pairNames, distance = distance)
}, simplify = FALSE)

# turn into a data frame
# initialize an empty matrix
n <- length(hvs) # Number of hypervolumes
distance_matrix <- matrix(NA, nrow = n, ncol = n)
rownames(distance_matrix) <- names(hvs)
colnames(distance_matrix) <- names(hvs)

# fill matrix with distances
for(item in hv_centroid_distances) {
  pair <- item$pair
  distance <- item$distance
  distance_matrix[pair[1], pair[2]] <- distance
  distance_matrix[pair[2], pair[1]] <- distance # assuming distance is symmetric
}
# convert to data frame
distance_df <- as.data.frame(distance_matrix)
dim(distance_df)

distance_df$RowName <- rownames(distance_df)

# use melt and specify RowName as the id variable
distance_long <- melt(distance_df, id.vars = "RowName", variable.name = "ColumnName", value.name = "Distance")

# rename columns for clarity
colnames(distance_long) <- c("Row", "Column", "Distance")
distance_long$Column <- as.character(distance_long$Column)


## melt to create a long format data frame
head(distance_matrix)
str(distance_matrix)

# Set variable names
melt_correlation_matrix <- function(corr_matrix, 
                                    include_diagonal = FALSE,
                                    upper_only = TRUE,
                                    lower_threshold = NULL,
                                    upper_threshold = NULL,
                                    abs_threshold = NULL,
                                    var_names = NULL) {
  
  # convert to matrix if it is a data frame
  if (is.data.frame(corr_matrix)) {
    corr_matrix <- as.matrix(corr_matrix)
  }
  
  # Set variable names
  if (is.null(var_names)) {
    if (is.null(rownames(corr_matrix))) {
      var_names <- paste0("var_", 1:nrow(corr_matrix))
    } else {
      var_names <- rownames(corr_matrix)
    }
  }
  
  rownames(corr_matrix) <- var_names
  colnames(corr_matrix) <- var_names
  
  # Convert to data frame and add rownames as a column
  corr_df <- corr_matrix %>%
    as.data.frame() %>%
    rownames_to_column(var = "var1")
  
  # Melt the correlation matrix
  melted <- corr_df %>%
    pivot_longer(cols = -var1, 
                 names_to = "var2", 
                 values_to = "correlation")
  
  # Remove self-correlations (diagonal) if requested
  if (!include_diagonal) {
    melted <- melted %>%
      filter(var1 != var2)
  }
  
  # Keep only upper triangle to avoid duplicates if requested
  if (upper_only && !include_diagonal) {
    # Create factor levels to maintain order
    var_levels <- var_names
    melted <- melted %>%
      mutate(var1 = factor(var1, levels = var_levels),
             var2 = factor(var2, levels = var_levels)) %>%
      filter(as.numeric(var1) < as.numeric(var2)) %>%
      mutate(var1 = as.character(var1),
             var2 = as.character(var2))
  }
  
  # Apply filtering thresholds
  if (!is.null(lower_threshold)) {
    melted <- melted %>%
      filter(correlation >= lower_threshold)
  }
  
  if (!is.null(upper_threshold)) {
    melted <- melted %>%
      filter(correlation <= upper_threshold)
  }
  
  if (!is.null(abs_threshold)) {
    melted <- melted %>%
      filter(abs(correlation) >= abs_threshold)
  }
  
  # Sort by absolute correlation (strongest first)
  melted <- melted %>%
    arrange(desc(abs(correlation)))
  
  return(melted)
}

distance_df_melt <- melt_correlation_matrix(
  distance_matrix,
  include_diagonal = FALSE,
  upper_only = TRUE
)
head(distance_df_melt)
head(mam.Jacc.melt)
str(mam.Jacc.melt)
colnames(distance_df_melt) <- c("TargetFID", "FID", "hvcentroiddist")
head(distance_df_melt)
distance_df_melt$FID <- as.integer(as.character(distance_df_melt$FID))
distance_df_melt$TargetFID <- as.integer(as.character(distance_df_melt$TargetFID))
head(distance_df_melt)

## test
which(mam.Jacc.melt$FID==59857 & mam.Jacc.melt$TargetFID==57662)

## merge with mam.Jacc.melt
mam.Jacc.melt.hv <- merge(mam.Jacc.melt, distance_df_melt, by=c("FID","TargetFID"), all.x=T)
head(mam.Jacc.melt.hv)

## remove rows with NA hvcentroiddist
mam.Jacc.melt.hv <- mam.Jacc.melt.hv[!is.na(mam.Jacc.melt.hv$hvcentroiddist), ]
dim(mam.Jacc.melt.hv)
head(mam.Jacc.melt.hv)

## plot hvcentroid distance against distance with ggplot2
mam.hvcentdist.dist.plot <- ggplot(mam.Jacc.melt.hv, aes(x=distkm, y=logit(hvcentroiddist))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit distance between trait centroids") +
  theme_minimal()
mam.hvcentdist.dist.plot

mam.hvcentdist.dist.fit <- lm(logit(hvcentroiddist) ~ distkm, data=mam.Jacc.melt.hv)
summary(mam.hvcentdist.dist.fit)

## recalculate logit Jaccard's correcting for 0s and 1s
mam.Jacc.melt.hv$ljacc <- ifelse(mam.Jacc.melt.hv$jacc ==0, logit(0.01), mam.Jacc.melt.hv$ljacc)
mam.Jacc.melt.hv$ljacc <- ifelse(mam.Jacc.melt.hv$jacc ==1, logit(0.99), mam.Jacc.melt.hv$ljacc)
head(mam.Jacc.melt.hv)

## plot hvcentroid distance against Jaccard SR with ggplot2
mam.hvcentdist.jacc.plot <- ggplot(mam.Jacc.melt.hv, aes(x=ljacc, y=logit(hvcentroiddist))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("logit Jaccard's index of species dissimilarity") +
  ylab("logit distance between trait centroids") +
  theme_minimal()
mam.hvcentdist.jacc.plot

mam.hvcentdist.jacc.fit <- lm(logit(hvcentroiddist) ~ jacc, data=mam.Jacc.melt.hv)
summary(mam.hvcentdist.jacc.fit)


## overlap
names(hvs)
overlap_stats_list <- combn(names(hvs), 2, simplify = FALSE, FUN = function(pairNames) {
  hv1 <- hvs[[pairNames[1]]]
  hv2 <- hvs[[pairNames[2]]]
  
  # create hypervolume set 
  hv_set <- hypervolume_set(hv1, hv2, check.memory = FALSE)
  
  # calculate overlap statistics for set
  set_overlap_stats <- hypervolume_overlap_statistics(hv_set)
  
  # name each item in list based on names of hypervolumes being compared
  list_name <- paste(pairNames[1], pairNames[2], sep = "_vs_")
  
  # return named list for this pair's overlap statistics
  setNames(list(set_overlap_stats), list_name)
})

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(overlap_stats_list,"mam_overlap_stats_list.RDS")

# turn into a data frame
unList <- function(x){
  x <- c(names(x),unlist(x))
  return(x)
}
overL <- lapply(overlap_stats_list, unList)
overL <- data.frame(do.call("rbind",overL))
names(overL) <- c("comparison","jaccard","sorensen","frac_unique_1","frac_unique_2")

# split comparison column
split_comparison <- strsplit(overL$comparison, "_vs_")
overL$Place1 <- sapply(split_comparison, `[`, 1)  # extract first part of each split
overL$Place2 <- sapply(split_comparison, `[`, 2)  # extract second part of each split
overL$comparison <- NULL
jac <- overL[,names(overL) %in% c("jaccard","Place1","Place2")]
jac$jaccard <- as.numeric(jac$jaccard)
jac2 <- jac[,c("jaccard","Place2","Place1")]
names(jac2) <- c("jaccard","Place1","Place2")
jac <- rbind(jac,jac2)

jaccard_matrix <- xtabs(jaccard ~ Place2 + Place1, data = jac)
jaccard_matrix <- matrix(data = as.vector(jaccard_matrix), 
                         nrow = nrow(jaccard_matrix), 
                         byrow = FALSE, 
                         dimnames = dimnames(jaccard_matrix))

jac_df <- as.data.frame(jaccard_matrix)
jac_long <- melt(jaccard_matrix, id.vars = "RowName", variable.name = "ColumnName", value.name = "jaccard")

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(jac_long, "mam_jac_long.rds")

distance_cut <- distance_long
names(distance_cut)[names(distance_cut)==c("Row","Column","Distance")] <- c("Place1","Place2","Distance")
place1_numeric <- suppressWarnings(as.numeric(as.character(distance_cut$Place1)))
place2_numeric <- suppressWarnings(as.numeric(as.character(distance_cut$Place2)))
numeric_ids <- is.finite(place1_numeric) & is.finite(place2_numeric)
keep_distance_pairs <- !is.na(distance_cut$Distance) &
  ifelse(
    numeric_ids,
    place1_numeric < place2_numeric,
    as.character(distance_cut$Place1) < as.character(distance_cut$Place2)
  )
distance_cut <- distance_cut[keep_distance_pairs, , drop = FALSE]
names(distance_cut)[names(distance_cut)==c("Place1","Place2","Distance")] <- c("Row","Column","Distance")

# add volumes of different communities to the overlap data
jdf <- merge(overL, vols, by.x = "Place1", by.y = "FID", all.x=T)
names(jdf)[names(jdf)=="vol"] <- "vol_Place1"

jdf <- merge(jdf, vols, by.x = "Place2", by.y = "FID", all.x=T)
names(jdf)[names(jdf)=="vol"] <- "vol_Place2"
head(jdf)

# comparisons in all directions
jdf2 <- jdf[,names(jdf) %in% c("Place2","Place1", "jaccard", "sorensen", "frac_unique_1", "frac_unique_2", "vol_Place1", "vol_Place2")]
names(jdf2) <- c("Place1","Place2", "jaccard", "sorensen", "frac_unique_1", "frac_unique_2", "vol_Place1", "vol_Place2")
jdf <- rbind(jdf,jdf2)
head(jdf)

# convert columns that need to be numeric
jdf <- jdf %>% mutate(across(-c(Place1, Place2), as.numeric))
jdf$a <- jdf$vol_Place1 - jdf$frac_unique_1 * jdf$vol_Place1
jdf$b <- jdf$frac_unique_1 * jdf$vol_Place1
jdf$c <- jdf$frac_unique_2 * jdf$vol_Place2
jdf$jac <- (jdf$b + jdf$c)/(jdf$a + jdf$b + jdf$c)
head(jdf)

# check it
plot((jdf$vol_Place1-jdf$frac_unique_1*jdf$vol_Place1),(jdf$vol_Place2-jdf$frac_unique_2*jdf$vol_Place2))

# calculate BJtu
jdf$BJtu <- (2*pmin(jdf$b, jdf$c))/(jdf$a+2*pmin(jdf$b, jdf$c))

# calculate Bjne
jdf$BJne <- (abs(jdf$b - jdf$c)/(jdf$a + jdf$b +jdf$c)) * (jdf$a/(jdf$a+2*pmin(jdf$b, jdf$c)))

# Check it
plot(jdf$BJtu+jdf$BJne,jdf$jaccard) 

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(jdf, "mam_jdf_meanBW.rds")

# turnover
turn <- jdf[,names(jdf)%in%c("Place1","Place2","BJtu")] 
head(turn)
dim(turn)
str(turn)

# rename Place1 and Place2, and make integer
turn$Place1 <- as.integer(as.character(turn$Place1))
turn$Place2 <- as.integer(as.character(turn$Place2))
head(turn)
colnames(turn) <- c("TargetFID", "FID", "BJtu")
head(turn)

# merge with mam.Jacc.melt to get distances
str(mam.Jacc.melt)
turn.dist <- merge(turn, mam.Jacc.melt,
              by=c("TargetFID","FID"), all.x=T)
dim(turn.dist)
head(turn.dist)

## plot trait turnover distance against distance with ggplot2
mam.turn.dist.plot <- ggplot(turn.dist, aes(x=distkm, y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
mam.turn.dist.plot

## plot trait turnover against  Jaccard SR with ggplot2
mam.turn.jacc.plot <- ggplot(turn.dist, aes(x=ljacc, y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  #scale_x_log10() +
  xlab("logit Jaccard's index of species dissimilarity") +
  ylab("trait Jaccard turnover") +
  theme_minimal()
mam.turn.jacc.plot

# fix logit Jaccard's
turn.dist$ljacc <- ifelse(turn.dist$jacc ==0, logit(0.01), turn.dist$ljacc)
turn.dist$ljacc <- ifelse(turn.dist$jacc ==1, logit(0.99), turn.dist$ljacc)
head(turn.dist)

turn.dist$lBJtu <- ifelse(turn.dist$BJtu==0, logit(0.01), logit(turn.dist$BJtu))
turn.dist$lBJtu <- ifelse(turn.dist$BJtu==1, logit(0.99), turn.dist$lBJtu)

turn.dist$lBJtu.sc <- scale(turn.dist$lBJtu, center=T, scale=T)
turn.dist$ljacc.sc <- scale(turn.dist$ljacc, center=T, scale=T)
head(turn.dist)

## model fits 
turn.fit.dat <- na.omit(data.frame(lBJtu.sc = turn.dist$lBJtu.sc,
                           ljacc.sc = turn.dist$ljacc.sc, ljacc.sc2 = turn.dist$ljacc.sc^2))
turn.fit1.sc <- lm(lBJtu.sc ~ ljacc.sc, data=turn.fit.dat)
summary(turn.fit1.sc)
turn.fit2.sc <- lm(lBJtu.sc ~ ljacc.sc + ljacc.sc2, data=turn.fit.dat)
summary(turn.fit2.sc)

turn.AICc <- AICc(turn.fit1.sc, turn.fit2.sc)
turn.dAICc <- delta.AIC(turn.AICc)
turn.wAICc <- weight.AIC(turn.dAICc)
turn.ER <- turn.wAICc[2]/turn.wAICc[1]
turn.ER

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(turn.dist, "mam_turnover_dist.csv", row.names=F)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam_turnover_dist <- read.csv("mam_turnover_dist.csv")


# nestedness
nest <- jdf[,names(jdf)%in%c("Place1","Place2","BJne")]
head(nest)
dim(nest)
str(nest)

# rename Place1 and Place2, and make integer
nest$Place1 <- as.integer(as.character(nest$Place1))
nest$Place2 <- as.integer(as.character(nest$Place2))
head(nest)
colnames(nest) <- c("TargetFID", "FID", "BJne")
head(nest)

# merge with mam.Jacc.melt to get distances
str(mam.Jacc.melt)
nest.dist <- merge(nest, mam.Jacc.melt,
                   by=c("TargetFID","FID"), all.x=T)
dim(nest.dist)
head(nest.dist)

## plot trait nestedness against distance with ggplot2
mam.nest.dist.plot <- ggplot(nest.dist, aes(x=distkm, y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
mam.nest.dist.plot

mam.nest.jacc.plot <- ggplot(nest.dist, aes(x=ljacc, y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("logit Jaccard's index of species dissimilarity") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
mam.nest.jacc.plot

# fix logit Jaccard's
nest.dist$ljacc <- ifelse(nest.dist$jacc ==0, logit(0.01), nest.dist$ljacc)
nest.dist$ljacc <- ifelse(nest.dist$jacc ==1, logit(0.99), nest.dist$ljacc)
head(nest.dist)

nest.dist$lBJne <- ifelse(nest.dist$BJne==0, logit(0.01), logit(nest.dist$BJne))
nest.dist$lBJne <- ifelse(nest.dist$BJne==1, logit(0.99), nest.dist$lBJne)

nest.dist$lBJne.sc <- scale(nest.dist$lBJne, center=T, scale=T)
nest.dist$ljacc.sc <- scale(nest.dist$ljacc, center=T, scale=T)
head(nest.dist)

## model fits 
nest.fit.dat <- na.omit(data.frame(lBJne.sc = nest.dist$lBJne.sc,
                                   ljacc.sc = nest.dist$ljacc.sc, ljacc.sc2 = nest.dist$ljacc.sc^2))
nest.fit1.sc <- lm(lBJne.sc ~ ljacc.sc, data=nest.fit.dat)
summary(nest.fit1.sc)
nest.fit2.sc <- lm(lBJne.sc ~ ljacc.sc + ljacc.sc2, data=nest.fit.dat)
summary(nest.fit2.sc)

nest.AICc <- AICc(nest.fit1.sc, nest.fit2.sc)
nest.dAICc <- delta.AIC(nest.AICc)
nest.wAICc <- weight.AIC(nest.dAICc)
nest.ER <- nest.wAICc[2]/nest.wAICc[1]
nest.ER

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(nest.dist, "mam_nestedness_dist.csv", row.names=F)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam_nestedness_dist <- read.csv("mam_nestedness_dist.csv")

## combine
head(mam_turnover_dist)
head(mam_nestedness_dist)

mam_tturnnest_dist <- merge(mam_turnover_dist, mam_nestedness_dist,
                             by=c("FID","TargetFID"), all=T)
dim(mam_tturnnest_dist)
head(mam_tturnnest_dist)

mam_tJacc_dist <- na.omit(data.frame(FID=mam_tturnnest_dist$FID, TargetFID=mam_tturnnest_dist$TargetFID,
                             SRjacc=mam_tturnnest_dist$jacc.x,
                             tjacc=mam_tturnnest_dist$BJtu+mam_tturnnest_dist$BJne,
                             tBJtu=mam_tturnnest_dist$BJtu, tBJne=mam_tturnnest_dist$BJne,
                             distkm=mam_tturnnest_dist$distkm.x))
dim(mam_tJacc_dist)
head(mam_tJacc_dist)

## remove tjacc = 0 or 1
mam_tJacc_dist2 <- mam_tJacc_dist[mam_tJacc_dist$tjacc>0 & mam_tJacc_dist$tjacc<1, ]
dim(mam_tJacc_dist2)
head(mam_tJacc_dist2)

## plot trait Jaccard by dist in ggplot2
mam.tjacc.dist.plot <- ggplot(mam_tJacc_dist2, aes(x=distkm, y=logit(tjacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard's index of dissimilarity") +
  theme_minimal()
mam.tjacc.dist.plot

## fit scaled values in linear model
mam_tJacc_dist2$ltjacc <- logit(mam_tJacc_dist2$tjacc)
mam_tJacc_dist2$ltjacc.sc <- scale(logit(mam_tJacc_dist2$tjacc), center=T, scale=T)
mam_tJacc_dist2$distkm.sc <- scale(mam_tJacc_dist2$distkm, center=T, scale=T)

mam.tjacc.dist.fit <- lm(ltjacc.sc ~ distkm.sc, data=mam_tJacc_dist2)
summary(mam.tjacc.dist.fit)


## plot trait turnover by dist in ggplot2
mam.tturn.dist.plot <- ggplot(mam_tJacc_dist2, aes(x=distkm, y=logit(tBJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait turnover") +
  theme_minimal()
mam.tturn.dist.plot

## fit scaled values in linear model
mam_tJacc_dist2$ltBJtu.sc <- scale(logit(mam_tJacc_dist2$tBJtu), center=T, scale=T)

mam.tBJtu.dist.fit <- lm(ltBJtu.sc ~ distkm.sc, data=mam_tJacc_dist2)
summary(mam.tBJtu.dist.fit)

## plot trait nestedness by dist in ggplot2
mam.tnest.dist.plot <- ggplot(mam_tJacc_dist2, aes(x=distkm, y=logit(tBJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait nestedness") +
  theme_minimal()
mam.tnest.dist.plot

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(mam_tJacc_dist2, "mam_trait_jaccard_dist.csv", row.names=F)


#############
## birds
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/data/bird traits/")

# read in 3 versions (different taxonomy used in each)
bl <- read_excel ("TraitData/AVONET1_Birdlife.xlsx", sheet = "AVONET1_BirdLife")
eb <- read_excel ("TraitData/AVONET2_eBird.xlsx", sheet = "AVONET2_eBird")
bt <- read_excel ("TraitData/AVONET3_BirdTree.xlsx", sheet = "AVONET3_BirdTree")

# missing data appears to have been imputed
dim(bl)
colnames(bl)
table(bl$Beak.Length_Culmen > 0)
table(bl$Mass > 0)

# colnames differ among datasets - seems to just be taxonomic and distribution information
#View(cbind(names(bl),(names(bl) %in% names(eb))))
#View(cbind(names(bl),(names(bl) %in% names(bt))))
#View(cbind(names(bt),(names(bt) %in% names(bl))))

names(bl)
keep <- c("Species1","Beak.Length_Culmen", "Beak.Length_Nares", "Beak.Width", "Beak.Depth", "Tarsus.Length","Wing.Length",
          "Kipps.Distance","Secondary1", "Hand-Wing.Index", "Tail.Length", "Mass","Mass.Source", "Mass.Refs.Other",
          "Inference", "Traits.inferred", "Reference.species",  "Habitat", "Habitat.Density", "Migration", "Trophic.Level",
          "Trophic.Niche", "Primary.Lifestyle", "Min.Latitude", "Max.Latitude", "Centroid.Latitude", "Centroid.Longitude",
          "Range.Size")

rm_keep <- c("Beak.Length_Culmen", "Secondary1","Kipps.Distance", "Mass.Source", "Mass.Refs.Other","Inference", 
             "Traits.inferred", "Reference.species", "Habitat", "Trophic.Niche", "Min.Latitude", "Max.Latitude",
             "Centroid.Latitude",  "Centroid.Longitude", "Range.Size") 
# removed "Habitat" and"Trophic.Niche" because there are similar variables with broader categories
# (less problematic when calculating Gower distances)
# removed distribution data to keep the island analyses independent of species distribution

# make the selection adjustment
keep <- keep[!keep%in%rm_keep]

bl_traits <- bl[,names(bl) %in% keep]
colnames(bl_traits)

# remove the kiwis - the wing lengths and tail lengths are off
bl_traits <- bl_traits[bl_traits$Wing.Length>0.1,]

# check for correlations with mass
# select only numeric columns
numeric_data <- bl_traits[sapply(bl_traits, is.numeric)]

# remove Mass and non-numeric column from set of predictors
other_vars <- setdiff(names(numeric_data), "Mass")

# remove rows with NA or non-positive values (log requires positive numbers)
filtered_data <- numeric_data[complete.cases(numeric_data[, c("Mass", other_vars)]), ]
filtered_data <- filtered_data[apply(filtered_data[, c("Mass", other_vars)], 1, function(x) all(x > 0)), ]

# log-transform data
log_data <- log10(filtered_data)

# compute correlations between log(Mass) and log(other variables)
sapply(other_vars, function(col) cor(log_data[[col]], log_data$Mass))

# Set up plotting area: adjust number of rows/columns based on number of traits
par(mfrow = c(3, 3))  # e.g., 3 rows and 3 columns = 9 plots

# loop through each trait
for (trait in other_vars) {
  plot(log_data[[trait]], log_data$Mass,
       xlab = paste("log(", trait, ")", sep = ""),
       ylab = "log(Mass)",
       #main = paste("log(Mass) vs.", trait),
       pch = 16, col = "darkgreen")
}

par(mfrow=c(1, 1))  # reset to single plot)

# Some are correlated with mass. 
# Consider using residuals against mass for beak length, beak width, 
# beak depth, tarsus length, wing length, and tail length
logresids <- function (x,y) { LogResid <- resid(lm(log(x)~log(y))) }
bl_traits$BeakLengthResids <- logresids(bl_traits$Mass,bl_traits$Beak.Length_Nares)
bl_traits$Beak.Length_Nares <- NULL
bl_traits$BeakWidthResids <- logresids(bl_traits$Mass,bl_traits$Beak.Width)
bl_traits$Beak.Width <- NULL
bl_traits$BeakDepthResids <- logresids(bl_traits$Mass,bl_traits$Beak.Depth)
bl_traits$Beak.Depth <- NULL
bl_traits$TarsusLengthResids <- logresids(bl_traits$Mass,bl_traits$Tarsus.Length)
bl_traits$Tarsus.Length <- NULL
bl_traits$WingLengthResids <- logresids(bl_traits$Mass,bl_traits$Wing.Length)
bl_traits$Wing.Length <- NULL
bl_traits$TailLengthResids <- logresids(bl_traits$Mass,bl_traits$Tail.Length)
bl_traits$Tail.Length <- NULL

# examine data
colnames(bl_traits)
str(bl_traits)
bl_traits$Species1

# any NAs?
na_counts <- sapply(bl_traits, function(x) sum(is.na(x)))
na_counts

# merge with island ALA dataset
head(ausisles.avala.df)

# unique species only
ausisles.avala.df.unique <- unique(ausisles.avala.df[,c("FID", "scientific")])
head(ausisles.avala.df.unique)
colnames(ausisles.avala.df.unique)[2] <- 'Species1' # rename to match AVONET

# any NAs?
na_counts2 <- sapply(ausisles.avala.df.unique, function(x) sum(is.na(x)))
na_counts2

ausisles.avala.traits <- merge(ausisles.avala.df.unique, bl_traits, by="Species1", all.x=F)
head(ausisles.avala.traits)
dim(ausisles.avala.traits)
table(ausisles.avala.traits$FID)

# any NAs?
na_counts3 <- sapply(ausisles.avala.traits, function(x) sum(is.na(x)))
na_counts3

# which don't have any matches?
colnames(bl_traits)
unique(ausisles.avala.traits$Species1[is.na(ausisles.avala.traits$Mass)]) # all good now

# make a list of unique species and traits
avsp_traits <- ausisles.avala.traits
head(avsp_traits)
avsp_traits <- avsp_traits[,!names(avsp_traits) %in% c("FID")]
avsp_traits <- unique(avsp_traits)

# any NAs?
na_counts4 <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts4

# check distributions of the traits being used - transform if skewed
hist(avsp_traits$Mass) # needs to be log transformed (skewed) and renamed logBodyMass (or something like that)
avsp_traits$Log_Body_mass <- log(avsp_traits$Mass)
hist(avsp_traits$Log_Body_mass)
avsp_traits$Mass <- NULL

table(avsp_traits$Migration)
# str(avsp_traits$Migration)
# avsp_traits$Migration <- as.integer(avsp_traits$Migration) # change to integer
# str(avsp_traits$Migration)
# hist(avsp_traits$Migration)
avsp_traits$Migration <- as.factor(avsp_traits$Migration)
avsp_traits$Habitat.Density <- as.factor(avsp_traits$Habitat.Density)
avsp_traits$Primary.Lifestyle <- as.factor(avsp_traits$Primary.Lifestyle)

table(avsp_traits$Trophic.Level)

# check trophic level from mammals for recoding birds
mamtraits$scientific
mamtraits[which(mamtraits$scientific == "Sarcophilus harrisii"),"trophic_level"] # carnivore trophic level = 3
mamtraits[which(mamtraits$scientific == "Wallabia bicolor"),"trophic_level"] # herbivore trophic level = 1

avsp_traits$trophic_level <- as.factor(ifelse(avsp_traits$Trophic.Level == "Carnivore", 3,
                                              ifelse(avsp_traits$Trophic.Level == "Herbivore", 1,
                                                     ifelse(avsp_traits$Trophic.Level == "Omnivore", 2, NA))))
table(avsp_traits$trophic_level)
avsp_traits$Trophic.Level <- NULL

table(avsp_traits$Habitat.Density)

table(avsp_traits$Primary.Lifestyle)

# any NAs?
na_counts4 <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts4

dim(avsp_traits)
avsp_traits$Species1

# check for NAs
na_counts <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts

# check structure
str(avsp_traits)

## make list of bird communities by island (FID)
ausisles.avala.traits.list <- split(ausisles.avala.traits, ausisles.avala.traits$FID)
#View(ausisles.avala.traits.list[[which.max(sapply(ausisles.avala.traits.list, nrow))]]) # view the island with the most records

# make a presence absence matrix with row = FID and colname = species
combined_unique <- unique(ausisles.avala.traits[, c("FID", "Species1")])
island_pres <- table(combined_unique$FID, combined_unique$Species1)

# convert table to a data frame with species as columns
island_pres_df <- as.data.frame.matrix(island_pres)

# any NAs?
na_counts5 <- sapply(island_pres_df, function(x) sum(is.na(x)))
na_counts5

# add FID as its own column (from row names)
island_pres_df$FID <- rownames(island_pres_df)

# move FID to the first column
island_pres_df <- island_pres_df[, c("FID", setdiff(names(island_pres_df), "FID"))]

# reset row names
rownames(island_pres_df) <- NULL
head(island_pres_df)

# trait type data frame
avtt <- data.frame(trait_name = names(avsp_traits), trait_type=NA)

# fix the trait_type column
avtt$trait_name
avtt$trait_type[avtt$trait_name %in% c("Primary.Lifestyle")] <- "N"
avtt$trait_type[avtt$trait_name %in% c("Habitat.Density","Migration","trophic_level")] <- "O"
avtt$trait_type[avtt$trait_name %in% c("Hand-Wing.Index","BeakLengthResids","BeakWidthResids","BeakDepthResids","TarsusLengthResids", 
                                       "WingLengthResids", "TailLengthResids", "Log_Body_mass")] <- "Q"
avtt$trait_type

# add the fuzzy column
# tt$fuzzy_name[tt$trait_name %in% c("Plant..0.1.","Terrestrial.vertebrate..0.1.","Fish..0.1.",
#                                    "Invertebrate..0.1.","Carrion..0.1.")] <- "diet"
# tt$fuzzy_name[tt$trait_name %in% c("DigitsWebbed","DigitsClaws","DigitsFlippers","DigitsHooves")] <- "digits"
# tt$fuzzy_name[tt$trait_name %in% c("LocoAquatic","LocoArboreal","LocoFossorial","LocoGliding",
#                                    "LocoCursorial","LocoSaltation","LocoTerrestrial")] <- "locomotion"
# tt$fuzzy_name[tt$trait_name %in% c("day_active","night_active","crepuscular_active")] <- "activity_time"
# tt$fuzzy_name[tt$trait_name%in%c("niche_aerial","niche_arboreal","niche_ground","niche_marine",
#                                  "niche_scansorial")] <- "niche"
#tt$fuzzy_name <- ifelse(is.na(tt$fuzzy_name), tt$trait_name, tt$fuzzy_name)

# remove non-trait rows  
avtt <- avtt[!avtt$trait_name %in% c("Species1","FID"),]

# species as row name in avsp_traits
row.names(avsp_traits) <- avsp_traits$Species1
avsp_traits$Species1 <- NULL
head(avsp_traits)

# format data in avsp_traits. mFD required particular formatting
# loop over each trait defined in tt
for (i in seq_len(nrow(avtt))) {
  trait <- avtt$trait_name[i]
  type <- avtt$trait_type[i]
  
  if (trait %in% colnames(avsp_traits)) {
    if (type == "N") {
      avsp_traits[[trait]] <- as.factor(avsp_traits[[trait]])
    } else if (type == "Q" || type == "F") {
      avsp_traits[[trait]] <- as.numeric(avsp_traits[[trait]])
    } else if (type == "O") {
      avsp_traits[[trait]] <- as.ordered(avsp_traits[[trait]])
    } else {
      warning(paste("unknown trait type for", trait))
    }
  } else {
    warning(paste("trait", trait, "not found in avsp_traits"))
  }
}

# any NAs?
na_counts6 <- sapply(avsp_traits, function(x) sum(is.na(x)))
na_counts6

# species traits summary:
traits_summ <- mFD::sp.tr.summary(
  tr_cat     = avtt,   
  sp_tr      = avsp_traits, 
  stop_if_NA = TRUE)

traits_summ$"tr_types" 
traits_summ$"mod_list"

# summary of assemblages * species dataframe:
island_pres_mat <- island_pres_df
row.names(island_pres_mat) <- island_pres_mat$FID
island_pres_mat$FID <- NULL
island_pres_mat[] <- lapply(island_pres_mat, as.numeric)
island_pres_mat <- as.matrix(island_pres_mat)

isl_summ <- mFD::asb.sp.summary(asb_sp_w = island_pres_mat)
isl_summ$"asb_sp_richn" # sp richness by island (non-zero only)

# remove variables with no variation
#avsp_traits$DigitsFlippers <- NULL
#avsp_traits$DigitsHooves <- NULL  # can change this if invasives are added
#avsp_traits$LocoGliding <- NULL
#avsp_traits$LocoSaltation <- NULL
#avsp_traits$niche_marine <- NULL
#avsp_traits$niche_scansorial <- NULL

# cut trait type df back to traits in sp_traits
avtt <- avtt[avtt$trait_name %in% names(avsp_traits),]

# reorder rows to match cols in sp_traits
avtt <- avtt[match(names(avsp_traits), avtt$trait_name), ]

sp_dist <- mFD::funct.dist(  # might want to change w.type
  sp_tr         = avsp_traits,
  tr_cat        = avtt,
  metric        = "gower",
  scale_euclid  = "scale_center",
  ordinal_var   = "classic",
  weight_type   = "equal",
  stop_if_NA    = TRUE)

avtt$trait_name
avsp_traits

## reformat trait matrix to a data.frame where islands are repeated in rows, and species composition listed in rows
island_pres_df_t <- island_pres_mat %>%
  as.data.frame() %>%
  rownames_to_column("FID") %>%
  pivot_longer(cols = -FID, 
               names_to = "species", 
               values_to = "presence")
head(island_pres_df_t)

# filter to only present species
island_pres_df_t1 <- island_pres_df_t[island_pres_df_t$presence == 1, ]
head(island_pres_df_t1)

# transform into wide format
presence_matrix <- island_pres_df[,-1]
row.names(presence_matrix) <- island_pres_df$FID
head(presence_matrix)

## remove islands (FID) with < 4 species
presence_matge4 <- presence_matrix[rowSums(presence_matrix) >= 4, ]

trait_det <- avtt
avtt$trait_weight <- 1
trait_det
str(avsp_traits)
traits <- avsp_traits
#traits <- lapply(avsp_traits, function(x) if(class(x) == "character") as.factor(x) else x)
traits <- as.data.frame(traits)
rownames(traits) <- rownames(avsp_traits)
head(traits)

# check content of the data frames
sp.tr.summary(sp_tr = traits, tr_cat = trait_det)

## get distances using gawdis
GD_all <- gawdis(traits, w.type='optimized') # no issue with negative weights, but still have unbalanced distributions for some traits
attr(GD_all,"correls") # contributions are equal
attr(GD_all,"weights")

# compute mPCoA and assess quality
# compute multidimensional functional spaces (PCoA) 
qual <- quality.fspaces(sp_dist = GD_all, fdendro = "average", maxdim_pcoa = 11,
                        deviation_weighting = c("absolute", "squared"), fdist_scaling = c(TRUE, FALSE)) 

# position of species
sp_coords <- qual$details_fspaces$sp_pc_coord

# pull rows out for each assemblage using presence_matrix & sp_coords or spco
# initialise empty list to store data frames for each FID
FID_data_frames1 <- list()

# loop through each FID in presence matrix
for (FID in rownames(presence_matge4)) {
  
  # identify species present at this FID
  species_present <- colnames(presence_matge4)[presence_matge4[FID, ] == 1]
  
  # extract rows for these species from spco1
  FID_df <- sp_coords[species_present, ]
  
  # add new data frame to list, named by FID
  FID_data_frames1[[FID]] <- FID_df
}

# use first 3 PCoAs to build hypervolumes, get average bandwidths for each axis
# and then set as fixed bandwidths (so same are used for each assemblage)
# PCoA axes roughly Normally distributed, so use Guassian method
nPCoA <- 3
start_time <- Sys.time()
hvsprep <- lapply(FID_data_frames1, function(x){x <- x[,1:nPCoA]})
hvs1 <- lapply(hvsprep, hypervolume_gaussian)
end_time <- Sys.time()
end_time - start_time

# compare hypervolumes
# initialise an empty data frame
rdf <- data.frame(FID=character(), vol=numeric(), stringsAsFactors=FALSE)

# loop through each hypervolume in hvs
for(i in 1:length(hvs1)) {
  
  # append new row to rdf
  rdf <- rbind(rdf, data.frame(FID=names(hvs1)[i], vol=hvs1[[i]]@Volume, stringsAsFactors=FALSE))
  
} # dissimilar because different bandwidths used
head(rdf)

# loop through each hypervolume in hvs
bandw <- data.frame(FID=character(), bw1=numeric(), bw2=numeric(), bw3=numeric(), stringsAsFactors=FALSE)

for(i in 1:length(hvs1)) {
  
  # append a new row to rdf
  bandw <- rbind(bandw, data.frame(FID=names(hvs1)[i], bw1=hvs1[[i]]@Parameters$kde.bandwidth[1],
                                   bw2=hvs1[[i]]@Parameters$kde.bandwidth[2], bw3=hvs1[[i]]@Parameters$kde.bandwidth[3],
                                   stringsAsFactors=FALSE))
}
head(bandw)
mns <- colSums(bandw[,2:4])/dim(bandw)[1]

# recalculate hvs with specified bandwidths
bandwidths_fixed <- estimate_bandwidth(hvsprep[[1]], method="fixed", value=mns)
hvs <- hypervolume_gaussian(hvsprep[[1]], kde.bandwidth=bandwidths_fixed)

start_time <- Sys.time()
hvsprep <- lapply(FID_data_frames1, function(x){x <- x[, 1:nPCoA]})
bandwidths_fixed <- lapply(hvsprep, function(x) {x <- estimate_bandwidth(x, method="fixed", value=mns)})

hvs <- list()
for(i in 1:length(hvsprep)){
  hvs[[i]] <- hypervolume_gaussian(hvsprep[[i]], kde.bandwidth=bandwidths_fixed[[i]])
}
names(hvs) <- names(hvsprep)
end_time <- Sys.time()
end_time - start_time

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(hvs, "avhvs.rds")
saveRDS(hvsprep, "avhvsprep.rds")

hvs <- readRDS("avhvs.rds")
hvsprep <- readRDS("avhvsprep.rds")


# loop through each hypervolume in hvs
vols <- data.frame(FID=character(), vol=numeric(), stringsAsFactors=FALSE)

for(i in 1:length(hvs)) {
  # append a new row to rdf
  vols <- rbind(vols, data.frame(FID=names(hvsprep)[i], vol=hvs[[i]]@Volume, stringsAsFactors=FALSE))
}

# distances between all centroids
hv_centroid_distances <- combn(names(hvs), 2, function(pairNames) {
  hv1 <- hvs[[pairNames[1]]]
  hv2 <- hvs[[pairNames[2]]]
  distance <- hypervolume::hypervolume_distance(hv1, hv2, type="centroid")
  list(pair = pairNames, distance = distance)
}, simplify = FALSE)

# turn into a data frame
# initialize an empty matrix
n <- length(hvs) # Number of hypervolumes
distance_matrix <- matrix(NA, nrow = n, ncol = n)
rownames(distance_matrix) <- names(hvs)
colnames(distance_matrix) <- names(hvs)

# fill matrix with distances
for(item in hv_centroid_distances) {
  pair <- item$pair
  distance <- item$distance
  distance_matrix[pair[1], pair[2]] <- distance
  distance_matrix[pair[2], pair[1]] <- distance # assuming distance is symmetric
}
head(distance_matrix)
dim(distance_matrix)

# convert to data frame
distance_df <- as.data.frame(distance_matrix)
dim(distance_df)

distance_df_melt <- melt_correlation_matrix(distance_df, include_diagonal=FALSE, upper_only=TRUE)
head(distance_df_melt)

distance_df$RowName <- rownames(distance_df)

# use melt and specify RowName as the id variable
distance_long <- melt(distance_df, id.vars = "RowName", variable.name = "ColumnName", value.name = "Distance")

# rename columns for clarity
colnames(distance_long) <- c("Row", "Column", "Distance")
distance_long$Column <- as.character(distance_long$Column)

## melt to create a long format data frame
head(distance_matrix)
str(distance_matrix)


setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.Jacc.melt <- read.csv("AUSavJaccDist.csv", header=T, stringsAsFactors=F)

head(av.Jacc.melt)
str(av.Jacc.melt)
colnames(distance_df_melt) <- c("TargetFID", "FID", "hvcentroiddist")
head(distance_df_melt)
distance_df_melt$FID <- as.integer(as.character(distance_df_melt$FID))
distance_df_melt$TargetFID <- as.integer(as.character(distance_df_melt$TargetFID))
head(distance_df_melt)

## test
which(av.Jacc.melt$FID==271282 & av.Jacc.melt$TargetFID==58963)

## merge with mam.Jacc.melt
av.Jacc.melt.hv <- merge(av.Jacc.melt, distance_df_melt, by=c("FID","TargetFID"), all.x=T)
head(av.Jacc.melt.hv)

## remove rows with NA hvcentroiddist
av.Jacc.melt.hv <- av.Jacc.melt.hv[!is.na(av.Jacc.melt.hv$hvcentroiddist), ]
dim(av.Jacc.melt.hv)
head(av.Jacc.melt.hv)

## plot hvcentroid distance against distance with ggplot2
av.hvcentdist.dist.plot <- ggplot(av.Jacc.melt.hv, aes(x=distkm, y=logit(hvcentroiddist))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit distance between trait centroids") +
  theme_minimal()
av.hvcentdist.dist.plot

av.hvcentdist.dist.fit <- lm(logit(hvcentroiddist) ~ distkm, data=av.Jacc.melt.hv)
summary(av.hvcentdist.dist.fit)

## recalculate logit Jaccard's correcting for 0s and 1s
av.Jacc.melt.hv$ljacc <- ifelse(av.Jacc.melt.hv$jacc ==0, logit(0.01), av.Jacc.melt.hv$ljacc)
av.Jacc.melt.hv$ljacc <- ifelse(av.Jacc.melt.hv$jacc ==1, logit(0.99), av.Jacc.melt.hv$ljacc)
head(av.Jacc.melt.hv)

## plot hvcentroid distance against Jaccard SR with ggplot2
av.hvcentdist.jacc.plot <- ggplot(av.Jacc.melt.hv, aes(x=ljacc, y=logit(hvcentroiddist))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("logit Jaccard's index of species dissimilarity") +
  ylab("logit distance between trait centroids") +
  theme_minimal()
av.hvcentdist.jacc.plot

av.hvcentdist.jacc.fit <- lm(logit(hvcentroiddist) ~ jacc, data=av.Jacc.melt.hv)
summary(av.hvcentdist.jacc.fit)


## overlap
names(hvs)
overlap_stats_list <- combn(names(hvs), 2, simplify = FALSE, FUN = function(pairNames) {
  hv1 <- hvs[[pairNames[1]]]
  hv2 <- hvs[[pairNames[2]]]
  
  # create hypervolume set 
  hv_set <- hypervolume_set(hv1, hv2, check.memory = FALSE)
  
  # calculate overlap statistics for set
  set_overlap_stats <- hypervolume_overlap_statistics(hv_set)
  
  # name each item in list based on names of hypervolumes being compared
  list_name <- paste(pairNames[1], pairNames[2], sep = "_vs_")
  
  # return named list for this pair's overlap statistics
  setNames(list(set_overlap_stats), list_name)
})

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(overlap_stats_list,"av_overlap_stats_list.RDS")

overlap_stats_list <- readRDS("av_overlap_stats_list.RDS")

# turn into a data frame
unList <- function(x){
  x <- c(names(x),unlist(x))
  return(x)
}
overL <- lapply(overlap_stats_list, unList)
overL <- data.frame(do.call("rbind",overL))
names(overL) <- c("comparison","jaccard","sorensen","frac_unique_1","frac_unique_2")
head(overL)

# split comparison column
split_comparison <- strsplit(overL$comparison, "_vs_")
overL$Place1 <- sapply(split_comparison, `[`, 1)  # extract first part of each split
overL$Place2 <- sapply(split_comparison, `[`, 2)  # extract second part of each split
overL$comparison <- NULL
jac <- overL[,names(overL) %in% c("jaccard","Place1","Place2")]
jac$jaccard <- as.numeric(jac$jaccard)
jac2 <- jac[,c("jaccard","Place2","Place1")]
names(jac2) <- c("jaccard","Place1","Place2")
jac <- rbind(jac,jac2)
head(jac)

jaccard_matrix <- xtabs(jaccard ~ Place2 + Place1, data = jac)
jaccard_matrix <- matrix(data = as.vector(jaccard_matrix), 
                         nrow = nrow(jaccard_matrix), 
                         byrow = FALSE, 
                         dimnames = dimnames(jaccard_matrix))
head(jaccard_matrix)
jac_df <- as.data.frame(jaccard_matrix)
jac_long <- melt(jaccard_matrix, id.vars = "RowName", variable.name = "ColumnName", value.name = "jaccard")
head(jac_long)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(jac_long, "av_jac_long.rds")

# add the volumes of different communities to the overlap data
jdf <- merge(overL, vols, by.x = "Place1", by.y = "FID", all.x=T)
names(jdf)[names(jdf)=="vol"] <- "vol_Place1"
head(jdf)

jdf <- merge(jdf, vols, by.x = "Place2", by.y = "FID", all.x=T)
names(jdf)[names(jdf)=="vol"] <- "vol_Place2"
head(jdf)

# comparisons in all directions
jdf2 <- jdf[,names(jdf) %in% c("Place2","Place1", "jaccard", "sorensen", "frac_unique_1", "frac_unique_2", "vol_Place1", "vol_Place2")]
names(jdf2) <- c("Place1","Place2", "jaccard", "sorensen", "frac_unique_1", "frac_unique_2", "vol_Place1", "vol_Place2")
jdf <- rbind(jdf,jdf2)
head(jdf)

# convert columns that need to be numeric
jdf <- jdf %>% mutate(across(-c(Place1, Place2), as.numeric))
jdf$a <- jdf$vol_Place1 - jdf$frac_unique_1 * jdf$vol_Place1
jdf$b <- jdf$frac_unique_1 * jdf$vol_Place1
jdf$c <- jdf$frac_unique_2 * jdf$vol_Place2
jdf$jac <- (jdf$b + jdf$c)/(jdf$a + jdf$b + jdf$c)
head(jdf)

# check it
plot((jdf$vol_Place1-jdf$frac_unique_1*jdf$vol_Place1),(jdf$vol_Place2-jdf$frac_unique_2*jdf$vol_Place2))

# calculate BJtu
jdf$BJtu <- (2*pmin(jdf$b, jdf$c))/(jdf$a+2*pmin(jdf$b, jdf$c))

# calculate Bjne
jdf$BJne <- (abs(jdf$b - jdf$c)/(jdf$a + jdf$b +jdf$c)) * (jdf$a/(jdf$a+2*pmin(jdf$b, jdf$c)))

# Check it
plot(jdf$BJtu+jdf$BJne,jdf$jaccard) 

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
saveRDS(jdf, "av_jdf_meanBW.rds")

# turnover
turn <- jdf[,names(jdf)%in%c("Place1","Place2","BJtu")] 
head(turn)
dim(turn)
str(turn)

# rename Place1 and Place2, and make integer
turn$Place1 <- as.integer(as.character(turn$Place1))
turn$Place2 <- as.integer(as.character(turn$Place2))
head(turn)
colnames(turn) <- c("TargetFID", "FID", "BJtu")
head(turn)

# merge with mam.Jacc.melt to get distances
str(mam.Jacc.melt)
turn.dist <- merge(turn, av.Jacc.melt,
                   by=c("TargetFID","FID"), all.x=T)
dim(turn.dist)
head(turn.dist)
turn.dist.noNA <- na.omit(turn.dist)
dim(turn.dist.noNA)

## plot trait turnover distance against distance with ggplot2
av.turn.dist.plot <- ggplot(turn.dist.noNA, aes(x=distkm, y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
av.turn.dist.plot


## plot trait turnover against  Jaccard SR with ggplot2
av.turn.jacc.plot <- ggplot(turn.dist.noNA, aes(x=ljacc, y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  #scale_x_log10() +
  xlab("logit Jaccard's index of species dissimilarity") +
  ylab("trait Jaccard turnover") +
  theme_minimal()
av.turn.jacc.plot

# fix logit Jaccard's
turn.dist.noNA$ljacc <- ifelse(turn.dist.noNA$jacc ==0, logit(0.01), turn.dist.noNA$ljacc)
turn.dist.noNA$ljacc <- ifelse(turn.dist.noNA$jacc ==1, logit(0.99), turn.dist.noNA$ljacc)
head(turn.dist.noNA)

turn.dist.noNA$lBJtu <- ifelse(turn.dist.noNA$BJtu==0, logit(0.01), logit(turn.dist.noNA$BJtu))
turn.dist.noNA$lBJtu <- ifelse(turn.dist.noNA$BJtu==1, logit(0.99), turn.dist.noNA$lBJtu)

turn.dist.noNA$lBJtu.sc <- scale(turn.dist.noNA$lBJtu, center=T, scale=T)
turn.dist.noNA$ljacc.sc <- scale(turn.dist.noNA$ljacc, center=T, scale=T)
head(turn.dist.noNA)

## model fits 
turn.fit.dat <- na.omit(data.frame(lBJtu.sc = turn.dist.noNA$lBJtu.sc,
                                   ljacc.sc = turn.dist.noNA$ljacc.sc, ljacc.sc2 = turn.dist.noNA$ljacc.sc^2))
turn.fit1.sc <- lm(lBJtu.sc ~ ljacc.sc, data=turn.fit.dat)
summary(turn.fit1.sc)
turn.fit2.sc <- lm(lBJtu.sc ~ ljacc.sc + ljacc.sc2, data=turn.fit.dat)
summary(turn.fit2.sc)

turn.AICc <- AICc(turn.fit1.sc, turn.fit2.sc)
turn.dAICc <- delta.AIC(turn.AICc)
turn.wAICc <- weight.AIC(turn.dAICc)
turn.ER <- turn.wAICc[2]/turn.wAICc[1]
turn.ER

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(turn.dist.noNA, "av_turnover_dist.csv", row.names=F)

## export plot-specific files
## trait turnover-distance
head(turn.dist.noNA)
av.traitturn.dist <- data.frame(distkm = turn.dist.noNA$distkm,
                               BJtu = turn.dist.noNA$BJtu, lBJtu = turn.dist.noNA$lBJtu)
head(av.traitturn.dist)
dim(av.traitturn.dist)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(av.traitturn.dist, "avtraitturndist.csv", row.names=F)

## trait turnover-SR turnover
head(turn.dist.noNA)
av.traitturn.SRturn <- data.frame(ljacc = turn.dist.noNA$ljacc,
                                lBJtu = turn.dist.noNA$lBJtu)
av.traitturn.SRturn$ljacc <- ifelse(turn.dist.noNA$jacc == 1, NA, av.traitturn.SRturn$ljacc)
av.traitturn.SRturn$ljacc <- ifelse(turn.dist.noNA$jacc == 0, NA, av.traitturn.SRturn$ljacc)

head(av.traitturn.SRturn)
dim(av.traitturn.SRturn)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(av.traitturn.SRturn, "avtraitturnSRturn.csv", row.names=F)



# nestedness
nest <- jdf[,names(jdf)%in%c("Place1","Place2","BJne")]
head(nest)
dim(nest)
str(nest)

# rename Place1 and Place2, and make integer
nest$Place1 <- as.integer(as.character(nest$Place1))
nest$Place2 <- as.integer(as.character(nest$Place2))
head(nest)
colnames(nest) <- c("TargetFID", "FID", "BJne")
head(nest)

# merge with mam.Jacc.melt to get distances
str(mam.Jacc.melt)
nest.dist <- merge(nest, av.Jacc.melt,
                   by=c("TargetFID","FID"), all.x=T)
dim(nest.dist)
head(nest.dist)

nest.dist.noNA <- na.omit(nest.dist)
dim(nest.dist.noNA)


## plot trait nestedness against distance with ggplot2
av.nest.dist.plot <- ggplot(nest.dist.noNA, aes(x=distkm, y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
av.nest.dist.plot

av.nest.jacc.plot <- ggplot(nest.dist.noNA, aes(x=ljacc, y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("logit Jaccard's index of species dissimilarity") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
av.nest.jacc.plot

# fix logit Jaccard's
nest.dist.noNA$ljacc <- ifelse(nest.dist.noNA$jacc ==0, logit(0.01), nest.dist.noNA$ljacc)
nest.dist.noNA$ljacc <- ifelse(nest.dist.noNA$jacc ==1, logit(0.99), nest.dist.noNA$ljacc)
head(nest.dist.noNA)

nest.dist.noNA$lBJne <- ifelse(nest.dist.noNA$BJne==0, logit(0.01), logit(nest.dist.noNA$BJne))
nest.dist.noNA$lBJne <- ifelse(nest.dist.noNA$BJne==1, logit(0.99), nest.dist.noNA$lBJne)

nest.dist.noNA$lBJne.sc <- scale(nest.dist.noNA$lBJne, center=T, scale=T)
nest.dist.noNA$ljacc.sc <- scale(nest.dist.noNA$ljacc, center=T, scale=T)
head(nest.dist.noNA)

## model fits 
nest.fit.dat <- na.omit(data.frame(lBJne.sc = nest.dist.noNA$lBJne.sc,
                                   ljacc.sc = nest.dist.noNA$ljacc.sc, ljacc.sc2 = nest.dist.noNA$ljacc.sc^2))
nest.fit1.sc <- lm(lBJne.sc ~ ljacc.sc, data=nest.fit.dat)
summary(nest.fit1.sc)
nest.fit2.sc <- lm(lBJne.sc ~ ljacc.sc + ljacc.sc2, data=nest.fit.dat)
summary(nest.fit2.sc)

nest.AICc <- AICc(nest.fit1.sc, nest.fit2.sc)
nest.dAICc <- delta.AIC(nest.AICc)
nest.wAICc <- weight.AIC(nest.dAICc)
nest.ER <- nest.wAICc[2]/nest.wAICc[1]
nest.ER

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(nest.dist.noNA, "av_nestedness_dist.csv", row.names=F)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av_turnover_dist <- read.csv("av_turnover_dist.csv")
av_nestedness_dist <- read.csv("av_nestedness_dist.csv")

## combine
head(av_turnover_dist)
head(av_nestedness_dist)

av_tturnnest_dist <- merge(av_turnover_dist, av_nestedness_dist,
                            by=c("FID","TargetFID"), all=T)
dim(av_tturnnest_dist)
head(av_tturnnest_dist)

av_tJacc_dist <- na.omit(data.frame(FID=av_tturnnest_dist$FID, TargetFID=av_tturnnest_dist$TargetFID,
                                     SRjacc=av_tturnnest_dist$jacc.x,
                                     tjacc=av_tturnnest_dist$BJtu+av_tturnnest_dist$BJne,
                                     tBJtu=av_tturnnest_dist$BJtu, tBJne=av_tturnnest_dist$BJne,
                                     distkm=av_tturnnest_dist$distkm.x))
dim(av_tJacc_dist)
head(av_tJacc_dist)

## remove tjacc = 0 or 1
av_tJacc_dist2 <- av_tJacc_dist[av_tJacc_dist$tjacc>0 & av_tJacc_dist$tjacc<1, ]
dim(av_tJacc_dist2)
head(av_tJacc_dist2)

## plot trait Jaccard by dist in ggplot2
av.tjacc.dist.plot <- ggplot(av_tJacc_dist2, aes(x=distkm, y=logit(tjacc))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard's index of dissimilarity") +
  theme_minimal()
av.tjacc.dist.plot

## fit scaled values in linear model
av_tJacc_dist2$ltjacc <- logit(av_tJacc_dist2$tjacc)
av_tJacc_dist2$ltjacc.sc <- scale(logit(av_tJacc_dist2$tjacc), center=T, scale=T)
av_tJacc_dist2$distkm.sc <- scale(av_tJacc_dist2$distkm, center=T, scale=T)

av.tjacc.dist.fit <- lm(ltjacc.sc ~ distkm.sc, data=av_tJacc_dist2)
summary(av.tjacc.dist.fit)


## plot trait turnover by dist in ggplot2
av.tturn.dist.plot <- ggplot(av_tJacc_dist2, aes(x=distkm, y=logit(tBJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait turnover") +
  theme_minimal()
av.tturn.dist.plot

## fit scaled values in linear model
av_tJacc_dist2$ltBJtu.sc <- scale(logit(av_tJacc_dist2$tBJtu), center=T, scale=T)

av.tBJtu.dist.fit <- lm(ltBJtu.sc ~ distkm.sc, data=av_tJacc_dist2)
summary(av.tBJtu.dist.fit)

## plot trait nestedness by dist in ggplot2
av.tnest.dist.plot <- ggplot(av_tJacc_dist2, aes(x=distkm, y=logit(tBJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait nestedness") +
  theme_minimal()
av.tnest.dist.plot

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(av_tJacc_dist2, "av_trait_jaccard_dist.csv", row.names=F)



## examine relationship between trait turnover/nestedness and difference in island size/isolation
## mammals
# trait turnover & nestedness
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam.turn.dist.noNA <- read.csv("mam_turnover_dist.csv")
mam.nest.dist.noNA <- read.csv("mam_nestedness_dist.csv")

# create trait turnover/nestedness dataframe
head(mam.turn.dist.noNA)
head(mam.nest.dist.noNA)
dim(mam.turn.dist.noNA)
dim(mam.nest.dist.noNA)
mam.turn.nest <- data.frame(TargetFID=mam.turn.dist.noNA$TargetFID, FID=mam.turn.dist.noNA$FID,
                            BJtu=mam.turn.dist.noNA$BJtu, BJne=mam.nest.dist.noNA$BJne)
head(mam.turn.nest)

# island size and isolation
ausisl_A_I <- data.frame(FID=ausisldatcorr$FID, areakm2=ausisldatcorr$area_2/1e6, 
                         distkm=ausisldatcorr$distance/1000)
head(ausisl_A_I)

# merge with trait turnover/nestedness data
mam.turn.nest.AI1 <- merge(mam.turn.nest, ausisl_A_I, by="FID", all.x=T)
head(mam.turn.nest.AI1)
colnames(mam.turn.nest.AI1) <- c("FID", "TargetFID", "BJtu", "BJne", "areakm2_FID", "distkm_FID")
mam.turn.nest.AI2 <- merge(mam.turn.nest.AI1, ausisl_A_I, by.x="TargetFID", by.y="FID", all.x=T)
head(mam.turn.nest.AI2)
colnames(mam.turn.nest.AI2) <- c("TargetFID", "FID", "BJtu", "BJne", "areakm2_FID", "distkm_FID",
                                 "areakm2_TargetFID", "distkm_TargetFID")
head(mam.turn.nest.AI2)

## calculate differences in area and isolation between island pairs
mam.turn.nest.AI2$area_diff <- mam.turn.nest.AI2$areakm2_FID - mam.turn.nest.AI2$areakm2_TargetFID
mam.turn.nest.AI2$dist_diff <- mam.turn.nest.AI2$distkm_FID - mam.turn.nest.AI2$distkm_TargetFID
head(mam.turn.nest.AI2)
hist(mam.turn.nest.AI2$area_diff)
hist(mam.turn.nest.AI2$dist_diff)

## plot trait turnover against area_diff
mam.turn.area.plot <- ggplot(mam.turn.nest.AI2, aes(x=abs(area_diff), y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island area (km2)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
mam.turn.area.plot

mam.turn.area.fit <- lm(logit(BJtu) ~ log10(abs(area_diff)), data=mam.turn.nest.AI2)
summary(mam.turn.area.fit)

## plot trait turnover against dist_diff
mam.turn.dist.plot <- ggplot(mam.turn.nest.AI2, aes(x=abs(dist_diff), y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island isolation (km)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
mam.turn.dist.plot

mam.turn.dist.fit <- lm(logit(BJtu) ~ log10(abs(dist_diff)), data=mam.turn.nest.AI2)
summary(mam.turn.dist.fit)

## plot trait nestedness against area_diff
mam.nest.area.plot <- ggplot(mam.turn.nest.AI2, aes(x=abs(area_diff), y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island area (km2)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
mam.nest.area.plot

mam.nest.area.fit <- lm(logit(BJne) ~ log10(abs(area_diff)), data=mam.turn.nest.AI2)
summary(mam.nest.area.fit)

## plot trait nestedness against dist_diff
mam.nest.dist.plot <- ggplot(mam.turn.nest.AI2, aes(x=abs(dist_diff), y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island isolation (km)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
mam.nest.dist.plot

mam.nest.dist.fit <- lm(logit(BJne) ~ log10(abs(dist_diff)), data=mam.turn.nest.AI2)
summary(mam.nest.dist.fit)

## transforms for export
range(mam.turn.nest.AI2$BJtu)
range(mam.turn.nest.AI2$BJne)

# remove BJtu values = 1
mam.turn.nest.AI3 <- mam.turn.nest.AI2
mam.turn.nest.AI3$lBJtu <- logit(mam.turn.nest.AI3$BJtu)
mam.turn.nest.AI3$lBJne <- logit(mam.turn.nest.AI3$BJne)
mam.turn.nest.AI3$labsarea_diff <- log10(abs(mam.turn.nest.AI3$area_diff))
mam.turn.nest.AI3$labsdist_diff <- log10(abs(mam.turn.nest.AI3$dist_diff))
head(mam.turn.nest.AI3)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(mam.turn.nest.AI3, "mam_turn_nest_AIdiffs.csv", row.names=F)



########
## birds
# trait turnover & nestedness
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.turn.dist.noNA <- read.csv("av_turnover_dist.csv")
av.nest.dist.noNA <- read.csv("av_nestedness_dist.csv")

# create trait turnover/nestedness dataframe
head(av.turn.dist.noNA)
head(av.nest.dist.noNA)
dim(av.turn.dist.noNA)
dim(av.nest.dist.noNA)
av.turn.nest <- data.frame(TargetFID=av.turn.dist.noNA$TargetFID, FID=av.turn.dist.noNA$FID,
                            BJtu=av.turn.dist.noNA$BJtu, BJne=av.nest.dist.noNA$BJne)
head(av.turn.nest)

# island size and isolation
ausisl_A_I <- data.frame(FID=ausisldatcorr$FID, areakm2=ausisldatcorr$area_2/1e6, 
                         distkm=ausisldatcorr$distance/1000)
head(ausisl_A_I)

# merge with trait turnover/nestedness data
av.turn.nest.AI1 <- merge(av.turn.nest, ausisl_A_I, by="FID", all.x=T)
head(av.turn.nest.AI1)
colnames(av.turn.nest.AI1) <- c("FID", "TargetFID", "BJtu", "BJne", "areakm2_FID", "distkm_FID")
av.turn.nest.AI2 <- merge(av.turn.nest.AI1, ausisl_A_I, by.x="TargetFID", by.y="FID", all.x=T)
head(av.turn.nest.AI2)
colnames(av.turn.nest.AI2) <- c("TargetFID", "FID", "BJtu", "BJne", "areakm2_FID", "distkm_FID",
                                 "areakm2_TargetFID", "distkm_TargetFID")
head(av.turn.nest.AI2)
dim(av.turn.nest.AI2)

## calculate differences in area and isolation between island pairs
av.turn.nest.AI2$area_diff <- av.turn.nest.AI2$areakm2_FID - av.turn.nest.AI2$areakm2_TargetFID
av.turn.nest.AI2$dist_diff <- av.turn.nest.AI2$distkm_FID - av.turn.nest.AI2$distkm_TargetFID
head(av.turn.nest.AI2)
hist(av.turn.nest.AI2$area_diff)
hist(av.turn.nest.AI2$dist_diff)

## plot trait turnover against area_diff
av.turn.area.plot <- ggplot(av.turn.nest.AI2, aes(x=abs(area_diff), y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island area (km2)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
av.turn.area.plot

range(av.turn.nest.AI2$BJtu)
range(av.turn.nest.AI2$area_diff)

# remove BJtu values = 1
av.turn.nest.AI3 <- av.turn.nest.AI2[av.turn.nest.AI2$BJtu < 1, ]

av.turn.area.fit <- lm((BJtu) ~ log10(abs(area_diff)), data=av.turn.nest.AI3)
summary(av.turn.area.fit)

## plot trait turnover against dist_diff
av.turn.dist.plot <- ggplot(av.turn.nest.AI2, aes(x=abs(dist_diff), y=logit(BJtu))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island isolation (km)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
av.turn.dist.plot

av.turn.dist.fit <- lm(logit(BJtu) ~ log10(abs(dist_diff)), data=av.turn.nest.AI3)
summary(av.turn.dist.fit)

## plot trait nestedness against area_diff
av.nest.area.plot <- ggplot(av.turn.nest.AI2, aes(x=abs(area_diff), y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island area (km2)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
av.nest.area.plot

# remove BJne values = 0
av.turn.nest.AI4 <- av.turn.nest.AI2[av.turn.nest.AI2$BJne > 0, ]

av.nest.area.fit <- lm(logit(BJne) ~ log10(abs(area_diff)), data=av.turn.nest.AI4)
summary(av.nest.area.fit)

## plot trait nestedness against dist_diff
av.nest.dist.plot <- ggplot(av.turn.nest.AI2, aes(x=abs(dist_diff), y=logit(BJne))) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  scale_x_log10() +
  xlab("log10 absolute difference in island isolation (km)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
av.nest.dist.plot


## transforms for export
# remove BJtu values = 1
av.turn.nest.AI5 <- av.turn.nest.AI4[av.turn.nest.AI4$BJtu < 1, ]
head(av.turn.nest.AI5)
av.turn.nest.AI5$lBJtu <- logit(av.turn.nest.AI5$BJtu)
av.turn.nest.AI5$lBJne <- logit(av.turn.nest.AI5$BJne)
av.turn.nest.AI5$labsarea_diff <- log10(abs(av.turn.nest.AI5$area_diff))
av.turn.nest.AI5$labsdist_diff <- log10(abs(av.turn.nest.AI5$dist_diff))
head(av.turn.nest.AI5)

range(av.turn.nest.AI5$lBJtu)
range(av.turn.nest.AI5$lBJne)
range(av.turn.nest.AI5$labsarea_diff)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(av.turn.nest.AI5, "av_turn_nest_AIdiffs.csv", row.names=F)



## boosted regression trees examining nonlinearity in relationship between trait turnover and species turnover
## mammals
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam.turn.dist.noNA <- read.csv("mam_turnover_dist.csv")
head(mam.turn.dist.noNA)
dim(mam.turn.dist.noNA)
hist(mam.turn.dist.noNA$lBJtu.sc)
hist(mam.turn.dist.noNA$ljacc.sc)

## redo ljacc
mam.turn.dist.noNA$ljacc <- ifelse(mam.turn.dist.noNA$jacc ==0, logit(0.02), mam.turn.dist.noNA$ljacc)
mam.turn.dist.noNA$ljacc <- ifelse(mam.turn.dist.noNA$jacc ==1, logit(0.98), mam.turn.dist.noNA$ljacc)
mam.turn.dist.noNA$ljacc.sc <- scale(mam.turn.dist.noNA$ljacc, center=T, scale=T)
head(mam.turn.dist.noNA)
hist(mam.turn.dist.noNA$ljacc.sc)

# remove jacc == 1 or 0
mam.turn.dist.noNA2 <- na.omit(mam.turn.dist.noNA[mam.turn.dist.noNA$jacc > 0 & mam.turn.dist.noNA$jacc < 1, ])
head(mam.turn.dist.noNA2)
dim(mam.turn.dist.noNA2)

resp.ttst <- which(colnames(mam.turn.dist.noNA2) == 'lBJtu.sc')
pred.ttst <- which(colnames(mam.turn.dist.noNA2) == 'ljacc.sc')

mamtt_st.brt <- gbm.step(mam.turn.dist.noNA2, gbm.x = attr(mam.turn.dist.noNA2, "names")[pred.ttst],
                         gbm.y = attr(mam.turn.dist.noNA2, "names")[resp.ttst], family="gaussian", max.trees=100000,
                         tolerance = 0.002, learning.rate = 0.001, bag.fraction=0.75,
                         tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(mamtt_st.brt)

mamtt_st.brt.CV.cor <- 100 * mamtt_st.brt$cv.statistics$correlation.mean
mamtt_st.brt.CV.cor.se <- 100 * mamtt_st.brt$cv.statistics$correlation.se
print(c(mamtt_st.brt.CV.cor, mamtt_st.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(mamtt_st.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         x.label="Jaccard's index of species dissimilarity", y.label="scaled logit Jaccard's turnover of traits", plot.layout=c(1,1))

## violin plot of lBJtu.sc for jacc == 1
mam.turn.dist.noNA.j1 <- mam.turn.dist.noNA[mam.turn.dist.noNA$jacc == 1, ]
head(mam.turn.dist.noNA.j1)
dim(mam.turn.dist.noNA.j1)
str(mam.turn.dist.noNA.j1)

# violin plot in ggplot2 with points
mam.turn.dist.noNA.j1.plot2 <- ggplot(mam.turn.dist.noNA.j1, aes(x=factor(1), y=BJtu)) +
  geom_violin(fill="lightblue", color='lightblue') +
  #geom_boxplot(width=0.1, position=position_dodge(0.9), outlier.shape=NA) +
  #geom_jitter() +
  ggforce::geom_sina(alpha=0.5, color="darkblue", size=1) +
  xlab("Jaccard's index of species dissimilarity = 1") +
  ylab("Jaccard's turnover of traits") +
  theme_minimal() +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank())
mam.turn.dist.noNA.j1.plot2


## birds
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.turn.dist.noNA <- read.csv("av_turnover_dist.csv")
head(av.turn.dist.noNA)
dim(av.turn.dist.noNA)
hist(av.turn.dist.noNA$lBJtu.sc)
hist(av.turn.dist.noNA$ljacc.sc)

## redo ljacc
av.turn.dist.noNA$ljacc <- ifelse(av.turn.dist.noNA$jacc ==0, logit(0.02), av.turn.dist.noNA$ljacc)
av.turn.dist.noNA$ljacc <- ifelse(av.turn.dist.noNA$jacc ==1, logit(0.98), av.turn.dist.noNA$ljacc)
av.turn.dist.noNA$ljacc.sc <- scale(av.turn.dist.noNA$ljacc, center=T, scale=T)
head(av.turn.dist.noNA)
hist(av.turn.dist.noNA$ljacc.sc)

# remove jacc == 1 or 0
av.turn.dist.noNA2 <- na.omit(av.turn.dist.noNA[av.turn.dist.noNA$jacc > 0 & av.turn.dist.noNA$jacc < 1, ])
head(av.turn.dist.noNA2)
dim(av.turn.dist.noNA2)

resp.ttst <- which(colnames(av.turn.dist.noNA2) == 'lBJtu.sc')
pred.ttst <- which(colnames(av.turn.dist.noNA2) == 'ljacc.sc')

avtt_st.brt <- gbm.step(av.turn.dist.noNA2, gbm.x = attr(av.turn.dist.noNA2, "names")[pred.ttst],
                         gbm.y = attr(av.turn.dist.noNA2, "names")[resp.ttst], family="gaussian", max.trees=100000,
                         tolerance = 0.002, learning.rate = 0.001, bag.fraction=0.75,
                         tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(avtt_st.brt)

avtt_st.brt.CV.cor <- 100 * avtt_st.brt$cv.statistics$correlation.mean
avtt_st.brt.CV.cor.se <- 100 * avtt_st.brt$cv.statistics$correlation.se
print(c(avtt_st.brt.CV.cor, avtt_st.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(avtt_st.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         x.label="Jaccard's index of species dissimilarity", y.label="scaled logit Jaccard's turnover of traits", plot.layout=c(1,1))

## violin plot of lBJtu.sc for jacc == 1
av.turn.dist.noNA.j1 <- av.turn.dist.noNA[av.turn.dist.noNA$jacc == 1, ]
head(av.turn.dist.noNA.j1)
dim(av.turn.dist.noNA.j1)

# violin plot in ggplot2 with points
av.turn.dist.noNA.j1.plot2 <- ggplot(av.turn.dist.noNA.j1, aes(x=factor(1), y=BJtu)) +
  geom_violin(fill="pink", color='pink') +
  #geom_boxplot(width=0.1, position=position_dodge(0.9), outlier.shape=NA) +
  #geom_jitter() +
  ggforce::geom_sina(alpha=0.1, color="darkred", size=1) +
  xlab("Jaccard's index of species dissimilarity = 1") +
  ylab("Jaccard's turnover of traits") +
  theme_minimal() +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank())
av.turn.dist.noNA.j1.plot2



#####################################################################################
## compute turnover and nestedness components of beta diversity for species richness


## mammals
head(mam_pres_mat_df_noZero)
mam_pres_mat_adj <- mam_pres_mat_df_noZero[,-1]

## adjust values to presence (1) or absence (0)
mam_pres_mat_adj[mam_pres_mat_adj > 0] <- 1
rownames(mam_pres_mat_adj) <- mam_pres_mat_df_noZero$FID
head(mam_pres_mat_adj)

# computes 3 multiple-site dissimilarities accounting for spatial turnover and nestedness components
## of beta diversity, and the sum of both values
FID1.ex <- 1
FID2.ex <- 4
mam_beta_multi <- beta.multi(mam_pres_mat_adj[c(FID1.ex,FID2.ex),], index.family="jaccard")
mam_beta_multi

head(mam.Jacc.df)
row.ex <- which(mam.Jacc.df$FID == as.numeric(rownames(mam_pres_mat_adj[c(FID1.ex,FID2.ex),])[1]))
col.ex <- which(as.numeric(colnames(mam.Jacc.df[,-1])) == as.numeric(rownames(mam_pres_mat_adj[c(FID1.ex,FID2.ex),])[2]))
mam.Jacc.df[row.ex, col.ex+1]

## cycle through all pairs of islands
SRoverlap_stats_list_mam <- list()
for(i in 1:(nrow(mam_pres_mat_adj)-1)) {
  for(j in (i+1):nrow(mam_pres_mat_adj)) {
    mam_beta_multi <- beta.multi(mam_pres_mat_adj[c(i,j),], index.family="jaccard")
    comparison <- paste(rownames(mam_pres_mat_adj[c(i,j),])[1], "vs", rownames(mam_pres_mat_adj[c(i,j),])[2], sep="_")
    SRoverlap_stats_list_mam[[comparison]] <- list(comparison=comparison, jaccard=mam_beta_multi$beta.JAC,
                                                 turnover=mam_beta_multi$beta.JTU,
                                                 nestedness=mam_beta_multi$beta.JNE)
    # print % progress
       print(paste("% complete", comparison, "(", 
                  round(100 * (i-1)/nrow(mam_pres_mat_adj) + 100 * (j-1)/
                          (nrow(mam_pres_mat_adj)*(nrow(mam_pres_mat_adj)-1)/2), 2), "% )", sep=" "))
  } # end j
} # end i
length(SRoverlap_stats_list_mam)
str(SRoverlap_stats_list_mam)

# decompose SRoverlap_stats_list_mam to a dataframe where each list element becomes a row-column pair
names(SRoverlap_stats_list_mam)
FIDsplit_comparison_mam <- strsplit(names(SRoverlap_stats_list_mam), "_vs_")
SRoverlap_stats_df <- data.frame(TargetFID=sapply(FIDsplit_comparison_mam, `[`, 1 ),
                                 FID=sapply(FIDsplit_comparison_mam, `[`, 2),
                                 jaccard=sapply(SRoverlap_stats_list_mam, function(x) x$jaccard),
                                 turnover=sapply(SRoverlap_stats_list_mam, function(x) x$turnover),
                                 nestedness=sapply(SRoverlap_stats_list_mam, function(x) x$nestedness))

head(SRoverlap_stats_df)

# reset row names
rownames(SRoverlap_stats_df) <- NULL

## remove FIDs that are the same
SRoverlap_stats_df_nosame <- SRoverlap_stats_df[SRoverlap_stats_df$FID != SRoverlap_stats_df$TargetFID, ]
dim(SRoverlap_stats_df_nosame)
dim(SRoverlap_stats_df)
head(SRoverlap_stats_df_nosame)

# change FIDs and TargetIDs to integer
SRoverlap_stats_df_nosame$FID <- as.integer(SRoverlap_stats_df_nosame$FID)
SRoverlap_stats_df_nosame$TargetFID <- as.integer(SRoverlap_stats_df_nosame$TargetFID)
str(SRoverlap_stats_df_nosame)
dim(SRoverlap_stats_df_nosame)

## remove identical pairs
SRoverlap_stats_df_noIdent <- SRoverlap_stats_df_nosame[!duplicated(t(apply(SRoverlap_stats_df_nosame, 1, sort))), ]
dim(SRoverlap_stats_df_noIdent)

## merge with mam.Jacc.melt to get distances
str(mam.Jacc.melt)
mam.SRoverlap.dist <- merge(SRoverlap_stats_df_noIdent, mam.Jacc.melt,
                   by=c("FID","TargetFID"), all.x=T)
dim(mam.SRoverlap.dist)
head(mam.SRoverlap.dist)
plot(mam.SRoverlap.dist$jaccard, mam.SRoverlap.dist$jacc) # sanity check
plot(mam.SRoverlap.dist$turnover, mam.SRoverlap.dist$jaccard) # sanity check

## merge with mam trait turnover results
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam_tturn_dist <- read.csv("mam_turnover_dist.csv", header=T)
head(mam_tturn_dist)

# merge
mam.SRoverlap.tturn.dist <- merge(mam.SRoverlap.dist, mam_tturn_dist,
                                 by=c("FID","TargetFID"), all.x=T)
dim(mam.SRoverlap.tturn.dist)
head(mam.SRoverlap.tturn.dist)

# remove NAs
mam.SRoverlap.tturn.dist.noNA <- na.omit(mam.SRoverlap.tturn.dist)
dim(mam.SRoverlap.tturn.dist.noNA)
head(mam.SRoverlap.tturn.dist.noNA)

## plot trait turnover by species turnover in ggplot2
range(mam.SRoverlap.tturn.dist.noNA$turnover)
range(mam.SRoverlap.tturn.dist.noNA$BJtu)

# remove turnover values = 0 or 1
mam.SRoverlap.tturn.dist.noNA01 <- mam.SRoverlap.tturn.dist.noNA[mam.SRoverlap.tturn.dist.noNA$turnover > 0 &
                                                                   mam.SRoverlap.tturn.dist.noNA$turnover < 1, ]  
# scale turnover
mam.SRoverlap.tturn.dist.noNA01$lturnover.sc <- scale(logit(mam.SRoverlap.tturn.dist.noNA01$turnover), center=T, scale=T)
head(mam.SRoverlap.tturn.dist.noNA01)

mam.SRturn.tturn.plot <- ggplot(mam.SRoverlap.tturn.dist.noNA01, aes(x=lturnover.sc, y=lBJtu.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled logit species turnover") +
  ylab("scaled logit trait turnover") +
  theme_minimal()
mam.SRturn.tturn.plot

fit.mam.SRturn.tturn <- lm(lBJtu.sc ~ lturnover.sc, data=mam.SRoverlap.tturn.dist.noNA01)
summary(fit.mam.SRturn.tturn)

fit.mam.SRturn.tturn2 <- lm(lBJtu.sc ~ poly(lturnover.sc,2), data=mam.SRoverlap.tturn.dist.noNA01)
summary(fit.mam.SRturn.tturn2)

fit.mam.SRturn.tturn.AICc <- AICc(fit.mam.SRturn.tturn, fit.mam.SRturn.tturn2)
fit.mam.SRturn.tturn.dAICc <- delta.AIC(fit.mam.SRturn.tturn.AICc)
fit.mam.SRturn.tturn.wAICc <- weight.AIC(fit.mam.SRturn.tturn.dAICc)
fit.mam.SRturn.tturn.ER <- fit.mam.SRturn.tturn.wAICc[2]/fit.mam.SRturn.tturn.wAICc[1]
fit.mam.SRturn.tturn.ER


## boosted regression tree analysis
head(mam.SRoverlap.tturn.dist.noNA01)
which(colnames(mam.SRoverlap.tturn.dist.noNA01)=="lturnover.sc")
which(colnames(mam.SRoverlap.tturn.dist.noNA01)=="lBJtu.sc")

mam.tturn.SRturn.brt <- gbm.step(mam.SRoverlap.tturn.dist.noNA01, gbm.x = attr(mam.SRoverlap.tturn.dist.noNA01, "names")[c(16)],
                         gbm.y = attr(mam.SRoverlap.tturn.dist.noNA01, "names")[14], family="gaussian", max.trees=100000,
                         tolerance = 0.0002, learning.rate = 0.0005, bag.fraction=0.75,
                         tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(mam.tturn.SRturn.brt)

mam.tturn.SRturn.brt.CV.cor <- 100 * mam.tturn.SRturn.brt$cv.statistics$correlation.mean
mam.tturn.SRturn.brt.CV.cor.se <- 100 * mam.tturn.SRturn.brt$cv.statistics$correlation.se
print(c(mam.tturn.SRturn.brt.CV.cor, mam.tturn.SRturn.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(mam.tturn.SRturn.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="scaled logit trait turnover", x.label="scaled logit species turnover", plot.layout=c(1,1))

## export partial dependency values
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam.tturn.SRturn.brt_data <- plot.gbm(mam.tturn.SRturn.brt, i.var=1, continuous.resolution = eq.sp.pts, return.grid=T)
write.csv(mam.tturn.SRturn.brt_data, file = "mamtturnSRturnbrt_data.csv")




## merge with mam trait nestedness results
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam_tnest_dist <- read.csv("mam_nestedness_dist.csv", header=T)
head(mam_tnest_dist)

# merge
mam.SRoverlap.tnest.dist <- merge(mam.SRoverlap.dist, mam_tnest_dist,
                                  by=c("FID","TargetFID"), all.x=T)
dim(mam.SRoverlap.tnest.dist)
head(mam.SRoverlap.tnest.dist)

# remove NAs
mam.SRoverlap.tnest.dist.noNA <- na.omit(mam.SRoverlap.tnest.dist)
dim(mam.SRoverlap.tnest.dist.noNA)
head(mam.SRoverlap.tnest.dist.noNA)

range(mam.SRoverlap.tnest.dist.noNA$nestedness, na.rm = T)
range(mam.SRoverlap.tnest.dist.noNA$BJne, na.rm = T)

# remove nestedness values = 0 or 1
mam.SRoverlap.tnest.dist.noNA01 <- mam.SRoverlap.tnest.dist.noNA[mam.SRoverlap.tnest.dist.noNA$nestedness > 0 &
                                                                   mam.SRoverlap.tnest.dist.noNA$nestedness < 1, ]  

# scale nestedness
mam.SRoverlap.tnest.dist.noNA01$lnestedness.sc <- scale(logit(mam.SRoverlap.tnest.dist.noNA01$nestedness), center=T, scale=T)
head(mam.SRoverlap.tnest.dist.noNA01)

mam.SRnest.tnest.plot <- ggplot(mam.SRoverlap.tnest.dist.noNA01, aes(x=lnestedness.sc, y=lBJne.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled logit species nestedness") +
  ylab("scaled logit trait nestedness") +
  theme_minimal()
mam.SRnest.tnest.plot

fit.mam.SRnest.tnest <- lm(lBJne.sc ~ lnestedness.sc, data=mam.SRoverlap.tnest.dist.noNA01)
summary(fit.mam.SRnest.tnest)

## boosted regression tree analysis
head(mam.SRoverlap.tnest.dist.noNA01)
which(colnames(mam.SRoverlap.tnest.dist.noNA01)=="lnestedness.sc")
which(colnames(mam.SRoverlap.tnest.dist.noNA01)=="lBJne.sc")

mam.tnest.SRnest.brt <- gbm.step(mam.SRoverlap.tnest.dist.noNA01, gbm.x = attr(mam.SRoverlap.tnest.dist.noNA01, "names")[c(16)],
                                 gbm.y = attr(mam.SRoverlap.tnest.dist.noNA01, "names")[14], family="gaussian", max.trees=100000,
                                 tolerance = 0.0002, learning.rate = 0.0005, bag.fraction=0.75,
                                 tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(mam.tnest.SRnest.brt)

mam.tnest.SRnest.brt.CV.cor <- 100 * mam.tnest.SRnest.brt$cv.statistics$correlation.mean
mam.tnest.SRnest.brt.CV.cor.se <- 100 * mam.tnest.SRnest.brt$cv.statistics$correlation.se
print(c(mam.tnest.SRnest.brt.CV.cor, mam.tnest.SRnest.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(mam.tnest.SRnest.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="scaled logit trait nestedness", x.label="scaled logit species nestedness", plot.layout=c(1,1))

## export partial dependency values
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam.tnest.SRnest.brt_data <- plot.gbm(mam.tnest.SRnest.brt, i.var=1, continuous.resolution = eq.sp.pts, return.grid=T)
write.csv(mam.tnest.SRnest.brt_data, file = "mamtnestSRnestbrt_data.csv")

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(mam.SRoverlap.tturn.dist.noNA01, "mam_SRturn_tturn_dist.csv", row.names=F)
write.csv(mam.SRoverlap.tnest.dist.noNA01, "mam_SRturn_tnest_dist.csv", row.names=F)

head(mam.SRoverlap.tturn.dist.noNA01)
mam.SRoverlap.tturn.dist.noNA01$distkm.sc <- scale(mam.SRoverlap.tturn.dist.noNA01$distkm.x, center=T, scale=T)
mam.SRturn.dist.sc.fit <- lm(lturnover.sc ~ distkm.sc, data=mam.SRoverlap.tturn.dist.noNA01)
summary(mam.SRturn.dist.sc.fit)

head(mam.SRoverlap.tnest.dist.noNA01)
mam.SRoverlap.tnest.dist.noNA01$distkm.sc <- scale(mam.SRoverlap.tnest.dist.noNA01$distkm.x, center=T, scale=T)
mam.SRnest.dist.sc.fit <- lm(lnestedness.sc ~ distkm.sc, data=mam.SRoverlap.tnest.dist.noNA01)
summary(mam.SRnest.dist.sc.fit)


## birds
head(av_pres_mat_df_noZero)
av_pres_mat_adj <- av_pres_mat_df_noZero[,-1]

## adjust values to presence (1) or absence (0)
av_pres_mat_adj[av_pres_mat_adj > 0] <- 1
rownames(av_pres_mat_adj) <- av_pres_mat_df_noZero$FID
head(av_pres_mat_adj)

# computes 3 multiple-site dissimilarities accounting for spatial turnover and nestedness components
## of beta diversity, and the sum of both values
FID1.ex <- 1
FID2.ex <- 4
av_beta_multi <- beta.multi(av_pres_mat_adj[c(FID1.ex,FID2.ex),], index.family="jaccard")
av_beta_multi

head(av.Jacc.df)
row.ex <- which(av.Jacc.df$FID == as.numeric(rownames(av_pres_mat_adj[c(FID1.ex,FID2.ex),])[1]))
col.ex <- which(as.numeric(colnames(av.Jacc.df[,-1])) == as.numeric(rownames(av_pres_mat_adj[c(FID1.ex,FID2.ex),])[2]))
av.Jacc.df[row.ex, col.ex+1]

# cycle through all pairs of islands
SRoverlap_stats_list_av <- list()
for(i in 1:(nrow(av_pres_mat_adj)-1)) {
  for(j in (i+1):nrow(av_pres_mat_adj)) {
    av_beta_multi <- beta.multi(av_pres_mat_adj[c(i,j),], index.family="jaccard")
    comparison <- paste(rownames(av_pres_mat_adj[c(i,j),])[1], "vs", rownames(av_pres_mat_adj[c(i,j),])[2], sep="_")
    SRoverlap_stats_list_av[[comparison]] <- list(comparison=comparison, jaccard=av_beta_multi$beta.JAC,
                                                 turnover=av_beta_multi$beta.JTU,
                                                 nestedness=av_beta_multi$beta.JNE)
    # print % progress
       print(paste("% complete", comparison, "(", 
                  round(100 * (i-1)/nrow(av_pres_mat_adj) + 100 * (j-1)/
                          (nrow(av_pres_mat_adj)*(nrow(av_pres_mat_adj)-1)/2), 2), "% )", sep=" "))
  } # end j
} # end i
length(SRoverlap_stats_list_av)
str(SRoverlap_stats_list_av)

# decompose SRoverlap_stats_list_av to a dataframe where each list element becomes a row-column pair
names(SRoverlap_stats_list_av)
FIDsplit_comparison_av <- strsplit(names(SRoverlap_stats_list_av), "_vs_")
avSRoverlap_stats_df <- data.frame(TargetFID=sapply(FIDsplit_comparison_av, `[`, 1 ),
                                 FID=sapply(FIDsplit_comparison_av, `[`, 2),
                                 jaccard=sapply(SRoverlap_stats_list_av, function(x) x$jaccard),
                                 turnover=sapply(SRoverlap_stats_list_av, function(x) x$turnover),
                                 nestedness=sapply(SRoverlap_stats_list_av, function(x) x$nestedness))
head(avSRoverlap_stats_df)

# reset row names
rownames(avSRoverlap_stats_df) <- NULL

## remove FIDs that are the same
avSRoverlap_stats_df_nosame <- avSRoverlap_stats_df[avSRoverlap_stats_df$FID != avSRoverlap_stats_df$TargetFID, ]
dim(avSRoverlap_stats_df_nosame)
dim(avSRoverlap_stats_df)
head(avSRoverlap_stats_df_nosame)

# change FIDs and TargetIDs to integer
avSRoverlap_stats_df_nosame$FID <- as.integer(avSRoverlap_stats_df_nosame$FID)
avSRoverlap_stats_df_nosame$TargetFID <- as.integer(avSRoverlap_stats_df_nosame$TargetFID)
str(avSRoverlap_stats_df_nosame)
dim(avSRoverlap_stats_df_nosame)

## remove identical pairs
avSRoverlap_stats_df_noIdent <- avSRoverlap_stats_df_nosame[!duplicated(t(apply(avSRoverlap_stats_df_nosame, 1, sort))), ]
dim(avSRoverlap_stats_df_noIdent)

## merge with av.Jacc.melt to get distances
str(av.Jacc.melt)
av.SRoverlap.dist <- merge(avSRoverlap_stats_df_noIdent, av.Jacc.melt,
                   by=c("FID","TargetFID"), all.x=T)
dim(av.SRoverlap.dist)
head(av.SRoverlap.dist)
plot(av.SRoverlap.dist$jaccard, av.SRoverlap.dist$jacc) # sanity check
plot(av.SRoverlap.dist$turnover, av.SRoverlap.dist$jaccard) # sanity check

## merge with av trait turnover results
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av_tturn_dist <- read.csv("av_turnover_dist.csv", header=T)
head(av_tturn_dist)

# merge
av.SRoverlap.tturn.dist <- merge(av.SRoverlap.dist, av_tturn_dist,
                                 by=c("FID","TargetFID"), all.x=T)
dim(av.SRoverlap.tturn.dist)
head(av.SRoverlap.tturn.dist)

# remove NAs
av.SRoverlap.tturn.dist.noNA <- na.omit(av.SRoverlap.tturn.dist)
dim(av.SRoverlap.tturn.dist.noNA)
head(av.SRoverlap.tturn.dist.noNA)

## plot trait turnover by species turnover in ggplot2
range(av.SRoverlap.tturn.dist.noNA$turnover)
range(av.SRoverlap.tturn.dist.noNA$BJtu)

# remove turnover values = 0 or 1
av.SRoverlap.tturn.dist.noNA01 <- av.SRoverlap.tturn.dist.noNA[av.SRoverlap.tturn.dist.noNA$turnover > 0 &
                                                                   av.SRoverlap.tturn.dist.noNA$turnover < 1, ]
# remove BJtu values = 0 or 1
av.SRoverlap.tturn.dist.noNA01 <- av.SRoverlap.tturn.dist.noNA01[av.SRoverlap.tturn.dist.noNA01$BJtu > 0 &
                                                                   av.SRoverlap.tturn.dist.noNA01$BJtu < 1, ]

# scale turnover
av.SRoverlap.tturn.dist.noNA01$lturnover.sc <- scale(logit(av.SRoverlap.tturn.dist.noNA01$turnover), center=T, scale=T)
head(av.SRoverlap.tturn.dist.noNA01)

av.SRturn.tturn.plot <- ggplot(av.SRoverlap.tturn.dist.noNA01, aes(x=lturnover.sc, y=lBJtu.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled logit species turnover") +
  ylab("scaled logit trait turnover") +
  theme_minimal()
av.SRturn.tturn.plot

fit.av.SRturn.tturn <- lm(lBJtu.sc ~ lturnover.sc, data=av.SRoverlap.tturn.dist.noNA01)
summary(fit.av.SRturn.tturn)

fit.av.SRturn.tturn2 <- lm(lBJtu.sc ~ poly(lturnover.sc,2), data=av.SRoverlap.tturn.dist.noNA01)
summary(fit.av.SRturn.tturn2)

fit.av.SRturn.tturn.AICc <- AICc(fit.av.SRturn.tturn, fit.av.SRturn.tturn2)
fit.av.SRturn.tturn.dAICc <- delta.AIC(fit.av.SRturn.tturn.AICc)
fit.av.SRturn.tturn.wAICc <- weight.AIC(fit.av.SRturn.tturn.dAICc)
fit.av.SRturn.tturn.ER <- fit.av.SRturn.tturn.wAICc[2]/fit.av.SRturn.tturn.wAICc[1]
fit.av.SRturn.tturn.ER

## boosted regression tree analysis
head(av.SRoverlap.tturn.dist.noNA01)
which(colnames(av.SRoverlap.tturn.dist.noNA01)=="lturnover.sc")
which(colnames(av.SRoverlap.tturn.dist.noNA01)=="lBJtu.sc")

av.tturn.SRturn.brt <- gbm.step(av.SRoverlap.tturn.dist.noNA01, gbm.x = attr(av.SRoverlap.tturn.dist.noNA01, "names")[c(16)],
                                 gbm.y = attr(av.SRoverlap.tturn.dist.noNA01, "names")[14], family="gaussian", max.trees=100000,
                                 tolerance = 0.02, learning.rate = 0.01, bag.fraction=0.75,
                                 tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(av.tturn.SRturn.brt)

av.tturn.SRturn.brt.CV.cor <- 100 * av.tturn.SRturn.brt$cv.statistics$correlation.mean
av.tturn.SRturn.brt.CV.cor.se <- 100 * av.tturn.SRturn.brt$cv.statistics$correlation.se
print(c(av.tturn.SRturn.brt.CV.cor, av.tturn.SRturn.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(av.tturn.SRturn.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="scaled logit trait turnover", x.label="scaled logit species turnover", plot.layout=c(1,1))

## export partial dependency values
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.tturn.SRturn.brt_data <- plot.gbm(av.tturn.SRturn.brt, i.var=1, continuous.resolution = eq.sp.pts, return.grid=T)
write.csv(av.tturn.SRturn.brt_data, file = "avtturnSRturnbrt_data.csv")


## merge with av trait nestedness results
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av_tnest_dist <- read.csv("av_nestedness_dist.csv", header=T)
head(av_tnest_dist)

# merge
av.SRoverlap.tnest.dist <- merge(av.SRoverlap.dist, av_tnest_dist,
                                  by=c("FID","TargetFID"), all.x=T)
dim(av.SRoverlap.tnest.dist)
head(av.SRoverlap.tnest.dist)

# remove NAs
av.SRoverlap.tnest.dist.noNA <- na.omit(av.SRoverlap.tnest.dist)
dim(av.SRoverlap.tnest.dist.noNA)
head(av.SRoverlap.tnest.dist.noNA)
range(av.SRoverlap.tnest.dist.noNA$nestedness, na.rm = T)
range(av.SRoverlap.tnest.dist.noNA$BJne, na.rm = T)

# remove nestedness values = 0 or 1
av.SRoverlap.tnest.dist.noNA01 <- av.SRoverlap.tnest.dist.noNA[av.SRoverlap.tnest.dist.noNA$nestedness > 0 &
                                                                   av.SRoverlap.tnest.dist.noNA$nestedness < 1, ]

# scale nestedness
av.SRoverlap.tnest.dist.noNA01$lnestedness.sc <- scale(logit(av.SRoverlap.tnest.dist.noNA01$nestedness), center=T, scale=T)
head(av.SRoverlap.tnest.dist.noNA01)

av.SRnest.tnest.plot <- ggplot(av.SRoverlap.tnest.dist.noNA01, aes(x=lnestedness.sc, y=lBJne.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled logit species nestedness") +
  ylab("scaled logit trait nestedness") +
  theme_minimal()
av.SRnest.tnest.plot

fit.av.SRnest.tnest <- lm(lBJne.sc ~ lnestedness.sc, data=av.SRoverlap.tnest.dist.noNA01)
summary(fit.av.SRnest.tnest)

## boosted regression tree analysis
head(av.SRoverlap.tnest.dist.noNA01)
which(colnames(av.SRoverlap.tnest.dist.noNA01)=="lnestedness.sc")
which(colnames(av.SRoverlap.tnest.dist.noNA01)=="lBJne.sc")

av.tnest.SRnest.brt <- gbm.step(av.SRoverlap.tnest.dist.noNA01, gbm.x = attr(av.SRoverlap.tnest.dist.noNA01, "names")[c(16)],
                                 gbm.y = attr(av.SRoverlap.tnest.dist.noNA01, "names")[14], family="gaussian", max.trees=100000,
                                 tolerance = 0.02, learning.rate = 0.01, bag.fraction=0.75,
                                 tree.complexity = 2, silent=F, tolerance.method = "auto")
summary(av.tnest.SRnest.brt)

av.tnest.SRnest.brt.CV.cor <- 100 * av.tnest.SRnest.brt$cv.statistics$correlation.mean
av.tnest.SRnest.brt.CV.cor.se <- 100 * av.tnest.SRnest.brt$cv.statistics$correlation.se
print(c(av.tnest.SRnest.brt.CV.cor, av.tnest.SRnest.brt.CV.cor.se))

## plot partial dependence plots
gbm.plot(av.tnest.SRnest.brt, variable.no=1, smooth=T, rug=T, common.scale=T, write.title=F, show.contrib=T, 
         y.label="scaled logit trait nestedness", x.label="scaled logit species nestedness", plot.layout=c(1,1))

## export partial dependency values
eq.sp.pts <- 100

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.tnest.SRnest.brt_data <- plot.gbm(av.tnest.SRnest.brt, i.var=1, continuous.resolution = eq.sp.pts, return.grid=T)
write.csv(av.tnest.SRnest.brt_data, file = "avtnestSRnestbrt_data.csv")


# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(av.SRoverlap.tturn.dist.noNA01, "av_SRturn_tturn_dist.csv", row.names=F)
write.csv(av.SRoverlap.tnest.dist.noNA01, "av_SRturn_tnest_dist.csv", row.names=F)

head(av.SRoverlap.tturn.dist.noNA01)
av.SRoverlap.tturn.dist.noNA01$distkm.sc <- scale(av.SRoverlap.tturn.dist.noNA01$distkm.x, center=T, scale=T)
av.SRturn.dist.sc.fit <- lm(lturnover.sc ~ distkm.sc, data=av.SRoverlap.tturn.dist.noNA01)
summary(av.SRturn.dist.sc.fit)

head(av.SRoverlap.tnest.dist.noNA01)
av.SRoverlap.tnest.dist.noNA01$distkm.sc <- scale(av.SRoverlap.tnest.dist.noNA01$distkm.x, center=T, scale=T)
av.SRnest.dist.sc.fit <- lm(lnestedness.sc ~ distkm.sc, data=av.SRoverlap.tnest.dist.noNA01)
summary(av.SRnest.dist.sc.fit)


## reptiles
head(rept_pres_mat_df_noZero)
rept_pres_mat_adj <- rept_pres_mat_df_noZero[,-1]

## adjust values to presence (1) or absence (0)
rept_pres_mat_adj[rept_pres_mat_adj > 0] <- 1
rownames(rept_pres_mat_adj) <- rept_pres_mat_df_noZero$FID
head(rept_pres_mat_adj)

# computes 3 multiple-site dissimilarities accounting for spatial turnover and nestedness components
## of beta diversity, and the sum of both values
FID1.ex <- 1
FID2.ex <- 573
rept_beta_multi <- beta.multi(rept_pres_mat_adj[c(FID1.ex,FID2.ex),], index.family="jaccard")
rept_beta_multi

head(rept.Jacc.df)
row.ex <- which(rept.Jacc.df$FID == as.numeric(rownames(rept_pres_mat_adj[c(FID1.ex,FID2.ex),])[1]))
col.ex <- which(as.numeric(colnames(rept.Jacc.df[,-1])) == as.numeric(rownames(rept_pres_mat_adj[c(FID1.ex,FID2.ex),])[2]))
rept.Jacc.df[row.ex, col.ex+1]

# cycle through all pairs of islands
SRoverlap_stats_list_rept <- list()
for(i in 1:(nrow(rept_pres_mat_adj)-1)) {
  for(j in (i+1):nrow(rept_pres_mat_adj)) {
    rept_beta_multi <- beta.multi(rept_pres_mat_adj[c(i,j),], index.family="jaccard")
    comparison <- paste(rownames(rept_pres_mat_adj[c(i,j),])[1], "vs", rownames(rept_pres_mat_adj[c(i,j),])[2], sep="_")
    SRoverlap_stats_list_rept[[comparison]] <- list(comparison=comparison, jaccard=rept_beta_multi$beta.JAC,
                                                  turnover=rept_beta_multi$beta.JTU,
                                                  nestedness=rept_beta_multi$beta.JNE)
    # print % progress
    print(paste("% complete", comparison, "(", 
                round(100 * (i-1)/nrow(rept_pres_mat_adj) + 100 * (j-1)/
                        (nrow(rept_pres_mat_adj)*(nrow(rept_pres_mat_adj)-1)/2), 2), "% )", sep=" "))
  } # end j
} # end i
length(SRoverlap_stats_list_rept)
str(SRoverlap_stats_list_rept)

# decompose SRoverlap_stats_list_av to a dataframe where each list element becomes a row-column pair
names(SRoverlap_stats_list_rept)
FIDsplit_comparison_rept <- strsplit(names(SRoverlap_stats_list_rept), "_vs_")
reptSRoverlap_stats_df <- data.frame(TargetFID=sapply(FIDsplit_comparison_rept, `[`, 1 ),
                                   FID=sapply(FIDsplit_comparison_rept, `[`, 2),
                                   jaccard=sapply(SRoverlap_stats_list_rept, function(x) x$jaccard),
                                   turnover=sapply(SRoverlap_stats_list_rept, function(x) x$turnover),
                                   nestedness=sapply(SRoverlap_stats_list_rept, function(x) x$nestedness))
head(reptSRoverlap_stats_df)

# reset row names
rownames(reptSRoverlap_stats_df) <- NULL

## remove FIDs that are the same
reptSRoverlap_stats_df_nosame <- reptSRoverlap_stats_df[reptSRoverlap_stats_df$FID != reptSRoverlap_stats_df$TargetFID, ]
dim(reptSRoverlap_stats_df_nosame)
dim(reptSRoverlap_stats_df)
head(reptSRoverlap_stats_df_nosame)

# change FIDs and TargetIDs to integer
reptSRoverlap_stats_df_nosame$FID <- as.integer(reptSRoverlap_stats_df_nosame$FID)
reptSRoverlap_stats_df_nosame$TargetFID <- as.integer(reptSRoverlap_stats_df_nosame$TargetFID)
str(reptSRoverlap_stats_df_nosame)
dim(reptSRoverlap_stats_df_nosame)

## remove identical pairs
reptSRoverlap_stats_df_noIdent <- reptSRoverlap_stats_df_nosame[!duplicated(t(apply(reptSRoverlap_stats_df_nosame, 1, sort))), ]
dim(reptSRoverlap_stats_df_noIdent)

## merge with rept.Jacc.melt to get distances
str(rept.Jacc.melt)
rept.SRoverlap.dist <- merge(reptSRoverlap_stats_df_noIdent, rept.Jacc.melt,
                           by=c("FID","TargetFID"), all.x=T)
dim(rept.SRoverlap.dist)
head(rept.SRoverlap.dist)
plot(rept.SRoverlap.dist$jaccard, rept.SRoverlap.dist$jacc) # sanity check
plot(rept.SRoverlap.dist$turnover, rept.SRoverlap.dist$jaccard) # sanity check

## remove turnover and nestedness values = 0 or 1
rept.SRoverlap.dist.no01 <- rept.SRoverlap.dist[rept.SRoverlap.dist$turnover > 0 & rept.SRoverlap.dist$turnover < 1, ] 
rept.SRoverlap.dist.no01 <- rept.SRoverlap.dist.no01[rept.SRoverlap.dist.no01$nestedness > 0 & rept.SRoverlap.dist.no01$nestedness < 1, ]
dim(rept.SRoverlap.dist.no01)

## scaled logit turnover and nestedness
rept.SRoverlap.dist.no01$lturnover.sc <- scale(logit(rept.SRoverlap.dist.no01$turnover), center=T, scale=T)
rept.SRoverlap.dist.no01$lnestedness.sc <- scale(logit(rept.SRoverlap.dist.no01$nestedness), center=T, scale=T)
head(rept.SRoverlap.dist.no01)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(rept.SRoverlap.dist.no01, "rept_SRturn_dist.csv", row.names=F)

rept.SRoverlap.dist.no01$distkm.sc <- scale(rept.SRoverlap.dist.no01$distkm, center=T, scale=T)
rept.SRturn.dist.sc.fit <- lm(lturnover.sc ~ distkm.sc, data=rept.SRoverlap.dist.no01)
summary(rept.SRturn.dist.sc.fit)

rept.SRnest.dist.sc.fit <- lm(lnestedness.sc ~ distkm.sc, data=rept.SRoverlap.dist.no01)
summary(rept.SRnest.dist.sc.fit)

## amphibians
head(amph_pres_mat_df_noZero)
amph_pres_mat_adj <- amph_pres_mat_df_noZero[,-1]

## adjust values to presence (1) or absence (0)
amph_pres_mat_adj[amph_pres_mat_adj > 0] <- 1
rownames(amph_pres_mat_adj) <- amph_pres_mat_df_noZero$FID
head(amph_pres_mat_adj)

# computes 3 multiple-site dissimilarities accounting for spatial turnover and nestedness components
## of beta diversity, and the sum of both values
FID1.ex <- 1
FID2.ex <- 4
amph_beta_multi <- beta.multi(amph_pres_mat_adj[c(FID1.ex,FID2.ex),], index.family="jaccard")
amph_beta_multi

head(amph.Jacc.df)
row.ex <- which(amph.Jacc.df$FID == as.numeric(rownames(amph_pres_mat_adj[c(FID1.ex,FID2.ex),])[1]))
col.ex <- which(as.numeric(colnames(amph.Jacc.df[,-1])) == as.numeric(rownames(amph_pres_mat_adj[c(FID1.ex,FID2.ex),])[2]))
amph.Jacc.df[row.ex, col.ex+1]

# cycle through all pairs of islands
SRoverlap_stats_list_amph <- list()
for(i in 1:(nrow(amph_pres_mat_adj)-1)) {
  for(j in (i+1):nrow(amph_pres_mat_adj)) {
    amph_beta_multi <- beta.multi(amph_pres_mat_adj[c(i,j),], index.family="jaccard")
    comparison <- paste(rownames(amph_pres_mat_adj[c(i,j),])[1], "vs", rownames(amph_pres_mat_adj[c(i,j),])[2], sep="_")
    SRoverlap_stats_list_amph[[comparison]] <- list(comparison=comparison, jaccard=amph_beta_multi$beta.JAC,
                                                    turnover=amph_beta_multi$beta.JTU,
                                                    nestedness=amph_beta_multi$beta.JNE)
    # print % progress
    print(paste("% complete", comparison, "(", 
                round(100 * (i-1)/nrow(amph_pres_mat_adj) + 100 * (j-1)/
                        (nrow(amph_pres_mat_adj)*(nrow(amph_pres_mat_adj)-1)/2), 2), "% )", sep=" "))
  } # end j
} # end i
length(SRoverlap_stats_list_amph)
str(SRoverlap_stats_list_amph)

# decompose SRoverlap_stats_list_av to a dataframe where each list element becomes a row-column pair
names(SRoverlap_stats_list_amph)
FIDsplit_comparison_amph <- strsplit(names(SRoverlap_stats_list_amph), "_vs_")
amphSRoverlap_stats_df <- data.frame(TargetFID=sapply(FIDsplit_comparison_amph, `[`, 1 ),
                                     FID=sapply(FIDsplit_comparison_amph, `[`, 2),
                                     jaccard=sapply(SRoverlap_stats_list_amph, function(x) x$jaccard),
                                     turnover=sapply(SRoverlap_stats_list_amph, function(x) x$turnover),
                                     nestedness=sapply(SRoverlap_stats_list_amph, function(x) x$nestedness))
head(amphSRoverlap_stats_df)

# reset row names
rownames(amphSRoverlap_stats_df) <- NULL

## remove FIDs that are the same
amphSRoverlap_stats_df_nosame <- amphSRoverlap_stats_df[amphSRoverlap_stats_df$FID != amphSRoverlap_stats_df$TargetFID, ]
dim(amphSRoverlap_stats_df_nosame)
dim(amphSRoverlap_stats_df)
head(amphSRoverlap_stats_df_nosame)

# change FIDs and TargetIDs to integer
amphSRoverlap_stats_df_nosame$FID <- as.integer(amphSRoverlap_stats_df_nosame$FID)
amphSRoverlap_stats_df_nosame$TargetFID <- as.integer(amphSRoverlap_stats_df_nosame$TargetFID)
str(amphSRoverlap_stats_df_nosame)
dim(amphSRoverlap_stats_df_nosame)

## remove identical pairs
amphSRoverlap_stats_df_noIdent <- amphSRoverlap_stats_df_nosame[!duplicated(t(apply(amphSRoverlap_stats_df_nosame, 1, sort))), ]
dim(amphSRoverlap_stats_df_noIdent)

## merge with amph.Jacc.melt to get distances
str(amph.Jacc.melt)
amph.SRoverlap.dist <- merge(amphSRoverlap_stats_df_noIdent, amph.Jacc.melt,
                             by=c("FID","TargetFID"), all.x=T)
dim(amph.SRoverlap.dist)
head(amph.SRoverlap.dist)
plot(amph.SRoverlap.dist$jaccard, amph.SRoverlap.dist$jacc) # sanity check
plot(amph.SRoverlap.dist$turnover, amph.SRoverlap.dist$jaccard) # sanity check

## remove tunrover and nestedness values = 0 or 1
amph.SRoverlap.dist.no01 <- amph.SRoverlap.dist[amph.SRoverlap.dist$turnover > 0 & amph.SRoverlap.dist$turnover < 1, ] 
amph.SRoverlap.dist.no01 <- amph.SRoverlap.dist.no01[amph.SRoverlap.dist.no01$nestedness > 0 & amph.SRoverlap.dist.no01$nestedness < 1, ]
dim(amph.SRoverlap.dist.no01)

## scaled logit turnover and nestedness
amph.SRoverlap.dist.no01$lturnover.sc <- scale(logit(amph.SRoverlap.dist.no01$turnover), center=T, scale=T)
amph.SRoverlap.dist.no01$lnestedness.sc <- scale(logit(amph.SRoverlap.dist.no01$nestedness), center=T, scale=T)
head(amph.SRoverlap.dist.no01)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(amph.SRoverlap.dist.no01, "amph_SRturn_dist.csv", row.names=F)

amph.SRoverlap.dist.no01$distkm.sc <- scale(amph.SRoverlap.dist.no01$distkm, center=T, scale=T)
amph.SRturn.dist.sc.fit <- lm(lturnover.sc ~ distkm.sc, data=amph.SRoverlap.dist.no01)
summary(amph.SRturn.dist.sc.fit)

amph.SRnest.dist.sc.fit <- lm(lnestedness.sc ~ distkm.sc, data=amph.SRoverlap.dist.no01)
summary(amph.SRnest.dist.sc.fit)



###############################################
###############################################
## other relationships
# birds
# scaled logit trait turnover (lBJtu.sc) vs. scaled logit species dissimilarity (ljacc.sc)
head(av.SRoverlap.tturn.dist.noNA01)
fit.av.tturn.SRdiss <- lm(lBJtu.sc ~ ljacc.sc, data=av.SRoverlap.tturn.dist.noNA01)
summary(fit.av.tturn.SRdiss)

fit.av.tturn.SRdiss2 <- lm(lBJtu.sc ~ poly(ljacc.sc,2), data=av.SRoverlap.tturn.dist.noNA01)
summary(fit.av.tturn.SRdiss2)

fit.av.tturn.SRdiss.AICc <- AICc(fit.av.tturn.SRdiss, fit.av.tturn.SRdiss2)
fit.av.tturn.SRdiss.dAICc <- delta.AIC(fit.av.tturn.SRdiss.AICc)
fit.av.tturn.SRdiss.wAICc <- weight.AIC(fit.av.tturn.SRdiss.dAICc)
fit.av.tturn.SRdiss.ER <- fit.av.tturn.SRdiss.wAICc[2]/fit.av.tturn.SRdiss.wAICc[1]
fit.av.tturn.SRdiss.ER

# scaled logit trait nestedness (lBJne.sc) vs. scaled logit species dissimilarity (ljacc.sc)
head(av.SRoverlap.tnest.dist.noNA01)
fit.av.tnest.SRdiss <- lm(lBJne.sc ~ ljacc.sc, data=av.SRoverlap.tnest.dist.noNA01)
summary(fit.av.tnest.SRdiss)

fit.av.tnest.SRdiss2 <- lm(lBJne.sc ~ poly(ljacc.sc,2), data=av.SRoverlap.tnest.dist.noNA01)
summary(fit.av.tnest.SRdiss2)

fit.av.tnest.SRdiss.AICc <- AICc(fit.av.tnest.SRdiss, fit.av.tnest.SRdiss2)
fit.av.tnest.SRdiss.dAICc <- delta.AIC(fit.av.tnest.SRdiss.AICc)
fit.av.tnest.SRdiss.wAICc <- weight.AIC(fit.av.tnest.SRdiss.dAICc)
fit.av.tnest.SRdiss.ER <- fit.av.tnest.SRdiss.wAICc[2]/fit.av.tnest.SRdiss.wAICc[1]
fit.av.tnest.SRdiss.ER


#################################################
## FRic independent of species richness
#################################################
colnames(avTraitSRout)
av_fric_lm <- lm(log10(fric + 1e-6) ~ log10(sp_richn), data = avTraitSRout)
summary(av_fric_lm)
linreg.ER(log10(avTraitSRout$sp_richn), log10(avTraitSRout$fric + 1e-6))

avTraitSRout$FRic_resid <- residuals(av_fric_lm)

av_fric_area_resid_lm <- lm(
  FRic_resid ~ larea.x,
  data = avTraitSRout)
summary(av_fric_area_resid_lm)

linreg.ER(avTraitSRout$larea.x, avTraitSRout$FRic_resid)

ggplot(avTraitSRout,
       aes(sp_richn, fric)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm") +
  theme_classic()

# export data
AUS_aves_FRic_residuals <- data.frame(sp_richn = avTraitSRout$sp_richn,
                                      fric = avTraitSRout$fric,
                                      FRic_resid = avTraitSRout$FRic_resid)
head(AUS_aves_FRic_residuals)
write.csv(AUS_aves_FRic_residuals, "AUS_aves_FRic_residuals.csv", row.names = FALSE)


av_fric_full_lm <- lm(
  log10(fric + 1e-6) ~
    log10(sp_richn) +
    larea.x +
    ldistance,
  data = avTraitSRout)

summary(av_fric_full_lm)

anova(av_fric_full_lm)

#################################################
## functional redundancy
#################################################

avTraitSRout$FRic_per_species <-
  avTraitSRout$fric /
  avTraitSRout$sp_richn

av_redundancy_lm <- lm(
  FRic_per_species ~ log10(sp_richn),
  data = avTraitSRout)

summary(av_redundancy_lm)

summary(av_fric_lm)
summary(av_fric_area_resid_lm)
summary(av_redundancy_lm)


# mammals
# scaled logit trait turnover (lBJtu.sc) vs. scaled logit species dissimilarity (ljacc.sc)
head(mam.SRoverlap.tturn.dist.noNA01)
fit.mam.tturn.SRdiss <- lm(lBJtu.sc ~ ljacc.sc, data=mam.SRoverlap.tturn.dist.noNA01)
summary(fit.mam.tturn.SRdiss)

fit.mam.tturn.SRdiss2 <- lm(lBJtu.sc ~ poly(ljacc.sc,2), data=mam.SRoverlap.tturn.dist.noNA01)
summary(fit.mam.tturn.SRdiss2)
plot(mam.SRoverlap.tturn.dist.noNA01$ljacc.sc, mam.SRoverlap.tturn.dist.noNA01$lBJtu.sc, pch=19, cex=0.4, col="lightblue")
x.vec <- seq(min(mam.SRoverlap.tturn.dist.noNA01$ljacc.sc), max(mam.SRoverlap.tturn.dist.noNA01$ljacc.sc), length.out=100)
y.vec <- predict(fit.mam.tturn.SRdiss2, newdata=data.frame(ljacc.sc=x.vec))
lines(x.vec, y.vec, col="red", lwd=3, lty=2)
abline(fit.mam.tturn.SRdiss, col="blue", lwd=3, lty=2)

fit.mam.tturn.SRdiss.AICc <- AICc(fit.mam.tturn.SRdiss, fit.mam.tturn.SRdiss2)
fit.mam.tturn.SRdiss.dAICc <- delta.AIC(fit.mam.tturn.SRdiss.AICc)
fit.mam.tturn.SRdiss.wAICc <- weight.AIC(fit.mam.tturn.SRdiss.dAICc)
fit.mam.tturn.SRdiss.ER <- fit.mam.tturn.SRdiss.wAICc[2]/fit.mam.tturn.SRdiss.wAICc[1]
fit.mam.tturn.SRdiss.ER

# scaled logit trait nestedness (lBJne.sc) vs. scaled logit species dissimilarity (ljacc.sc)
head(mam.SRoverlap.tnest.dist.noNA01)
fit.mam.tnest.SRdiss <- lm(lBJne.sc ~ ljacc.sc, data=mam.SRoverlap.tnest.dist.noNA01)
summary(fit.mam.tnest.SRdiss)

fit.mam.tnest.SRdiss2 <- lm(lBJne.sc ~ poly(ljacc.sc,2), data=mam.SRoverlap.tnest.dist.noNA01)
summary(fit.mam.tnest.SRdiss2)
plot(mam.SRoverlap.tnest.dist.noNA01$ljacc.sc, mam.SRoverlap.tnest.dist.noNA01$lBJne.sc, pch=19, cex=0.4, col="lightblue")
x.vec <- seq(min(mam.SRoverlap.tnest.dist.noNA01$ljacc.sc), max(mam.SRoverlap.tnest.dist.noNA01$ljacc.sc), length.out=100)
y.vec <- predict(fit.mam.tnest.SRdiss2, newdata=data.frame(ljacc.sc=x.vec))
lines(x.vec, y.vec, col="red", lwd=3, lty=2)
abline(fit.mam.tnest.SRdiss, col="blue", lwd=3, lty=2)

fit.mam.tnest.SRdiss.AICc <- AICc(fit.mam.tnest.SRdiss, fit.mam.tnest.SRdiss2)
fit.mam.tnest.SRdiss.dAICc <- delta.AIC(fit.mam.tnest.SRdiss.AICc)
fit.mam.tnest.SRdiss.wAICc <- weight.AIC(fit.mam.tnest.SRdiss.dAICc)
fit.mam.tnest.SRdiss.ER <- fit.mam.tnest.SRdiss.wAICc[2]/fit.mam.tnest.SRdiss.wAICc[1]
fit.mam.tnest.SRdiss.ER


#################################################
## FRic independent of species richness
#################################################

fric_lm <- lm(log10(fric + 1e-6) ~ log10(sp_richn),
              data = ausisles.mamala.traitIndices)
summary(fric_lm)
linreg.ER(log10(ausisles.mamala.traitIndices$sp_richn), log10(ausisles.mamala.traitIndices$fric + 1e-6))

ausisles.mamala.traitIndices$FRic_resid <-
  residuals(fric_lm)

fric_area_resid_lm <- lm(
  FRic_resid ~ log10(area),
  data = ausisles.mamala.traitIndices)
summary(fric_area_resid_lm)
linreg.ER(log10(ausisles.mamala.traitIndices$area), ausisles.mamala.traitIndices$FRic_resid)

ggplot(ausisles.mamala.traitIndices,
       aes(sp_richn, fric)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm") +
  theme_classic()

mam_fric_full_lm <- lm(
  log10(fric + 1e-6) ~
    log10(sp_richn) +
    log10(area) +
    distance,
  data = ausisles.mamala.traitIndices)

summary(mam_fric_full_lm)
anova(mam_fric_full_lm)

# export data
AUS_mammal_FRic_residuals <- data.frame(sp_richn = ausisles.mamala.traitIndices$sp_richn,
                                        fric = ausisles.mamala.traitIndices$fric,
                                        FRic_resid = ausisles.mamala.traitIndices$FRic_resid)
head(AUS_mammal_FRic_residuals)
write.csv(AUS_mammal_FRic_residuals, "AUS_mammal_FRic_residuals.csv", row.names = FALSE)




## reptiles and amphibians
## these suites currently provide island-level functional indices, but not
## pairwise trait-turnover tables; therefore only directly supported
## richness-adjusted functional-diversity relationships are calculated here.
run_herp_other_relationships <- function(suite, taxon, suite_name) {
  if (is.null(suite) || is.null(suite$indices)) {
    return(NULL)
  }

  dat <- suite$indices
  dat <- dat[
    is.finite(dat$fric) &
      is.finite(dat$sp_richn) &
      dat$sp_richn > 0 &
      is.finite(dat$area_2) &
      dat$area_2 > 0 &
      is.finite(dat$distance) &
      dat$distance > 0,
    ,
    drop = FALSE
  ]
  if (nrow(dat) < 3) {
    warning("< 3 usable islands for ", suite_name,
            "; other relationships skipped")
    return(NULL)
  }

  fric_lm <- lm(log10(fric + 1e-6) ~ log10(sp_richn), data = dat)
  dat$FRic_resid <- residuals(fric_lm)
  dat$FRic_per_species <- dat$fric / dat$sp_richn

  area_resid_lm <- lm(
    FRic_resid ~ log10(area_2 / 1e6),
    data = dat
  )
  full_lm <- lm(
    log10(fric + 1e-6) ~
      log10(sp_richn) +
      log10(area_2 / 1e6) +
      log10(distance / 1000),
    data = dat
  )
  redundancy_lm <- lm(
    FRic_per_species ~ log10(sp_richn),
    data = dat
  )

  prefix <- paste0("AUS_", taxon, "_", suite_name)
  write.csv(
    dat[, c("FID", "sp_richn", "fric", "FRic_resid",
            "FRic_per_species", "area_2", "distance")],
    paste0(prefix, "_FRic_relationships.csv"),
    row.names = FALSE
  )
  fric_plot <- ggplot(dat, aes(sp_richn, fric)) +
    geom_point(alpha = 0.4) +
    geom_smooth(method = "lm") +
    theme_classic() +
    xlab("species richness") +
    ylab("functional richness") +
    ggtitle(paste(taxon, suite_name, sep = " - "))
  if (interactive()) {
    print(fric_plot)
  }
  write.csv(
    data.frame(
      taxon = taxon,
      suite = suite_name,
      model = c(
        "FRic_vs_species_richness",
        "richness_adjusted_FRic_vs_area",
        "FRic_vs_species_richness_area_isolation",
        "FRic_per_species_vs_species_richness"
      ),
      r_squared = c(
        summary(fric_lm)$r.squared,
        summary(area_resid_lm)$r.squared,
        summary(full_lm)$r.squared,
        summary(redundancy_lm)$r.squared
      ),
      n = nrow(dat)
    ),
    paste0(prefix, "_FRic_relationship_models.csv"),
    row.names = FALSE
  )

  list(
    data = dat,
    fric_plot = fric_plot,
    fric_lm = fric_lm,
    area_resid_lm = area_resid_lm,
    full_lm = full_lm,
    redundancy_lm = redundancy_lm
  )
}

pool_herp_imputed_area_relationships <- function(
    imputations,
    island_species,
    taxon,
    suite_name,
    trait_columns,
    trait_types,
    output_dir,
    min_species = 3,
    trait_weights = NULL
) {
  if (is.null(imputations) || length(imputations) == 0) {
    warning("No imputations available for ", taxon, " ", suite_name, ".")
    return(NULL)
  }
  results <- lapply(seq_along(imputations), function(i) {
    traits <- imputations[[i]]$traits
    if (taxon == "reptiles" &&
        all(c("reproductive_mode", "reproductive_oviparous",
              "reproductive_ovoviviparous",
              "reproductive_viviparous") %in% names(traits))) {
      mode_columns <- c("reproductive_oviparous",
                        "reproductive_ovoviviparous",
                        "reproductive_viviparous")
      mode_labels <- c("oviparous", "ovoviviparous", "viviparous")
      traits$reproductive_mode <- mode_labels[
        max.col(as.matrix(traits[, mode_columns, drop = FALSE]),
                ties.method = "first")
      ]
    }
    suite <- run_herp_trait_suite(
      taxon = taxon,
      island_species = island_species,
      trait_data = traits,
      trait_columns = trait_columns,
      trait_types = trait_types,
      trait_weights = trait_weights,
      output_dir = output_dir,
      output_prefix = paste0(
        "AUS_", taxon, "_mi", sprintf("%02d", i),
        "_traits_", suite_name
      ),
      min_species = min_species
    )
    if (is.null(suite)) {
      return(NULL)
    }
    relationships <- run_herp_area_difference_relationships(
      suite = suite,
      taxon = taxon,
      suite_name = suite_name,
      output_prefix = paste0(
        "AUS_", taxon, "_mi", sprintf("%02d", i),
        "_", suite_name
      )
    )
    if (is.null(relationships) || is.null(relationships$data)) {
      return(NULL)
    }
    relationships$data$imputation <- i
    relationships$data
  })
  raw <- dplyr::bind_rows(results)
  if (nrow(raw) == 0) {
    warning("No usable imputed turnover/nestedness results for ",
            taxon, " ", suite_name, ".")
    return(NULL)
  }
  pooled <- raw |>
    dplyr::group_by(FID, TargetFID) |>
    dplyr::summarise(
      BJtu = mean(BJtu, na.rm = TRUE),
      BJne = mean(BJne, na.rm = TRUE),
      lBJtu = mean(lBJtu, na.rm = TRUE),
      lBJne = mean(lBJne, na.rm = TRUE),
      labsarea_diff = mean(labsarea_diff, na.rm = TRUE),
      n_imputations = dplyr::n(),
      sd_lBJtu = sd(lBJtu, na.rm = TRUE),
      sd_lBJne = sd(lBJne, na.rm = TRUE),
      .groups = "drop"
    )
  write.csv(
    raw,
    file.path(
      output_dir,
      paste0("AUS_", taxon, "_", suite_name,
             "_turn_nest_AIdiffs_all_imputations.csv")
    ),
    row.names = FALSE
  )
  write.csv(
    pooled,
    file.path(
      output_dir,
      paste0("AUS_", taxon, "_", suite_name,
             "_turn_nest_AIdiffs_pooled.csv")
    ),
    row.names = FALSE
  )
  pooled
}

if (exists("reptile_core") && !is.null(reptile_core)) {
  reptile_core_other_relationships <- run_herp_other_relationships(
    reptile_core, "reptiles", "core"
  )
}
if (exists("reptile_ecology") && !is.null(reptile_ecology)) {
  reptile_ecology_other_relationships <- run_herp_other_relationships(
    reptile_ecology, "reptiles", "ecology"
  )
}
if (exists("amphibian_core") && !is.null(amphibian_core)) {
  amphibian_core_other_relationships <- run_herp_other_relationships(
    amphibian_core, "amphibians", "core"
  )
}
if (exists("amphibian_ecology_suite") && !is.null(amphibian_ecology_suite)) {
  amphibian_ecology_other_relationships <- run_herp_other_relationships(
    amphibian_ecology_suite, "amphibians", "ecology"
  )
}
if (exists("amphibian_morphology_suite") &&
    !is.null(amphibian_morphology_suite)) {
  amphibian_morphology_other_relationships <- run_herp_other_relationships(
    amphibian_morphology_suite, "amphibians", "morphology"
  )
}

# birds: save the same plot and relationship table alongside the herpetofaunal
# outputs.
av_relationship_data <- avTraitSRout[
  is.finite(avTraitSRout$fric) &
    is.finite(avTraitSRout$sp_richn) &
    avTraitSRout$sp_richn > 0 &
    is.finite(avTraitSRout$area_2.x) &
    avTraitSRout$area_2.x > 0 &
    is.finite(avTraitSRout$distance.x) &
    avTraitSRout$distance.x > 0,
  ,
  drop = FALSE
]
av_relationship_data$FRic_resid <- residuals(
  lm(log10(fric + 1e-6) ~ log10(sp_richn), data = av_relationship_data)
)
av_relationship_data$FRic_per_species <-
  av_relationship_data$fric / av_relationship_data$sp_richn
write.csv(
  av_relationship_data[, c("FID", "sp_richn", "fric", "FRic_resid",
                           "FRic_per_species", "area_2.x", "distance.x")],
  "AUS_birds_FRic_relationships.csv",
  row.names = FALSE
)
av_fric_relationship_plot <- ggplot(
  av_relationship_data,
  aes(sp_richn, fric)
) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm") +
  theme_classic() +
  xlab("species richness") +
  ylab("functional richness") +
  ggtitle("birds")
if (interactive()) {
  print(av_fric_relationship_plot)
}


# birds
## trait turnover vs. absolute difference in island area
head(av.turn.nest.AI5)
range(av.turn.nest.AI5$lBJtu)
range(av.turn.nest.AI5$labsarea_diff)

# scale labsarea_diff & lBJtu
av.turn.nest.AI5$labsarea_diff.sc <- scale(av.turn.nest.AI5$labsarea_diff, center=T, scale=T)
av.turn.nest.AI5$lBJtu.sc <- scale(av.turn.nest.AI5$lBJtu, center=T, scale=T)

# plot
av.tturn.Adiff.plot <- ggplot(av.turn.nest.AI5, aes(x=labsarea_diff.sc, y=lBJtu.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled log10 absolute difference in island area") +
  ylab("scaled logit trait turnover") +
  theme_minimal()
av.tturn.Adiff.plot

fit.av.tturn.Adiff <- lm(lBJtu.sc ~ labsarea_diff.sc, data=av.turn.nest.AI5)
summary(fit.av.tturn.Adiff)

## trait nestedness vs. absolute difference in island area
head(av.turn.nest.AI5)
range(av.turn.nest.AI5$lBJne)

# scale labsarea_diff & lBJtu
av.turn.nest.AI5$lBJne.sc <- scale(av.turn.nest.AI5$lBJne, center=T, scale=T)

# plot
av.tnest.Adiff.plot <- ggplot(av.turn.nest.AI5, aes(x=labsarea_diff.sc, y=lBJne.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled log10 absolute difference in island area") +
  ylab("scaled logit trait nestedness") +
  theme_minimal()
av.tnest.Adiff.plot

fit.av.tnest.Adiff <- lm(lBJne.sc ~ labsarea_diff.sc, data=av.turn.nest.AI5)
summary(fit.av.tnest.Adiff)


# mammals
## trait turnover vs. absolute difference in island area
head(mam.turn.nest.AI3)
range(mam.turn.nest.AI3$lBJtu)
range(mam.turn.nest.AI3$labsarea_diff)

# scale labsarea_diff & lBJtu
mam.turn.nest.AI3$labsarea_diff.sc <- scale(mam.turn.nest.AI3$labsarea_diff, center=T, scale=T)
mam.turn.nest.AI3$lBJtu.sc <- scale(mam.turn.nest.AI3$lBJtu, center=T, scale=T)

# plot
mam.tturn.Adiff.plot <- ggplot(mam.turn.nest.AI3, aes(x=labsarea_diff.sc, y=lBJtu.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled log10 absolute difference in island area") +
  ylab("scaled logit trait turnover") +
  theme_minimal()
mam.tturn.Adiff.plot

fit.mam.tturn.Adiff <- lm(lBJtu.sc ~ labsarea_diff.sc, data=mam.turn.nest.AI3)
summary(fit.mam.tturn.Adiff)



## trait nestedness vs. absolute difference in island area
head(mam.turn.nest.AI3)
range(mam.turn.nest.AI3$lBJne)

# scale labsarea_diff & lBJtu
mam.turn.nest.AI3$lBJne.sc <- scale(mam.turn.nest.AI3$lBJne, center=T, scale=T)

# plot
mam.tnest.Adiff.plot <- ggplot(mam.turn.nest.AI3, aes(x=labsarea_diff.sc, y=lBJne.sc)) +
  geom_point() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="lm", formula = y ~ poly(x, 2), se=T, color = "red") +
  xlab("scaled log10 absolute difference in island area") +
  ylab("scaled logit trait nestedness") +
  theme_minimal()
mam.tnest.Adiff.plot

fit.mam.tnest.Adiff <- lm(lBJne.sc ~ labsarea_diff.sc, data=mam.turn.nest.AI3)
summary(fit.mam.tnest.Adiff)


## reptiles and amphibians
run_herp_area_difference_relationships <- function(
    suite,
    taxon,
    suite_name,
    output_prefix = paste0("AUS_", taxon, "_", suite_name)
) {
  if (is.null(suite) || is.null(suite$presence) || is.null(suite$quality)) {
    return(NULL)
  }
  coordinates <- suite$quality$details_fspaces$sp_pc_coord
  presence <- suite$presence
  common_species <- intersect(colnames(presence), row.names(coordinates))
  presence <- presence[, common_species, drop = FALSE]
  coordinates <- coordinates[common_species, , drop = FALSE]
  present_species <- colSums(presence) > 0
  presence <- presence[, present_species, drop = FALSE]
  coordinates <- coordinates[colnames(presence), , drop = FALSE]
  if (ncol(presence) < 3) {
    warning("Fewer than three species occur in the islands retained for ",
            taxon, " ", suite_name, " functional beta-diversity.")
    return(NULL)
  }
  variable_axes <- apply(
    coordinates,
    2,
    function(x) all(is.finite(x)) && is.finite(sd(x)) && sd(x) > 0
  )
  coordinates <- coordinates[, variable_axes, drop = FALSE]
  n_axes <- min(3, ncol(coordinates))
  if (n_axes < 2) {
    warning("insufficient functional data for ", taxon, " ", suite_name,
            " area-difference relationships.")
    return(NULL)
  }
  presence <- presence[rowSums(presence) > n_axes, , drop = FALSE]
  if (nrow(presence) < 2) {
    warning(
      "Fewer than two islands contain more than ", n_axes,
      " complete species for ", taxon, " ", suite_name,
      " area-difference relationships."
    )
    return(NULL)
  }
  axes <- paste0("PC", seq_len(n_axes))
  beta <- tryCatch(
    mFD::beta.fd.multidim(
      sp_faxes_coord = coordinates[, axes, drop = FALSE],
      asb_sp_occ = presence,
      beta_family = "Jaccard",
      details_returned = FALSE,
      betapart_chullopt = list(conv1 = "QJ", conv2 = "TR")
    ),
    error = function(err) {
      warning("Functional beta-diversity failed for ", taxon, " ",
              suite_name, ": ", conditionMessage(err))
      NULL
    }
  )
  if (is.null(beta)) {
    return(NULL)
  }

  pairwise_matrix_to_data <- function(x, value_name) {
    x <- as.matrix(x)
    pairs <- which(lower.tri(x), arr.ind = TRUE)
    data.frame(
      FID = as.integer(sub("^traits_", "", rownames(x)[pairs[, 1]])),
      TargetFID = as.integer(sub("^traits_", "", colnames(x)[pairs[, 2]])),
      value = x[pairs],
      stringsAsFactors = FALSE
    ) |>
      setNames(c("FID", "TargetFID", value_name))
  }
  turnover <- pairwise_matrix_to_data(
    beta$pairasb_fbd_indices$jac_turn, "BJtu"
  )
  nestedness <- pairwise_matrix_to_data(
    beta$pairasb_fbd_indices$jac_nest, "BJne"
  )
  dat <- merge(turnover, nestedness, by = c("FID", "TargetFID"))
  area <- ausisldatcorr[, c("FID", "area_2")]
  names(area) <- c("FID", "area_1")
  dat <- merge(dat, area, by = "FID", all.x = TRUE)
  names(area) <- c("TargetFID", "area_2")
  dat <- merge(dat, area, by = "TargetFID", all.x = TRUE)
  dat$lBJtu <- logit(dat$BJtu)
  dat$lBJne <- logit(dat$BJne)
  dat$labsarea_diff <- log10(abs(dat$area_1 - dat$area_2) / 1e6)
  dat$usable_for_model <- is.finite(dat$lBJtu) &
    is.finite(dat$lBJne) &
    is.finite(dat$labsarea_diff)
  relationship_repo_dir <- Sys.getenv(
    "AUS_ISL_REPO_DIR",
    unset = repo_start_dir
  )
  if (!file.exists(file.path(relationship_repo_dir, "scripts",
                              "islbiogeogrtraits.R"))) {
    relationship_repo_dir <-
      "/Users/brad0317/Documents/GitHub/AusIslBiogeogrTraits"
  }
  relationship_output_dir <- file.path(relationship_repo_dir, "out")
  dir.create(
    relationship_output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  write.csv(
    dat,
    file.path(
      relationship_output_dir,
      paste0(output_prefix, "_turn_nest_AIdiffs.csv")
    ),
    row.names = FALSE
  )
  model_dat <- dat[dat$usable_for_model, , drop = FALSE]
  if (nrow(model_dat) < 3) {
    warning("< 3 usable pairs for ", taxon, " ", suite_name,
            " area-difference relationships; raw pairwise results exported")
    return(list(data = dat))
  }
  model_dat$labsarea_diff.sc <- as.numeric(scale(model_dat$labsarea_diff))
  model_dat$lBJtu.sc <- as.numeric(scale(model_dat$lBJtu))
  model_dat$lBJne.sc <- as.numeric(scale(model_dat$lBJne))

  turnover_plot <- ggplot(model_dat, aes(labsarea_diff.sc, lBJtu.sc)) +
    geom_point() +
    geom_smooth(method = "lm", se = TRUE, colour = "blue") +
    xlab("scaled log10 absolute difference in island area") +
    ylab("scaled logit trait turnover") +
    theme_minimal()
  nestedness_plot <- ggplot(model_dat, aes(labsarea_diff.sc, lBJne.sc)) +
    geom_point() +
    geom_smooth(method = "lm", se = TRUE, colour = "blue") +
    xlab("scaled log10 absolute difference in island area") +
    ylab("scaled logit trait nestedness") +
    theme_minimal()
  if (interactive()) {
    print(turnover_plot)
    print(nestedness_plot)
  }

  list(
    data = model_dat,
    turnover_plot = turnover_plot,
    nestedness_plot = nestedness_plot,
    turnover_fit = lm(lBJtu.sc ~ labsarea_diff.sc, data = model_dat),
    nestedness_fit = lm(lBJne.sc ~ labsarea_diff.sc, data = model_dat)
  )
}

if (exists("reptile_all") && !is.null(reptile_all)) {
  reptile_all_area_relationships <- run_herp_area_difference_relationships(
    reptile_all, "reptiles", "all"
  )
}
if (exists("amphibian_all") && !is.null(amphibian_all)) {
  amphibian_all_area_relationships <-
    run_herp_area_difference_relationships(
      amphibian_all, "amphibians", "all"
    )
}

herp_mi_output_dir <- file.path(repo_start_dir, "out")
dir.create(herp_mi_output_dir, recursive = TRUE, showWarnings = FALSE)

relationship_repo_dir <- Sys.getenv(
  "AUS_ISL_REPO_DIR",
  unset = repo_start_dir
)
if (!file.exists(file.path(relationship_repo_dir, "scripts",
                            "islbiogeogrtraits.R"))) {
  relationship_repo_dir <-
    "/Users/brad0317/Documents/GitHub/AusIslBiogeogrTraits"
}
relationship_output_dir <- file.path(relationship_repo_dir, "out")
dir.create(relationship_output_dir, recursive = TRUE, showWarnings = FALSE)
herp_relationship_specs <- data.frame(
  taxon = c("reptiles", "amphibians"),
  suite = c("all", "all"),
  object = c("reptile_all_area_relationships",
             "amphibian_all_area_relationships"),
  stringsAsFactors = FALSE
)
herp_relationship_status <- do.call(
  rbind,
  lapply(seq_len(nrow(herp_relationship_specs)), function(i) {
    object <- herp_relationship_specs$object[i]
    available <- exists(object, inherits = TRUE)
    result <- if (available) get(object, inherits = TRUE) else NULL
    data.frame(
      taxon = herp_relationship_specs$taxon[i],
      suite = herp_relationship_specs$suite[i],
      object = object,
      available = available,
      exported = !is.null(result) && !is.null(result$data),
      reason = if (!available) {
        "suite was not created in the current R session"
      } else if (is.null(result)) {
        "functional beta-diversity was not estimable; see warning"
      } else {
        "exported"
      },
      stringsAsFactors = FALSE
    )
  })
)
write.csv(
  herp_relationship_status,
  file.path(relationship_output_dir, "AUS_herp_AIdiffs_status.csv"),
  row.names = FALSE
)

# averaged combined-trait turnover and nestedness versus absolute island-area
# difference, matching the corresponding bird and mammal analyses above.
if (exists("reptile_all_area_relationships") &&
    !is.null(reptile_all_area_relationships$data)) {
  reptile.turn.nest.AIdiff <-
    reptile_all_area_relationships$data
  reptile.turn.nest.AIdiff$labsarea_diff.sc <-
    as.numeric(scale(reptile.turn.nest.AIdiff$labsarea_diff))
  reptile.turn.nest.AIdiff$lBJtu.sc <-
    as.numeric(scale(reptile.turn.nest.AIdiff$lBJtu))
  reptile.turn.nest.AIdiff$lBJne.sc <-
    as.numeric(scale(reptile.turn.nest.AIdiff$lBJne))

  reptile.tturn.Adiff.plot <-
    ggplot(reptile.turn.nest.AIdiff,
           aes(x = labsarea_diff.sc, y = lBJtu.sc)) +
    geom_point(col="green") +
    geom_smooth(method = "lm", se = TRUE, colour = "black") +
    xlab("scaled log10 absolute difference in island area") +
    ylab("scaled logit trait turnover") +
    ggtitle("reptiles") +
    theme_minimal()
  reptile.tnest.Adiff.plot <-
    ggplot(reptile.turn.nest.AIdiff,
           aes(x = labsarea_diff.sc, y = lBJne.sc)) +
    geom_point(col="green") +
    geom_smooth(method = "lm", se = TRUE, colour = "black") +
    xlab("scaled log10 absolute difference in island area") +
    ylab("scaled logit trait nestedness") +
    ggtitle("reptiles") +
    theme_minimal()
  fit.reptile.tturn.Adiff <-
    lm(lBJtu.sc ~ labsarea_diff.sc, data = reptile.turn.nest.AIdiff)
  fit.reptile.tnest.Adiff <-
    lm(lBJne.sc ~ labsarea_diff.sc, data = reptile.turn.nest.AIdiff)
  if (interactive()) {
    print(reptile.tturn.Adiff.plot)
    print(reptile.tnest.Adiff.plot)
    print(summary(fit.reptile.tturn.Adiff))
    print(summary(fit.reptile.tnest.Adiff))
  }
}

if (exists("amphibian_all_area_relationships") &&
    !is.null(amphibian_all_area_relationships$data)) {
  amphibian.turn.nest.AIdiff <-
    amphibian_all_area_relationships$data
  amphibian.turn.nest.AIdiff$labsarea_diff.sc <-
    as.numeric(scale(amphibian.turn.nest.AIdiff$labsarea_diff))
  amphibian.turn.nest.AIdiff$lBJtu.sc <-
    as.numeric(scale(amphibian.turn.nest.AIdiff$lBJtu))
  amphibian.turn.nest.AIdiff$lBJne.sc <-
    as.numeric(scale(amphibian.turn.nest.AIdiff$lBJne))

  amphibian.tturn.Adiff.plot <-
    ggplot(amphibian.turn.nest.AIdiff,
           aes(x = labsarea_diff.sc, y = lBJtu.sc)) +
    geom_point(col="brown") +
    geom_smooth(method = "lm", se = TRUE, colour = "black") +
    xlab("scaled log10 absolute difference in island area") +
    ylab("scaled logit trait turnover") +
    ggtitle("amphibians") +
    theme_minimal()
  amphibian.tnest.Adiff.plot <-
    ggplot(amphibian.turn.nest.AIdiff,
           aes(x = labsarea_diff.sc, y = lBJne.sc)) +
    geom_point(col="brown") +
    geom_smooth(method = "lm", se = TRUE, colour = "black") +
    xlab("scaled log10 absolute difference in island area") +
    ylab("scaled logit trait nestedness") +
    ggtitle("amphibians") +
    theme_minimal()
  fit.amphibian.tturn.Adiff <-
    lm(lBJtu.sc ~ labsarea_diff.sc, data = amphibian.turn.nest.AIdiff)
  fit.amphibian.tnest.Adiff <-
    lm(lBJne.sc ~ labsarea_diff.sc, data = amphibian.turn.nest.AIdiff)
  if (interactive()) {
    print(amphibian.tturn.Adiff.plot)
    print(amphibian.tnest.Adiff.plot)
    print(summary(fit.amphibian.tturn.Adiff))
    print(summary(fit.amphibian.tnest.Adiff))
  }
}


## turnover/nestedness distance between islands
# birds
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.turn.dist.imp <- read.csv("av_turnover_dist.csv", header=T)

write.csv(av.turn.dist.imp, file.path(
  relationship_output_dir, "AUS_birds_turn_dist.csv"), row.names = FALSE)

av.turn.dist.plot <- ggplot(av.turn.dist.imp, aes(x=distkm, y=logit(BJtu))) +
  geom_point(col="red") +
  geom_smooth(method="lm", se=T, color="black") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
av.turn.dist.plot

head(av.turn.dist.imp)
av.turn.dist.imp$distkm.sc <- scale(av.turn.dist.imp$distkm, center=T, scale=T)
av.turn.dist.fit <- lm(lBJtu.sc ~ distkm.sc, data=av.turn.dist.imp)
summary(av.turn.dist.fit)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
av.nest.dist.imp <- read.csv("av_nestedness_dist.csv", header=T)

write.csv(av.nest.dist.imp, file.path(
  relationship_output_dir, "AUS_birds_nest_dist.csv"), row.names = FALSE)

av.nest.dist.plot <- ggplot(av.nest.dist.imp, aes(x=distkm, y=logit(BJne))) +
  geom_point(col="red") +
  geom_smooth(method="lm", se=T, color="black") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
av.nest.dist.plot

head(av.nest.dist.imp)
av.nest.dist.imp$distkm.sc <- scale(av.nest.dist.imp$distkm, center=T, scale=T)
av.nest.dist.fit <- lm(lBJne.sc ~ distkm.sc, data=av.nest.dist.imp)
summary(av.nest.dist.fit)

# mammals
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam.turn.dist.imp <- read.csv("mam_turnover_dist.csv", header=T)
head(mam.turn.dist.imp)

write.csv(mam.turn.dist.imp, file.path(
  relationship_output_dir, "AUS_mammals_turn_dist.csv"), row.names = FALSE)

mam.turn.dist.plot <- ggplot(mam.turn.dist.imp, aes(x=distkm, y=logit(BJtu))) +
  geom_point(col="blue") +
  geom_smooth(method="lm", se=T, color="black") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard turnover") +
  theme_minimal()
mam.turn.dist.plot

mam.turn.dist.imp$distkm.sc <- scale(mam.turn.dist.imp$distkm, center=T, scale=T)
mam.turn.dist.fit <- lm(lBJtu.sc ~ distkm.sc, data=mam.turn.dist.imp)
summary(mam.turn.dist.fit)

setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
mam.nest.dist.imp <- read.csv("mam_nestedness_dist.csv", header=T)
head(mam.nest.dist.imp)

write.csv(mam.nest.dist.imp, file.path(
  relationship_output_dir, "AUS_mammals_nest_dist.csv"), row.names = FALSE)

mam.nest.dist.plot <- ggplot(mam.nest.dist.imp, aes(x=distkm, y=logit(BJne))) +
  geom_point(col="blue") +
  geom_smooth(method="lm", se=T, color="black") +
  #geom_smooth(method="gam", se=T, color="red") +
  #scale_x_log10() +
  xlab("straight-line distance between islands (km)") +
  ylab("logit trait Jaccard nestedness") +
  theme_minimal()
mam.nest.dist.plot

mam.nest.dist.imp$distkm.sc <- scale(mam.nest.dist.imp$distkm, center=T, scale=T)
mam.nest.dist.fit <- lm(lBJne.sc ~ distkm.sc, data=mam.nest.dist.imp)
summary(mam.nest.dist.fit)

# averaged combined-trait turnover and nestedness versus straight-line
# distance between island pairs.
herp_distance_relationship_data <- function(relationships, taxon) {
  if (is.null(relationships) || is.null(relationships$data)) {
    return(NULL)
  }
  dat <- relationships$data
  pair_distance <- if (exists("isldistbtw", inherits = TRUE)) {
    get("isldistbtw", inherits = TRUE)
  } else {
    distance_path <- file.path(
      relationship_repo_dir, "out", "ausislands_centroid_distMat.csv"
    )
    if (!file.exists(distance_path)) {
      warning("Centroid-distance table is unavailable for ", taxon, ".")
      return(NULL)
    }
    read.csv(distance_path, stringsAsFactors = FALSE)
  }
  if (all(c("InputID", "TargetID", "Distance") %in% names(pair_distance))) {
    pair_distance <- pair_distance[, c("InputID", "TargetID", "Distance")]
    names(pair_distance) <- c("FID", "TargetFID", "distance")
  } else if (all(c("FID", "FID_2", "distance") %in% names(pair_distance))) {
    pair_distance <- pair_distance[, c("FID", "FID_2", "distance")]
    names(pair_distance) <- c("FID", "TargetFID", "distance")
  } else {
    warning("Centroid-distance table has unexpected columns for ", taxon, ".")
    return(NULL)
  }
  dat$FID <- as.integer(dat$FID)
  dat$TargetFID <- as.integer(dat$TargetFID)
  pair_distance$FID <- as.integer(pair_distance$FID)
  pair_distance$TargetFID <- as.integer(pair_distance$TargetFID)
  direct_key <- paste(dat$FID, dat$TargetFID, sep = "_")
  reverse_key <- paste(dat$TargetFID, dat$FID, sep = "_")
  distance_keys <- paste(
    pair_distance$FID, pair_distance$TargetFID, sep = "_"
  )
  reverse_distance_keys <- paste(
    pair_distance$TargetFID, pair_distance$FID, sep = "_"
  )
  dat$distance <- pair_distance$distance[
    match(direct_key, distance_keys)
  ]
  missing_distance <- !is.finite(dat$distance)
  dat$distance[missing_distance] <- pair_distance$distance[
    match(reverse_key[missing_distance], reverse_distance_keys)
  ]
  dat$distkm <- dat$distance / 1000
  dat <- dat[is.finite(dat$distkm) &
             is.finite(dat$lBJtu) &
             is.finite(dat$lBJne), , drop = FALSE]
  if (nrow(dat) < 3) {
    warning("Fewer than three usable distance pairs for ", taxon, ".")
    return(NULL)
  }
  write.csv(
    dat,
    file.path(
      relationship_output_dir,
      paste0("AUS_", taxon, "_all_turn_nest_dist.csv")
    ),
    row.names = FALSE
  )
  dat
}

reptile.turn.dist.imp <- herp_distance_relationship_data(
  reptile_all_area_relationships,
  "reptiles"
)
write.csv(reptile.turn.dist.imp, file.path(
  relationship_output_dir, "AUS_reptiles_all_turn_nest_dist.csv"), row.names = FALSE)

if (!is.null(reptile.turn.dist.imp)) {
  reptile.turn.dist.imp$distkm.sc <-
    as.numeric(scale(reptile.turn.dist.imp$distkm))
  reptile.turn.dist.imp$lBJtu.sc <-
    as.numeric(scale(reptile.turn.dist.imp$lBJtu))
  reptile.turn.dist.imp$lBJne.sc <-
    as.numeric(scale(reptile.turn.dist.imp$lBJne))
  reptile.turn.dist.plot <-
    ggplot(reptile.turn.dist.imp, aes(x = distkm, y = lBJtu)) +
    geom_point(col="green") +
    geom_smooth(method = "lm", se = TRUE, colour = "blue") +
    xlab("straight-line distance between islands (km)") +
    ylab("logit trait Jaccard turnover") +
    ggtitle("reptiles") +
    theme_minimal()
  reptile.nest.dist.plot <-
    ggplot(reptile.turn.dist.imp, aes(x = distkm, y = lBJne)) +
    geom_point(col="green") +
    geom_smooth(method = "lm", se = TRUE, colour = "blue") +
    xlab("straight-line distance between islands (km)") +
    ylab("logit trait Jaccard nestedness") +
    ggtitle("reptiles") +
    theme_minimal()
  reptile.turn.dist.fit <-
    lm(lBJtu.sc ~ distkm.sc, data = reptile.turn.dist.imp)
  reptile.nest.dist.fit <-
    lm(lBJne.sc ~ distkm.sc, data = reptile.turn.dist.imp)
  if (interactive()) {
    print(reptile.turn.dist.plot)
    print(reptile.nest.dist.plot)
    print(summary(reptile.turn.dist.fit))
    print(summary(reptile.nest.dist.fit))
  }
}

amphibian.turn.dist.imp <- herp_distance_relationship_data(
  amphibian_all_area_relationships,
  "amphibians"
)
write.csv(amphibian.turn.dist.imp, file.path(
  relationship_output_dir, "AUS_amphibians_all_turn_nest_dist.csv"), row.names = FALSE)

if (!is.null(amphibian.turn.dist.imp)) {
  amphibian.turn.dist.imp$distkm.sc <-
    as.numeric(scale(amphibian.turn.dist.imp$distkm))
  amphibian.turn.dist.imp$lBJtu.sc <-
    as.numeric(scale(amphibian.turn.dist.imp$lBJtu))
  amphibian.turn.dist.imp$lBJne.sc <-
    as.numeric(scale(amphibian.turn.dist.imp$lBJne))
  amphibian.turn.dist.plot <-
    ggplot(amphibian.turn.dist.imp, aes(x = distkm, y = lBJtu)) +
    geom_point(col="brown") +
    geom_smooth(method = "lm", se = TRUE, colour = "blue") +
    xlab("straight-line distance between islands (km)") +
    ylab("logit trait Jaccard turnover") +
    ggtitle("amphibians") +
    theme_minimal()
  amphibian.nest.dist.plot <-
    ggplot(amphibian.turn.dist.imp, aes(x = distkm, y = lBJne)) +
    geom_point(col="brown") +
    geom_smooth(method = "lm", se = TRUE, colour = "blue") +
    xlab("straight-line distance between islands (km)") +
    ylab("logit trait Jaccard nestedness") +
    ggtitle("amphibians") +
    theme_minimal()
  amphibian.turn.dist.fit <-
    lm(lBJtu.sc ~ distkm.sc, data = amphibian.turn.dist.imp)
  amphibian.nest.dist.fit <-
    lm(lBJne.sc ~ distkm.sc, data = amphibian.turn.dist.imp)
  if (interactive()) {
    print(amphibian.turn.dist.plot)
    print(amphibian.nest.dist.plot)
    print(summary(amphibian.turn.dist.fit))
    print(summary(amphibian.nest.dist.fit))
  }
}


## merge LL with AusIslalaNoZero.NoDups.csv
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
ALAge1spp_island_data <- read.csv("AusIslalaNoZero.NoDups.csv", header=T)
head(ALAge1spp_island_data)

head(ausIslalaNoZero.NoDupsLL)
FIDLL <- ausIslalaNoZero.NoDupsLL[,c("FID","lon","lat")]
head(FIDLL)

# merge
ALAge1spp_island_data_LL <- merge(ALAge1spp_island_data, FIDLL, by="FID", all.x=T)
dim(ALAge1spp_island_data_LL)
head(ALAge1spp_island_data_LL)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(ALAge1spp_island_data_LL, "AusIslalaNoZero.NoDups.LL.csv", row.names=F)

# birds
head(ALAge1spp_island_data_LL)
latSRav.dat <- na.omit(ALAge1spp_island_data_LL[,c("lat","avSR")])
latSRav.dat <- subset(latSRav.dat, avSR > 0) # remove rows with avSR = 0
head(latSRav.dat)
latSRav.dat$lavSR.sc <- scale(log(latSRav.dat$avSR), center=T, scale=T)
head(latSRav.dat)
latSRav.fit <- lm(lavSR.sc ~ lat, data=latSRav.dat)
summary(latSRav.fit)
plot(latSRav.dat$lat, latSRav.dat$lavSR.sc, xlab="latitude", ylab="log SR", pch=19, cex=0.6)
abline(latSRav.fit, col="red", lwd=3, lty=2)

# mammals
head(ALAge1spp_island_data_LL)
latSRmam.dat <- na.omit(ALAge1spp_island_data_LL[,c("lat","mamSR")])
latSRmam.dat <- subset(latSRmam.dat, mamSR > 0) # remove rows with mamSR = 0
head(latSRmam.dat)
latSRmam.dat$lmamSR.sc <- scale(log(latSRmam.dat$mamSR), center=T, scale=T)
head(latSRmam.dat)
latSRmam.fit <- lm(lmamSR.sc ~ lat, data=latSRmam.dat)
summary(latSRmam.fit)
plot(latSRmam.dat$lat, latSRmam.dat$lmamSR.sc, xlab="latitude", ylab="log SR", pch=19, cex=0.6)
abline(latSRmam.fit, col="red", lwd=3, lty=2)

# reptiles
head(ALAge1spp_island_data_LL)
latSRrept.dat <- na.omit(ALAge1spp_island_data_LL[,c("lat","reptSR")])
latSRrept.dat <- subset(latSRrept.dat, reptSR > 0) # remove rows with reptSR = 0
head(latSRrept.dat)
latSRrept.dat$lreptSR.sc <- scale(log(latSRrept.dat$reptSR), center=T, scale=T)
head(latSRrept.dat)
latSRrept.fit <- lm(lreptSR.sc ~ lat, data=latSRrept.dat)
summary(latSRrept.fit)
plot(latSRrept.dat$lat, latSRrept.dat$lreptSR.sc, xlab="latitude", ylab="log SR", pch=19, cex=0.6)
abline(latSRrept.fit, col="red", lwd=3, lty=2)

# amphibians
head(ALAge1spp_island_data_LL)
latSRamph.dat <- na.omit(ALAge1spp_island_data_LL[,c("lat","amphSR")])
latSRamph.dat <- subset(latSRamph.dat, amphSR > 0) # remove rows with amphSR = 0
head(latSRamph.dat)
latSRamph.dat$lamphSR.sc <- scale(log(latSRamph.dat$amphSR), center=T, scale=T)
head(latSRamph.dat)
latSRamph.fit <- lm(lamphSR.sc ~ lat, data=latSRamph.dat)
summary(latSRamph.fit)
plot(latSRamph.dat$lat, latSRamph.dat$lamphSR.sc, xlab="latitude", ylab="log SR", pch=19, cex=0.6)
abline(latSRamph.fit, col="red", lwd=3, lty=2)

## all species
head(ALAge1spp_island_data_LL)
latSRtot.dat <- na.omit(ALAge1spp_island_data_LL[,c("lat","totSR")])
latSRtot.dat <- subset(latSRtot.dat, totSR > 0) # remove rows with totSR = 0
head(latSRtot.dat)
latSRtot.dat$ltotSR.sc <- scale(log(latSRtot.dat$totSR), center=T, scale=T)
head(latSRtot.dat)
latSRtot.fit <- lm(ltotSR.sc ~ lat, data=latSRtot.dat)
summary(latSRtot.fit)
plot(latSRtot.dat$lat, latSRtot.dat$ltotSR.sc, xlab="latitude", ylab="log SR", pch=19, cex=0.6)
abline(latSRtot.fit, col="red", lwd=3, lty=2)


## plot island size versus latitude in ggplot2
head(ALAge1spp_island_data_LL)
ALAge1spp_island_data_LL$areakm2 <- ALAge1spp_island_data_LL$area_2.x/1e6
islandA.lat.plot <- ggplot(ALAge1spp_island_data_LL, aes(x=lat, y=areakm2)) +
  geom_point() +
  scale_y_log10() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  xlab("latitude") +
  ylab("island area (km2)") +
  theme_minimal()
islandA.lat.plot

islandA.lat.fit <- lm(log10(areakm2) ~ lat, data=ALAge1spp_island_data_LL)
summary(islandA.lat.fit)
linreg.ER(ALAge1spp_island_data_LL$lat, log10(ALAge1spp_island_data_LL$areakm2))

lat.vec <- seq(min(ALAge1spp_island_data_LL$lat, na.rm=T), max(ALAge1spp_island_data_LL$lat, na.rm=T), length.out=100)
y.vec <- 10^predict(islandA.lat.fit, newdata=data.frame(lat=lat.vec), interval="confidence")


islandA.pred <- data.frame(lat=lat.vec, areakm2med=y.vec[,1], areakm2up=y.vec[,3], areakm2low=y.vec[,2])
head(islandA.pred)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(islandA.pred, "islandA_lat_pred.csv", row.names=F)


## merge centroid coordinates with island area (full sample)
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
islcentroids <- read.csv("ausislcentroids.csv", header=T)
islareas <- read.csv("ausislareas.csv", header=T)
head(islcentroids)
head(islareas)

# merge
islcentroids_areas <- merge(islcentroids, islareas, by="FID", all.x=T)
dim(islcentroids_areas)
head(islcentroids_areas)
islcentroids_areas$areakm2 <- islcentroids_areas$area_2/1e6
head(islcentroids_areas)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(islcentroids_areas, "ausislcentroids_areas.csv", row.names=F)

# plot area vs. latitude with ggplot2
islandA.lat.plot2 <- ggplot(islcentroids_areas, aes(x=ycoord_2, y=areakm2)) +
  geom_point() +
  scale_y_log10() +
  geom_smooth(method="lm", se=T, color="blue") +
  #geom_smooth(method="gam", se=T, color="red") +
  xlab("latitude") +
  ylab("island area (km2)") +
  theme_minimal()
islandA.lat.plot2

islandA.lat.fit2 <- lm(log10(areakm2) ~ ycoord_2, data=islcentroids_areas)
summary(islandA.lat.fit2)
linreg.ER(islcentroids_areas$ycoord_2, log10(islcentroids_areas$areakm2))

lat.vec2 <- seq(min(islcentroids_areas$ycoord_2, na.rm=T), max(islcentroids_areas$ycoord_2, na.rm=T), length.out=100)
y.vec2 <- 10^predict(islandA.lat.fit2, newdata=data.frame(ycoord_2=lat.vec2), interval="confidence")

islandA.pred2 <- data.frame(lat=lat.vec2, areakm2med=y.vec2[,1], areakm2up=y.vec2[,3], areakm2low=y.vec2[,2])
head(islandA.pred2)

# export
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/out")
write.csv(islandA.pred2, "islandA_lat_pred2.csv", row.names=F)


## plot overlapping probability density functions for island area
head(ALAge1spp_island_data_LL)
islandA.dens.plot <- ggplot(ALAge1spp_island_data_LL, aes(x=areakm2)) +
  geom_density(fill="lightblue", alpha=0.5) +
  scale_x_log10(breaks=c(0.00001,0.0001,0.001,0.01,0.1,1,10,100,1000),
                labels=c("0.00001","0.0001","0.001","0.01","0.1","1","10","100","1000")) +
  xlab(expression(paste("island area (km" ^2,")"))) +
  ylab("density") +
  theme(axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 12))
islandA.dens.plot


head(islcentroids_areas)
islandA.dens.plot2 <- ggplot(islcentroids_areas, aes(x=areakm2)) +
  geom_density(fill="lightgreen", alpha=0.5) +
  scale_x_log10(breaks=c(0.00001,0.0001,0.001,0.01,0.1,1,10,100,1000),
                labels=c("0.00001","0.0001","0.001","0.01","0.1","1","10","100","1000")) +
  xlab(expression(paste("island area (km" ^2,")"))) +
  ylab("density") +
  theme(axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 12))
islandA.dens.plot2

# overlay
islandA.dens.plot + 
  geom_density(data=islcentroids_areas, aes(x=areakm2), fill="lightgreen", alpha=0.5)

# add vertical lines for median and mean
options(scipen = 999)
islandA.dens.plot + 
  geom_density(data=islcentroids_areas, aes(x=areakm2), fill="lightgreen", alpha=0.5) +
  geom_vline(aes(xintercept=median(islcentroids_areas$areakm2, na.rm=T)), color="darkgreen", linetype="dashed", size=1) +
  geom_vline(aes(xintercept=median(ALAge1spp_island_data_LL$areakm2, na.rm=T)), color="darkblue", linetype="dashed", size=1) +
  annotate("text", x=median(islcentroids_areas$areakm2, na.rm=T), y=0.15, label="median all islands", color="darkgreen", angle=90, vjust=-0.5, size=5) +
  annotate("text", x=median(ALAge1spp_island_data_LL$areakm2, na.rm=T), y=0.12, label="median ALA-sampled islands", color="darkblue", angle=90, vjust=-0.5, size=5)


############################################################
## Supplementary figure:
## Total Jaccard dissimilarity, turnover, and nestedness
## as functions of inter-island distance by taxon
############################################################



############################################################
## 1. Prepare presence-absence matrices
############################################################
prep_pa_matrix <- function(df, id_col = "FID") {
  
  ids <- df[[id_col]]
  
  mat <- as.matrix(df[, setdiff(names(df), id_col)])
  mat <- (mat > 0) * 1
  mat[is.na(mat)] <- 0
  
  rownames(mat) <- as.character(ids)
  
  keep_rows <- rowSums(mat) > 0
  mat <- mat[keep_rows, , drop = FALSE]
  
  return(mat)
}

av_pa   <- prep_pa_matrix(av_pres_mat_df_noZero,   id_col = "FID")
mam_pa  <- prep_pa_matrix(mam_pres_mat_df_noZero,  id_col = "FID")
rept_pa <- prep_pa_matrix(rept_pres_mat_df_noZero, id_col = "FID")
amph_pa <- prep_pa_matrix(amph_pres_mat_df_noZero, id_col = "FID")


############################################################
## 2. Prepare pairwise inter-island distance data
############################################################
prepare_distance_pairs <- function(dist_df,
                                   id1_col = "InputID",
                                   id2_col = "TargetID",
                                   distance_col = "Distance",
                                   distance_divisor = 1000) {
  
  out <- dist_df %>%
    mutate(
      island_j_raw = as.character(.data[[id1_col]]),
      island_k_raw = as.character(.data[[id2_col]]),
      island_1 = pmin(island_j_raw, island_k_raw),
      island_2 = pmax(island_j_raw, island_k_raw),
      distance = as.numeric(.data[[distance_col]]) / distance_divisor
    ) %>%
    select(island_1, island_2, distance) %>%
    filter(!is.na(distance), distance > 0) %>%
    distinct(island_1, island_2, .keep_all = TRUE)
  
  return(out)
}

isldistbtw_long <- prepare_distance_pairs(
  dist_df = isldistbtw,
  id1_col = "InputID",
  id2_col = "TargetID",
  distance_col = "Distance",
  distance_divisor = 1000
)


############################################################
## 3. Calculate beta components and join distances
############################################################
make_beta_component_long <- function(pa_mat,
                                     dist_long,
                                     taxon) {
  
  bp <- betapart::beta.pair(pa_mat, index.family = "jaccard")
  
  beta_jac <- as.matrix(bp$beta.jac)
  beta_jtu <- as.matrix(bp$beta.jtu)
  beta_jne <- as.matrix(bp$beta.jne)
  
  upper_idx <- upper.tri(beta_jac)
  
  out <- tibble(
    taxon = taxon,
    island_j_raw = rownames(beta_jac)[row(beta_jac)[upper_idx]],
    island_k_raw = colnames(beta_jac)[col(beta_jac)[upper_idx]],
    `total Jaccard` = as.numeric(beta_jac[upper_idx]),
    turnover = as.numeric(beta_jtu[upper_idx]),
    nestedness = as.numeric(beta_jne[upper_idx])
  ) %>%
    mutate(
      island_j_raw = as.character(island_j_raw),
      island_k_raw = as.character(island_k_raw),
      island_1 = pmin(island_j_raw, island_k_raw),
      island_2 = pmax(island_j_raw, island_k_raw)
    ) %>%
    left_join(dist_long, by = c("island_1", "island_2")) %>%
    pivot_longer(
      cols = c(`total Jaccard`, turnover, nestedness),
      names_to = "component",
      values_to = "value"
    ) %>%
    mutate(
      taxon = dplyr::recode(
        taxon,
        "Birds" = "birds",
        "Mammals" = "mammals",
        "Reptiles" = "reptiles",
        "Amphibians" = "amphibians"
      ),
      taxon = factor(
        taxon,
        levels = c("birds", "mammals", "reptiles", "amphibians")
      ),
      component = factor(
        component,
        levels = c("total Jaccard", "turnover", "nestedness")
      )
    ) %>%
    filter(
      !is.na(distance),
      !is.na(value),
      !is.na(component),
      distance > 0
    )
  
  return(out)
}


############################################################
## 4. Build long dataframe for all taxa
############################################################
species_beta_components_long <- bind_rows(
  make_beta_component_long(av_pa,   isldistbtw_long, "Birds"),
  make_beta_component_long(mam_pa,  isldistbtw_long, "Mammals"),
  make_beta_component_long(rept_pa, isldistbtw_long, "Reptiles"),
  make_beta_component_long(amph_pa, isldistbtw_long, "Amphibians")
)

## Check labels
table(species_beta_components_long$taxon, useNA = "ifany")
table(species_beta_components_long$component, useNA = "ifany")


############################################################
## 5. Sanity check
############################################################
beta_check <- species_beta_components_long %>%
  pivot_wider(
    names_from = component,
    values_from = value
  ) %>%
  mutate(
    decomposition_error = `total Jaccard` - (turnover + nestedness)
  )

summary(beta_check$decomposition_error)

max(abs(beta_check$decomposition_error), na.rm = TRUE)


############################################################
## 6. Plot
############################################################
set.seed(123)

point_n <- 20000

species_beta_components_points <- species_beta_components_long %>%
  group_by(taxon, component) %>%
  group_modify(~ slice_sample(.x, n = min(nrow(.x), point_n))) %>%
  ungroup()

species_beta_components_plot <- ggplot() +
  geom_point(
    data = species_beta_components_points,
    aes(
      x = log10(distance),
      y = value,
      colour = component
    ),
    alpha = 0.035,
    size = 0.35
  ) +
  geom_smooth(
    data = species_beta_components_long,
    aes(
      x = log10(distance),
      y = value,
      colour = component,
      fill = component
    ),
    method = "gam",
    formula = y ~ s(x, k = 4),
    se = TRUE,
    linewidth = 0.9,
    alpha = 0.15
  ) +
  facet_wrap(~ taxon, ncol = 2) +
  scale_colour_manual(
    values = c(
      "total Jaccard" = "black",
      "turnover" = "#0072B2",
      "nestedness" = "#D55E00"
    ),
    drop = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "total Jaccard" = "grey40",
      "turnover" = "#0072B2",
      "nestedness" = "#D55E00"
    ),
    drop = FALSE
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  ) +
  labs(
    x = expression(log[10]~"inter-island distance (km)"),
    y = expression(beta~"diversity component")
  )

species_beta_components_plot

## save workspace
setwd("~/Documents/Papers/Biogeography/Aus Isl traits/R images")
save.image(file="AUS_Isl_traits.RData")
