# ============================================================================
# SPARK — Graph-based Module Discovery
# ============================================================================
#
# Description:
# Construction of pathway co-activity networks and identification of stable
# transcriptomic pathway modules using Leiden community detection and
# resolution optimisation.
#
# Inputs:
#   example_output/gmm_filtering/filtered_gsva_scores.csv
#
# Outputs:
#   example_output/module_discovery/
#
# Reproducibility:
#   Random seed: 42
#   Bootstrap iterations: 500
#   Pathway resampling: 80% without replacement
#   Sample resampling: 80% without replacement
#
# ============================================================================


# ============================================================================
# 1. Load Libraries
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(WGCNA)
  library(igraph)
  library(mclust)
  library(purrr)
  library(ComplexHeatmap)
  library(circlize)
})


# ============================================================================
# 2. Reproducibility and Parameters
# ============================================================================

random_seed <- 42
set.seed(random_seed)

n_boot <- 500
bootstrap_fraction <- 0.80

resolution_grid <- seq(
  from = 0.5,
  to = 2.0,
  by = 0.1
)


# ============================================================================
# 3. Setup
# ============================================================================

output_dir <- "example_output/module_discovery"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================================
# 4. Load Filtered GSVA Matrix
# ============================================================================

gsva_scores <- read.csv(
  "example_output/gmm_filtering/filtered_gsva_scores.csv",
  row.names = 1,
  check.names = FALSE
)

# The input matrix is pathways x samples.
# Transpose it so rows represent samples and columns represent pathways.
datExpr <- as.data.frame(t(as.matrix(gsva_scores)))

if (nrow(datExpr) < 3 || ncol(datExpr) < 3) {
  stop("The filtered GSVA matrix must contain at least 3 samples and 3 pathways.")
}

if (is.null(rownames(datExpr)) || is.null(colnames(datExpr))) {
  stop("Sample and pathway names must be present in the filtered GSVA matrix.")
}

if (anyDuplicated(rownames(datExpr)) || anyDuplicated(colnames(datExpr))) {
  stop("Duplicate sample or pathway names were detected.")
}

if (!all(vapply(datExpr, is.numeric, logical(1)))) {
  stop("All GSVA values must be numeric.")
}

if (any(!is.finite(as.matrix(datExpr)))) {
  stop("The filtered GSVA matrix contains NA, NaN, or infinite values.")
}

message(
  sprintf(
    "Loaded filtered GSVA matrix: %d pathways x %d samples",
    ncol(datExpr),
    nrow(datExpr)
  )
)


# ============================================================================
# 5. Soft-threshold Selection
# ============================================================================

powers <- 1:20

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = "signed",
  verbose = 0
)

fit_df <- sft$fitIndices

eligible_powers <- fit_df$Power[
  which(
    is.finite(fit_df$SFT.R.sq) &
      fit_df$SFT.R.sq > 0.8
  )
]

if (length(eligible_powers) > 0) {
  # Select the smallest power achieving scale-free topology fit > 0.8.
  optimal_power <- min(eligible_powers)
} else {
  # If no power exceeds the threshold, select the power with the highest
  # finite scale-free topology fit.
  finite_fit <- which(is.finite(fit_df$SFT.R.sq))

  if (length(finite_fit) == 0) {
    stop("Soft-threshold selection failed: no finite scale-free fit values.")
  }

  best_fit_index <- finite_fit[
    which.max(fit_df$SFT.R.sq[finite_fit])
  ]

  optimal_power <- fit_df$Power[best_fit_index]

  warning(
    "No power achieved SFT.R.sq > 0.8; using the power with the highest finite fit."
  )
}

message(
  paste("Selected soft-threshold power:", optimal_power)
)


# ============================================================================
# 6. Adjacency and Graph Construction
# ============================================================================

adjacency_matrix <- adjacency(
  datExpr,
  power = optimal_power,
  type = "signed"
)

graph <- graph_from_adjacency_matrix(
  adjacency_matrix,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

# Explicitly preserve pathway names as graph vertex names.
V(graph)$name <- colnames(datExpr)

message(
  sprintf(
    "Constructed graph with %d nodes and %d edges",
    vcount(graph),
    ecount(graph)
  )
)


# ============================================================================
# 7. Helper Functions
# ============================================================================

# Run Leiden and return a membership vector explicitly named by pathway.
run_leiden <- function(graph_object, resolution_value) {

  leiden_result <- cluster_leiden(
    graph_object,
    resolution = resolution_value,
    objective_function = "modularity",
    n_iterations = -1
  )

  membership <- leiden_result$membership
  names(membership) <- V(graph_object)$name

  membership
}


# Calculate the mean absolute pairwise correlation within a module.
calculate_mapc <- function(pathways, expression_matrix) {

  if (length(pathways) < 2) {
    return(NA_real_)
  }

  module_cor <- cor(
    expression_matrix[, pathways, drop = FALSE],
    use = "pairwise.complete.obs",
    method = "pearson"
  )

  lower_values <- module_cor[lower.tri(module_cor)]

  if (length(lower_values) == 0 || all(!is.finite(lower_values))) {
    return(NA_real_)
  }

  mean(abs(lower_values), na.rm = TRUE)
}


# Min-max scale a metric across resolutions.
# A constant metric receives 0.5 at every resolution.
scale_metric <- function(x) {

  finite_values <- x[is.finite(x)]

  if (length(finite_values) != length(x)) {
    stop("A metric contains non-finite values; entropy weighting cannot proceed.")
  }

  metric_range <- range(x)

  if (diff(metric_range) == 0) {
    return(rep(0.5, length(x)))
  }

  (x - metric_range[1]) / diff(metric_range)
}


# Calculate the information divergence (1 - normalized entropy) for one metric.
calculate_entropy_divergence <- function(x) {

  if (length(x) < 2 || any(!is.finite(x)) || any(x < 0)) {
    stop("Entropy calculation requires at least two finite, non-negative values.")
  }

  total <- sum(x)

  # A constant metric is represented by equal normalized proportions and
  # therefore has zero information divergence.
  if (total == 0) {
    return(0)
  }

  proportions <- x / total
  positive_proportions <- proportions[proportions > 0]

  entropy <- -sum(
    positive_proportions * log(positive_proportions)
  ) / log(length(x))

  1 - entropy
}


# ============================================================================
# 8. Resolution-wise Leiden Clustering and Bootstrap Stability
# ============================================================================

results_df <- map_dfr(
  resolution_grid,
  function(resolution) {

    message("Testing Leiden resolution: ", resolution)

    # ------------------------------------------------------------------------
    # 8.1 Original Leiden partition at this resolution
    # ------------------------------------------------------------------------

    original_membership <- run_leiden(
      graph,
      resolution
    )

    module_df <- tibble(
      Pathway = names(original_membership),
      Module = paste0("Module_", unname(original_membership))
    ) %>%
      group_by(Module) %>%
      filter(n() >= 2) %>%
      ungroup()

    num_modules <- n_distinct(module_df$Module)

    if (num_modules < 1) {
      stop(
        paste(
          "No modules containing at least two pathways were identified",
          "at resolution", resolution
        )
      )
    }

    # ------------------------------------------------------------------------
    # 8.2 Module-level correlation structure (MAPC)
    # ------------------------------------------------------------------------

    mapc_df <- module_df %>%
      group_by(Module) %>%
      summarise(
        pathways = list(Pathway),
        n_pathways = n(),
        .groups = "drop"
      ) %>%
      mutate(
        MAPC = map_dbl(
          pathways,
          calculate_mapc,
          expression_matrix = datExpr
        )
      )

    valid_mapc <- is.finite(mapc_df$MAPC) &
      is.finite(mapc_df$n_pathways) &
      mapc_df$n_pathways > 0

    if (!any(valid_mapc)) {
      stop(
        paste("MAPC could not be calculated at resolution", resolution)
      )
    }

    weighted_mapc <- weighted.mean(
      mapc_df$MAPC[valid_mapc],
      mapc_df$n_pathways[valid_mapc]
    )


    # ------------------------------------------------------------------------
    # 8.3 Bootstrap stability: pathway and sample resampling
    # ------------------------------------------------------------------------

    pathway_ari <- rep(NA_real_, n_boot)
    sample_ari <- rep(NA_real_, n_boot)

    for (b in seq_len(n_boot)) {

      # ----------------------------------------------------------------------
      # A. Pathway resampling: sample 80% of pathways without replacement
      # ----------------------------------------------------------------------

      boot_pathways <- sample(
        colnames(datExpr),
        size = floor(bootstrap_fraction * ncol(datExpr)),
        replace = FALSE
      )

      graph_boot <- induced_subgraph(
        graph,
        vids = V(graph)[name %in% boot_pathways]
      )

      bootstrap_pathway_membership <- run_leiden(
        graph_boot,
        resolution
      )

      pathway_overlap <- intersect(
        module_df$Pathway,
        names(bootstrap_pathway_membership)
      )

      if (length(pathway_overlap) > 2) {

        original_pathway_labels <- module_df$Module[
          match(pathway_overlap, module_df$Pathway)
        ]

        bootstrap_pathway_labels <- paste0(
          "Module_",
          bootstrap_pathway_membership[pathway_overlap]
        )

        pathway_ari[b] <- adjustedRandIndex(
          original_pathway_labels,
          bootstrap_pathway_labels
        )
      }


      # ----------------------------------------------------------------------
      # B. Sample resampling: sample 80% of samples without replacement
      # ----------------------------------------------------------------------

      boot_samples <- sample(
        rownames(datExpr),
        size = floor(bootstrap_fraction * nrow(datExpr)),
        replace = FALSE
      )

      datExpr_boot <- datExpr[
        boot_samples,
        ,
        drop = FALSE
      ]

      # Recalculate the adjacency matrix using the same soft-threshold
      # power selected from the original discovery matrix.
      adjacency_boot <- adjacency(
        datExpr_boot,
        power = optimal_power,
        type = "signed"
      )

      graph_sample <- graph_from_adjacency_matrix(
        adjacency_boot,
        mode = "undirected",
        weighted = TRUE,
        diag = FALSE
      )

      V(graph_sample)$name <- colnames(datExpr_boot)

      bootstrap_sample_membership <- run_leiden(
        graph_sample,
        resolution
      )

      sample_overlap <- intersect(
        module_df$Pathway,
        names(bootstrap_sample_membership)
      )

      if (length(sample_overlap) > 2) {

        original_sample_labels <- module_df$Module[
          match(sample_overlap, module_df$Pathway)
        ]

        bootstrap_sample_labels <- paste0(
          "Module_",
          bootstrap_sample_membership[sample_overlap]
        )

        sample_ari[b] <- adjustedRandIndex(
          original_sample_labels,
          bootstrap_sample_labels
        )
      }


      if (b %% 100 == 0) {
        message(
          sprintf(
            "  Resolution %.1f: completed %d/%d bootstrap iterations",
            resolution,
            b,
            n_boot
          )
        )
      }
    }


    # ------------------------------------------------------------------------
    # 8.4 Mean ARI for each resampling procedure
    # ------------------------------------------------------------------------

    valid_pathway_ari <- pathway_ari[is.finite(pathway_ari)]
    valid_sample_ari <- sample_ari[is.finite(sample_ari)]

    if (length(valid_pathway_ari) == 0 ||
        length(valid_sample_ari) == 0) {
      stop(
        paste(
          "Insufficient valid bootstrap ARI values at resolution",
          resolution,
          "- inspect pathway/sample overlap and clustering results."
        )
      )
    }

    mean_pathway_ari <- mean(valid_pathway_ari)
    mean_sample_ari <- mean(valid_sample_ari)


    # ------------------------------------------------------------------------
    # 8.5 Geometric stability
    # ------------------------------------------------------------------------

    # The geometric mean of ARI values is real-valued only when both means
    # are non-negative. Do not silently transform negative ARI values.
    if (mean_pathway_ari < 0 || mean_sample_ari < 0) {
      stop(
        paste0(
          "A mean ARI is negative at resolution ", resolution,
          ". The geometric mean specified in the Methods is not real-valued ",
          "for this result. Review the stability definition before proceeding."
        )
      )
    }

    geo_stability <- sqrt(
      mean_pathway_ari * mean_sample_ari
    )


    # ------------------------------------------------------------------------
    # 8.6 Return resolution-level metrics
    # ------------------------------------------------------------------------

    tibble(
      Resolution = resolution,
      Num_Modules = num_modules,
      Weighted_MAPC = weighted_mapc,
      Mean_Pathway_ARI = mean_pathway_ari,
      Mean_Sample_ARI = mean_sample_ari,
      Valid_Pathway_Bootstraps = length(valid_pathway_ari),
      Valid_Sample_Bootstraps = length(valid_sample_ari),
      GeoStability = geo_stability
    )
  }
)


# ============================================================================
# 9. Entropy-weighted Composite Score Optimisation
# ============================================================================

results_df <- results_df %>%
  mutate(
    MAPC_Norm = scale_metric(Weighted_MAPC),
    Stability_Norm = scale_metric(GeoStability)
  )

mapc_divergence <- calculate_entropy_divergence(
  results_df$MAPC_Norm
)

stability_divergence <- calculate_entropy_divergence(
  results_df$Stability_Norm
)

total_divergence <- mapc_divergence + stability_divergence

if (total_divergence == 0) {

  # Both metrics contain no information for distinguishing resolutions.
  # Equal weights are used as a neutral fallback.
  mapc_weight <- 0.5
  stability_weight <- 0.5

} else {

  mapc_weight <- mapc_divergence / total_divergence
  stability_weight <- stability_divergence / total_divergence
}

results_df <- results_df %>%
  mutate(
    MAPC_Weight = mapc_weight,
    Stability_Weight = stability_weight,
    Composite_Score = (
      MAPC_Weight * MAPC_Norm +
        Stability_Weight * Stability_Norm
    )
  )

best_resolution <- results_df$Resolution[
  which.max(results_df$Composite_Score)
]

message("Optimal resolution selected: ", best_resolution)
message("MAPC entropy weight: ", round(mapc_weight, 4))
message("GeoStability entropy weight: ", round(stability_weight, 4))

write.csv(
  results_df,
  file.path(output_dir, "resolution_metrics.csv"),
  row.names = FALSE
)


# ============================================================================
# 10. Final Leiden Clustering
# ============================================================================

final_membership <- run_leiden(
  graph,
  best_resolution
)

module_assignments <- tibble(
  Pathway = names(final_membership),
  Module = paste0("Module_", unname(final_membership))
) %>%
  group_by(Module) %>%
  filter(n() >= 2) %>%
  ungroup()

write.csv(
  module_assignments,
  file.path(output_dir, "module_assignments.csv"),
  row.names = FALSE
)

message(
  "Final number of modules: ",
  n_distinct(module_assignments$Module)
)


# ============================================================================
# 11. Module Score Generation
# ============================================================================

module_scores <- list()
pc1_loadings <- list()

for (module_name in unique(module_assignments$Module)) {

  module_pathways <- module_assignments$Pathway[
    module_assignments$Module == module_name
  ]

  module_matrix <- datExpr[
    ,
    module_pathways,
    drop = FALSE
  ]

  if (ncol(module_matrix) == 1) {

    score <- module_matrix[, 1]

    loading_df <- tibble(
      Pathway = module_pathways,
      Module = module_name,
      PC1_Loading = 1
    )

  } else {

    pca <- prcomp(
      module_matrix,
      center = TRUE,
      scale. = TRUE
    )

    score <- pca$x[, 1]

    loading_df <- tibble(
      Pathway = rownames(pca$rotation),
      Module = module_name,
      PC1_Loading = pca$rotation[, 1]
    )
  }

  module_scores[[module_name]] <- score
  pc1_loadings[[module_name]] <- loading_df
}

module_scores_df <- as.data.frame(module_scores)
pc1_loadings_df <- bind_rows(pc1_loadings)

# Preserve sample identifiers as row names, matching the original output format.
write.csv(
  module_scores_df,
  file.path(output_dir, "module_scores.csv"),
  row.names = TRUE
)

write.csv(
  pc1_loadings_df,
  file.path(output_dir, "module_pc1_loadings.csv"),
  row.names = FALSE
)


# ============================================================================
# 12. Resolution Optimisation Plot
# ============================================================================

p_resolution <- ggplot(
  results_df,
  aes(
    x = Resolution,
    y = Composite_Score
  )
) +
  geom_line(
    linewidth = 1,
    color = "#1F77B4"
  ) +
  geom_point(
    size = 2,
    color = "#D62728"
  ) +
  geom_vline(
    xintercept = best_resolution,
    linetype = "dashed"
  ) +
  theme_bw() +
  labs(
    title = "Entropy-weighted Composite Score Across Leiden Resolutions",
    x = "Leiden resolution",
    y = "Composite score"
  )

ggsave(
  file.path(output_dir, "resolution_optimization.svg"),
  p_resolution,
  width = 7,
  height = 5,
  bg = "white"
)


# ============================================================================
# 13. Module Correlation Heatmap
# ============================================================================

module_score_matrix <- as.data.frame(module_scores_df)

if (ncol(module_score_matrix) > 1) {

  module_cor <- cor(
    module_score_matrix,
    use = "pairwise.complete.obs"
  )

  color_fun <- colorRamp2(
    c(-1, 0, 1),
    c("blue", "white", "red")
  )

  heatmap_plot <- Heatmap(
    module_cor,
    name = "Correlation",
    col = color_fun
  )

  svg(
    file.path(output_dir, "module_correlation_heatmap.svg"),
    width = 7,
    height = 7
  )

  draw(heatmap_plot)
  dev.off()
}


# ============================================================================
# 14. Save Reproducibility Information
# ============================================================================

writeLines(
  c(
    paste("Random seed:", random_seed),
    paste("Bootstrap iterations:", n_boot),
    paste("Bootstrap fraction:", bootstrap_fraction),
    paste("Selected soft-threshold power:", optimal_power),
    paste("Optimal Leiden resolution:", best_resolution),
    paste("Number of final modules:", n_distinct(module_assignments$Module)),
    paste("MAPC entropy weight:", mapc_weight),
    paste("GeoStability entropy weight:", stability_weight)
  ),
  con = file.path(output_dir, "analysis_parameters.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "sessionInfo.txt")
)

message("SPARK graph-based module discovery completed successfully.")
