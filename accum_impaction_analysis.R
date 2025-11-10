#===============================================================================
#
# Part 5 ACCUMLATION IMPACTION ANALYSIS 
# read count of target microbes and ahpla and beta analysis 
#===============================================================================
# Load required libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(vegan)
library(ape)
library(ggdendro)
library(patchwork)

# Configuration for all tools
TOOL_CONFIG <- list(
  kraken2 = list(
    dna = list(
      input_file = "classification_results.RData",
      output_prefix = "DNAclassification_kraken2",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("D0", "D5", paste0("R", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("D", 1:13)),
      rank_column = "rank",
      name_column = "name",
      data_selector = function(data) data$kraken2_results
    ),
    rna_virus = list(
      input_file = "virus_data_R0-R13.RData",
      output_prefix = "RNAclassification_kraken2",
      ground_truth_types = c("RNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "rank",
      name_column = "name",
      data_selector = function(data) data$kraken2_virus_data
    ),
    rna_all = list(
      input_file = "classification_results.RData",
      output_prefix = "RNAallclassification_kraken2",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "rank",
      name_column = "name",
      data_selector = function(data) data$kraken2_results
    )
  ),
  centrifuge = list(
    dna = list(
      input_file = "classification_results.RData",
      output_prefix = "DNAclassification_centrifuge",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("D0", "D5", paste0("R", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("D", 1:13)),
      rank_column = "taxRank",
      name_column = "name",
      data_selector = function(data) data$centrifuge_results
    ),
    rna_virus = list(
      input_file = "virus_data_R0-R13.RData",
      output_prefix = "RNAclassification_centrifuge",
      ground_truth_types = c("RNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "taxRank",
      name_column = "name",
      data_selector = function(data) data$centrifuge_virus_data
    ),
    rna_all = list(
      input_file = "classification_results.RData",
      output_prefix = "RNAallclassification_centrifuge",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "taxRank",
      name_column = "name",
      data_selector = function(data) data$centrifuge_results
    )
  ),
  metaphlan = list(
    dna = list(
      input_file = "classification_results.RData",
      output_prefix = "DNAclassification_metaphlan",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("D0", "D5", paste0("R", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("D", 1:13)),
      rank_column = "rank",
      name_column = "taxon_name",
      data_selector = function(data) data$metaphlan_results,
      preprocessor = function(data) {
        data$taxon_name <- gsub("_", " ", data$taxon_name)
        return(data)
      }
    ),
    rna_all = list(
      input_file = "classification_results.RData",
      output_prefix = "RNAallclassification_metaphlan",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "rank",
      name_column = "taxon_name",
      data_selector = function(data) data$metaphlan_results,
      preprocessor = function(data) {
        data$taxon_name <- gsub("_", " ", data$taxon_name)
        return(data)
      }
    )
  )
)

# Name standardization mapping (applied to all tools)
NAME_STANDARDIZATION <- list(
  "Respirovirus pneumoniae" = "Human respirovirus 3",
  "Orthopneumovirus hominis" = "Human orthopneumovirus", 
  "Bocaparvovirus primate1" = "Primate bocaparvovirus 1",
  "Alphainfluenzavirus influenzae" = "Influenza A virus"
)

# Function to standardize names
standardize_names <- function(data, name_column = "name") {
  data %>%
    mutate(!!sym(name_column) := recode(!!sym(name_column), !!!NAME_STANDARDIZATION))
}

# Core metrics calculation function
calculate_metrics <- function(expected, detected) {
  if (length(expected) == 0) {
    return(list(TP = NA, FP = NA, FN = NA, precision = NA, recall = NA, f1_score = NA))
  }
  
  TP <- sum(detected %in% expected)
  FP <- sum(!detected %in% expected)
  FN <- sum(!expected %in% detected)
  
  precision <- ifelse((TP + FP) > 0, TP / (TP + FP), 0)
  recall <- ifelse((TP + FN) > 0, TP / (TP + FN), 0)
  f1_score <- ifelse((precision + recall) > 0, 
                     2 * precision * recall / (precision + recall), 0)
  
  return(list(
    TP = TP, FP = FP, FN = FN,
    precision = precision, recall = recall, f1_score = f1_score
  ))
}

# Alpha diversity calculation function
calculate_alpha_diversity <- function(data, name_column) {
  if (nrow(data) == 0) {
    return(data.frame(
      sample_id = character(),
      trimming_tool = character(),
      alignment_tool = character(),
      richness = numeric(),
      shannon = numeric(),
      simpson = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  
  # Check if there are any species to calculate diversity
  if (n_distinct(data[[name_column]]) == 0) {
    return(data.frame(
      sample_id = character(),
      trimming_tool = character(),
      alignment_tool = character(),
      richness = numeric(),
      shannon = numeric(),
      simpson = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  
  diversity_results <- data %>%
    group_by(sample_id, trimming_tool, alignment_tool) %>%
    summarise(
      richness = n_distinct(!!sym(name_column)),
      shannon = ifelse(richness > 0, 
                       diversity(table(!!sym(name_column)), index = "shannon"), 
                       0),
      simpson = ifelse(richness > 0, 
                       diversity(table(!!sym(name_column)), index = "simpson"), 
                       0),
      .groups = 'drop'
    )
  
  return(diversity_results)
}

# Beta diversity calculation and visualization
calculate_beta_diversity <- function(data, name_column, tool_name, analysis_type) {
  if (nrow(data) == 0) {
    return(list(
      nmds_plot = NULL,
      permanova = NULL,
      distance_matrix = NULL
    ))
  }
  
  # Create species abundance matrix
  species_matrix <- data %>%
    group_by(sample_id, trimming_tool, alignment_tool, !!sym(name_column)) %>%
    summarise(abundance = n(), .groups = 'drop') %>%
    pivot_wider(
      names_from = !!sym(name_column),
      values_from = abundance,
      values_fill = 0
    )
  
  # Extract metadata
  metadata <- species_matrix %>% 
    select(sample_id, trimming_tool, alignment_tool)
  
  # Extract species data
  species_data <- species_matrix %>% 
    select(-sample_id, -trimming_tool, -alignment_tool)
  
  if (ncol(species_data) < 2) {
    warning("Insufficient species for beta diversity analysis")
    return(list(
      nmds_plot = NULL,
      permanova = NULL,
      distance_matrix = NULL
    ))
  }
  
  # Calculate Bray-Curtis distance
  bray_dist <- vegdist(species_data, method = "bray")
  
  # PERMANOVA
  permanova <- tryCatch({
    adonis2(bray_dist ~ trimming_tool + alignment_tool, 
            data = metadata, permutations = 999)
  }, error = function(e) {
    warning("PERMANOVA failed: ", e$message)
    return(NULL)
  })
  
  # Use PCA instead of NMDS for more reliable results
  pca_result <- tryCatch({
    rda(species_data)
  }, error = function(e) {
    warning("PCA failed: ", e$message)
    return(NULL)
  })
  
  if (is.null(pca_result)) {
    return(list(
      nmds_plot = NULL,
      dendro_plot = NULL,
      permanova = permanova,
      distance_matrix = as.matrix(bray_dist)
    ))
  }
  
  # Extract PCA scores
  pca_scores <- as.data.frame(scores(pca_result, display = "sites"))
  pca_scores$sample_id <- metadata$sample_id
  pca_scores$trimming_tool <- metadata$trimming_tool
  pca_scores$alignment_tool <- metadata$alignment_tool
  pca_scores$tool_combo <- paste(metadata$trimming_tool, metadata$alignment_tool, sep = " + ")
  
  # Calculate variance explained
  variance_explained <- summary(pca_result)$cont$importance[2, 1:2] * 100
  
  # Create PCA plot
  pca_plot <- ggplot(pca_scores, aes(x = PC1, y = PC2, 
                                     color = trimming_tool, 
                                     shape = alignment_tool)) +
    geom_point(size = 3, alpha = 0.8) +
    labs(title = paste("PCA - Beta Diversity:", tool_name, "-", analysis_type),
         x = paste0("PC1 (", round(variance_explained[1], 1), "%)"),
         y = paste0("PC2 (", round(variance_explained[2], 1), "%)"),
         color = "Trimming Tool", shape = "Alignment Tool") +
    theme_minimal() +
    theme(legend.position = "bottom",
          axis.text = element_text(size = 14, color = "black"),
          axis.title = element_text(size = 16, face = "bold"),
          plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  
  # Add PERMANOVA results to subtitle if available
  if (!is.null(permanova)) {
    pca_plot <- pca_plot +
      labs(subtitle = paste("PERMANOVA - Trimming: R² =", 
                            round(permanova$R2[1], 3),
                            "p =", round(permanova$`Pr(>F)`[1], 3)))
  }
  
  # Hierarchical clustering
  hclust_result <- tryCatch({
    hclust(bray_dist, method = "average")
  }, error = function(e) {
    warning("Clustering failed: ", e$message)
    return(NULL)
  })
  
  dendro_plot <- NULL
  if (!is.null(hclust_result)) {
    dendro_plot <- ggdendrogram(hclust_result, rotate = TRUE) +
      labs(title = paste("Hierarchical Clustering:", tool_name, "-", analysis_type))
  }
  
  return(list(
    nmds_plot = pca_plot,
    dendro_plot = dendro_plot,
    permanova = permanova,
    distance_matrix = as.matrix(bray_dist),
    pca_scores = pca_scores
  ))
}

# Load ground truth data with caching
load_ground_truth <- function() {
  if (!file.exists("targetmicrobes_samples.csv")) {
    stop("Ground truth file not found: targetmicrobes_samples.csv")
  }
  read.csv("targetmicrobes_samples.csv")
}

# Load tool data with error handling
load_tool_data <- function(config) {
  if (!file.exists(config$input_file)) {
    warning("Data file not found: ", config$input_file)
    return(NULL)
  }
  
  loaded_data <- new.env()
  load(config$input_file, envir = loaded_data)
  
  # Get the appropriate data using the selector function
  tool_data <- config$data_selector(loaded_data)
  if (is.null(tool_data)) {
    warning("Data not found in ", config$input_file, " for ", config$output_prefix)
    return(NULL)
  }
  
  # Apply preprocessor if specified
  if (!is.null(config$preprocessor)) {
    tool_data <- config$preprocessor(tool_data)
  }
  
  return(tool_data)
}

# Performance plotting function
create_performance_plot <- function(results, prefix, tool_name) {
  results_long <- results %>%
    pivot_longer(cols = c(precision, recall, f1_score), 
                 names_to = "metric", values_to = "score") %>%
    mutate(metric = factor(metric, 
                           levels = c("precision", "recall", "f1_score"),
                           labels = c("Precision", "Recall", "F1-Score")))
  
  ggplot(results_long, aes(x = tool_sample, y = score, 
                           group = interaction(trimming_tool, alignment_tool),
                           color = trimming_tool, linetype = alignment_tool)) +
    geom_line(size = 0.8) +
    geom_point(size = 1.5) +
    facet_wrap(~metric, ncol = 1, scales = "free_y") +
    labs(title = paste("Performance Metrics -", prefix),
         subtitle = paste("Tool:", tool_name),
         x = "Sample", y = "Score",
         color = "Trimming Tool", linetype = "Alignment Tool") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.background = element_rect(fill = "lightgray"),
          legend.position = "bottom",
          axis.text = element_text(size = 14, color = "black"),
          axis.title = element_text(size = 16, face = "bold"),
          plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
}

# Alpha diversity plotting function
create_alpha_diversity_plot <- function(alpha_results, prefix, tool_name) {
  alpha_long <- alpha_results %>%
    pivot_longer(cols = c(richness, shannon, simpson), 
                 names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric,
                           levels = c("richness", "shannon", "simpson"),
                           labels = c("Species Richness", "Shannon Diversity", "Simpson Diversity")))
  
  ggplot(alpha_long, aes(x = tool_combo, y = value, fill = trimming_tool)) +
    geom_boxplot(alpha = 0.7) +
    geom_point(position = position_jitterdodge(jitter.width = 0.2), alpha = 0.6) +
    facet_wrap(~metric, scales = "free_y", ncol = 1) +
    labs(title = paste("Alpha Diversity -", tool_name, "-", prefix),
         x = "Tool Combination", y = "Diversity Value",
         fill = "Trimming Tool") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom",
          axis.text = element_text(size = 14, color = "black"),
          axis.title = element_text(size = 16, face = "bold"),
          plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
}

# Main analysis function
run_tool_analysis <- function(tool_name, config) {
  cat("Running", tool_name, "analysis for:", config$output_prefix, "\n")
  
  # Load data
  tool_data <- load_tool_data(config)
  if (is.null(tool_data)) return(NULL)
  
  # Load ground truth
  ground_truth <- load_ground_truth()
  ground_truth_filtered <- ground_truth %>%
    filter(type %in% config$ground_truth_types)
  
  # Filter and process tool data
  filtered_data <- tool_data %>%
    filter(
      !sample_id %in% config$exclude_samples,
      !!sym(config$rank_column) == "species"
    )
  
  # Apply name standardization for tools that use 'name' column
  if (config$name_column == "name") {
    filtered_data <- standardize_names(filtered_data, config$name_column)
  }
  
  # Get unique tool combinations
  tool_combinations <- filtered_data %>%
    distinct(sample_id, trimming_tool, alignment_tool)
  
  if (nrow(tool_combinations) == 0) {
    warning("No valid tool combinations found for ", config$output_prefix)
    return(NULL)
  }
  
  # Calculate metrics
  results_list <- tool_combinations %>%
    mutate(
      ground_truth_sample = config$sample_mapping[sample_id]
    ) %>%
    filter(!is.na(ground_truth_sample)) %>%
    mutate(
      metrics = pmap(list(sample_id, trimming_tool, alignment_tool, ground_truth_sample), 
                     function(sid, tt, at, gts) {
                       expected <- ground_truth_filtered %>%
                         filter(sample == gts) %>%
                         pull(taxonomic_name)
                       
                       detected <- filtered_data %>%
                         filter(sample_id == sid,
                                trimming_tool == tt,
                                alignment_tool == at) %>%
                         pull(!!sym(config$name_column))
                       
                       calculate_metrics(expected, detected)
                     })
    ) %>%
    unnest_wider(metrics) %>%
    select(ground_truth_sample, 
           tool_sample = sample_id, 
           trimming_tool, alignment_tool, 
           TP, FP, FN, precision, recall, f1_score)
  
  if (nrow(results_list) == 0) {
    warning("No valid results after metric calculation for ", config$output_prefix)
    return(NULL)
  }
  
  # Generate performance summary statistics
  summary_stats <- results_list %>%
    group_by(trimming_tool, alignment_tool) %>%
    summarise(
      across(c(precision, recall, f1_score), 
             list(avg = ~mean(., na.rm = TRUE), sd = ~sd(., na.rm = TRUE))),
      n_samples = n(),
      .groups = 'drop'
    )
  
  # Alpha diversity analysis
  alpha_diversity <- calculate_alpha_diversity(filtered_data, config$name_column)
  
  # Add tool combination for plotting
  if (nrow(alpha_diversity) > 0) {
    alpha_diversity <- alpha_diversity %>%
      mutate(tool_combo = paste(trimming_tool, alignment_tool, sep = " + "))
  }
  
  # Beta diversity analysis
  beta_diversity <- calculate_beta_diversity(
    filtered_data, config$name_column, tool_name, config$output_prefix
  )
  
  # Create plots
  performance_plot <- create_performance_plot(results_list, config$output_prefix, tool_name)
  alpha_plot <- NULL
  if (nrow(alpha_diversity) > 0) {
    alpha_plot <- create_alpha_diversity_plot(alpha_diversity, config$output_prefix, tool_name)
  }
  
  # Save plots (removed CSV saving)
  plot_file <- paste0("../taxa_result/", config$output_prefix, "_performance_plot.pdf")
  ggsave(plot_file, plot = performance_plot, width = 12, height = 16, dpi = 600, bg = "white")
  
  if (!is.null(alpha_plot)) {
    alpha_plot_file <- paste0("../taxa_result/", config$output_prefix, "_alpha_diversity_plot.pdf")
    ggsave(alpha_plot_file, plot = alpha_plot, width = 10, height = 12, dpi = 600, bg = "white")
  }
  
  if (!is.null(beta_diversity$nmds_plot)) {
    beta_plot_file <- paste0("../taxa_result/", config$output_prefix, "_beta_diversity_plot.pdf")
    
    # Check if we have both plots
    if (!is.null(beta_diversity$dendro_plot)) {
      # Combine NMDS/PCA and dendrogram plots
      combined_beta_plot <- beta_diversity$nmds_plot + beta_diversity$dendro_plot + 
        plot_layout(ncol = 1, heights = c(2, 1))
    } else {
      # Use only the ordination plot
      combined_beta_plot <- beta_diversity$nmds_plot
    }
    
    ggsave(beta_plot_file, plot = combined_beta_plot, width = 12, height = 14, dpi = 600, bg = "white")
  }
  
  # Print summary (removed CSV file references)
  cat("Analysis completed for:", config$output_prefix, "\n")
  cat("Plots saved to ../taxa_result/\n\n")
  
  return(list(
    tool = tool_name,
    analysis = config$output_prefix,
    results = results_list, 
    summary = summary_stats,
    alpha_diversity = alpha_diversity,
    beta_diversity = beta_diversity,
    performance_plot = performance_plot,
    alpha_plot = alpha_plot
  ))
}

# Function to run all analyses for a specific tool
run_all_tool_analyses <- function(tool_name) {
  cat("\n", strrep("=", 50), "\n")
  cat("Starting analyses for:", tool_name, "\n")
  cat(strrep("=", 50), "\n")
  
  tool_configs <- TOOL_CONFIG[[tool_name]]
  results <- list()
  
  for (analysis_name in names(tool_configs)) {
    cat("\n--- Running", analysis_name, "analysis ---\n")
    result <- run_tool_analysis(tool_name, tool_configs[[analysis_name]])
    if (!is.null(result)) {
      results[[analysis_name]] = result
    }
  }
  
  return(results)
}

# Execute all analyses for all tools
all_results <- list()

# Run Kraken2 analyses
all_results$kraken2 <- run_all_tool_analyses("kraken2")

# Run Centrifuge analyses  
all_results$centrifuge <- run_all_tool_analyses("centrifuge")

# Run Metaphlan analyses
all_results$metaphlan <- run_all_tool_analyses("metaphlan")

# Generate combined summary
combined_summary <- map_dfr(names(all_results), function(tool_name) {
  tool_results <- all_results[[tool_name]]
  map_dfr(names(tool_results), function(analysis_name) {
    analysis <- tool_results[[analysis_name]]
    analysis$summary %>%
      mutate(tool = tool_name, analysis = analysis_name)
  })
})

# Generate combined alpha diversity summary
combined_alpha <- map_dfr(names(all_results), function(tool_name) {
  tool_results <- all_results[[tool_name]]
  map_dfr(names(tool_results), function(analysis_name) {
    analysis <- tool_results[[analysis_name]]
    if (!is.null(analysis$alpha_diversity) && nrow(analysis$alpha_diversity) > 0) {
      analysis$alpha_diversity %>%
        mutate(tool = tool_name, analysis_type = analysis_name)
    }
  })
})

# Create performance comparison data
comparison_data <- map_dfr(names(all_results), function(tool_name) {
  tool_results <- all_results[[tool_name]]
  map_dfr(names(tool_results), function(analysis_name) {
    analysis <- tool_results[[analysis_name]]
    analysis$results %>%
      mutate(tool = tool_name, analysis_type = analysis_name)
  })
})

# Detailed comparison by tool combination
detailed_comparison <- comparison_data %>%
  group_by(tool, analysis_type, trimming_tool, alignment_tool) %>%
  summarise(
    mean_f1 = mean(f1_score, na.rm = TRUE),
    sd_f1 = sd(f1_score, na.rm = TRUE),
    n = n(),
    .groups = 'drop'
  )

cat("\nDetailed comparison by tool combination:\n")
print(detailed_comparison)

# Save complete workspace with updated filename
save(all_results, combined_summary, combined_alpha, comparison_data, detailed_comparison,
     file = "taxaallgroup_analysis_results.RData")

cat("\n", strrep("=", 60), "\n")
cat("ANALYSIS COMPLETED SUCCESSFULLY!\n")
cat("Generated files:\n")
cat("- Individual plot files for each tool and analysis type in ../taxa_result/\n")
cat("- Complete workspace: taxaallgroup_analysis_results.RData\n")
cat(strrep("=", 60), "\n")



#===============================================================================
#
# Part 6 Extract target microbes abundance  
#
#===============================================================================


# Configuration for all tools - UPDATED WITH ABUNDANCE COLUMNS (MetaPhlAn removed)
TOOL_CONFIG <- list(
  kraken2 = list(
    dna = list(
      input_file = "classification_results.RData",
      output_prefix = "DNAclassification_kraken2",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("D0", "D5", paste0("R", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("D", 1:13)),
      rank_column = "rank",
      name_column = "name",
      data_selector = function(data) data$kraken2_results,
      abundance_column = "clade_reads"
    ),
    rna_virus = list(
      input_file = "virus_data_R0-R13.RData",
      output_prefix = "RNAclassification_kraken2",
      ground_truth_types = c("RNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "rank",
      name_column = "name",
      data_selector = function(data) data$kraken2_virus_data,
      abundance_column = "clade_reads"
    ),
    rna_all = list(
      input_file = "classification_results.RData",
      output_prefix = "RNAallclassification_kraken2",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "rank",
      name_column = "name",
      data_selector = function(data) data$kraken2_results,
      abundance_column = "clade_reads"
    )
  ),
  centrifuge = list(
    dna = list(
      input_file = "classification_results.RData",
      output_prefix = "DNAclassification_centrifuge",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("D0", "D5", paste0("R", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("D", 1:13)),
      rank_column = "taxRank",
      name_column = "name",
      data_selector = function(data) data$centrifuge_results,
      abundance_column = "numUniqueReads"
    ),
    rna_virus = list(
      input_file = "virus_data_R0-R13.RData",
      output_prefix = "RNAclassification_centrifuge",
      ground_truth_types = c("RNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "taxRank",
      name_column = "name",
      data_selector = function(data) data$centrifuge_virus_data,
      abundance_column = "numUniqueReads"
    ),
    rna_all = list(
      input_file = "classification_results.RData",
      output_prefix = "RNAallclassification_centrifuge",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("R0", "R5", paste0("D", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("R", 1:13)),
      rank_column = "taxRank",
      name_column = "name",
      data_selector = function(data) data$centrifuge_results,
      abundance_column = "numUniqueReads"
    )
  )
  # MetaPhlAn section completely removed
)

# Load tool data
load_tool_data <- function(config) {
  if (!file.exists(config$input_file)) {
    warning("Data file not found: ", config$input_file)
    return(NULL)
  }
  
  loaded_data <- new.env()
  load(config$input_file, envir = loaded_data)
  
  tool_data <- config$data_selector(loaded_data)
  if (is.null(tool_data)) {
    warning("Data not found in ", config$input_file, " for ", config$output_prefix)
    return(NULL)
  }
  
  if (!is.null(config$preprocessor)) {
    tool_data <- config$preprocessor(tool_data)
  }
  
  return(tool_data)
}

# Load ground truth data
load_ground_truth <- function() {
  if (!file.exists("targetmicrobes_samples.csv")) {
    stop("Ground truth file not found: targetmicrobes_samples.csv")
  }
  read.csv("targetmicrobes_samples.csv")
}

# Name standardization mapping
NAME_STANDARDIZATION <- list(
  "Respirovirus pneumoniae" = "Human respirovirus 3",
  "Orthopneumovirus hominis" = "Human orthopneumovirus", 
  "Bocaparvovirus primate1" = "Primate bocaparvovirus 1",
  "Alphainfluenzavirus influenzae" = "Influenza A virus"
)

# Function to standardize names
standardize_names <- function(data, name_column = "name") {
  data %>%
    mutate(!!sym(name_column) := recode(!!sym(name_column), !!!NAME_STANDARDIZATION))
}

# Function to extract reads for ground truth microbes with tool combinations
create_ground_truth_with_reads <- function() {
  # Load ground truth
  ground_truth <- load_ground_truth()
  
  # Initialize results
  ground_truth_with_reads <- data.frame()
  
  # Process Kraken2 data
  kraken2_configs <- TOOL_CONFIG$kraken2
  
  for (analysis_name in names(kraken2_configs)) {
    config <- kraken2_configs[[analysis_name]]
    
    # Load tool data
    tool_data <- load_tool_data(config)
    if (is.null(tool_data)) next
    
    # Filter and process tool data
    filtered_data <- tool_data %>%
      filter(
        !sample_id %in% config$exclude_samples,
        !!sym(config$rank_column) == "species"
      )
    
    # Apply name standardization
    if (config$name_column == "name") {
      filtered_data <- standardize_names(filtered_data, config$name_column)
    }
    
    # Check if abundance column exists
    if (!config$abundance_column %in% colnames(filtered_data)) {
      warning("Abundance column '", config$abundance_column, "' not found in ", config$output_prefix)
      next
    }
    
    # For each ground truth microbe and sample, extract reads for each tool combination
    for (i in 1:nrow(ground_truth)) {
      ground_truth_sample <- ground_truth$sample[i]
      microbe_name <- ground_truth$taxonomic_name[i]
      microbe_type <- ground_truth$type[i]
      
      # Skip if this microbe type doesn't match the analysis type
      if (!microbe_type %in% config$ground_truth_types) next
      
      # Find the corresponding sample ID in the tool data
      tool_sample <- names(config$sample_mapping)[config$sample_mapping == ground_truth_sample]
      if (length(tool_sample) == 0) next
      
      # Get all tool combinations that detected this microbe
      microbe_data <- filtered_data %>%
        filter(
          sample_id == tool_sample,
          !!sym(config$name_column) == microbe_name
        )
      
      if (nrow(microbe_data) > 0) {
        # Process each tool combination separately
        for (j in 1:nrow(microbe_data)) {
          tool_combo <- microbe_data[j, ]
          reads_count <- tool_combo[[config$abundance_column]]
          
          if (!is.na(reads_count) && reads_count > 0) {
            # Create tool combination string
            tool_combination <- paste(
              tool_combo$trimming_tool,
              tool_combo$alignment_tool,
              "k2uniq",  # classification tool for kraken2
              sep = "_"
            )
            
            # Create new row
            new_row <- ground_truth[i, ] %>%
              mutate(
                reads = reads_count,
                classification_tool = "k2uniq",
                analysis_type = analysis_name,
                sample_id_in_tool = tool_sample,
                tool_combination = tool_combination,
                trimming_tool = tool_combo$trimming_tool,
                alignment_tool = tool_combo$alignment_tool
              )
            
            ground_truth_with_reads <- ground_truth_with_reads %>%
              bind_rows(new_row)
          }
        }
      }
    }
  }
  
  # Process Centrifuge data
  centrifuge_configs <- TOOL_CONFIG$centrifuge
  
  for (analysis_name in names(centrifuge_configs)) {
    config <- centrifuge_configs[[analysis_name]]
    
    # Load tool data
    tool_data <- load_tool_data(config)
    if (is.null(tool_data)) next
    
    # Filter and process tool data
    filtered_data <- tool_data %>%
      filter(
        !sample_id %in% config$exclude_samples,
        !!sym(config$rank_column) == "species"
      )
    
    # Apply name standardization
    if (config$name_column == "name") {
      filtered_data <- standardize_names(filtered_data, config$name_column)
    }
    
    # Check if abundance column exists
    if (!config$abundance_column %in% colnames(filtered_data)) {
      warning("Abundance column '", config$abundance_column, "' not found in ", config$output_prefix)
      next
    }
    
    # For each ground truth microbe and sample, extract reads for each tool combination
    for (i in 1:nrow(ground_truth)) {
      ground_truth_sample <- ground_truth$sample[i]
      microbe_name <- ground_truth$taxonomic_name[i]
      microbe_type <- ground_truth$type[i]
      
      # Skip if this microbe type doesn't match the analysis type
      if (!microbe_type %in% config$ground_truth_types) next
      
      # Find the corresponding sample ID in the tool data
      tool_sample <- names(config$sample_mapping)[config$sample_mapping == ground_truth_sample]
      if (length(tool_sample) == 0) next
      
      # Get all tool combinations that detected this microbe
      microbe_data <- filtered_data %>%
        filter(
          sample_id == tool_sample,
          !!sym(config$name_column) == microbe_name
        )
      
      if (nrow(microbe_data) > 0) {
        # Process each tool combination separately
        for (j in 1:nrow(microbe_data)) {
          tool_combo <- microbe_data[j, ]
          reads_count <- tool_combo[[config$abundance_column]]
          
          if (!is.na(reads_count) && reads_count > 0) {
            # Create tool combination string
            tool_combination <- paste(
              tool_combo$trimming_tool,
              tool_combo$alignment_tool,
              "centrifuge",  # classification tool for centrifuge
              sep = "_"
            )
            
            # Create new row
            new_row <- ground_truth[i, ] %>%
              mutate(
                reads = reads_count,
                classification_tool = "centrifuge",
                analysis_type = analysis_name,
                sample_id_in_tool = tool_sample,
                tool_combination = tool_combination,
                trimming_tool = tool_combo$trimming_tool,
                alignment_tool = tool_combo$alignment_tool
              )
            
            ground_truth_with_reads <- ground_truth_with_reads %>%
              bind_rows(new_row)
          }
        }
      }
    }
  }
  
  # Add summary statistics for each microbe-sample combination
  if (nrow(ground_truth_with_reads) > 0) {
    # Calculate total reads per microbe per sample across all tools
    summary_stats <- ground_truth_with_reads %>%
      group_by(sample, taxonomic_name, type) %>%
      summarise(
        total_reads = sum(reads, na.rm = TRUE),
        n_tool_combinations = n_distinct(tool_combination),
        n_classification_tools = n_distinct(classification_tool),
        .groups = 'drop'
      )
    
    # Join summary stats back to main data
    ground_truth_with_reads <- ground_truth_with_reads %>%
      left_join(summary_stats, by = c("sample", "taxonomic_name", "type"))
    
    # Add detection confidence based on reads
    ground_truth_with_reads <- ground_truth_with_reads %>%
      mutate(
        detection_confidence = case_when(
          reads >= 100 ~ "High",
          reads >= 10 ~ "Medium",
          reads >= 1 ~ "Low",
          TRUE ~ "Very Low"
        )
      )
  }
  
  return(ground_truth_with_reads)
}

# Add reads to ground truth table
cat("\nExtracting reads for ground truth microbes...\n")
ground_truth_with_reads <- create_ground_truth_with_reads()
write.csv(ground_truth_with_reads, file.path("ground_truth_with_reads.csv"), row.names = FALSE)

# Illustration 
library(ggplot2)
library(dplyr)
library(tidyr)



# Read the data
data <- read.csv("ground_truth_with_reads.csv")

# Remove rows with analysis_type "rna_all" 
data <- data %>% filter(analysis_type != "rna_all")

# Your original approach was correct - no need for aggregation
heatmap_plot <- data %>%
  ggplot(aes(x = tool_combination, y = taxonomic_name, fill = reads)) +
  geom_tile() +
  facet_grid(sample ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(trans = "log10", name = "Read Count\n(log10)") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text.y = element_text(angle = 0)
  ) +
  labs(
    title = "Read Counts by Species, Tool Combination, and Sample",
    x = "Tool Combination",
    y = "Species"
  )
ggsave("../taxa_result/reads_toocomb_heatmap.pdf", 
       plot = heatmap_plot, width = 12, height = 16, dpi = 600, bg = "white")
print(heatmap_plot)


# # Normalize within each sample
# normalized_data <- data %>%
#   group_by(sample) %>%
#   mutate(normalized_reads = (reads - min(reads)) / (max(reads) - min(reads)))
# 
# # Then use normalized_reads for the fill
# heatmap_plot_normalized <- normalized_data %>%
#   ggplot(aes(x = tool_combination, y = taxonomic_name, fill = normalized_reads)) +
#   geom_tile() +
#   facet_grid(sample ~ ., scales = "free_y", space = "free_y") +
#   scale_fill_viridis_c(name = "Normalized Read Count") +
#   theme_minimal() +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     strip.text.y = element_text(angle = 0)
#   ) +
#   labs(
#     title = "Normalized Read Counts by Species, Tool Combination, and Sample",
#     x = "Tool Combination",
#     y = "Species"
#   )
# 
# print(heatmap_plot_normalized)