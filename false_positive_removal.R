
#===============================================================================
#
# False positive removal method selection should performed based on each domain level
#
#===============================================================================
library(tidyverse)
library(readxl)
library(vegan)
library(ggpubr)
library(patchwork)

# Set working directory
setwd("~/dataanalysis/projects/comparise_tools/taxa_output")
load("classificaiton_results.Rdata")
#===============================================================================
#
# PART 0: Classify each species into domain level
#
#===============================================================================
# Set ENTREZ API key to avoid rate limiting
# Get a free API key from: https://www.ncbi.nlm.nih.gov/account/
Sys.setenv(ENTREZ_KEY = "d8cb380a40a5eba29629f020aba2b5b55808")  # Replace with your actual key

# ===========================For Kraken2uniq results
# Get unique taxon_ids from your data
kraken2uniq_results_species <- kraken2uniq_results %>%
  filter(rank == "species",sample_id %in% paste0("D", 0:13)) %>%
  mutate(
    tool = "kraken2uniq",
    abundance = clade_reads,
    sample_type = "DNA"
  )
# 


unique_taxa <- kraken2uniq_results_species %>%
  distinct(taxon_id, taxon_name)


message(sprintf("Found %d unique taxon_ids in your data", nrow(unique_taxa)))
# Check if taxa_domain.csv already exists
if (file.exists("taxa_domain.csv")) {
  # Load existing mapping
  existing_mapping <- read_csv("taxa_domain.csv", show_col_types = FALSE)
  
  message(sprintf("Loaded existing mapping with %d taxon_ids", nrow(existing_mapping)))
  
  # Find taxon_ids that are not in the existing mapping
  new_taxa <- unique_taxa %>%
    anti_join(existing_mapping, by = "taxon_id")
  
  message(sprintf("Found %d new taxon_ids to query", nrow(new_taxa)))
} else {
  # No existing file, so all taxa are new
  existing_mapping <- data.frame(
    taxon_id = integer(),
    taxon_name = character(),
    domain = character(),
    rank_used = character(),
    query_date = as.Date(character()),
    stringsAsFactors = FALSE
  )
  new_taxa <- unique_taxa
  message("No existing taxa_domain.csv found. Creating new file.")
}

# Alternative: More robust function that handles the classification structure better
get_domains_safe <- function(taxon_ids, taxon_names) {
  results <- data.frame(
    taxon_id = taxon_ids,
    taxon_name = taxon_names,
    domain = NA_character_,
    rank_used = NA_character_,
    query_date = Sys.Date(),
    stringsAsFactors = FALSE
  )
  
  for (i in seq_along(taxon_ids)) {
    taxon_id <- taxon_ids[i]
    taxon_name <- taxon_names[i]
    
    tryCatch({
      # Use try() to catch warnings and errors
      class_result <- tryCatch({
        classification(taxon_id, db = "ncbi")
      }, error = function(e) {
        NULL
      })
      
      # Process if we got a valid result
      if (!is.null(class_result) && length(class_result) > 0) {
        # Extract the classification data frame
        class_df <- class_result[[1]]
        
        if (!is.null(class_df) && is.data.frame(class_df) && nrow(class_df) > 0) {
          # Function to safely extract rank
          safe_extract <- function(rank_name) {
            vals <- class_df$name[class_df$rank == rank_name]
            if (length(vals) > 0 && !is.na(vals[1])) vals[1] else NA_character_
          }
          
          # Try different ranks in order of preference
          domain_val <- safe_extract("acellular root")
          rank_used <- "acellular root"
          
          if (is.na(domain_val)) {
            domain_val <- safe_extract("domain")
            rank_used <- "domain"
          }
          
          if (is.na(domain_val)) {
            domain_val <- safe_extract("superkingdom")
            rank_used <- "superkingdom"
          }
          
          if (!is.na(domain_val)) {
            results$domain[i] <- domain_val
            results$rank_used[i] <- rank_used
          }
        }
      }
    }, error = function(e) {
      # Silent error - we'll just keep NA values
    })
    
    # Progress update
    if (i %% 20 == 0) {
      message(sprintf("Processed %d/%d taxon_ids", i, length(taxon_ids)))
    }
    
    Sys.sleep(0.1)
  }
  
  return(results)
}

# Process new taxa if any
if (nrow(new_taxa) > 0) {
  message("Querying NCBI for new taxon_ids...")
  
  # Process in smaller batches to avoid timeouts
  batch_size <- 100  # Increased batch size since we're using API key
  num_batches <- ceiling(nrow(new_taxa) / batch_size)
  
  all_new_domains <- data.frame()
  
  for (batch_num in 1:num_batches) {
    start_idx <- (batch_num - 1) * batch_size + 1
    end_idx <- min(batch_num * batch_size, nrow(new_taxa))
    
    batch_taxa <- new_taxa[start_idx:end_idx, ]
    
    message(sprintf("Processing batch %d/%d (taxon_ids %d to %d)", 
                    batch_num, num_batches, start_idx, end_idx))
    
    # Use the safer function
    batch_domains <- get_domains_safe(batch_taxa$taxon_id, batch_taxa$taxon_name)
    all_new_domains <- bind_rows(all_new_domains, batch_domains)
    
    # Save intermediate results after each batch
    temp_mapping <- bind_rows(existing_mapping, all_new_domains)
    write_csv(temp_mapping, "taxa_domain_temp.csv")
    message("Saved temporary backup to taxa_domain_temp.csv")
  }
  
  # Combine existing mapping with new results
  updated_mapping <- bind_rows(existing_mapping, all_new_domains) %>%
    arrange(taxon_id)
  
  # Save the updated mapping
  write_csv(updated_mapping, "taxa_domain.csv")
  message(sprintf("Saved updated taxa_domain.csv with %d taxon_ids", nrow(updated_mapping)))
  
  # Remove temporary file
  if (file.exists("taxa_domain_temp.csv")) {
    file.remove("taxa_domain_temp.csv")
  }
  
} else {
  message("No new taxon_ids to query. Using existing mapping.")
  updated_mapping <- existing_mapping
}



# Now join the domain information to your original data
kraken2uniq_results_species_with_domain <- kraken2uniq_results_species %>%
  left_join(updated_mapping %>% select(taxon_id, domain), by = "taxon_id")

# Check the results
message("Domain assignment completed. Summary:")
domain_summary <- table(kraken2uniq_results_species_with_domain$domain, useNA = "always")
print(domain_summary)


# Archaea  Bacteria Eukaryota   Viruses      <NA> 
#   446     76584      3793      1841        34 


# Calculate percentage with domains
total_rows <- nrow(kraken2uniq_results_species_with_domain)
rows_with_domain <- sum(!is.na(kraken2uniq_results_species_with_domain$domain))
message(sprintf("Successfully assigned domains to %.1f%% of rows", 
                (rows_with_domain / total_rows) * 100))
# Successfully assigned domains to 100.0% of rows

# Save the enriched dataset
write_csv(kraken2uniq_results_species_with_domain, "kraken2uniq_results_species_with_domains.csv")
message("Saved kraken2_results_species_with_domains.csv")


#=======================For centrifuge 
centrifuge_results_species <- centrifuge_results %>% 
  filter(taxRank == "species",sample_id %in% paste0("D", 0:13)) %>%  # Only keep species level
  mutate(
    tool = "centrifuge", 
    name = name, 
    abundance = numUniqueReads,  # Use numUniqueReads for Centrifuge
    sample_type = "DNA"
  )


unique_taxa <- centrifuge_results_species %>%
  distinct(taxID, name)
colnames(unique_taxa) <- c("taxon_id", "taxon_name")


message(sprintf("Found %d unique taxon_ids in your data", nrow(unique_taxa)))

# Check if taxa_domain.csv already exists
if (file.exists("taxa_domain.csv")) {
  # Load existing mapping
  existing_mapping <- read_csv("taxa_domain.csv", show_col_types = FALSE)
  
  message(sprintf("Loaded existing mapping with %d taxon_ids", nrow(existing_mapping)))
  
  # Find taxon_ids that are not in the existing mapping
  new_taxa <- unique_taxa %>%
    anti_join(existing_mapping, by = "taxon_id")
  
  message(sprintf("Found %d new taxon_ids to query", nrow(new_taxa)))
} else {
  # No existing file, so all taxa are new
  existing_mapping <- data.frame(
    taxon_id = integer(),
    taxon_name = character(),
    domain = character(),
    rank_used = character(),
    query_date = as.Date(character()),
    stringsAsFactors = FALSE
  )
  new_taxa <- unique_taxa
  message("No existing taxa_domain.csv found. Creating new file.")
}

# Process new taxa if any
if (nrow(new_taxa) > 0) {
  message("Querying NCBI for new taxon_ids...")
  
  # Process in smaller batches to avoid timeouts
  batch_size <- 100  # Increased batch size since we're using API key
  num_batches <- ceiling(nrow(new_taxa) / batch_size)
  
  all_new_domains <- data.frame()
  
  for (batch_num in 1:num_batches) {
    start_idx <- (batch_num - 1) * batch_size + 1
    end_idx <- min(batch_num * batch_size, nrow(new_taxa))
    
    batch_taxa <- new_taxa[start_idx:end_idx, ]
    
    message(sprintf("Processing batch %d/%d (taxon_ids %d to %d)", 
                    batch_num, num_batches, start_idx, end_idx))
    
    # Use the safer function
    batch_domains <- get_domains_safe(batch_taxa$taxon_id, batch_taxa$taxon_name)
    all_new_domains <- bind_rows(all_new_domains, batch_domains)
    
    # Save intermediate results after each batch
    temp_mapping <- bind_rows(existing_mapping, all_new_domains)
    write_csv(temp_mapping, "taxa_domain_temp.csv")
    message("Saved temporary backup to taxa_domain_temp.csv")
  }
  
  # Combine existing mapping with new results
  updated_mapping <- bind_rows(existing_mapping, all_new_domains) %>%
    arrange(taxon_id)
  
  # Save the updated mapping
  write_csv(updated_mapping, "taxa_domain.csv")
  message(sprintf("Saved updated taxa_domain.csv with %d taxon_ids", nrow(updated_mapping)))
  
  # Remove temporary file
  if (file.exists("taxa_domain_temp.csv")) {
    file.remove("taxa_domain_temp.csv")
  }
  
} else {
  message("No new taxon_ids to query. Using existing mapping.")
  updated_mapping <- existing_mapping
}



# Now join the domain information to your original data
centrifuge_results_species <- centrifuge_results_species %>% rename("taxon_id" = "taxID")
centrifuge_results_species_with_domain <- centrifuge_results_species %>%
  left_join(updated_mapping %>% select(taxon_id, domain), by = "taxon_id")

# Check the results
message("Domain assignment completed. Summary:")
domain_summary <- table(centrifuge_results_species_with_domain$domain, useNA = "always")
print(domain_summary)

# Archaea  Bacteria Eukaryota   Viruses      <NA> 
#   7514    240653    354874     30251     26337 



# Calculate percentage with domains
total_rows <- nrow(centrifuge_results_species_with_domain)
rows_with_domain <- sum(!is.na(centrifuge_results_species_with_domain$domain))
message(sprintf("Successfully assigned domains to %.1f%% of rows", 
                (rows_with_domain / total_rows) * 100))


# Save the enriched dataset
write_csv(centrifuge_results_species_with_domain, "centrifuge_results_species_with_domains.csv")
message("Saved centrifuge_results_species_with_domains.csv")


#=======================For Kraken2uniq bracken
bracken_results_species <- bracken_species_results %>% 
  filter(rank == "species",sample_id %in% paste0("D", 0:13)) %>%
  mutate(
    tool = "bracken",
    abundance = clade_reads,
    sample_type = "DNA"
  )

updated_mapping <- read_csv("../taxa_domain.csv")
# Now join the domain information to your original data
bracken_results_species_with_domain <- bracken_results_species %>%
  left_join(updated_mapping %>% select(taxon_id, domain), by = "taxon_id")

# Check the results
message("Domain assignment completed. Summary:")
domain_summary <- table(bracken_results_species_with_domain$domain, useNA = "always")
print(domain_summary)


# Archaea  Bacteria Eukaryota   Viruses      <NA> 
#   446     76584      3793      1841        34 


# Calculate percentage with domains
total_rows <- nrow(bracken_results_species_with_domain)
rows_with_domain <- sum(!is.na(bracken_results_species_with_domain$domain))
message(sprintf("Successfully assigned domains to %.1f%% of rows", 
                (rows_with_domain / total_rows) * 100))
# Successfully assigned domains to 100.0% of rows

# Save the enriched dataset
write_csv(bracken_results_species_with_domain, "bracken_results_species_with_domains.csv")
message("Saved bracken_results_species_with_domains.csv")


#===============================================================================
#
# PART 1: LOAD AND PREPARE DATA
#
#===============================================================================

# Load required libraries
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(readr)

# Load ground truth data
load_ground_truth <- function() {
  if (!file.exists("targetmicrobes_samples.csv")) {
    # Read from Excel if CSV doesn't exist
    df <- read_excel("卫生部标品-标注v4.xlsx", sheet = "Table 1", skip = 2)
    colnames(df) <- c("Chinese_name", "taxonomic_name", "type", paste0("S", 1:13))
    
    result_df <- df %>%
      filter(!is.na(taxonomic_name) & taxonomic_name != "") %>%
      pivot_longer(
        cols = S1:S13,
        names_to = "sample",
        values_to = "concentration"
      ) %>%
      filter(!is.na(concentration) & concentration != "\\" & concentration != "") %>%
      select(taxonomic_name, type, sample) %>%
      arrange(sample, taxonomic_name)
    
    write.csv(result_df, "targetmicrobes_samples.csv", row.names = FALSE)
    return(result_df)
  } else {
    return(read.csv("targetmicrobes_samples.csv"))
  }
}

# Load tool results from both DNA and RNA datasets
load_tool_data <- function() {
  # Load DNA data
  if (!file.exists("centrifuge_results_species_with_domains.csv") || 
      !file.exists("kraken2uniq_results_species_with_domains.csv")||
      !file.exists("bracken_results_species_with_domains.csv")) {
    stop("species with domains files not found for DNA samples.")
  }
  cat("Loading DNA data from classification_results.RData...\n")
  species_domian_kraken2uniq_results <- read_csv("kraken2uniq_results_species_with_domains.csv")
  species_domian_kraken2uniq_results <- species_domian_kraken2uniq_results %>%
    filter(taxon_id !=9606) %>%
    group_by(sample_id, trimming_tool, alignment_tool) %>%
    mutate(
      total_reads = sum(abundance),
      relative_abundance = (abundance / total_reads) * 100
    ) %>%
    ungroup() %>%
    mutate(relative_abundance = round(relative_abundance, 4))
  species_domian_centrifuge_results <- read_csv("centrifuge_results_species_with_domains.csv")
  species_domian_centrifuge_results <- species_domian_centrifuge_results %>%
    filter(taxon_id !=9606) %>%
    group_by(sample_id, trimming_tool, alignment_tool) %>%
    mutate(
      total_reads = sum(abundance),
      relative_abundance = (abundance / total_reads) * 100
    ) %>%
    ungroup() %>%
    mutate(relative_abundance = round(relative_abundance, 4))
  
  species_domian_bracken_results <- read_csv("bracken_results_species_with_domains.csv")
  # Load RNA data
  if (!file.exists("virus_data_R0-R13.RData")) {
    stop("virus_data_R0-R13.RData not found for RNA samples.")
  }
  cat("Loading RNA data from virus_data_R0-R13.RData...\n")
  load("virus_data_R0-R13.RData")
  
  # Check if required RNA datasets exist
  if (!exists("centrifuge_virus_data")) {
    stop("centrifuge_virus_data not found in virus_data_R0-R13.RData")
  }
  if (!exists("kraken2_virus_data")) {
    stop("kraken2_virus_data not found in virus_data_R0-R13.RData")
  }
  kraken2_virus_data <- kraken2_virus_data %>%
    filter(rank == "species") %>%
    group_by(sample_id, trimming_tool, alignment_tool) %>%
    mutate(
      total_reads = sum(clade_reads),
      relative_abundance = (clade_reads / total_reads) * 100
    ) %>%
    ungroup() %>%
    mutate(relative_abundance = round(relative_abundance, 4))
  
  centrifuge_virus_data <- centrifuge_virus_data %>%
    filter(taxRank == "species") %>%
    group_by(sample_id, trimming_tool, alignment_tool) %>%
    mutate(
      total_reads = sum(numUniqueReads),
      relative_abundance = (numUniqueReads / total_reads) * 100
    ) %>%
    ungroup() %>%
    mutate(relative_abundance = round(relative_abundance, 4))  
  
  
  
  
  cat("Processing DNA and RNA data for centrifuge and kraken2 only...\n")
  
  # Process DNA data (from classification_results.RData)
  dna_data <- bind_rows(
    # Kraken2: use relative_abundance, filter for species level
    species_domian_kraken2uniq_results %>% 
      filter(rank == "species") %>%  # Only keep species level
      mutate(
        classification_tool = "kraken2uniq", 
        name = name, 
        abundance = relative_abundance,  # Use RELATIVE ABUNDANCE
        sample_type = "DNA",
        domain = domain
      ),
    
    # Centrifuge: use relative_abundance, filter for species level  
    species_domian_centrifuge_results %>% 
      filter(taxRank == "species") %>%  # Only keep species level
      mutate(
        classification_tool = "centrifuge", 
        name = name, 
        abundance = relative_abundance,  # Use RELATIVE ABUNDANCE 
        sample_type = "DNA",
        domain = domain
      ),
    species_domian_bracken_results %>% 
      filter(rank == "species") %>%  # Only keep species level
      mutate(
        classification_tool = "bracken", 
        name = name, 
        abundance = clade_reads,  # Use clade_reads for BRACKEN
        sample_type = "DNA",
        domain = domain
      )
  ) %>%
    filter(!is.na(name) & abundance > 0)
  
  # Process RNA data (from virus_data_R0-R13.RData)
  rna_data <- bind_rows(
    # Kraken2 RNA virus data
    kraken2_virus_data %>%
      filter(rank == "species") %>%
      mutate(
        classification_tool = "kraken2uniq",
        name = name,
        abundance = relative_abundance,
        sample_type = "RNA",
        domain = "Viruses"
      ),
    
    # Centrifuge RNA virus data
    centrifuge_virus_data %>%
      filter(taxRank == "species") %>%
      mutate(
        classification_tool = "centrifuge",
        name = name,
        abundance = relative_abundance,
        sample_type = "RNA",
        domain = "Viruses"
      ),
    bracken_virus_data %>%
      mutate(
        classification_tool = "bracken",
        name = name,
        abundance = clade_reads,
        sample_type = "RNA",
        domain = "Viruses"
      )
  ) %>%
    filter(!is.na(name) & abundance > 0)
  
  # Combine DNA and RNA data
  all_data <- bind_rows(dna_data, rna_data)
  
  # Select only the columns we need
  cols_to_keep <- c("sample_id", "trimming_tool", "alignment_tool", "classification_tool", "name", "abundance", "sample_type","domain")
  
  # Check which columns actually exist
  available_cols <- colnames(all_data)
  cols_to_keep <- intersect(cols_to_keep, available_cols)
  
  cat("Tools being analyzed: centrifuge, kraken2\n")
  cat("DNA observations:", nrow(dna_data), "\n")
  cat("RNA observations:", nrow(rna_data), "\n")
  cat("Total species-level observations:", nrow(all_data), "\n")
  
  # Use base R selection to avoid any_of() issues
  all_data <- all_data[, cols_to_keep, drop = FALSE]
  
  return(all_data)
}

# Conservative name standardization - only critical mappings
CRITICAL_NAME_MAPPING <- list(
  "Respirovirus pneumoniae" = "Human respirovirus 3",
  "Orthopneumovirus hominis" = "Human orthopneumovirus", 
  "Bocaparvovirus primate1" = "Primate bocaparvovirus 1",
  "Alphainfluenzavirus influenzae" = "Influenza A virus"
)

standardize_names <- function(data, name_column = "name") {
  data %>%
    mutate(!!sym(name_column) := recode(!!sym(name_column), !!!CRITICAL_NAME_MAPPING))
}

#===============================================================================
#
# PART 2: FALSE POSITIVE REMOVAL METHODS (SEPARATE FOR DNA/RNA)
#
#===============================================================================

# Get appropriate negative controls based on sample type
get_negative_controls <- function(sample_type) {
  if (sample_type == "DNA") {
    return(c("D0", "D5"))
  } else if (sample_type == "RNA") {
    return(c("R0", "R5"))
  } else {
    stop("Unknown sample type. Use 'DNA' or 'RNA'.")
  }
}

# Method 1: Z-score based filtering using appropriate negative controls
calculate_zscore_thresholds <- function(tool_data, sample_type) {
  negative_samples <- get_negative_controls(sample_type)
  
  # Use appropriate data for negative control calculation
  if (sample_type == "DNA") {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^D"))
  } else {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^R"))
  }
  
  negative_controls <- data_for_neg %>%
    filter(sample_id %in% negative_samples)
  
  if (nrow(negative_controls) == 0) {
    stop("No negative control data found for ", sample_type, ". Check sample IDs.")
  }
  
  zscore_thresholds <- negative_controls %>%
    group_by(trimming_tool, alignment_tool, classification_tool, name) %>%
    summarise(
      mean_abundance_neg = mean(abundance, na.rm = TRUE),
      sd_abundance_neg = sd(abundance, na.rm = TRUE),
      n_neg = n(),
      .groups = 'drop'
    ) %>%
    mutate(
      mean_abundance_neg = ifelse(is.na(mean_abundance_neg) | mean_abundance_neg == 0, 0.001, mean_abundance_neg),
      sd_abundance_neg = ifelse(is.na(sd_abundance_neg) | sd_abundance_neg == 0, 0.001, sd_abundance_neg)
    )
  
  return(zscore_thresholds)
}

apply_zscore_filter <- function(tool_data, zscore_thresholds, z_threshold = 2) {
  filtered_data <- tool_data %>%
    left_join(zscore_thresholds, by = c("trimming_tool", "alignment_tool", "classification_tool", "name")) %>%
    mutate(
      z_score = (abundance - mean_abundance_neg) / sd_abundance_neg,
      keep = ifelse(is.na(z_score) | is.infinite(z_score), TRUE, z_score > z_threshold)
    ) %>%
    filter(keep) %>%
    select(-mean_abundance_neg, -sd_abundance_neg, -n_neg, -z_score, -keep)
  
  return(filtered_data)
}

# Method 2: Fold-change based filtering
apply_fold_change_filter <- function(tool_data, fc_threshold = 5, sample_type) {
  negative_samples <- get_negative_controls(sample_type)
  
  # Use appropriate data for negative control calculation
  if (sample_type == "DNA") {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^D"))
  } else {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^R"))
  }
  
  # Calculate mean abundance in negatives
  neg_means <- data_for_neg %>%
    filter(sample_id %in% negative_samples) %>%
    group_by(trimming_tool, alignment_tool, classification_tool, name) %>%
    summarise(mean_neg_abundance = mean(abundance, na.rm = TRUE), .groups = 'drop') %>%
    mutate(mean_neg_abundance = ifelse(mean_neg_abundance == 0, 0.001, mean_neg_abundance))
  
  filtered_data <- tool_data %>%
    left_join(neg_means, by = c("trimming_tool", "alignment_tool", "classification_tool", "name")) %>%
    mutate(
      fold_change = abundance / mean_neg_abundance,
      keep = ifelse(is.na(fold_change) | is.infinite(fold_change), TRUE, fold_change > fc_threshold)
    ) %>%
    filter(keep) %>%
    select(-mean_neg_abundance, -fold_change, -keep)
  
  return(filtered_data)
}

# Method 3: Absolute abundance threshold
apply_abundance_threshold <- function(tool_data, abundance_threshold = 0.001) {
  tool_data %>%
    filter(abundance > abundance_threshold)
}

# Method 4: Presence in multiple negative controls
apply_negative_consensus_filter <- function(tool_data, max_negative_presence = 1, sample_type) {
  negative_samples <- get_negative_controls(sample_type)
  
  # Use appropriate data for negative control calculation
  if (sample_type == "DNA") {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^D"))
  } else {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^R"))
  }
  
  # Find microbes present in negatives
  neg_microbes <- data_for_neg %>%
    filter(sample_id %in% negative_samples & abundance > 0) %>%
    group_by(trimming_tool, alignment_tool, classification_tool, name) %>%
    summarise(n_negative_samples = n_distinct(sample_id), .groups = 'drop')
  
  filtered_data <- tool_data %>%
    left_join(neg_microbes, by = c("trimming_tool", "alignment_tool", "classification_tool", "name")) %>%
    mutate(
      n_negative_samples = ifelse(is.na(n_negative_samples), 0, n_negative_samples),
      keep = n_negative_samples <= max_negative_presence
    ) %>%
    filter(keep) %>%
    select(-n_negative_samples, -keep)
  
  return(filtered_data)
}

# Method 5: LOD/LOB (Limit of Detection/Blank) methods
calculate_lod_lob_thresholds <- function(tool_data, sample_type) {
  negative_samples <- get_negative_controls(sample_type)
  
  # Use appropriate data for negative control calculation
  if (sample_type == "DNA") {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^D"))
  } else {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^R"))
  }
  
  negative_controls <- data_for_neg %>%
    filter(sample_id %in% negative_samples)
  
  if (nrow(negative_controls) == 0) {
    stop("No negative control data found for LOD/LOB calculation for ", sample_type, ".")
  }
  
  lod_lob_thresholds <- negative_controls %>%
    group_by(trimming_tool, alignment_tool, classification_tool, name) %>%
    summarise(
      mean_blank = mean(abundance, na.rm = TRUE),
      sd_blank = sd(abundance, na.rm = TRUE),
      n_blank = n(),
      .groups = 'drop'
    ) %>%
    mutate(
      # Limit of Blank (LOB) = mean_blank + 1.645 * SD_blank (95% confidence)
      lob = mean_blank + 1.645 * sd_blank,
      # Limit of Detection (LOD) = LOB + 1.645 * SD_low_concentration_sample
      # Using common approximation: LOD = 3 * SD_blank when low concentration samples not available
      lod = pmax(3 * sd_blank, lob * 1.5),
      # Ensure minimum detection limits
      lob = ifelse(lob < 1, 1, lob),  # Minimum 1 read for LOB
      lod = ifelse(lod < 2, 2, lod)   # Minimum 2 reads for LOD
    )
  
  return(lod_lob_thresholds)
}

apply_lob_filter <- function(tool_data, lod_lob_thresholds) {
  filtered_data <- tool_data %>%
    left_join(lod_lob_thresholds, by = c("trimming_tool", "alignment_tool", "classification_tool", "name")) %>%
    mutate(
      keep = ifelse(is.na(lob), TRUE, abundance > lob)
    ) %>%
    filter(keep) %>%
    select(-mean_blank, -sd_blank, -n_blank, -lob, -lod, -keep)
  
  return(filtered_data)
}

apply_lod_filter <- function(tool_data, lod_lob_thresholds) {
  filtered_data <- tool_data %>%
    left_join(lod_lob_thresholds, by = c("trimming_tool", "alignment_tool", "classification_tool", "name")) %>%
    mutate(
      keep = ifelse(is.na(lod), TRUE, abundance > lod)
    ) %>%
    filter(keep) %>%
    select(-mean_blank, -sd_blank, -n_blank, -lob, -lod, -keep)
  
  return(filtered_data)
}

# Method 6: Percentile-based method
calculate_percentile_thresholds <- function(tool_data, percentile = 0.95, sample_type) {
  negative_samples <- get_negative_controls(sample_type)
  
  # Use appropriate data for negative control calculation
  if (sample_type == "DNA") {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^D"))
  } else {
    data_for_neg <- tool_data %>% filter(str_detect(sample_id, "^R"))
  }
  
  negative_controls <- data_for_neg %>%
    filter(sample_id %in% negative_samples)
  
  percentile_thresholds <- negative_controls %>%
    group_by(trimming_tool, alignment_tool, classification_tool, name) %>%
    summarise(
      percentile_threshold = quantile(abundance, percentile, na.rm = TRUE),
      n_neg = n(),
      .groups = 'drop'
    ) %>%
    mutate(
      percentile_threshold = ifelse(percentile_threshold < 1, 1, percentile_threshold)
    )
  
  return(percentile_thresholds)
}

apply_percentile_filter <- function(tool_data, percentile_thresholds) {
  filtered_data <- tool_data %>%
    left_join(percentile_thresholds, by = c("trimming_tool", "alignment_tool", "classification_tool", "name")) %>%
    mutate(
      keep = ifelse(is.na(percentile_threshold), TRUE, abundance > percentile_threshold)
    ) %>%
    filter(keep) %>%
    select(-percentile_threshold, -n_neg, -keep)
  
  return(filtered_data)
}

#===============================================================================
#
# PART 3: PERFORMANCE METRICS CALCULATION
#
#===============================================================================
# calculate_performance_metrics <- function(tool_data, ground_truth, sample_type, domain) {
#   # First, filter the tool_data to only include the current domain
#   tool_data <- tool_data %>% filter(domain == domain)
#   
#   # Map sample IDs (D1-D13 -> S1-S13, R1-R13 -> S1-S13)
#   if (sample_type == "DNA" && domain == "Eukaryota") {
#     sample_mapping <- setNames(paste0("S", 1:13), paste0("D", 1:13))
#     expected_types <- c("Fungi")
#   } else if (sample_type == "DNA" && domain == "Bacteria") {
#     sample_mapping <- setNames(paste0("S", 1:13), paste0("D", 1:13))
#     expected_types <- c("Bacteria")
#   } else if (sample_type == "DNA" && domain == "Viruses") {
#     sample_mapping <- setNames(paste0("S", 1:13), paste0("D", 1:13))
#     expected_types <- c("DNAvirus")
#   } else if (sample_type == "RNA" && domain == "Viruses") {
#     sample_mapping <- setNames(paste0("S", 1:13), paste0("R", 1:13))
#     expected_types <- c("RNAvirus")
#   } else {
#     stop("Invalid sample_type and domain combination")
#   }
#   
#   performance_results <- data.frame()
#   
#   for (sample_tool in unique(tool_data$sample_id)) {
#     # Skip negative controls
#     if (sample_tool %in% c("D0", "R0", "D5", "R5")) next
#     
#     # Determine ground truth sample
#     ground_truth_sample <- sample_mapping[sample_tool]
#     
#     if (is.na(ground_truth_sample)) next
#     
#     # Get expected microbes from ground truth
#     expected <- ground_truth %>%
#       filter(sample == ground_truth_sample & type %in% expected_types) %>%
#       pull(taxonomic_name)
#     
#     # Skip if no ground truth for this sample
#     if (length(expected) == 0) next
#     
#     # Calculate metrics for each tool combination
#     tool_combinations <- tool_data %>%
#       filter(sample_id == sample_tool) %>%
#       distinct(trimming_tool, alignment_tool, classification_tool)
#     
#     for (i in 1:nrow(tool_combinations)) {
#       combo <- tool_combinations[i, ]
#       
#       detected <- tool_data %>%
#         filter(sample_id == sample_tool &
#                  trimming_tool == combo$trimming_tool &
#                  alignment_tool == combo$alignment_tool &
#                  classification_tool == combo$classification_tool) %>%
#         pull(name)
#       
#       # Calculate metrics
#       tp <- sum(detected %in% expected)
#       fp <- sum(!detected %in% expected)
#       fn <- sum(!expected %in% detected)
#       
#       precision <- ifelse((tp + fp) > 0, tp / (tp + fp), 0)
#       recall <- ifelse((tp + fn) > 0, tp / (tp + fn), 0)
#       f1_score <- ifelse((precision + recall) > 0, 
#                          2 * precision * recall / (precision + recall), 0)
#       
#       performance_results <- bind_rows(performance_results, data.frame(
#         sample_id = sample_tool,
#         sample_type = sample_type,
#         ground_truth_sample = ground_truth_sample,
#         trimming_tool = combo$trimming_tool,
#         alignment_tool = combo$alignment_tool,
#         classification_tool = combo$classification_tool,
#         domain = domain,
#         tp = tp,
#         fp = fp,
#         fn = fn,
#         precision = precision,
#         recall = recall,
#         f1_score = f1_score,
#         stringsAsFactors = FALSE
#       ))
#     }
#   }
#   
#   return(performance_results)
# }
calculate_performance_metrics <- function(tool_data, ground_truth, sample_type, domain) {
  # Map sample IDs (D1-D13 -> S1-S13, R1-R13 -> S1-S13)
  if (sample_type == "DNA" && domain == "Eukaryota") {
    sample_mapping <- setNames(paste0("S", 1:13), paste0("D", 1:13))
    expected_types <- c("Fungi")
  } else if (sample_type == "DNA" && domain == "Bacteria") {
    sample_mapping <- setNames(paste0("S", 1:13), paste0("D", 1:13))
    expected_types <- c("Bacteria")
  } else if (sample_type == "DNA" && domain == "Viruses") {
    sample_mapping <- setNames(paste0("S", 1:13), paste0("D", 1:13))
    expected_types <- c("DNAvirus")
  } else if (sample_type == "RNA" && domain == "Viruses") {
    sample_mapping <- setNames(paste0("S", 1:13), paste0("R", 1:13))
    expected_types <- c("RNAvirus")
  } else {
    stop("Invalid sample_type and domain combination")
  }

  performance_results <- data.frame()

  for (sample_tool in unique(tool_data$sample_id)) {
    # Skip negative controls
    if (sample_tool %in% c("D0", "R0", "D5", "R5")) next

    # Determine ground truth sample
    ground_truth_sample <- sample_mapping[sample_tool]

    if (is.na(ground_truth_sample)) next

    # Get expected microbes from ground truth
    expected <- ground_truth %>%
      filter(sample == ground_truth_sample & type %in% expected_types) %>%
      pull(taxonomic_name)

    # Skip if no ground truth for this sample
    if (length(expected) == 0) next

    # Calculate metrics for each tool combination
    tool_combinations <- tool_data %>%
      filter(sample_id == sample_tool) %>%
      distinct(trimming_tool, alignment_tool, classification_tool)

    for (i in 1:nrow(tool_combinations)) {
      combo <- tool_combinations[i, ]

      detected <- tool_data %>%
        filter(sample_id == sample_tool &
                 trimming_tool == combo$trimming_tool &
                 alignment_tool == combo$alignment_tool &
                 classification_tool == combo$classification_tool &
                 domain == domain) %>%
        pull(name)

      # Calculate metrics
      tp <- sum(detected %in% expected)
      fp <- sum(!detected %in% expected)
      fn <- sum(!expected %in% detected)

      precision <- ifelse((tp + fp) > 0, tp / (tp + fp), 0)
      recall <- ifelse((tp + fn) > 0, tp / (tp + fn), 0)
      f1_score <- ifelse((precision + recall) > 0,
                         2 * precision * recall / (precision + recall), 0)

      performance_results <- bind_rows(performance_results, data.frame(
        sample_id = sample_tool,
        sample_type = sample_type,
        ground_truth_sample = ground_truth_sample,
        trimming_tool = combo$trimming_tool,
        alignment_tool = combo$alignment_tool,
        classification_tool = combo$classification_tool,
        domain = domain,
        tp = tp,
        fp = fp,
        fn = fn,
        precision = precision,
        recall = recall,
        f1_score = f1_score,
        stringsAsFactors = FALSE
      ))
    }
  }

  return(performance_results)
}

#===============================================================================
#
# PART 4: COMPREHENSIVE EVALUATION FUNCTION (SEPARATE FOR DNA/RNA)
#
#===============================================================================

# Updated evaluation function with better error handling and domain support
evaluate_fp_removal_methods <- function() {
  
  cat("Loading data...\n")
  ground_truth <- load_ground_truth()
  tool_data <- load_tool_data() %>%
    standardize_names()
  
  # Separate DNA and RNA data
  dna_data <- tool_data %>% filter(str_detect(sample_id, "^D"))
  rna_data <- tool_data %>% filter(str_detect(sample_id, "^R"))
  
  # Remove negative controls from main analysis
  dna_analysis <- dna_data %>% filter(!sample_id %in% c("D0", "D5"))
  rna_analysis <- rna_data %>% filter(!sample_id %in% c("R0", "R5"))
  
  cat("Species-level data summary:\n")
  cat("DNA samples (D1-D13):", nrow(dna_analysis), "observations\n")
  cat("RNA samples (R1-R13):", nrow(rna_analysis), "observations\n")
  cat("Unique species in DNA:", n_distinct(dna_analysis$name), "\n")
  cat("Unique species in RNA:", n_distinct(rna_analysis$name), "\n")
  
  # Check if negative controls exist
  dna_negatives <- dna_data %>% filter(sample_id %in% c("D0", "D5"))
  rna_negatives <- rna_data %>% filter(sample_id %in% c("R0", "R5"))
  
  cat("DNA negative controls found:", nrow(dna_negatives), "observations\n")
  cat("RNA negative controls found:", nrow(rna_negatives), "observations\n")
  
  # Define filtering methods to test - SEPARATE FOR DNA AND RNA
  filtering_methods <- list(
    list(name = "No Filtering", 
         filter_func = function(data, sample_type) data),
    
    # Abundance threshold methods (don't need negative controls)
    list(name = "Abundance > 0.1% ", 
         filter_func = function(data, sample_type) apply_abundance_threshold(data, 0.001)),
    list(name = "Abundance > 0.5% ", 
         filter_func = function(data, sample_type) apply_abundance_threshold(data, 0.005))
  )
  
  # Only add methods that require negative controls if negatives exist
  if (nrow(dna_negatives) > 0 && nrow(rna_negatives) > 0) {
    cat("Adding methods that require negative controls...\n")
    
    methods_with_negatives <- list(
      # Z-score methods
      list(name = "Z-score (Z>2)", 
           filter_func = function(data, sample_type) {
             if (sample_type == "DNA") {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^D"))
             } else {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^R"))
             }
             thresholds <- calculate_zscore_thresholds(full_data_for_thresholds, sample_type)
             apply_zscore_filter(data, thresholds, 2)
           }),
      list(name = "Z-score (Z>3)", 
           filter_func = function(data, sample_type) {
             if (sample_type == "DNA") {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^D"))
             } else {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^R"))
             }
             thresholds <- calculate_zscore_thresholds(full_data_for_thresholds, sample_type)
             apply_zscore_filter(data, thresholds, 3)
           }),
      
      # Fold-change methods
      list(name = "Fold Change (FC>2)", 
           filter_func = function(data, sample_type) apply_fold_change_filter(data, 2, sample_type)),
      list(name = "Fold Change (FC>4)", 
           filter_func = function(data, sample_type) apply_fold_change_filter(data, 4, sample_type)),
      
      # Negative consensus methods
      list(name = "Neg Consensus (max 1)", 
           filter_func = function(data, sample_type) apply_negative_consensus_filter(data, 1, sample_type)),
      list(name = "Neg Consensus (max 0)", 
           filter_func = function(data, sample_type) apply_negative_consensus_filter(data, 0, sample_type)),
      
      # LOD/LOB methods
      list(name = "LOB Filter", 
           filter_func = function(data, sample_type) {
             if (sample_type == "DNA") {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^D"))
             } else {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^R"))
             }
             thresholds <- calculate_lod_lob_thresholds(full_data_for_thresholds, sample_type)
             apply_lob_filter(data, thresholds)
           }),
      list(name = "LOD Filter", 
           filter_func = function(data, sample_type) {
             if (sample_type == "DNA") {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^D"))
             } else {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^R"))
             }
             thresholds <- calculate_lod_lob_thresholds(full_data_for_thresholds, sample_type)
             apply_lod_filter(data, thresholds)
           }),
      
      # Percentile methods
      list(name = "95th Percentile", 
           filter_func = function(data, sample_type) {
             if (sample_type == "DNA") {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^D"))
             } else {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^R"))
             }
             thresholds <- calculate_percentile_thresholds(full_data_for_thresholds, 0.95, sample_type)
             apply_percentile_filter(data, thresholds)
           }),
      list(name = "99th Percentile", 
           filter_func = function(data, sample_type) {
             if (sample_type == "DNA") {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^D"))
             } else {
               full_data_for_thresholds <- tool_data %>% filter(str_detect(sample_id, "^R"))
             }
             thresholds <- calculate_percentile_thresholds(full_data_for_thresholds, 0.99, sample_type)
             apply_percentile_filter(data, thresholds)
           })
    )
    
    filtering_methods <- c(filtering_methods, methods_with_negatives)
  } else {
    cat("Warning: Negative controls not found. Skipping methods that require negative controls.\n")
  }
  
  results <- list()
  
  # Evaluate methods separately for DNA and RNA
  for (sample_type in c("DNA", "RNA")) {
    cat("\nEvaluating methods for", sample_type, "samples...\n")
    
    analysis_data <- if (sample_type == "DNA") dna_analysis else rna_analysis
    
    for (method in filtering_methods) {
      method_name <- method$name
      cat("  Evaluating method:", method_name, "\n")
      
      # Evaluate for each domain
      for (eachdomain in c("Eukaryota", "Bacteria", "Viruses")) {
        # Skip incompatible combinations
        if (sample_type == "RNA" && eachdomain %in% c("Eukaryota", "Bacteria")) {
          cat("    - Skipping", eachdomain, "for RNA samples (only Viruses expected)\n")
          next
        }
        
        domain_method_name <- paste(method_name, "(", sample_type, "-", eachdomain, ")", sep = "")
        cat("    - Domain:", eachdomain, "\n")
        
        # Apply filtering with appropriate sample type
        tryCatch({
          filtered_data <- method$filter_func(analysis_data, sample_type)
          
          # Calculate performance metrics
          performance <- calculate_performance_metrics(filtered_data, ground_truth, sample_type, eachdomain)
          
          # Store results with unique key
          results[[domain_method_name]] <- list(
            method_name = method_name,
            sample_type = sample_type,
            domain = eachdomain,
            filtered_data = filtered_data,
            performance = performance
          )
          
          cat("      Remaining species:", n_distinct(filtered_data$name), "\n")
          cat("      Total observations:", nrow(filtered_data), "\n")
          if (nrow(performance) > 0) {
            cat("      Average F1-score:", mean(performance$f1_score, na.rm = TRUE), "\n")
          }
        }, error = function(e) {
          cat("    - ERROR in method for domain", eachdomain, ":", e$message, "\n")
          # Store error information
          results[[domain_method_name]] <- list(
            method_name = method_name,
            sample_type = sample_type,
            domain = eachdomain,
            error = e$message
          )
        })
      }
    }
  }
  
  return(results)
}

#===============================================================================
#
# PART 5: RUN THE EVALUATION AND SAVE RESULTS
#
#===============================================================================

# Run the evaluation
cat("Starting comprehensive evaluation of false positive removal methods...\n")
results <- evaluate_fp_removal_methods()

# Save results
save(results, file = "fp_removal_evaluation_results.RData")

# Extract performance metrics for summary
performance_summary <- map_dfr(results, function(x) {
  if (!is.null(x$performance) && nrow(x$performance) > 0) {
    x$performance %>%
      group_by(sample_type, domain, trimming_tool, alignment_tool, classification_tool) %>%
      summarise(
        mean_precision = mean(precision, na.rm = TRUE),
        mean_recall = mean(recall, na.rm = TRUE),
        mean_f1 = mean(f1_score, na.rm = TRUE),
        .groups = 'drop'
      ) %>%
      mutate(method_name = x$method_name)
  } else {
    NULL
  }
}, .id = "method_domain")

# Save performance summary
write.csv(performance_summary, "performance_summary.csv", row.names = FALSE)

cat("\nEvaluation completed successfully!\n")
cat("Results saved to:\n")
cat("  - fp_removal_evaluation_results.RData (full results)\n")
cat("  - performance_summary.csv (summary metrics)\n")



# #===============================================================================
# #
# # PART 6: VISUALIZATION AND REPORTING (SEPARATE FOR DNA/RNA)
# #
# #===============================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(FNN)       # for normalization helpers
library(ggplot2)
library(ggrepel)
setwd("~/dataanalysis/projects/comparise_tools/taxa_output")
load("fp_removal_evaluation_results.RData")
# 1. IMPROVED DATA EXTRACTION WITH ERROR HANDLING
performance_list <- map(results, safely(~{
  method_info <- .x$method_name
  sample_type_info <- .x$sample_type
  domain <- .x$domain
  perf_df <- .x$performance
  
  # Check if required columns exist
  required_cols <- c("trimming_tool", "alignment_tool", "classification_tool", "precision", "recall", "f1_score")
  if(!all(required_cols %in% names(perf_df))) {
    stop("Missing required columns in performance data")
  }
  
  # Extract method name without sample type
  method_base <- gsub("\\(DNA\\)|\\(RNA\\)", "", method_info) %>% 
    trimws()
  
  # Create new tool combination including method
  perf_df$tool_combination <- paste(
    perf_df$trimming_tool,
    perf_df$alignment_tool,
    perf_df$classification_tool,
    method_base,
    sep = " | "
  )
  
  perf_df$method <- method_base
  perf_df$full_method_name <- method_info
  perf_df$sample_type <- sample_type_info
  
  return(perf_df)
}))

# Check for errors and extract successful results
errors <- map(performance_list, "error") %>% compact()
if(length(errors) > 0) {
  warning("Some methods had errors: ", paste(names(errors), collapse = ", "))
}

all_performance <- performance_list %>% 
  map("result") %>% 
  compact() %>% 
  bind_rows(.id = "original_method")

# Remove any rows with NA in critical metrics
all_performance <- all_performance %>%
  filter(!is.na(precision), !is.na(recall), !is.na(f1_score))


all_performance_final <- all_performance %>%
  mutate(method = case_when(
    classification_tool == "bracken" ~ "Bracken",
    TRUE ~ method  # keep original value for other cases
  ),
  classification_tool = case_when(
    classification_tool == "bracken" ~ "K",
    classification_tool == "kraken2uniq" ~ "K",
    classification_tool == "centrifuge" ~ "C",
    TRUE ~ classification_tool  # keep original value for other cases
  ),
  trimming_tool = case_when(
    trimming_tool == "fastp" ~ "F",
    trimming_tool == "soapnuke" ~ "S", 
    trimming_tool == "trimmomatic" ~ "T",
    TRUE ~ trimming_tool  # keep all other values as they are
  ),
  alignment_tool = case_when(
    alignment_tool == "bbmap" ~ "Bb",
    alignment_tool == "bt2" ~ "Bt2",
    alignment_tool == "bm2" ~ "Bm2",
    TRUE ~ alignment_tool  # keep all other values as they are
  )
  )

filteredFP_data <- all_performance_final %>%
  filter(
    !(trimming_tool == "none" | alignment_tool == "none")
  )
save(filteredFP_data, file = 'filteredFP_data.RData')

#===============================================================================
#
#  Cluster based on recall and weighted by precison 
#
#===============================================================================
library(pheatmap)
load("filteredFP_data.RData")
create_fpremoval_heatmap <- function(analysis_type_name,domain) {
  
  # Filter data - exclude MetaPhlAn
  subset_data <- filteredFP_data[filteredFP_data$sample_type == analysis_type_name & filteredFP_data$domain == domain, ]
  if (nrow(subset_data) == 0) {
    message("No data (after MetaPhlAn exclusion) for: ", analysis_type_name)
    return(NULL)
  }
  
  # Create tool combinations
  tool_combos <- paste(subset_data$trimming_tool, 
                       subset_data$alignment_tool, 
                       subset_data$classification_tool, 
                       subset_data$method, sep = "|")
  
  # Create unique combinations
  unique_combos <- unique(tool_combos)
  unique_samples <- unique(subset_data$ground_truth_sample)
  
  # Create matrices for recall and precision
  recall_matrix <- matrix(0, 
                          nrow = length(unique_combos), 
                          ncol = length(unique_samples),
                          dimnames = list(unique_combos, unique_samples))
  
  precision_matrix <- matrix(0,
                             nrow = length(unique_combos),
                             ncol = length(unique_samples),
                             dimnames = list(unique_combos, unique_samples))
  
  # Fill matrices
  for(i in 1:nrow(subset_data)) {
    combo <- tool_combos[i]
    sample <- subset_data$ground_truth_sample[i]
    recall_value <- subset_data$recall[i]
    precision_value <- subset_data$precision[i]
    
    if (is.finite(recall_value)) {
      recall_matrix[combo, sample] <- recall_value
    }
    if (is.finite(precision_value)) {
      precision_matrix[combo, sample] <- precision_value
    }
  }
  
  # Calculate average precision per tool combination for annotation
  avg_precision <- rowMeans(precision_matrix, na.rm = TRUE)
  
  # Create annotation data frame
  annotation_row <- data.frame(
    Avg_Precision = avg_precision
  )
  
  # Remove rows with all zeros in recall
  row_sums <- rowSums(recall_matrix)
  recall_matrix <- recall_matrix[row_sums > 0, , drop = FALSE]
  annotation_row <- annotation_row[row_sums > 0, , drop = FALSE]
  
  if (nrow(recall_matrix) == 0) {
    message("No non-zero recall data for: ", analysis_type_name)
    return(NULL)
  }
  
  # Define colors for precision annotation
  precision_palette <- colorRampPalette(c("#440154", "#31688e", "#35b779", "#fde725"))(100) #colorRampPalette(c("#f7f7f7", "#fddbc7", "#f4a582", "#d6604d", "#b2182b"))(100)
  
  # Create heatmap
  tool_heatmap <- pheatmap(
    recall_matrix,
    #main = paste("Recall -", analysis_type_name, "\n(No MetaPhlAn)"),
    main = paste("Recall -", analysis_type_name, "\n", domain),
    color = colorRampPalette(c("#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"))(100),
    scale = "none",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    annotation_row = annotation_row,
    annotation_colors = list(Avg_Precision = precision_palette),
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_row = 8,
    fontsize_col = 9,
    border_color = "grey60",
    cellwidth = 15,
    cellheight = 12,
    annotation_legend = TRUE,
    legend = TRUE
  )
  ggsave(paste0("../taxa_result/taxa_tool_comb_FPheatmap",analysis_type_name,domain,".pdf"), plot = tool_heatmap, 
         width = 16, height = 48, dpi = 600, bg = "white", limitsize = F)
}

# Create enhanced heatmaps
create_fpremoval_heatmap("DNA","Eukaryota")
create_fpremoval_heatmap("DNA","Bacteria")
create_fpremoval_heatmap("DNA","Viruses")
create_fpremoval_heatmap("RNA","Viruses")


#=========================================================================================================================
library(circlize)      # For circular heatmap visualization
library(dplyr)         # For data manipulation and filtering
library(ComplexHeatmap) # For creating legends (Legend function)
library(grid)  

create_fpremoval_circleheatmap <- function(analysis_type_name, domain) {
  
  # Filter data - exclude MetaPhlAn
  subset_data <- filteredFP_data[filteredFP_data$sample_type == analysis_type_name & filteredFP_data$domain == domain, ]
  
  if (nrow(subset_data) == 0) {
    message("No data for: ", analysis_type_name, " - ", domain)
    return(NULL)
  }
  
  # Create unique tool combinations
  subset_data <- subset_data %>%
    mutate(tool_combo = paste(trimming_tool, alignment_tool, classification_tool, method, sep = "|"))
  
  unique_combos <- unique(subset_data$tool_combo)
  unique_samples <- unique(subset_data$ground_truth_sample)
  
  # Build recall matrix
  recall_matrix <- matrix(NA,
                          nrow = length(unique_combos),
                          ncol = length(unique_samples),
                          dimnames = list(unique_combos, unique_samples))
  
  # Build precision matrix
  precision_matrix <- matrix(NA,
                             nrow = length(unique_combos),
                             ncol = length(unique_samples),
                             dimnames = list(unique_combos, unique_samples))
  
  for (i in 1:nrow(subset_data)) {
    combo <- subset_data$tool_combo[i]
    sample <- subset_data$ground_truth_sample[i]
    recall_value <- subset_data$recall[i]
    precision_value <- subset_data$precision[i]
    
    if (is.finite(recall_value)) recall_matrix[combo, sample] <- recall_value
    if (is.finite(precision_value)) precision_matrix[combo, sample] <- precision_value
  }
  
  # Remove empty rows and handle NAs
  row_sums <- rowSums(recall_matrix, na.rm = TRUE)
  recall_matrix <- recall_matrix[row_sums > 0, , drop = FALSE]
  precision_matrix <- precision_matrix[rownames(recall_matrix), , drop = FALSE]
  
  # Replace NAs with 0 for clustering
  recall_matrix[is.na(recall_matrix)] <- 0
  precision_matrix[is.na(precision_matrix)] <- 0
  
  if (nrow(recall_matrix) == 0) {
    message("No non-zero recall data for: ", analysis_type_name, " - ", domain)
    return(NULL)
  }
  
  # Calculate average precision per tool combination
  avg_precision <- rowMeans(precision_matrix, na.rm = TRUE)
  
  message("Matrix dimensions: ", nrow(recall_matrix), " rows x ", ncol(recall_matrix), " columns")
  message("Average precision range: ", round(min(avg_precision, na.rm = TRUE), 4), " - ", 
          round(max(avg_precision, na.rm = TRUE), 4))
  
  # Adjust parameters based on data size
  n_rows <- nrow(recall_matrix)
  gap_degree <- max(0.5, 360 / n_rows * 0.5)
  
  # Define colors
  recall_range <- range(recall_matrix, na.rm = TRUE)
  recall_colors <- colorRamp2(seq(recall_range[1], recall_range[2], length = 100),
                              colorRampPalette(c("#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"))(100))
  
  precision_range <- range(avg_precision, na.rm = TRUE)
  precision_colors <- colorRamp2(seq(precision_range[1], precision_range[2], length = 100),
                                 colorRampPalette(c("#440154", "#31688e", "#35b779", "#fde725"))(100))
  
  # Export to PDF
  pdf_file <- paste0("../taxa_result/taxa_tool_comb_CIRCLEheatmap_", analysis_type_name, "_", domain, ".pdf")
  pdf_width <- 16
  pdf_height <- 16
  pdf(pdf_file, width = pdf_width, height = pdf_height)
  
  # Single plot area - no layout splitting
  par(mar = c(1, 1, 3, 1))
  
  # Set up circular parameters
  circos.clear()
  circos.par(
    start.degree = 90,
    gap.degree = gap_degree,
    track.margin = c(0.002, 0.002),
    points.overflow.warning = FALSE
  )
  
  # Create average precision matrix for the INNER track
  avg_precision_matrix <- as.matrix(avg_precision)
  colnames(avg_precision_matrix) <- "Avg_Precision"
  
  # Create recall track FIRST (will be INNER circle)
  circos.heatmap(
    recall_matrix,
    col = recall_colors,
    cluster = TRUE,  # Enable clustering based on recall
    rownames.side = "outside",
    rownames.cex = 0.7,
    track.height = 0.2,
    dend.side = "inside",  # Dendrogram inside the circle
    dend.track.height = 0.1  # Height for dendrogram
  )
  
  # Create precision track SECOND (will be OUTER circle)
  circos.heatmap(
    avg_precision_matrix,
    col = precision_colors,
    cluster = FALSE,  # No clustering for single column
    track.height = 0.08,
    dend.side = "none",
    rownames.side = "none"  # No row names for outer track
  )
  
  # Add title
  title(main = paste("Circular Heatmap -", analysis_type_name, "-", domain,
                     "\nInner: Recall (clustered) | Outer: Avg Precision |", n_rows, "tool combinations"), 
        cex.main = 1.0)
  
  # ADD LEGENDS IN THE CENTER OF THE CIRCLE
  # Calculate center position
  center_x <- 0.5  # Center of the plot in normalized coordinates
  center_y <- 0.5
  
  # Create legends
  lgd_recall <- Legend(
    at = round(seq(recall_range[1], recall_range[2], length = 5), 3),
    col_fun = recall_colors,
    title_position = "topleft",
    title = "Recall",
    direction = "vertical",  # Vertical for center placement
    legend_height = unit(3, "cm"),
    legend_width = unit(0.8, "cm"),
    title_gp = gpar(fontsize = 10),
    labels_gp = gpar(fontsize = 8)
  )
  
  lgd_precision <- Legend(
    at = round(seq(precision_range[1], precision_range[2], length = 5), 3),
    col_fun = precision_colors,
    title_position = "topleft",
    title = "Avg Precision", 
    direction = "vertical",  # Vertical for center placement
    legend_height = unit(3, "cm"),
    legend_width = unit(0.8, "cm"),
    title_gp = gpar(fontsize = 10),
    labels_gp = gpar(fontsize = 8)
  )
  
  # Draw legends in the center - REMOVE newpage = FALSE
  pushViewport(viewport(x = center_x, y = center_y, width = unit(6, "cm"), height = unit(4, "cm")))
  
  # Arrange legends side by side in the center
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(2, 2), "cm"))))
  
  # Recall legend on left
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  draw(lgd_recall)  # Remove newpage = FALSE
  popViewport()
  
  # Precision legend on right
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  draw(lgd_precision)  # Remove newpage = FALSE
  popViewport()
  
  popViewport()  # pop layout
  popViewport()  # pop center viewport
  
  # Close device
  dev.off()
  message("Created: ", pdf_file)
  
  # Clear circos
  circos.clear()
  
  return(list(
    recall_matrix = recall_matrix,
    avg_precision = avg_precision,
    precision_range = precision_range
  ))
}

# Test the function
create_fpremoval_circleheatmap("DNA", "Eukaryota")
create_fpremoval_circleheatmap("DNA", "Bacteria")
create_fpremoval_circleheatmap("DNA", "Viruses")
create_fpremoval_circleheatmap("RNA", "Viruses")

#=========================================================================================================================

# 
set.seed(2017)
create_fpremoval_network("DNA","Bacteria")
set.seed(2017)
create_fpremoval_network("DNA","Viruses")
set.seed(2017)
create_fpremoval_network("RNA","Viruses")
#set.seed(1985)
#set.seed(2011)
set.seed(2017)
create_fpremoval_network("DNA","Eukaryota")

create_fpremoval_network <- function(analysis_type_name, domain) {
  
  # Load required libraries
  library(igraph)
  library(ggplot2)
  library(dplyr)
  library(ggraph)
  library(tidygraph)
  library(ggforce)
  # Filter data - exclude MetaPhlAn (using your existing code)
  subset_data <- filteredFP_data[filteredFP_data$sample_type == analysis_type_name & filteredFP_data$domain == domain, ]
  if (nrow(subset_data) == 0) {
    message("No data (after MetaPhlAn exclusion) for: ", analysis_type_name)
    return(NULL)
  }
  
  # Create tool combinations (using your existing code)
  tool_combos <- paste(subset_data$trimming_tool, 
                       subset_data$alignment_tool, 
                       subset_data$classification_tool, 
                       subset_data$method,
                       subset_data$domain, sep = "|")
  
  # Create unique combinations
  unique_combos <- unique(tool_combos)
  unique_samples <- unique(subset_data$ground_truth_sample)
  
  # Create matrices for recall and precision (using your existing code)
  recall_matrix <- matrix(0, 
                          nrow = length(unique_combos), 
                          ncol = length(unique_samples),
                          dimnames = list(unique_combos, unique_samples))
  
  precision_matrix <- matrix(0,
                             nrow = length(unique_combos),
                             ncol = length(unique_samples),
                             dimnames = list(unique_combos, unique_samples))
  
  # Fill matrices (using your existing code)
  for(i in 1:nrow(subset_data)) {
    combo <- tool_combos[i]
    sample <- subset_data$ground_truth_sample[i]
    recall_value <- subset_data$recall[i]
    precision_value <- subset_data$precision[i]
    
    if (is.finite(recall_value)) {
      recall_matrix[combo, sample] <- recall_value
    }
    if (is.finite(precision_value)) {
      precision_matrix[combo, sample] <- precision_value
    }
  }
  
  # Calculate average precision per tool combination
  avg_precision <- rowMeans(precision_matrix, na.rm = TRUE)
  
  # Calculate sum of recall values per tool combination
  sum_recall <- rowSums(recall_matrix, na.rm = TRUE)
  
  # Remove rows with all zeros in recall
  row_sums <- rowSums(recall_matrix)
  recall_matrix <- recall_matrix[row_sums > 0, , drop = FALSE]
  avg_precision <- avg_precision[row_sums > 0]
  sum_recall <- sum_recall[row_sums > 0]
  
  if (nrow(recall_matrix) == 0) {
    message("No non-zero recall data for: ", analysis_type_name)
    return(NULL)
  }
  
  # Create node data
  node_data <- data.frame(
    combo = rownames(recall_matrix),
    sum_recall = sum_recall,
    avg_precision = avg_precision,
    has_no_filtering = grepl("No Filtering", rownames(recall_matrix)),
    stringsAsFactors = FALSE
  )
  
  # Identify top 5 combinations by average precision (overall)
  top_5_overall <- node_data %>%
    arrange(desc(avg_precision)) %>%
    head(5) %>%
    pull(combo)
  
  # Create distance matrix based on recall profiles (similar to heatmap clustering)
  distance_matrix <- dist(recall_matrix, method = "euclidean")
  
  # Perform hierarchical clustering (like heatmap)
  hc <- hclust(distance_matrix, method = "complete")
  
  # Cut tree to get clusters - you can adjust the number of clusters
  num_clusters <- min(10, nrow(recall_matrix) %/% 3)  # Adaptive cluster number
  clusters <- cutree(hc, k = num_clusters)
  
  # Add cluster information to node_data
  node_data$cluster <- clusters[match(node_data$combo, names(clusters))]
  
  # Find clusters that contain at least one "No Filtering" combination
  clusters_with_no_filtering <- node_data %>%
    group_by(cluster) %>%
    filter(any(has_no_filtering)) %>%
    pull(cluster) %>%
    unique()
  
  # Identify top 5 combinations by average precision in clusters with "No Filtering"
  top_5_no_filtering_clusters <- node_data %>%
    filter(cluster %in% clusters_with_no_filtering) %>%
    group_by(cluster) %>%
    arrange(desc(avg_precision)) %>%
    slice_head(n = 5) %>%
    ungroup() %>%
    pull(combo)
  
  # Create adjacency matrix based on similarity within clusters
  similarity_matrix <- 1 - as.matrix(distance_matrix)/max(distance_matrix)
  
  # Create graph from similarity matrix (only keep strong similarities)
  similarity_threshold <- 0.7  # Adjust this to control edge density
  adj_matrix <- similarity_matrix
  adj_matrix[adj_matrix < similarity_threshold] <- 0
  diag(adj_matrix) <- 0  # Remove self-loops
  
  g <- graph_from_adjacency_matrix(
    adj_matrix, 
    mode = "undirected", 
    weighted = TRUE,
    diag = FALSE
  )
  
  # Add node attributes
  V(g)$size <- node_data$sum_recall[match(V(g)$name, node_data$combo)]
  V(g)$avg_precision <- node_data$avg_precision[match(V(g)$name, node_data$combo)]
  V(g)$shape <- ifelse(node_data$has_no_filtering[match(V(g)$name, node_data$combo)], 
                       "square", "circle")
  V(g)$cluster <- node_data$cluster[match(V(g)$name, node_data$combo)]
  V(g)$has_no_filtering <- node_data$has_no_filtering[match(V(g)$name, node_data$combo)]
  
  # Set labels: combine overall top 5 and top 5 from clusters with "No Filtering"
  all_labels <- unique(c(top_5_overall, top_5_no_filtering_clusters))
  V(g)$label <- ifelse(V(g)$name %in% all_labels, V(g)$name, "")
  
  # Create label type for potential coloring (optional)
  V(g)$label_type <- ifelse(V(g)$name %in% top_5_overall & V(g)$name %in% top_5_no_filtering_clusters, 
                            "Both", 
                            ifelse(V(g)$name %in% top_5_overall, 
                                   "Overall Top 5", 
                                   "No Filtering Cluster Top 5"))
  
  # Use a layout that respects the hierarchical clustering
  layout_matrix <- layout_with_fr(g)
  
  # Create a more structured layout based on clusters
  cluster_layout <- layout_with_fr(g)
  
  # Adjust layout to separate clusters
  for (cluster_id in unique(clusters)) {
    cluster_nodes <- which(clusters == cluster_id)
    if (length(cluster_nodes) > 1) {
      # Slightly separate clusters
      cluster_center <- colMeans(cluster_layout[cluster_nodes, ])
      cluster_layout[cluster_nodes, ] <- cluster_layout[cluster_nodes, ] + 
        (cluster_layout[cluster_nodes, ] - cluster_center) * 1.2
    }
  }
  
  # Create the network plot
  network_plot <- ggraph(g, layout = cluster_layout) + 
    geom_edge_link(aes(alpha = weight), color = "grey80", show.legend = FALSE) +
    geom_node_point(aes(size = size, color = avg_precision, shape = shape), 
                    alpha = 0.8) +
    geom_node_text(aes(label = label, color = avg_precision), 
                   repel = TRUE, size = 3, 
                   point.padding = 0.2, segment.color = "grey50",
                   max.overlaps = 200, show.legend = FALSE) +
    scale_color_gradientn(
      #colors = c("#f7f7f7", "#fddbc7", "#f4a582", "#d6604d", "#b2182b"),
      #colors = c("#440154", "#3b528b", "#21918c", "#5ec962", "#fde725"),
      #colors = c("#4575b4", "#91bfdb", "#e0f3f8", "#fee090", "#fc8d59", "#d73027"),
      #colors = c("#08306b", "#08519c", "#2171b5", "#4292c6", "#6baed6", "#9ecae1", "#c6dbef", "#deebf7"),
      colors = c("#00441b", "#1b7837", "#5aae61", "#a6dba0", "#d9f0d3", "#e7d4e8", "#c2a5cf", "#9970ab", "#762a83"),
      #colors = c("#67000d", "#a50f15", "#cb181d", "#ef3b2c", "#fb6a4a", "#fc9272", "#fcbba1", "#fee5d9"),
      name = "Avg Precision"
    ) +
    scale_size_continuous(
      name = "Sum of Recall",
      range = c(3, 12),
      breaks = pretty(node_data$sum_recall, n = 5)
    ) +
    scale_shape_manual(
      name = "Filtering Type",
      values = c("circle" = 16, "square" = 15),
      labels = c("circle" = "With Filtering", "square" = "NO Filtering")
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      legend.position = "right"
    ) +
    labs(
      title = paste("Network -", analysis_type_name, domain, "\n(No MetaPhlAn)"),
      subtitle = paste("Clustered like heatmap |", num_clusters, "clusters | Clusters with 'No Filtering':", 
                       paste(clusters_with_no_filtering, collapse = ", "),
                       "\nNode size = Sum of recall across samples | Labels: overall top 5 + top 5 from clusters with 'No Filtering'")
    ) +
    guides(
      color = guide_colorbar(barwidth = 1, barheight = 10),
      size = guide_legend(),
      shape = guide_legend()
    )
  
  # Add convex hulls around clusters, highlight clusters with "No Filtering"
  for (cluster_id in unique(clusters)) {
    cluster_nodes <- which(clusters == cluster_id)
    if (length(cluster_nodes) > 1) {
      hull_alpha <- ifelse(cluster_id %in% clusters_with_no_filtering, 0.15, 0.05)
      hull_color <- ifelse(cluster_id %in% clusters_with_no_filtering, "red", "grey40")
      hull_size <- ifelse(cluster_id %in% clusters_with_no_filtering, 0.8, 0.5)
      
      network_plot <- network_plot + 
        geom_mark_hull(
          data = data.frame(x = cluster_layout[cluster_nodes, 1], 
                            y = cluster_layout[cluster_nodes, 2],
                            cluster = cluster_id),
          aes(x, y, group = cluster),
          fill = NA,
          color = hull_color,
          size = hull_size,
          alpha = hull_alpha,
          concavity = 4,
          expand = unit(2, "mm"),
          radius = unit(2, "mm"),
          show.legend = FALSE
        )
    }
  }
  
  # Save the plot
  ggsave(
    paste0("../taxa_result/taxa_tool_comb_FPnetwork_", analysis_type_name, "_", domain, ".pdf"), 
    plot = network_plot, 
    width = 16, 
    height = 12, 
    dpi = 600, 
    bg = "white"
  )
  
  # Print cluster information
  cat("Cluster information for", analysis_type_name, domain, ":\n")
  cluster_summary <- data.frame(
    Cluster = 1:num_clusters,
    Count = as.numeric(table(clusters)),
    Has_No_Filtering = 1:num_clusters %in% clusters_with_no_filtering,
    Tools = tapply(names(clusters), clusters, function(x) paste(head(x, 3), collapse = ", "))
  )
  print(cluster_summary)
  
  # Print top combinations information
  cat("\nTop 5 overall combinations by avg_precision:\n")
  print(node_data %>% filter(combo %in% top_5_overall) %>% select(combo, avg_precision, cluster))
  
  cat("\nTop 5 combinations in clusters with 'No Filtering' by avg_precision:\n")
  print(node_data %>% filter(combo %in% top_5_no_filtering_clusters) %>% select(combo, avg_precision, cluster, has_no_filtering))
  
  return(list(plot = network_plot, 
              clusters = clusters, 
              node_data = node_data,
              clusters_with_no_filtering = clusters_with_no_filtering,
              top_overall = top_5_overall,
              top_no_filtering_clusters = top_5_no_filtering_clusters))
}
