#===============================================================================
#
# Part 1 Merge Classification Tool Results
#
#===============================================================================  

library(dplyr)
library(readr)
library(stringr)
library(purrr)

# Step 1 save classification data 
# Set your working directory to the folder containing the files
setwd("~/dataanalysis/projects/comparise_tools/taxa_output")

# Set your working directory to the folder containing the files
# setwd("path/to/your/files")

# Get all files in the directory
all_files <- list.files(pattern = ".*\\.(txt|tsv)$")

# Define patterns for extraction
sample_pattern <- "([DR]\\d+)"
trimming_tools <- c("fastp", "soapnuke", "trimmomatic", "")  # empty string for no trimming
alignment_tools <- c("bbmap", "bm2", "bt2", "")  # empty string for no alignment

# Function to extract tools from filename
extract_tools <- function(filename) {
  # Extract sample ID
  sample_id <- str_extract(filename, "^[DR]\\d+")
  
  # Initialize tools
  trimming_tool <- "none"
  alignment_tool <- "none"
  
  # Check for trimming tools
  for (tool in trimming_tools[trimming_tools != ""]) {
    if (str_detect(filename, tool)) {
      trimming_tool <- tool
      break
    }
  }
  
  # Check for alignment tools
  for (tool in alignment_tools[alignment_tools != ""]) {
    if (str_detect(filename, tool)) {
      alignment_tool <- tool
      break
    }
  }
  
  return(list(sample_id = sample_id, trimming_tool = trimming_tool, alignment_tool = alignment_tool))
}

# Function to convert MetaPhlAn profile to Kraken2-like format
convert_metaphlan_to_kraken2 <- function(file_path) {
  # Read the file, skipping comment lines
  lines <- readLines(file_path)
  # Remove comment lines and empty lines
  data_lines <- lines[!str_detect(lines, "^#") & lines != ""]
  
  # Extract the header and data
  if (length(data_lines) > 0) {
    # The first non-comment line is the header
    header_line <- data_lines[1]
    # The rest are data lines
    data_text <- data_lines[-1]
    
    # Read the data as a tab-delimited table
    if (length(data_text) > 0) {
      # Create a text connection to read the data
      data_conn <- textConnection(data_text)
      data <- read.delim(data_conn, sep = "\t", header = FALSE, 
                         col.names = c("clade_name", "NCBI_tax_id", "relative_abundance", "additional_species"),
                         stringsAsFactors = FALSE)
      close(data_conn)
      
      # Convert to a format similar to Kraken2/Centrifuge
      converted_data <- data %>%
        mutate(
          # Extract the taxonomic rank from the clade_name
          rank = case_when(
            str_detect(clade_name, "\\|s__[^|]+$") & str_detect(clade_name, "\\|t__") ~ "strain",
            str_detect(clade_name, "\\|s__[^|]+$") ~ "species",
            str_detect(clade_name, "\\|g__[^|]+$") ~ "genus",
            str_detect(clade_name, "\\|f__[^|]+$") ~ "family",
            str_detect(clade_name, "\\|o__[^|]+$") ~ "order",
            str_detect(clade_name, "\\|c__[^|]+$") ~ "class",
            str_detect(clade_name, "\\|p__[^|]+$") ~ "phylum",
            str_detect(clade_name, "\\|k__[^|]+$") ~ "kingdom",
            clade_name == "UNCLASSIFIED" ~ "unclassified",
            TRUE ~ "unknown"
          ),
          # Extract the taxon name (the last part after the last pipe)
          taxon_name = case_when(
            clade_name == "UNCLASSIFIED" ~ "UNCLASSIFIED",
            TRUE ~ str_replace(clade_name, "^.*\\|([^|]+)$", "\\1")
          ),
          # Remove the prefix (k__, p__, etc.) from taxon_name
          taxon_name = str_replace(taxon_name, "^[a-z]__", ""),
          # Use relative abundance as percentage
          percentage = as.numeric(relative_abundance),
          # For Kraken2-like format, we can use taxon_id or create a mock one
          taxon_id = as.character(NCBI_tax_id),
          # Counts are not available in MetaPhlAn, so we can use NA or calculate from percentage if total reads were available
          read_count = NA_integer_
        ) %>%
        select(rank, taxon_id, taxon_name, percentage, read_count, clade_name, additional_species)
      
      return(converted_data)
    }
  }
  return(NULL)
}

# Function to read Kraken2Uniq report files (8 columns)
read_kraken2uniq_report <- function(file_path) {
  # Read the file as fixed-width format
  # Kraken2Uniq format: percentage, clade_reads, direct_reads, num_markers, num_marker_reads, rank_code, taxon_id, name
  data <- read_delim(
    file_path,
    delim = "\t",
    col_names = c("percentage", "clade_reads", "direct_reads", "num_markers", "num_marker_reads", "rank_code", "taxon_id", "name"),
    trim_ws = TRUE,
    col_types = cols(
      percentage = col_double(),
      clade_reads = col_integer(),
      direct_reads = col_integer(),
      num_markers = col_integer(),
      num_marker_reads = col_integer(),
      rank_code = col_character(),
      taxon_id = col_integer(),
      name = col_character()
    )
  )
  
  # Map rank codes to full rank names
  rank_mapping <- c(
    "U" = "unclassified",
    "R" = "root",
    "R1" = "root1",
    "R2" = "root2", 
    "D" = "domain",
    "K" = "kingdom",
    "P" = "phylum",
    "C" = "class",
    "O" = "order",
    "F" = "family",
    "G" = "genus",
    "S" = "species"
  )
  
  # Add rank column and clean up the name
  data <- data %>%
    mutate(
      rank = ifelse(rank_code %in% names(rank_mapping), rank_mapping[rank_code], "other"),
      name = str_trim(name),  # Remove leading/trailing whitespace
      taxon_name = name
    ) %>%
    select(rank, taxon_id, taxon_name, percentage, direct_reads, everything())
  
  return(data)
}

# Function to read Bracken species report files (6 columns - standard Kraken2 format)
read_bracken_species_report <- function(file_path) {
  # Bracken species reports use standard Kraken2 format (6 columns)
  # Format: percentage, clade_reads, direct_reads, rank_code, taxon_id, name
  data <- read_delim(
    file_path,
    delim = "\t",
    col_names = c("percentage", "clade_reads", "direct_reads", "rank_code", "taxon_id", "name"),
    trim_ws = TRUE,
    col_types = cols(
      percentage = col_double(),
      clade_reads = col_integer(),
      direct_reads = col_integer(),
      rank_code = col_character(),
      taxon_id = col_integer(),
      name = col_character()
    )
  )
  
  # Map rank codes to full rank names
  rank_mapping <- c(
    "U" = "unclassified",
    "R" = "root",
    "R1" = "root1",
    "R2" = "root2", 
    "D" = "domain",
    "K" = "kingdom",
    "P" = "phylum",
    "C" = "class",
    "O" = "order",
    "F" = "family",
    "G" = "genus",
    "S" = "species"
  )
  
  # Add rank column and clean up the name
  data <- data %>%
    mutate(
      rank = ifelse(rank_code %in% names(rank_mapping), rank_mapping[rank_code], "other"),
      name = str_trim(name),  # Remove leading/trailing whitespace
      taxon_name = name
    ) %>%
    select(rank, taxon_id, taxon_name, percentage, direct_reads, everything())
  
  return(data)
}


# Function to read and combine files for a specific tool type
combine_tool_results <- function(file_pattern, tool_type) {
  tool_files <- all_files[str_detect(all_files, file_pattern)]
  
  if (length(tool_files) == 0) {
    return(NULL)
  }
  
  combined_data <- map_dfr(tool_files, function(file) {
    # Extract tool information
    tools_info <- extract_tools(file)
    
    # Read the file based on tool type
    if (tool_type == "metaphlan") {
      # Use the conversion function for MetaPhlAn files
      data <- convert_metaphlan_to_kraken2(file)
    } else if (tool_type == "kraken2") {
      # Use the custom reader for Kraken2Uniq reports (8 columns)
      data <- read_kraken2uniq_report(file)
    } else if (tool_type == "bracken_species") {
      # Use the custom reader for Bracken species reports (6 columns)
      data <- read_bracken_species_report(file)
    } else if (str_detect(file, "\\.tsv$")) {
      data <- read_tsv(file, show_col_types = FALSE)
    } else {
      data <- read_delim(file, delim = "\t", show_col_types = FALSE)
    }
    
    if (!is.null(data)) {
      # Add metadata columns
      data$sample_id <- tools_info$sample_id
      data$trimming_tool <- tools_info$trimming_tool
      data$alignment_tool <- tools_info$alignment_tool
      data$filename <- file
      data$tool_type <- tool_type
    }
    
    return(data)
  })
  
  return(combined_data)
}

# Combine results for each classification tool

# 1. Metaphlan results (profile files) - converted to Kraken2-like format
metaphlan_results <- combine_tool_results("profile\\.txt$", "metaphlan")
if (!is.null(metaphlan_results)) {
  metaphlan_results <- metaphlan_results %>% 
    select(sample_id, trimming_tool, alignment_tool, tool_type, everything()) 

}

# 2. Kraken2Uniq results (k2report.txt files)
kraken2uniq_results <- combine_tool_results("k2report\\.txt$", "kraken2")
if (!is.null(kraken2uniq_results)) {
  kraken2uniq_results <- kraken2uniq_results %>% 
    select(sample_id, trimming_tool, alignment_tool, tool_type, everything()) 
}

# 3. Kraken2 Bracken species results
bracken_species_results <- combine_tool_results("k2report_bracken_species\\.txt$", "bracken_species")
if (!is.null(bracken_species_results)) {
  bracken_species_results <- bracken_species_results %>% 
    select(sample_id, trimming_tool, alignment_tool, tool_type, everything())
}

# 4. Centrifuge results (centNTreport.txt files)
centrifuge_results <- combine_tool_results("centNTreport\\.txt$", "centrifuge")
if (!is.null(centrifuge_results)) {
  centrifuge_results <- centrifuge_results %>% 
    select(sample_id, trimming_tool, alignment_tool, tool_type, everything())
}

# Print summary and check the structure
cat("Summary of combined results:\n")
cat("Metaphlan:", ifelse(!is.null(metaphlan_results), nrow(metaphlan_results), 0), "rows\n")
cat("Kraken2Uniq:", ifelse(!is.null(kraken2uniq_results), nrow(kraken2uniq_results), 0), "rows\n")
cat("Bracken Species:", ifelse(!is.null(bracken_species_results), nrow(bracken_species_results), 0), "rows\n")
cat("Centrifuge:", ifelse(!is.null(centrifuge_results), nrow(centrifuge_results), 0), "rows\n")

# View the structure of the Bracken species data
if (!is.null(bracken_species_results)) {
  cat("\nBracken species results structure:\n")
  print(head(bracken_species_results))
  cat("\nColumns in Bracken species data:\n")
  print(colnames(bracken_species_results))
}

# Save as RData (multiple objects in one file)
save(metaphlan_results, kraken2uniq_results, bracken_species_results, centrifuge_results,
     file = "classification_results.RData")
cat("Saved all results to: classification_results.RData\n")
# write.csv(metaphlan_results, file.path("metaphlan_results.csv"), row.names = FALSE)
# write.csv(kraken2_results, file.path("kraken2_results.csv"), row.names = FALSE)
# write.csv(centrifuge_results, file.path("centrifuge_results.csv"), row.names = FALSE)


# Step 3 SAVE VIRUSE DATA FORM R sequencing 

# Function to filter virus data - FIXED VERSION
filter_virus_data <- function(data) {
  if (is.null(data)) return(NULL)
  
  # Check which columns are available in the data
  available_cols <- colnames(data)
  
  # Build filter conditions based on available columns
  conditions <- list()
  
  # Always check taxon_name if available
  if ("taxon_name" %in% available_cols) {
    taxon_conditions <- 
      str_detect(tolower(data$taxon_name), "virus") |
      str_detect(tolower(data$taxon_name), "viridae") |
      str_detect(tolower(data$taxon_name), "virales") |
      str_detect(tolower(data$taxon_name), "unclassified.*virus")
    conditions <- c(conditions, list(taxon_conditions))
  }
  
  # Check clade_name if available (MetaPhlAn)
  if ("clade_name" %in% available_cols) {
    clade_conditions <- 
      str_detect(tolower(data$clade_name), "\\|k__viruses") |
      (str_detect(tolower(data$clade_name), "\\|p__") & str_detect(tolower(data$clade_name), "viricota"))
    conditions <- c(conditions, list(clade_conditions))
  }
  
  # Check rank if available
  if ("rank" %in% available_cols) {
    rank_conditions <- data$rank %in% c("viruses", "virus")
    conditions <- c(conditions, list(rank_conditions))
  }
  
  # Check rank_code if available (Kraken2/Bracken)
  if ("rank_code" %in% available_cols) {
    rank_code_conditions <- !is.na(data$rank_code) & data$rank_code %in% c("V", "VR")
    conditions <- c(conditions, list(rank_code_conditions))
  }
  
  # Check name column if available (Kraken2/Bracken/Centrifuge)
  if ("name" %in% available_cols) {
    name_conditions <- 
      !is.na(data$name) & (
        str_detect(tolower(data$name), "virus") | 
          str_detect(tolower(data$name), "viridae") | 
          str_detect(tolower(data$name), "virales")
      )
    conditions <- c(conditions, list(name_conditions))
  }
  
  # If no conditions were created, return NULL
  if (length(conditions) == 0) {
    return(NULL)
  }
  
  # Combine all conditions with OR
  combined_condition <- conditions[[1]]
  if (length(conditions) > 1) {
    for (i in 2:length(conditions)) {
      combined_condition <- combined_condition | conditions[[i]]
    }
  }
  
  # Apply the filter
  virus_data <- data[combined_condition, ]
  
  return(virus_data)
}

# NEW FUNCTION: Extract and save virus data for specific samples by tool - FIXED VERSION
extract_and_save_virus_data_by_sample <- function(results_data, tool_name) {
  if (is.null(results_data)) {
    cat("No data available for", tool_name, "\n")
    return(NULL)
  }
  
  # Filter for R0-R13 samples first
  sample_data <- results_data %>%
    filter(sample_id %in% paste0("R", 0:13))
  
  if (nrow(sample_data) == 0) {
    cat("No data found for samples R0-R13 in", tool_name, "\n")
    return(NULL)
  }
  
  # Then apply virus filtering
  virus_data <- filter_virus_data(sample_data)
  
  if (is.null(virus_data) || nrow(virus_data) == 0) {
    cat("No virus data found for", tool_name, "in samples R0-R13\n")
    return(NULL)
  }
  
  return(virus_data)
}

# Extract virus data for each tool
metaphlan_virus_data <- extract_and_save_virus_data_by_sample(metaphlan_results, "metaphlan") #No virus data found for metaphlan in samples R0-R13
kraken2_virus_data <- extract_and_save_virus_data_by_sample(kraken2uniq_results, "kraken2")
bracken_virus_data <- extract_and_save_virus_data_by_sample(bracken_species_results, "bracken")
centrifuge_virus_data <- extract_and_save_virus_data_by_sample(centrifuge_results, "centrifuge")

save(kraken2_virus_data, bracken_virus_data, centrifuge_virus_data,
     file = "virus_data_R0-R13.RData")



#===============================================================================
#
# Part 2 Target microbes  
#
#===============================================================================  

# load targetmicrobes 

# Load required libraries
library(readxl)
library(dplyr)
library(tidyr)

# Read the Excel file
df <- read_excel("卫生部标品-标注v4.xlsx", sheet = "Table 1", skip = 2)

# Set column names
colnames(df) <- c("Chinese_name", "Taxonomic_name", "Type", 
                  paste0("S", 1:13))

# Remove empty rows
df <- df %>% filter(!is.na(Taxonomic_name) & Taxonomic_name != "")

# Convert to long format and filter out empty values
result_df <- df %>%
  pivot_longer(
    cols = S1:S13,
    names_to = "sample",
    values_to = "concentration"
  ) %>%
  filter(!is.na(concentration) & 
           concentration != "\\" & 
           concentration != "") %>%
  select(taxonomic_name = Taxonomic_name, type = Type, sample) %>%
  arrange(sample, taxonomic_name)

# View the result
print(result_df)
head(result_df)

# Save to CSV
write.csv(result_df, "targetmicrobes_samples.csv", row.names = FALSE)


#===============================================================================
#
# Part 3 Combined Performance Evaluation of Kraken2, Centrifuge and Metaphlan at Species Level
# with Alpha and Beta Diversity Analysis
#
#===============================================================================  

# Load required libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(vegan)

# Configuration for all tools
TOOL_CONFIG <- list(
  kraken2uniq = list(
    dna = list(
      input_file = "classification_results.RData",
      output_prefix = "DNAclassification_kraken2",
      ground_truth_types = c("Fungi", "Bacteria", "DNAvirus"),
      exclude_samples = c("D0", "D5", paste0("R", 0:13)),
      sample_mapping = setNames(paste0("S", 1:13), paste0("D", 1:13)),
      rank_column = "rank",
      name_column = "name",
      data_selector = function(data) data$kraken2uniq_results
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
      data_selector = function(data) data$kraken2uniq_results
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

# Load ground truth data
load_ground_truth <- function() {
  if (!file.exists("targetmicrobes_samples.csv")) {
    stop("Ground truth file not found: targetmicrobes_samples.csv")
  }
  read.csv("targetmicrobes_samples.csv")
}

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

# Main analysis function
run_tool_analysis <- function(tool_name, config) {
  cat("Running", tool_name, "analysis for:", config$output_prefix, "\n")
  
  tool_data <- load_tool_data(config)
  if (is.null(tool_data)) return(NULL)
  
  ground_truth <- load_ground_truth()
  ground_truth_filtered <- ground_truth %>%
    filter(type %in% config$ground_truth_types)
  
  filtered_data <- tool_data %>%
    filter(
      !sample_id %in% config$exclude_samples,
      !(trimming_tool == "none" | alignment_tool == "none"),
      !!sym(config$rank_column) == "species"
    )
  
  if (config$name_column == "name") {
    filtered_data <- standardize_names(filtered_data, config$name_column)
  }
  
  tool_combinations <- filtered_data %>%
    distinct(sample_id, trimming_tool, alignment_tool)
  
  if (nrow(tool_combinations) == 0) {
    warning("No valid tool combinations found for ", config$output_prefix)
    return(NULL)
  }
  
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
  
  alpha_diversity <- calculate_alpha_diversity(filtered_data, config$name_column)
  
  if (nrow(alpha_diversity) > 0) {
    alpha_diversity <- alpha_diversity %>%
      mutate(tool_combo = paste(trimming_tool, alignment_tool, sep = " + "))
  }
  
  return(list(
    tool = tool_name,
    analysis = config$output_prefix,
    results = results_list,
    alpha_diversity = alpha_diversity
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
all_results$kraken2uniq <- run_all_tool_analyses("kraken2uniq")

# Run Centrifuge analyses  
all_results$centrifuge <- run_all_tool_analyses("centrifuge")

# Run Metaphlan analyses
all_results$metaphlan <- run_all_tool_analyses("metaphlan")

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
combined_alpha <- combined_alpha %>%
  mutate(
    tool = case_when(
      tool == "kraken2uniq" ~ "Kraken2uniq",
      tool == "centrifuge" ~ "Centrifuge", 
      tool == "metaphlan" ~ "MetaPhlAn",
      TRUE ~ tool  # keep all other values as they are
    ),
    analysis_type = case_when(
      analysis_type == "dna" ~ "DNA",
      analysis_type == "rna_virus" ~ "RNAvirus",
      analysis_type == "rna_all" ~ "RNAall",
      TRUE ~ analysis_type  # keep all other values as they are
    )
  )

# Generate alpha_diversity_violin.pdf
# Define colors for classification tools (without Bracken)
tool_colors <- c("Kraken2uniq" = "#FF6B6B", "Centrifuge" = "#45B7D1", "MetaPhlAn" = "#96CEB4")
if (nrow(combined_alpha) > 0) {
  combined_alpha <- combined_alpha %>%
    mutate(tool_analysis = paste(tool, analysis_type, sep = " | "))
  
  alpha_long <- combined_alpha %>%
    pivot_longer(
      cols = c(richness, shannon, simpson),
      names_to = "diversity_metric",
      values_to = "value"
    ) %>%
    mutate(
      diversity_metric = factor(diversity_metric,
                                levels = c("richness", "shannon", "simpson"),
                                labels = c("Species Richness", "Shannon Diversity", "Simpson Diversity")
      )
    )
  
  alpha_violin_plot <- ggplot(alpha_long, 
                              aes(x = tool_analysis, 
                                  y = value, 
                                  fill = tool)) +
    geom_violin(alpha = 0.7, trim = FALSE) +
    geom_boxplot(width = 0.1, alpha = 0.8, outlier.shape = NA) +
    stat_summary(fun = mean, geom = "point", shape = 18, size = 2, color = "red") +
    facet_wrap(~diversity_metric, nrow = 1, scales = "free_y") +
    labs(title = "Alpha Diversity Distributions Across Tools and Analysis Types",
         subtitle = "Red diamond shows mean value",
         x = "Tool and Analysis Type", 
         y = "Diversity Value",
         fill = "Tool") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.background = element_rect(fill = "lightgray"),
      legend.position = "bottom",
      axis.text = element_text(size = 14, color = "black"),
      axis.title = element_text(size = 16, face = "bold"),
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
    ) +
    #scale_fill_brewer(palette = "Set2")
    scale_fill_manual(values = tool_colors) 
  
  ggsave("../taxa_result/taxa_alpha_diversity_violin.pdf", 
         plot = alpha_violin_plot, width = 16, height = 8, dpi = 600, bg = "white")
  
  cat("Generated: alpha_diversity_violin.pdf\n")
}

# Create performance comparison data for violin_metrics_comparison.pdf
comparison_data <- map_dfr(names(all_results), function(tool_name) {
  tool_results <- all_results[[tool_name]]
  map_dfr(names(tool_results), function(analysis_name) {
    analysis <- tool_results[[analysis_name]]
    analysis$results %>%
      mutate(tool = tool_name, analysis_type = analysis_name)
  })
})
comparison_data <- comparison_data %>%
  mutate(
    tool = case_when(
      tool == "kraken2uniq" ~ "Kraken2uniq",
      tool == "centrifuge" ~ "Centrifuge", 
      tool == "metaphlan" ~ "MetaPhlAn",
      TRUE ~ tool  # keep all other values as they are
    ),
    analysis_type = case_when(
      analysis_type == "dna" ~ "DNA",
      analysis_type == "rna_virus" ~ "RNAvirus",
      analysis_type == "rna_all" ~ "RNAall",
      TRUE ~ analysis_type  # keep all other values as they are
    ),
    trimming_tool = case_when(
      trimming_tool == "fastp" ~ "Fastp",
      trimming_tool == "soapnuke" ~ "Soapnuke", 
      trimming_tool == "trimmomatic" ~ "Trimmomatic",
      TRUE ~ trimming_tool  # keep all other values as they are
    ),
    alignment_tool = case_when(
      alignment_tool == "bbmap" ~ "Bbmap",
      alignment_tool == "bt2" ~ "Bt2",
      alignment_tool == "bm2" ~ "Bm2",
      TRUE ~ alignment_tool  # keep all other values as they are
    )
  )
# Generate violin_metrics_comparison.pdf
# Define colors for classification tools (without Bracken)
tool_colors <- c("Kraken2uniq" = "#FF6B6B", "Centrifuge" = "#45B7D1", "MetaPhlAn" = "#96CEB4")

if (nrow(comparison_data) > 0) {
  comparison_data_long <- comparison_data %>%
    pivot_longer(
      cols = c(precision, recall, f1_score),
      names_to = "metric",
      values_to = "score"
    ) %>%
    mutate(
      metric = factor(metric,
                      levels = c("precision", "recall", "f1_score"),
                      labels = c("Precision", "Recall", "F1-Score")
      )
    )
  
  violin_comparison_plot <- ggplot(comparison_data_long, 
                                   aes(x = interaction(tool, analysis_type), 
                                       y = score, 
                                       fill = tool)) +
    geom_violin(alpha = 0.7, trim = FALSE) +
    geom_boxplot(width = 0.1, alpha = 0.8, outlier.shape = NA) +
    stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "red") +
    facet_wrap(~metric, nrow = 1, scales = "free_y") +
    labs(title = "Performance Metrics Distribution Across Tools and Analysis Types",
         subtitle = "Red diamond shows mean value",
         x = "Tool and Analysis Type", 
         y = "Score",
         fill = "Tool") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.background = element_rect(fill = "lightgray"),
      legend.position = "bottom",
      axis.text = element_text(size = 14, color = "black"),
      axis.title = element_text(size = 16, face = "bold"),
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
    ) +
    #scale_fill_brewer(palette = "Set2")
    scale_fill_manual(values = tool_colors) 
  
  ggsave("../taxa_result/taxa_violin_metrics_comparison.pdf", plot = violin_comparison_plot, 
         width = 16, height = 8, dpi = 600, bg = "white")
  
  cat("Generated: violin_metrics_comparison.pdf\n")
}

# Generate combined summary for RData
combined_summary <- map_dfr(names(all_results), function(tool_name) {
  tool_results <- all_results[[tool_name]]
  map_dfr(names(tool_results), function(analysis_name) {
    analysis <- tool_results[[analysis_name]]
    analysis$results %>%
      group_by(trimming_tool, alignment_tool) %>%
      summarise(
        across(c(precision, recall, f1_score), 
               list(avg = ~mean(., na.rm = TRUE), sd = ~sd(., na.rm = TRUE))),
        n_samples = n(),
        .groups = 'drop'
      ) %>%
      mutate(tool = tool_name, analysis = analysis_name)
  })
})

# Detailed comparison
detailed_comparison <- comparison_data %>%
  group_by(tool, analysis_type, trimming_tool, alignment_tool) %>%
  summarise(
    mean_f1 = mean(f1_score, na.rm = TRUE),
    sd_f1 = sd(f1_score, na.rm = TRUE),
    n = n(),
    .groups = 'drop'
  )

# Save complete workspace
save(all_results, combined_summary, combined_alpha, comparison_data, detailed_comparison,
     file = "taxa_analysis_results.RData")

cat("Generated: complete_analysis_results.RData\n")

cat("\n", strrep("=", 60), "\n")
cat("SUCCESSFULLY GENERATED REQUESTED FILES:\n")
cat("- alpha_diversity_violin.pdf\n")
cat("- violin_metrics_comparison.pdf\n")
cat("- complete_analysis_results.RData\n")
cat(strrep("=", 60), "\n")


#===============================================================================
#
# Part 4 Cluster based on recall and weighted by precison 
#
#===============================================================================
library(pheatmap)

create_enhanced_heatmap <- function(analysis_type_name) {
  
  # Filter data - exclude MetaPhlAn
  subset_data <- comparison_data[comparison_data$analysis_type == analysis_type_name & 
                                   !grepl("MetaPhlAn", comparison_data$tool), ]
  
  if (nrow(subset_data) == 0) {
    message("No data (after MetaPhlAn exclusion) for: ", analysis_type_name)
    return(NULL)
  }
  
  # Create tool combinations
  tool_combos <- paste(subset_data$trimming_tool, 
                       subset_data$alignment_tool, 
                       subset_data$tool, sep = "|")
  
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
  precision_palette <- colorRampPalette(c("#f7f7f7", "#fddbc7", "#f4a582", "#d6604d", "#b2182b"))(100)
  
  # Create heatmap
  tool_heatmap <- pheatmap(
    recall_matrix,
    main = paste("Recall -", analysis_type_name, "\n(No MetaPhlAn)"),
    color = colorRampPalette(c("white", "#4393c3", "#2166ac"))(100),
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
  ggsave(paste0("../taxa_result/taxa_tool_comb_heatmap",analysis_type_name,".pdf"), plot = tool_heatmap, 
         width = 16, height = 16, dpi = 600, bg = "white")
}

# Create enhanced heatmaps
create_enhanced_heatmap("DNA")
create_enhanced_heatmap("RNAall")
create_enhanced_heatmap("RNAvirus")




#===============================================================================
#
# Part 5 Time, Speed,memory and index size (1,0,3)
#
#===============================================================================

#Step 1 Classification Rate 
# Load required libraries
library(ggplot2)
library(dplyr)
library(tidyr)
# Define colors for classification tools (without Bracken)
tool_colors <- c("Kraken2uniq" = "#FF6B6B", "Centrifuge" = "#45B7D1", "MetaPhlAn" = "#96CEB4")
# Read the data
data <- read.csv("classification_results.csv") # generated by tax_time_speed_results.R

# Filter data: keep only files with pattern "xx_xx_xx.gz" and remove Bracken
filtered_data <- data %>%
  filter(grepl(".*_.*_.*\\.gz", File)) %>%  # Files with pattern xx_xx_xx.gz
  filter(Software != "Bracken")  # Remove Bracken data

filtered_data$Software <- gsub("Kraken2", "Kraken2uniq", filtered_data$Software)

#  Boxplot version
p <- ggplot(filtered_data, aes(x = Software, y = Classification_Rate, fill = Software)) +
  geom_boxplot() +
  scale_fill_manual(values = tool_colors) +
  labs(
    title = "Distribution of Classification Rates by Software",
    #subtitle = "Filtered for files with pattern: xx_xx_xx.gz (Bracken removed)",
    x = "Software",
    y = "Classification Rate"
  ) +
  theme_minimal() +
  theme(plot.subtitle = element_text(hjust = 0.5),
        axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

ggsave("../taxa_result/taxa_classification_Rate.pdf", plot = p, 
       width = 12, height = 8, dpi = 600, bg = "white")


# Step 2 Time, Speed,memory
library(ggplot2)
library(dplyr)
library(ggradar)
library(scales)

# Read the classification benchmark data
data <- read.csv("performance_metrics.csv")
data$Software <- gsub("Kraken2", "Kraken2uniq", data$Software)
# Remove Bracken data and filter for files with pattern "xx_xx_xx.gz"
data <- data %>%
  filter(Software != "Bracken") %>%
  filter(grepl(".*_.*_.*\\.gz", File)) %>%
  mutate(
    tool = Software,
    throughput_reads_per_sec = Throughput,
    time_sec = Time_Seconds,
    mem_gb = Memory_GB,
    threads = Threads
  )



# Tradeoff Scatter Plot
p <- ggplot(data, aes(x = time_sec, y = throughput_reads_per_sec,
                      color = tool, size = mem_gb, shape = factor(threads))) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = tool_colors) +
  scale_x_log10(labels = label_number()) +
  scale_y_log10(labels = label_number()) +
  labs(title = "Classification Runtime vs Throughput - Processed Files Only\n(Memory = bubble size, Shape = threads)",
       x = "Time (sec, log scale)",
       y = "Throughput (reads/sec, log scale)",
       color = "Tool",
       size = "Memory (GB)",
       shape = "Threads") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11, color = "black"),
    legend.position = "right"
  )
# # Create directory if it doesn't exist
# if (!dir.exists("./taxa_result")) {
#   dir.create("./taxa_result")
# }

ggsave("../taxa_result/taxa_time_memory_speed_plot_processed.png", plot = p, 
       width = 12, height = 8, dpi = 600, bg = "white")



agg_data <- data %>%
  group_by(tool, threads) %>%
  summarise(
    time_sec = mean(time_sec, na.rm = TRUE),
    mem_gb = mean(mem_gb, na.rm = TRUE),
    throughput = mean(throughput_reads_per_sec, na.rm = TRUE),
    .groups = 'drop'
  )

# Normalize for radar plot (1 = best performance)
agg_data_normalized <- agg_data %>%
  mutate(
    # For time and memory, lower is better: 1 - normalized value
    time_norm = 1 - ((time_sec - min(time_sec)) / (max(time_sec) - min(time_sec))),
    mem_norm = 1 - ((mem_gb - min(mem_gb)) / (max(mem_gb) - min(mem_gb))),
    # For throughput, higher is better: direct normalized value
    throughput_norm = (throughput - min(throughput)) / (max(throughput) - min(throughput))
  ) %>%
  select(tool, threads, time_norm, mem_norm, throughput_norm)

# Create radar plots for each thread count
for(thread_count in c(16, 32, 48)) {
  plot_data <- agg_data_normalized %>%
    filter(threads == thread_count) %>%
    select(-threads) %>%
    rename(
      Time = time_norm,
      Memory = mem_norm,
      Throughput = throughput_norm
    )
  
  # Create radar plot with custom colors
  p_radar <- ggradar(
    plot_data,
    values.radar = c("0", "0.5", "1"),
    grid.min = 0,
    grid.mid = 0.5,
    grid.max = 1,
    plot.title = paste("Classification Performance - Processed Files -", thread_count, "Threads"),
    legend.title = "Tool",
    legend.position = "bottom"
  ) +
    theme(legend.text = element_text(size = 10)) +
    scale_color_manual(values = tool_colors) +
    scale_fill_manual(values = tool_colors)
  
  ggsave(paste0("../taxa_result/taxa_radar_", thread_count, "_threads_processed.pdf"), 
         plot = p_radar, width = 10, height = 10, dpi = 300, bg = "white")
}



print(paste("Remaining files after filtering:", paste(remaining_files, collapse = ", ")))
print(paste("Remaining tools:", paste(remaining_tools, collapse = ", ")))
print(paste("Total rows after filtering:", nrow(data)))
print("Analysis complete! Check the 'classification_results' folder for output plots.")

# ===========================================End====================================================================






