library(stringr)
library(data.table)
library(dplyr)
library(tidyverse)

# Define paths and parameters
fastq_dir <- "fastq"
cleaned_dir <- "cleaned_outputs"
#third_folder <- "third_folder"
hostrm_dir <- "hoststep_outputs"
# fastq_dir <- "test1"
# cleaned_dir <- "test_clean"
# third_folder <- "test_hr"



output_dir <- "taxa_output"
performance_dir <- "taxa_result"
db_kraken2 <- "/home/dell/dataanalysis/pipelines/databases/k2_pluspf_20241228"
db_bracken <- "/home/dell/dataanalysis/pipelines/databases/karken_database_20220607"
db_centrifuge <- "~/dataanalysis/pipelines/databases/centrifuge_database/nt/nt"
db_metaphlan <- "~/data_analysis/pipelines/databases/metaphlan_databases"

# Conda environments
conda_env_kraken2 <- "fastp"
conda_env_bracken <- "fastp"
conda_env_centrifuge <- "lazypipe"
conda_env_metaphlan <- "combdetecter"

# Create output directories
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(performance_dir, showWarnings = FALSE, recursive = TRUE)

# ==== HELPERS ====
# Functions from hr_time_speed_results.R for running commands with conda
sh <- function(cmd, conda_env) {
  # run in conda env with bash -lc so pipes and redirs work
  full <- sprintf('/home/dell/miniconda3/condabin/conda run -n %s bash -lc %s', 
                  shQuote(conda_env), shQuote(cmd))
  status <- system(full)
  if (status != 0) warning("Command failed: ", cmd)
  invisible(status)
}

sh_capture <- function(cmd, conda_env) {
  full <- sprintf('/home/dell/miniconda3/condabin/conda run -n %s bash -lc %s', 
                  shQuote(conda_env), shQuote(cmd))
  out <- system(full, intern = TRUE)
  out
}

elapsed_to_sec <- function(x) {
  # x like "h:mm:ss" or "m:ss"
  parts <- strsplit(x, ":", fixed = TRUE)[[1]]
  if (length(parts) == 3) {
    as.numeric(parts[1])*3600 + as.numeric(parts[2])*60 + as.numeric(parts[3])
  } else {
    as.numeric(parts[1])*60 + as.numeric(parts[2])
  }
}

parse_time_v <- function(logfile) {
  if (!file.exists(logfile)) return(tibble(elapsed_sec=NA_real_, user_sec=NA_real_, sys_sec=NA_real_, max_rss_mb=NA_real_))
  txt <- readLines(logfile, warn = FALSE)
  get_line <- function(pat) {
    val <- grep(pat, txt, value = TRUE)
    if (length(val)==0) return(NA_character_)
    sub(".*:\\s+", "", val[1])
  }
  elapsed <- get_line("^\\s*Elapsed \\(wall clock\\) time")
  user    <- get_line("^\\s*User time \\(seconds\\)")
  sys     <- get_line("^\\s*System time \\(seconds\\)")
  rss_kb  <- get_line("^\\s*Maximum resident set size \\(kbytes\\)")
  tibble(
    elapsed_sec = if (is.na(elapsed)) NA_real_ else elapsed_to_sec(elapsed),
    user_sec    = suppressWarnings(as.numeric(user)),
    sys_sec     = suppressWarnings(as.numeric(sys)),
    max_rss_mb  = suppressWarnings(as.numeric(rss_kb))/1024
  )
}

# Function to get non-human FASTQ files from a directory
get_non_human_fastq_files <- function(dir_path) {
  all_files <- list.files(dir_path, pattern = "\\.fq\\.gz$", full.names = TRUE)
  non_human_files <- all_files[!grepl("human", all_files, ignore.case = TRUE)]
  return(non_human_files)
}

# Get FASTQ files from all directories
fastq_files <- c(
  get_non_human_fastq_files(fastq_dir),
  get_non_human_fastq_files(cleaned_dir),
  get_non_human_fastq_files(hostrm_dir)
)

# fastq_files <- c(
#   get_non_human_fastq_files(hostrm_dir)
# )
# Data frames to store results
performance_results <- data.frame()
classification_results <- data.frame()

# Function to count reads in FASTQ file
count_fastq_reads <- function(fastq_file) {
  cmd <- sprintf('zcat -f %s | awk \'(NR%%4)==1{c++} END{print c+0}\'', shQuote(fastq_file))
  n <- as.numeric(sh_capture(cmd, conda_env_kraken2))
  n <- n[1] # ensure length 1
  if (is.na(n)) 0 else n
}

# # Function to parse Kraken2 report with better error handling
# parse_kraken_report <- function(report_file) {
#   if (!file.exists(report_file)) {
#     warning(paste("Kraken2 report file not found:", report_file))
#     return(NA_real_)
#   }
#   
#   tryCatch({
#     report_lines <- readLines(report_file)
#     classified_line <- grep("sequences classified", report_lines, value = TRUE)
#     if (length(classified_line) == 0) {
#       warning(paste("No classification line found in:", report_file))
#       return(NA_real_)
#     }
#     as.numeric(str_extract(classified_line, "\\d+"))[1]
#   }, error = function(e) {
#     warning(paste("Error reading Kraken2 report:", e$message))
#     return(NA_real_)
#   })
# }

# Function to parse Kraken2Uniq report
# Function to parse Kraken2Uniq report
parse_kraken2uniq_report <- function(report_file) {
  if (!file.exists(report_file)) {
    warning(paste("Kraken2Uniq report file not found:", report_file))
    return(NA_real_)
  }
  
  tryCatch({
    # Read the report as a table
    report_data <- read.delim(report_file, header = FALSE, sep = "\t", 
                              col.names = c("Percentage", "CladeReads", "DirectReads", "Minimizers", "DistinctMinimizers", "Rank", "TaxonID", "Taxon"))
    
    # Find the root row (which contains the total classified reads)
    root_row <- report_data[report_data$Taxon == "root", ]
    
    if (nrow(root_row) > 0) {
      # Return the CladeReads value for the root row
      return(root_row$CladeReads)
    } else {
      warning("No root row found in Kraken2Uniq report")
      return(NA_real_)
    }
  }, error = function(e) {
    warning(paste("Error reading Kraken2Uniq report:", e$message))
    return(NA_real_)
  })
}
# Function to parse Bracken output
parse_bracken_output <- function(bracken_file) {
  if (!file.exists(bracken_file)) return(NA)
  bracken_data <- fread(bracken_file)
  sum(bracken_data$new_est_reads)
}

# Function to parse Centrifuge report
parse_centrifuge_report <- function(report_file) {
  if (!file.exists(report_file)) {
    warning(paste("Centrifuge report file not found:", report_file))
    return(NA_real_)
  }
  
  tryCatch({
    # Read the Centrifuge report as a data table
    report_data <- fread(report_file)
    
    # The total number of classified reads is the sum of the numUniqueReads column not numReads column beacuse numReads is double-count reads at mulitple levels.
    # Exclude the root row if present
    if ("root" %in% report_data$name) {
      total_classified <- sum(report_data$numUniqueReads[report_data$name != "root"], na.rm = TRUE)
    } else {
      total_classified <- sum(report_data$numUniqueReads, na.rm = TRUE)
    }
    
    return(total_classified)
  }, error = function(e) {
    warning(paste("Error reading Centrifuge report:", e$message))
    return(NA_real_)
  })
}

parse_metaphlan_output <- function(profile_file) {
  if (!file.exists(profile_file)) return(NA)
  
  # Read file, skipping comment lines and header
  data <- data.table::fread(profile_file, skip = "clade_name", fill = TRUE)
  
  # Select relevant columns and handle names
  if (ncol(data) >= 3) {
    # Convert relative abundance to numeric and remove NA
    data$relative_abundance <- as.numeric(data[[3]])
    data <- data[!is.na(relative_abundance), ]
    
    # Return sum of relative abundances (should be ~100)
    sum(data$relative_abundance)
  } else {
    stop("Unexpected file format: fewer than 3 columns")
  }
}

# Function to create custom sample name
create_custom_sample_name <- function(filename) {
  base_name <- sub("\\.fq\\.gz$", "", filename)
  base_name <- gsub("\\.fq", "", base_name)
  base_name <- gsub("\\.", "_", base_name)
  return(base_name)
}

# Function to convert MB to GB
mb_to_gb <- function(mb) {
  return(mb / 1024)
}

# Process each FASTQ file
for (file in fastq_files) {
  base_filename <- basename(file)
  sample_name <- create_custom_sample_name(base_filename)
  short_sample <- str_extract(base_filename, "^[DR]\\d+")
  
  if (is.na(short_sample)) {
    short_sample <- str_extract(base_filename, "^[DR]\\d+_")
    if (!is.na(short_sample)) {
      short_sample <- substr(short_sample, 1, nchar(short_sample) - 1)
    }
  }
  
  if (is.na(short_sample)) {
    cat("Skipping file (could not parse sample name):", base_filename, "\n")
    next
  }
  
  total_reads <- count_fastq_reads(file)
  for (threads in c(16, 32, 48)) {
  #for (threads in c(48)) {
    suffix <- paste0(sample_name, "_t", threads)
    kraken2_output <- file.path(output_dir, paste0(sample_name, "_k2output.txt"))
    kraken2_report <- file.path(output_dir, paste0(sample_name, "_k2report.txt"))
    bracken_output <- file.path(output_dir, paste0(sample_name, "_k2_bktaxa.tsv"))
    centrifuge_output <- file.path(output_dir, paste0(sample_name, "_centNToutput.tsv"))
    centrifuge_report <- file.path(output_dir, paste0(sample_name, "_centNTreport.txt"))
    metaphlan_output <- file.path(output_dir, paste0(sample_name, "_profile.txt"))
    
    perf_kraken2 <- file.path(performance_dir, paste0(suffix, "_kraken2_perf.log"))
    perf_bracken <- file.path(performance_dir, paste0(suffix, "_bracken_perf.log"))
    perf_centrifuge <- file.path(performance_dir, paste0(suffix, "_centrifuge_perf.log"))
    perf_metaphlan <- file.path(performance_dir, paste0(suffix, "_metaphlan_perf.log"))
    
    # 1. Kraken2 command
    kraken2_cmd <- sprintf(
      '/usr/bin/time -v -o %s kraken2 --db %s --threads %d --use-names --minimum-hit-groups 3 --report-minimizer-data --output %s --report %s %s 2>> %s',
      shQuote(perf_kraken2), db_kraken2, threads, shQuote(kraken2_output), shQuote(kraken2_report), shQuote(file), shQuote(perf_kraken2)
    )
    
    # 2. Bracken command
    # bracken_cmd <- sprintf(
    #   'if [ -f %s ]; then /usr/bin/time -v -o %s bracken -d %s -i %s -o %s -r 50 -l S -t %d 2>> %s; fi',
    #   shQuote(kraken2_report), shQuote(perf_bracken), db_bracken, shQuote(kraken2_report), shQuote(bracken_output), threads, shQuote(perf_bracken)
    # )
    
    bracken_cmd <- sprintf(
      'if [ -f %s ]; then /usr/bin/time -v -o %s bracken -d %s -i %s -o %s -r 50 -l S 2>> %s; fi',
      shQuote(kraken2_report), shQuote(perf_bracken), db_bracken, shQuote(kraken2_report), shQuote(bracken_output), shQuote(perf_bracken)
    )
    
    
    # 3. Centrifuge command
    centrifuge_cmd <- sprintf(
      '/usr/bin/time -v -o %s centrifuge --threads %d -x %s -U %s -S %s --report-file %s 2>> %s',
      shQuote(perf_centrifuge), threads, db_centrifuge, shQuote(file), shQuote(centrifuge_output), shQuote(centrifuge_report), shQuote(perf_centrifuge)
    )
    
    # 4. MetaPhlAn command
    metaphlan_cmd <- sprintf(
      '/usr/bin/time -v -o %s metaphlan %s --nproc %d --input_type fastq -o %s --db_dir %s --read_min_len 36 2>> %s',
      shQuote(perf_metaphlan), shQuote(file), threads, shQuote(metaphlan_output), db_metaphlan, shQuote(perf_metaphlan)
    )
    
    # Execute commands with appropriate conda environments
    sh(kraken2_cmd, conda_env_kraken2)
    
    if (threads == 48) {
      # For 48 threads, run all tools and keep outputs
      sh(bracken_cmd, conda_env_bracken)
      sh(centrifuge_cmd, conda_env_centrifuge)
      sh(metaphlan_cmd, conda_env_metaphlan)
      
      # Parse performance data
      kraken2_perf <- parse_time_v(perf_kraken2)
      bracken_perf <- parse_time_v(perf_bracken)
      centrifuge_perf <- parse_time_v(perf_centrifuge)
      metaphlan_perf <- parse_time_v(perf_metaphlan)
      
      # Get classification results
      #kraken2_classified <- parse_kraken_report(kraken2_report)
      kraken2_classified <- parse_kraken2uniq_report(kraken2_report)
      bracken_classified <- parse_bracken_output(bracken_output)
      centrifuge_classified <- parse_centrifuge_report(centrifuge_report)
      metaphlan_classified <- parse_metaphlan_output(metaphlan_output)
      
      # Add to classification results
      classification_results <- rbind(classification_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "Kraken2",
        Total_Reads = total_reads,
        Classified_Reads = kraken2_classified,
        Classification_Rate = ifelse(is.na(kraken2_classified), NA, kraken2_classified / total_reads)
      ))
      
      classification_results <- rbind(classification_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "Bracken",
        Total_Reads = total_reads,
        Classified_Reads = bracken_classified,
        Classification_Rate = ifelse(is.na(bracken_classified), NA, bracken_classified / total_reads)
      ))
      
      classification_results <- rbind(classification_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "Centrifuge",
        Total_Reads = total_reads,
        Classified_Reads = centrifuge_classified,
        Classification_Rate = ifelse(is.na(centrifuge_classified), NA, centrifuge_classified / total_reads)
      ))
      
      classification_results <- rbind(classification_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "MetaPhlAn",
        Total_Reads = total_reads,
        Classified_Reads = metaphlan_classified,
        Classification_Rate = ifelse(is.na(metaphlan_classified), NA, metaphlan_classified / total_reads)
      ))
    } else {
      # For 16/32 threads, run but delete outputs after performance logging
      sh(bracken_cmd, conda_env_bracken)
      sh(centrifuge_cmd, conda_env_centrifuge)
      sh(metaphlan_cmd, conda_env_metaphlan)
      
      # Clean up outputs
      system(paste("rm -f", kraken2_output, kraken2_report, bracken_output, centrifuge_output, centrifuge_report, metaphlan_output))
    }
    
    # Parse performance data for all thread counts
    if (file.exists(perf_kraken2)) {
      kraken2_perf <- parse_time_v(perf_kraken2)
      performance_results <- rbind(performance_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "Kraken2",
        Threads = threads,
        Time_Seconds = kraken2_perf$elapsed_sec,
        Memory_MB = kraken2_perf$max_rss_mb,
        Memory_GB = mb_to_gb(kraken2_perf$max_rss_mb),
        Total_Reads = total_reads
      ))
    }
    
    if (file.exists(perf_bracken)) {
      bracken_perf <- parse_time_v(perf_bracken)
      performance_results <- rbind(performance_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "Bracken",
        Threads = threads,
        Time_Seconds = bracken_perf$elapsed_sec,
        Memory_MB = bracken_perf$max_rss_mb,
        Memory_GB = mb_to_gb(bracken_perf$max_rss_mb),
        Total_Reads = total_reads
      ))
    }
    
    if (file.exists(perf_centrifuge)) {
      centrifuge_perf <- parse_time_v(perf_centrifuge)
      performance_results <- rbind(performance_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "Centrifuge",
        Threads = threads,
        Time_Seconds = centrifuge_perf$elapsed_sec,
        Memory_MB = centrifuge_perf$max_rss_mb,
        Memory_GB = mb_to_gb(centrifuge_perf$max_rss_mb),
        Total_Reads = total_reads
      ))
    }
    
    if (file.exists(perf_metaphlan)) {
      metaphlan_perf <- parse_time_v(perf_metaphlan)
      performance_results <- rbind(performance_results, data.frame(
        Sample = short_sample,
        File = base_filename,
        Software = "MetaPhlAn",
        Threads = threads,
        Time_Seconds = metaphlan_perf$elapsed_sec,
        Memory_MB = metaphlan_perf$max_rss_mb,
        Memory_GB = mb_to_gb(metaphlan_perf$max_rss_mb),
        Total_Reads = total_reads
      ))
    }
  }
}

# Calculate throughput
performance_results <- performance_results %>%
  mutate(Throughput = Total_Reads / Time_Seconds)

# Save results
# write.csv(performance_results, file.path(output_dir, "performance_metrics_raw_qc.csv"), row.names = FALSE)
# write.csv(classification_results, file.path(output_dir, "classification_results_raw_qc.csv"), row.names = FALSE)

write.csv(performance_results, file.path(output_dir, "performance_metrics.csv"), row.names = FALSE)
write.csv(classification_results, file.path(output_dir, "classification_results.csv"), row.names = FALSE)

cat("Processing completed!\n")
cat("Performance metrics saved to:", file.path(output_dir, "performance_metrics.csv"), "\n")
cat("Classification results saved to:", file.path(output_dir, "classification_results.csv"), "\n")