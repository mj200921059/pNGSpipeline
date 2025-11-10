library(tidyverse)

# -------- Settings --------
fastq_dir <- "./fastq"
fastq_files <- list.files(fastq_dir, pattern = "\\.fq$|\\.fastq$|\\.fq.gz$|\\.fastq.gz$", full.names = TRUE)
threads_list <- c(48, 32, 16)

# Base output directory for 48-thread runs
out_base <- "cleaned_outputs"
dir.create(out_base, showWarnings = FALSE)

# Tool configs: env names & command generators
tool_cmds <- list(
  fastp = list(
    env = "fastp",
    cmd = function(input, output, threads) {
      sprintf("fastp -i %s -o %s -w %d -p --length_required 36 -r --cut_right_window_size 4 --cut_right_mean_quality 15",
              shQuote(input),  shQuote(output),threads)
      #paste("fastp", "-i", shQuote(input), "-o", shQuote(output), "-w", threads, "-p --length_required 36 -r --cut_right_window_size 4 --cut_right_mean_quality 15")
    }
  ),
  soapnuke = list(
    env = "fastp",
    cmd = function(input, output, sopanuke_folder,threads) {
      sprintf("SOAPnuke filter -1 %s -C %s -o %s -T %d --minReadLen 36 -l 15",
              shQuote(input), shQuote(output), sopanuke_folder, threads )
      #paste("soapnuke filter", "-1", shQuote(input), "-o", shQuote(output), "-C config.txt", "-T", threads,"--minReadLen 36 -l 15 ")
    }
  ),
  trimmomatic = list(
    env = "combdetecter",
    cmd = function(input, output, threads) {
      sprintf("trimmomatic SE -threads %d %s %s SLIDINGWINDOW:4:15 MINLEN:36",
              threads,shQuote(input),  shQuote(output))
      #paste("trimmomatic SE", "-threads",threads,  "-phred33",shQuote(input), shQuote(output), "SLIDINGWINDOW:4:15 MINLEN:36")
    }
  )
)

# -------- Functions --------

# Count reads in FASTQ (works for gzip and uncompressed)


count_reads <- function(file) {
  if (grepl("\\.gz$", file)) {
    cmd <- sprintf("zcat %s |wc -l", shQuote(file))
    #lines <- as.numeric(system2("zcat", file, stdout = TRUE, stderr = FALSE) |> length())
  } else {
    cmd <- sprintf("wc -l %s", shQuote(file))
    #lines <- length(readLines(file))
  }
  line_count <- as.numeric(system(cmd,intern =TRUE))
  return(line_count / 4)

}


# count_reads <- function(file) {
#   if (grepl("\\.gz$", file)) {
#     lines <- as.numeric(system2("zcat", file, stdout = TRUE, stderr = FALSE) |> length())
#   } else {
#     lines <- length(readLines(file))
#   }
#   # FASTQ = 4 lines per read
#   reads <- lines / 4
#   return(reads)
# }


# count_reads <- function(file) {
#   if (grepl("\\.gz$", file)) {
#     # Count lines in gzipped file using 'zcat | wc -l'
#     cmd <- paste("zcat", file, "| wc -l")
#     lines <- as.numeric(system(cmd, intern = TRUE))
#   } else {
#     # Count lines in uncompressed file
#     cmd <- paste("wc -l <", file)
#     lines <- as.numeric(system(cmd, intern = TRUE))
#   }
#   reads <- lines / 4  # FASTQ has 4 lines per read
#   return(reads)
# }
# library(data.table)
# 
# count_reads <- function(file) {
#   if (grepl("\\.gz$", file)) {
#     dt <- fread(cmd = paste("zcat", file), header = FALSE, sep = "\n")
#     lines <- nrow(dt)
#   } else {
#     dt <- fread(file, header = FALSE, sep = "\n")
#     lines <- nrow(dt)
#   }
#   reads <- lines / 4
#   return(reads)
# }


# Run command with conda env + /usr/bin/time
run_with_time <- function(env, cmd) {
  log_file <- tempfile(fileext = ".log")
  full_cmd <- sprintf("/home/dell/miniconda3/condabin/conda run -n %s /usr/bin/time -v %s > %s 2>&1",
                      env, cmd, log_file)
  #system(full_cmd,intern = TRUE)
  system(full_cmd)
  log_text <- readLines(log_file)
  
  # Parse elapsed time (in seconds)
  time_str <- str_trim(str_replace(grep("Elapsed \\(wall clock\\) time", log_text, value = TRUE), ".*: ", ""))
  # Convert format M:SS or H:MM:SS to seconds
  parts <- unlist(strsplit(time_str, ":"))
  time_sec <- if (length(parts) == 2) {
    as.numeric(parts[1]) * 60 + as.numeric(parts[2])
  } else {
    as.numeric(parts[1]) * 3600 + as.numeric(parts[2]) * 60 + as.numeric(parts[3])
  }
  
  # Parse memory usage (KB)
  mem_kb <- as.numeric(str_extract(grep("Maximum resident set size", log_text, value = TRUE), "\\d+"))
  mem_gb <- mem_kb / (1024^2)
  list(time_sec = time_sec, mem_gb = mem_gb)
}

# -------- Main Loop --------
results <- tibble()

for (fq in fastq_files) {
  total_reads <- count_reads(fq)  # Pre-count reads in original FASTQ
  
  # Separate base name from extension (handles .fq.gz)
  fq_base <- sub("\\.fq\\.gz$|\\.fastq\\.gz$|\\.fq$|\\.fastq$", "",basename(fq))
  fq_ext <- sub(fq_base, "", basename(fq),fixed = TRUE) # strip extension
  
  # sopanuke folder 
  sopanuke_folder <- file.path(out_base)
  
  for (thr in threads_list) {
    for (tool in names(tool_cmds)) {
      
      # if 48 threads --> keep file with tool name in output dir
      if (thr == 48) {
        output_file <- file.path(out_base, paste0(fq_base, "_", tool, fq_ext))
      } else {
        output_file <- tempfile(fileext = ".fq")
      }
      if (tool == "soapnuke"){
        output_file <- paste0(fq_base, "_", tool, fq_ext)
        cmd <- tool_cmds[[tool]]$cmd(fq, output_file, sopanuke_folder,thr)
      } else {
        cmd <- tool_cmds[[tool]]$cmd(fq, output_file, thr)
      }

      env <- tool_cmds[[tool]]$env
      
      cat("Running", tool, "on", basename(fq), "with", thr, "threads...\n")
      metrics <- run_with_time(env, cmd)
      
      throughput <- total_reads / metrics$time_sec  # reads/sec
      
      results <- bind_rows(results, tibble(
        file = basename(fq),
        tool = tool,
        threads = thr,
        time_sec = metrics$time_sec,
        mem_gb = metrics$mem_gb,
        throughput_reads_per_sec = throughput
      ))
    }
  }
}

# -------- Save & View --------
write_csv(results, "qc_time_speed_results.csv")
print(results)