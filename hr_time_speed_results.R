# benchmark_aligners.R
library(tidyverse)

# ==== CONFIG ====
conda_env   <- "fastp"                      # conda env that has bowtie2, bwa-mem2, bbmap, samtools
fastq_dir   <- "cleaned_outputs"                 # folder with D*_fastp.fq.gz, D*_soapnuke.fq.gz, D*_trimmomatic.fq.gz
output_dir  <- "hoststep_outputs"                    # all outputs will go here
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Human reference (make sure indices already exist)

## for build bowtie2 index and store in /home/dell/dataanalysis/pipelines/databases/bowtie2_index

# bowtie2-build --threads 16 -f GCF_000001405.40_GRCh38.p14_genomic.fna GRCh38_p14 
# bwa-mem2 index GCF_000001405.40_GRCh38.p14_genomic.fna
# cd ~/dataanalysis/pipelines/databases/bbmap_index
# bbmap.sh ref=GCF_000001405.40_GRCh38.p14_genomic.fna
# bowtie2 indexes: bowtie2-build hg38.fa hg38  -> use "-x ref_bt2" as the *prefix*
ref_bt2_idx <- "/home/dell/dataanalysis/pipelines/databases/bowtie2_index/GRCh38_p14"                    # bowtie2 index prefix (NOT .fa)
ref_bwa_fa  <- "/home/dell/dataanalysis/pipelines/databases/bwa_index/GCF_000001405.40_GRCh38.p14_genomic.fna"                 # bwa-mem2 reference FASTA (indexed with bwa-mem2 index)
ref_bbmap_fa<- "/home/dell/dataanalysis/pipelines/databases/bbmap_index/GCF_000001405.40_GRCh38.p14_genomic.fna"                 # bbmap uses FASTA; it will manage its own index

threads_list <- c(16, 32, 48)
aligners <- c("bowtie2", "bwa-mem2", "bbmap")
code_map <- c("bowtie2"="bt2", "bwa-mem2"="bm2", "bbmap"="bbmap")

# ==== HELPERS ====

sh <- function(cmd) {
  # run in conda env with bash -lc so pipes and redirs work
  full <- sprintf('/home/dell/miniconda3/condabin/conda run -n %s bash -lc %s', shQuote(conda_env), shQuote(cmd))
  status <- system(full)
  if (status != 0) warning("Command failed: ", cmd)
  invisible(status)
}

sh_capture <- function(cmd) {
  full <- sprintf('/home/dell/miniconda3/condabin/conda run -n %s bash -lc %s', shQuote(conda_env), shQuote(cmd))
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

count_reads_fastq <- function(fq) {
  # Count records in gz or plain: zcat -f and count every 4th line
  n <- as.numeric(sh_capture(sprintf('zcat -f %s | awk \'(NR%%4)==1{c++} END{print c+0}\'', shQuote(fq))))
  n <- n[1] # ensure length 1
  if (is.na(n)) 0 else n
}

# ==== CORE RUNNERS ====

align_one <- function(aligner, fq, threads) {
  base <- tools::file_path_sans_ext(basename(fq))           # D0_fastp.fq
  base <- sub("\\.gz$", "", base)                           # D0_fastp
  code <- code_map[[aligner]]
  sam  <- file.path(output_dir, sprintf("%s_%s_t%d.sam", base, code, threads))
  bam  <- sub("\\.sam$", ".bam", sam)
  logf <- file.path(output_dir, sprintf("%s_%s_t%d.timev.log", base, code, threads))
  
  # Build align command (single-end)
  cmd <- switch(
    aligner,
    "bowtie2"  = sprintf('/usr/bin/time -v -o %s bowtie2 -p %d -x %s -U %s -S %s 2>> %s',
                         shQuote(logf), threads, shQuote(ref_bt2_idx), shQuote(fq), shQuote(sam), shQuote(logf)),
    "bwa-mem2" = sprintf('/usr/bin/time -v -o %s bwa-mem2 mem -t %d %s %s > %s 2>> %s',
                         shQuote(logf), threads, shQuote(ref_bwa_fa), shQuote(fq), shQuote(sam), shQuote(logf)),
    "bbmap"    = sprintf('/usr/bin/time -v -o %s bbmap.sh ref=%s in=%s out=%s threads=%d 2>> %s',
                         shQuote(logf), shQuote(ref_bbmap_fa), shQuote(fq), shQuote(sam), threads, shQuote(logf))
  )
  
  message(sprintf("[run] %s | %s | t=%d", base, aligner, threads))
  sh(cmd)
  
  # SAM -> BAM (primary stream)
  sh(sprintf('samtools view -@ %d -bS %s > %s', max(1, floor(threads/4)), shQuote(sam), shQuote(bam)))
  
  # Parse /usr/bin/time -v
  tm <- parse_time_v(logf)
  
  # Stats
  total_reads <- count_reads_fastq(fq)
  mapped_primary <- as.numeric(sh_capture(sprintf('samtools view -c -F 0x904 %s', shQuote(bam))))  # exclude unmapped(0x4) + supp(0x800); include primary only
  mapped_primary <- mapped_primary[1]
  highmapq_primary <- as.numeric(sh_capture(sprintf('samtools view -c -q 30 -F 0x904 %s', shQuote(bam))))
  align_rate <- if (total_reads>0) 100 * mapped_primary / total_reads else NA_real_
  mapq30_rate <- if (!is.na(mapped_primary) && mapped_primary>0) 100 * highmapq_primary / mapped_primary else NA_real_
  throughput <- if (!is.na(tm$elapsed_sec) && tm$elapsed_sec>0) total_reads / tm$elapsed_sec else NA_real_
  
  tibble(
    sample = base,
    aligner = aligner,
    code = code,
    threads = threads,
    total_reads = total_reads,
    elapsed_sec = tm$elapsed_sec,
    user_sec = tm$user_sec,
    sys_sec = tm$sys_sec,
    max_mem_mb = tm$max_rss_mb,
    throughput_reads_per_sec = throughput,
    align_rate_percent = align_rate,
    mapq30_rate_percent = mapq30_rate,
    sam = sam,
    bam = bam,
    time_log = logf
  )
}

write_mapped_unmapped_fastq <- function(row, threads_for_io =48) {
  # For SE FASTQ:
  base <- row$sample                 # e.g., D0_fastp
  code <- row$code                   # bt2/bm2/bbmap
  bam  <- row$bam
  mapped_fq   <- file.path(output_dir, sprintf("%s_%s_human.fq.gz", base, code))
  unmapped_fq <- file.path(output_dir, sprintf("%s_%s.fq.gz",      base, code))
  
  message(sprintf("[fq] %s (%s) -> mapped=%s, unmapped=%s", base, code, basename(mapped_fq), basename(unmapped_fq)))
  
  # mapped (flag -F 4), primary only (exclude supp+secondary by default view)
  sh(sprintf('samtools view -@ %d -b -F 0x4 %s | samtools fastq -@ %d - | gzip -c > %s',
             threads_for_io, shQuote(bam), threads_for_io, shQuote(mapped_fq)))
  # unmapped (flag -f 4)
  sh(sprintf('samtools view -@ %d -b -f 0x4 %s | samtools fastq -@ %d - | gzip -c > %s',
             threads_for_io, shQuote(bam), threads_for_io, shQuote(unmapped_fq)))
  
  tibble(mapped_fq = mapped_fq, unmapped_fq = unmapped_fq)
}

# ==== MAIN ====

fq_files <- list.files(fastq_dir, pattern = "^((D|R)\\d+_(fastp|soapnuke|trimmomatic))\\.fq(\\.gz)?$", full.names = TRUE)

if (length(fq_files) == 0) {
  stop("No FASTQ files matched the expected pattern in ", fastq_dir)
}

all_runs <- list()

for (fq in fq_files) {
  for (aln in aligners) {
    for (t in threads_list) {
      res <- align_one(aln, fq, t)
      all_runs <- append(all_runs, list(res))
      
      # Only for 48 threads: create mapped/unmapped fq.gz with desired names
      if (t == 48) {
        mf <- write_mapped_unmapped_fastq(res)
        # (Optional) you could store mf paths in results if you want
      }
    }
  }
}

bench <- bind_rows(all_runs) |>
  select(sample, aligner, code, threads, total_reads,
         elapsed_sec, user_sec, sys_sec, max_mem_mb,
         throughput_reads_per_sec, align_rate_percent, mapq30_rate_percent,
         sam, bam, time_log)
bench <- bench[!is.na(bench$mapq30_rate_percent),]
#readr::write_csv(bench, file.path(output_dir, "alignment_benchmark_test.csv"))
readr::write_csv(bench, file.path(output_dir, "alignment_benchmark.csv"))
message("Done. Metrics -> results/alignment_benchmark.csv")
message("Mapped/unmapped fq.gz written for 48-thread runs with names like D0_fastp_bt2_human.fq.gz and D0_fastp_bt2.fq.gz")