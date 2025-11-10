# this is the lastest version 2025.0922
# Load libraries
library(tidyverse)

# ==== CONFIG ====
conda_env <- "sratool"  # Your conda environment name
raw_dir <- "fastq"   # Folder containing D1.fq.gz, D2.fq.gz, D3.fq.gz
proc_dir <- "cleaned_outputs" # Folder containing processed FASTQs
qc_raw_dir <- "fastqc_results/raw"
qc_proc_dir <- "fastqc_results/processed"

# ==== FUNCTIONS ====

# Run FastQC on a list of FASTQ files
run_fastqc <- function(fq_files, output_dir, conda_env) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  for (fq in fq_files) {
    cmd <- sprintf("/home/dell/miniconda3/condabin/conda run -n %s fastqc -o %s %s", conda_env, output_dir, fq)
    message("Running: ", cmd)
    system(cmd)
  }
}

# Parse FastQC section
parse_fastqc_section <- function(lines, section_name) {
  start <- grep(paste0(">>", section_name), lines)
  if (length(start) ==0) return(NULL)
  end <- grep(">>END_MODULE", lines)
  start_line <- start[1] + 1
  end_line <- end[end > start[1]][1] - 1
  if (start_line > end_line) return(NULL)
  
  section_lines <- lines[start_line:end_line]
  #section_lines <- section_lines[!grepl("^#", section_lines)]
  
  # #Detect if header exists (e.g., in GC content table)
  # header_flag <- grepl("Base",section_lines[1]) || grepl("GC",section_lines[1]) || grepl("Duplication", section_lines[1])
  # Keep header line if present
  header_flag <- grepl("^#",section_lines[1])
  if (header_flag){
    section_lines[1] <- sub("^#","",section_lines[1])
  }
  read.table(text = section_lines,
             ,header = header_flag,
             sep = "\t", 
             stringsAsFactors = FALSE,
             check.names = FALSE)
}

parse_duplication_levels <- function(lines) {
  start <- grep(">>Sequence Duplication Levels", lines)
  if (length(start) == 0) return(NULL)
  end <- grep(">>END_MODULE", lines)
  start_line <- start[1] + 1
  end_line <- end[end > start[1]][1] - 1
  if (start_line > end_line) return(NULL)
  
  section_lines <- lines[start_line:end_line]
  
  # Extract total deduplicated percentage
  total_dedup <- NA
  dedup_line <- grep("^#Total Deduplicated Percentage", section_lines, value = TRUE)
  if (length(dedup_line) > 0) {
    total_dedup <- as.numeric(sub("^#Total Deduplicated Percentage\\s+", "", dedup_line))
  }
  
  # Table lines (remove first comment line if present)
  table_lines <- section_lines[grep("^#Duplication Level", section_lines):length(section_lines)]
  table_lines[1] <- sub("^#", "", table_lines[1])
  
  table_df <- read.table(text = table_lines,
                         header = TRUE,
                         sep = "\t",
                         stringsAsFactors = FALSE,
                         check.names = FALSE)
  
  table_df$total_dedup_percentage <- total_dedup
  table_df
}

# Parse a single fastqc_data.txt from inside fastqc.zip
parse_fastqc_zip <- function(zip_file) {
  files_in_zip <- unzip(zip_file, list = TRUE)
  target_file <- files_in_zip$Name[grepl("fastqc_data.txt$",files_in_zip$Name)]
  if (length(target_file)==0) return(NULL)
  
  con <- unz(zip_file, target_file)
  lines <- readLines(con, warn = FALSE)
  close(con)
  
  sample_name <-sub("_fastqc.*","",basename(zip_file)) 
  
  # Detect tool name: assumes filename contains fastp/trimmomatic/soapnuke
  tool <- case_when(
    grepl("fastp",sample_name, ignore.case = TRUE) ~ "fastp",
    grepl("trimmomatic",sample_name, ignore.case = TRUE) ~ "trimmomatic",
    grepl("soapnuke",sample_name, ignore.case = TRUE) ~ "soapnuke",
    TRUE ~"raw"
  )
  
  list(
    sample = sample_name,
    tool = tool,
    total_sequences = as.numeric(sub(".*\t", "", grep("Total Sequences", lines, value = TRUE))),
    sequence_length = sub(".*\t", "", grep("Sequence length", lines, value = TRUE)),
    per_base_quality = parse_fastqc_section(lines, "Per base sequence quality") %>% mutate(sample = sample_name, tool= tool),
    per_base_content = parse_fastqc_section(lines, "Per base sequence content") %>% mutate(sample = sample_name,tool= tool),
    per_gc_content = parse_fastqc_section(lines, "Per sequence GC content") %>% mutate(sample = sample_name,tool= tool),
    #duplication_levels = parse_fastqc_section(lines, "Sequence Duplication Levels") %>% mutate(sample = sample_name,tool= tool)
    duplication_levels = parse_duplication_levels(lines) %>% mutate(sample =sample_name, tool = tool)
  )
}

# Read all fastqc_data.txt in a directory
parse_fastqc_dir <- function(qc_dir) {
  zip_files <- list.files(qc_dir, pattern = "\\.zip$", recursive = TRUE, full.names = TRUE)
  lapply(zip_files, parse_fastqc_zip)
}

# Combine metrics for plotting
combine_metric <- function(metric, raw_metrics, proc_metrics) {
  raw_df <- bind_rows(lapply(raw_metrics, metric)) #%>% mutate(type = "raw")
  proc_df <- bind_rows(lapply(proc_metrics, metric)) #%>% mutate(type = "processed")
  bind_rows(raw_df, proc_df)
}

# ==== RUN ====

# Step 1: Run FastQC
raw_files <- list.files(raw_dir, pattern = "\\.fq.gz$", full.names = TRUE)
proc_files <- list.files(proc_dir, pattern = "\\.fq.gz$", full.names = TRUE)

run_fastqc(raw_files, qc_raw_dir, conda_env)
run_fastqc(proc_files, qc_proc_dir, conda_env)

# Step 2: Parse FastQC output
raw_metrics <- parse_fastqc_dir(qc_raw_dir)
proc_metrics <- parse_fastqc_dir(qc_proc_dir)

# Step 3: Combine data for each metric
per_base_quality_df <- combine_metric(function(x) x$per_base_quality, raw_metrics,proc_metrics)
per_base_content_df <- combine_metric(function(x) x$per_base_content, raw_metrics,proc_metrics)
per_gc_df <- combine_metric(function(x) x$per_gc_content, raw_metrics,proc_metrics)
dup_levels_df <- combine_metric(function(x) x$duplication_levels, raw_metrics,proc_metrics)

total_seq_df <- bind_rows(
  data.frame(sample = sapply(raw_metrics, `[[`, "sample"),
             total_sequences = sapply(raw_metrics, `[[`, "total_sequences"),
             tool = sapply(raw_metrics,`[[`, "tool")
             ), # raw group
  data.frame(sample = sapply(proc_metrics, `[[`, "sample"),
             total_sequences = sapply(proc_metrics, `[[`, "total_sequences"),
             tool = sapply(proc_metrics,`[[`, "tool")
             ) # fastp/trimmomatic/soapnuke
)

# Save processed tables
write_rds(list(pbq = per_base_quality_df, pbc = per_base_content_df, pgc = per_gc_df, dup = dup_levels_df, total =  total_seq_df), "fastqc_parsed_results.rds")
write_csv(total_seq_df,"fastqc_total_sequences.csv")
write_csv(per_base_quality_df,"fastqc_per_base_quality_df.csv")
write_csv(per_base_content_df,"fastqc_per_base_content_df.csv")
write_csv(per_gc_df,"fastqc_per_gc_df.csv")
write_csv(dup_levels_df,"fastqc_dup_levels_df.csv")



# ==== STATISTICAL COMPARISON ====


# ===============================
# Part 1:  Per base quality data
# ===============================
# Load necessary libraries
library(tidyverse)
library(rstatix)
library(ggpubr)

# 1. Read the data
data <- read.csv("fastqc_per_base_quality_df.csv")

# 2. Make sure 'Base' and 'tool' are factors
data$Base <- as.factor(data$Base)
data$tool <- as.factor(data$tool)

# 3. Perform Kruskal-Wallis test for EACH Base and adjust for multiple comparisons
kruskal_results <- data %>%
  group_by(Base) %>%
  kruskal_test(Mean ~ tool) %>%
  adjust_pvalue(method = "BH") %>%  # Benjamini-Hochberg FDR correction
  add_significance("p.adj")

# View the results
print(kruskal_results, n = 50) # n=50 to see all bases

# 4. Filter for bases where p < 0.05 (significant difference)
significant_bases <- kruskal_results %>%
  filter(p.adj < 0.05)

# 5. Perform Dunn's post-hoc test for each significant base
dunn_results <- data %>%
  group_by(Base) %>%
  filter(Base %in% significant_bases$Base) %>% # Only run on significant bases
  dunn_test(Mean ~ tool, p.adjust.method = "bonferroni") # Adjust for multiple comparisons

# View the post-hoc results
print(dunn_results, n = 50)

# 6. Create a list of significant base numbers
sig_base_list <- unique(significant_bases$Base)

# 7. Loop through each significant base and create a plot

tool_colors <- c(
  "raw" = "#000000", 
  "fastp" = "#E41a1c",
  "trimmomatic" = "#377EB8",
  "soapnuke" = "#4DAF4A"
)


for (base_num in sig_base_list) {
  
  # Get the adjusted p-value and significance symbol for this base
  base_stats <- kruskal_results %>% filter(Base == base_num)
  p_adj_value <- base_stats$p.adj
  p_adj_signif <- base_stats$p.adj.signif
  
  p <- data %>%
    filter(Base == base_num) %>%
    ggplot(aes(x = tool, y = Mean, fill = tool)) +
    geom_boxplot() +
    scale_fill_manual(
      values =tool_colors,
      breaks =c("raw","fastp","trimmomatic","soapnuke"))+
    # Add the adjusted p-value annotation manually
    labs(title = paste("Base", base_num, " (p.adj =", format(p_adj_value, digits = 3), p_adj_signif, ")"),
         x = "",
         y = "Mean Quality Score") +
    theme_bw() +
    theme(panel.grid = element_blank(),axis.text.x = element_text(size = 24,color = "black"),axis.text.y = element_text(size = 24,color = "black"),
          axis.title = element_text(size = 24,face = "bold"),legend.position = "none")
  # Display the plot
  # print(p)
  
  # Save each plot to a file
 ggsave(paste0("base_", base_num, "_quality_plot.pdf"), plot = p, 
      width = 12, height = 6, dpi = 300)

}

# 8. Per base quality plot

p <- ggplot(data, aes(x = Base, y = Mean, color = tool, group = interaction(tool, sample))) +
  geom_line(alpha = 0.7,linewidth =0.4) +
  scale_color_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"),
    name = "Processing Tool"
  )+
  labs(title = "Per Base Sequence Quality", y = "Mean Quality Score",x = "") +
  #theme_minimal(base_size = 14)+
  theme_bw()+
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 11, color = "gray30"),
    axis.title = element_text(size = 13,face = "bold"),
    axis.text = element_text(size = 11,color = "black"),
    panel.grid = element_blank()
  )

# Save each plot to a file
ggsave(paste0("fastqc_per_base", "_quality_plot.png"), plot = p, 
       width = 12, height = 6, dpi = 600,bg = "white")

# 9. The num of significant bases for each tool based on Dunn's post-hoc test plot

# Filter for comparisons where raw is involved and results are significant
raw_comparisons <- dunn_results %>%
  filter((group1 == "raw" | group2 == "raw") & p.adj < 0.05)

# Create a complete list of all tools to compare with raw
all_tools <- c("fastp", "trimmomatic", "soapnuke")

# Count significant comparisons for each tool against raw
tool_counts <- raw_comparisons %>%
  mutate(comparison_tool = ifelse(group1 == "raw", group2, group1)) %>%
  count(comparison_tool, name = "significant_comparisons") %>%
  # Ensure all tools are included, even with 0 counts
  complete(comparison_tool = all_tools, fill = list(significant_comparisons = 0)) %>%
  arrange(comparison_tool)

# Display the results
print(tool_counts)

# Define colors for the plot (matching my previous scheme)
# tool_colors <- c(
#   "fastp" = "#E41A1C",
#   "trimmomatic" = "#377EB8", 
#   "soapnuke" = "#4DAF4A"
# )

# Create a bar plot to visualize the results
p <- ggplot(tool_counts, aes(x = comparison_tool, y = significant_comparisons, 
                        fill = comparison_tool)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = significant_comparisons), vjust = -0.5, size = 6, fontface = "bold") +
  scale_fill_manual(values = tool_colors) +
  labs(title = "Number of Significant Quality Differences vs Raw Tool",
       subtitle = "Across All Significant Base Positions",
       x = "",
       y = "Number of Significant Comparisons") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none") +
  ylim(0, max(tool_counts$significant_comparisons) * 1.1) # Add some headroom for labels

# Save each plot to a file
ggsave(paste0("fastqc_dunn_toolbase", "_plot.pdf"), plot = p, 
       width = 12, height = 6, dpi = 300,bg = "white")




# ===============================
# Part 2:  Per base content data
# ===============================
# How to define evaluation metrics

# Ensure dplyr is loaded
library(dplyr)

# 1. Read the data
data <- read.csv("fastqc_per_base_content_df.csv")

# 2. Sum of Squared Deviations (SSD) across bases per sample and tool

ssd_summary <- data %>%
  # separate "D1_fastp into "D1" and "fastp"
  separate(sample, into = c("sample_id","tool"),sep =  "_", extra = "merge", fill = "right") %>%
  mutate(tool = ifelse(is.na(tool), "raw", tool)) %>%
  group_by(sample_id, tool) %>%
  summarise(total_ssd = sum((A - 25)^2 + (T - 25)^2 + (G - 25)^2 + (C - 25)^2),.groups = "drop")


# 3. Statistical comparsion (Friedman test since same samples across tools)

friedman.test(total_ssd ~ tool | sample_id, data = ssd_summary)
# Friedman rank sum test
# 
# data:  total_ssd and tool and sample_id
# Friedman chi-squared = 19.329, df = 3, p-value = 0.0002338


# 4. Post-hoc pairwise Wilcoxon if significant
pairwise.wilcox.test(ssd_summary$total_ssd, ssd_summary$tool,
                     paired = TRUE, p.adjust.method = "BH")

# Pairwise comparisons using Wilcoxon signed rank exact test 
# 
# data:  ssd_summary$total_ssd and ssd_summary$tool 
# 
#             fastp   raw   soapnuke
# raw         1.3e-05 -     -       
# soapnuke    1.3e-05 0.138 -       
# trimmomatic 1.3e-05 0.098 0.089   


# 5. plot it 
p <- ggplot(ssd_summary, aes(x = tool, y = log10(total_ssd + 1), fill = tool)) +
  geom_boxplot() +
  scale_fill_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"))+
  labs(title = "Log-transformed Total SSD by Tool", 
       x = "", 
       y = "log10(Total SSD + 1)") +
  theme_bw() +
  theme(panel.grid = element_blank(),axis.text.x = element_text(size = 24,color = "black"),axis.text.y = element_text(size = 24,color = "black"),
        axis.title = element_text(size = 24,face = "bold"),legend.position = "none")

# Save each plot to a file
ggsave(paste0("fastqc_perbasecontent_ssd", "_plot.pdf"), plot = p, 
       width = 12, height = 6, dpi = 300,bg = "white")

# 6. Per base content plot 
for (baseid in c("C", "A", "T", "G")) {
  p <- ggplot(data, aes(x = Base, y = .data[[baseid]], color = tool, group = interaction(tool, sample))) +
    geom_line(alpha = 0.7, linewidth = 0.4) +
    scale_color_manual(
      values = tool_colors,
      breaks = c("raw", "fastp", "trimmomatic", "soapnuke"),
      name = "Processing Tool"
    ) +
    labs(title = paste0("Per Base Sequence Content (", baseid, "%)")) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.title = element_text(size = 15, face = "bold"),
      plot.subtitle = element_text(size = 11, color = "gray30"),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black"),
      panel.grid = element_blank()
    )
  
  # Save each plot to a file
  ggsave(paste0("fastqc_per_base", baseid, "_content_plot.png"), plot = p, 
         width = 12, height = 6, dpi = 300, bg = "white")
}






# ===============================
# Part 3:  Per sequence GC content data
# ===============================
library(dplyr)
library(purrr)

# Read and normalize the data
# 1. Read the data
data <- read.csv("fastqc_per_gc_df.csv")
data <- data %>%
  # separate "D1_fastp into "D1" and "fastp"
  separate(sample, into = c("sample_id","tool"),sep =  "_", extra = "merge", fill = "right") %>%
  mutate(tool = ifelse(is.na(tool), "raw", tool)) %>%
  group_by(sample_id, tool)

# 2. Normalize counts to percentages for fair comparison
data <- data %>%
  group_by(sample_id, tool) %>%
  mutate(Percent = Count / sum(Count) * 100) %>%
  ungroup()

# 3. Create a reference dataset with raw distributions
raw_data <- data %>%
  filter(tool == "raw") %>%
  select(sample_id, GC.Content, Raw_Percent = Percent)

# 4. Calculate KS statistic for each tool compared to raw within each sample
ks_results <- data %>%
  filter(tool != "raw") %>%
  left_join(raw_data, by = c("sample_id", "GC.Content")) %>%
  group_by(sample_id, tool) %>%
  summarise(
    KS_statistic = ks.test(Percent, Raw_Percent)$statistic,
    .groups = 'drop'
  )

# 5. Calculate correlation with raw data
cor_results <- data %>%
  filter(tool != "raw") %>%
  left_join(raw_data, by = c("sample_id", "GC.Content")) %>%
  group_by(sample_id, tool) %>%
  summarise(
    correlation = cor(Percent, Raw_Percent, method = "pearson"),
    .groups = 'drop'
  )

# Calculate noise metrics (TV and SD of differences)
noise_results <- data %>%
  arrange(sample_id, tool, GC.Content) %>%
  group_by(sample_id, tool) %>%
  mutate(Diff = c(NA, diff(Percent))) %>%
  summarise(
    TV = sum(abs(Diff), na.rm = TRUE),
    SD_Diff = sd(Diff, na.rm = TRUE),
    .groups = 'drop'
  )

# 6. Combine all results
results <- ks_results %>%
  left_join(cor_results, by = c("sample_id", "tool")) %>%
  left_join(noise_results, by = c("sample_id", "tool"))

print(results)

# Interpretation
# KS Statistic: Lower values indicate better shape retention.  (lower is better, indicates similar shape)
# 
# Correlation: Higher values indicate better shape similarity.  (higher is better, indicates similar shape)
# 
# TV & SD of Differences: Lower values indicate smoother distributions.(TV lower is better, indicates smoother distribution)
# SD_Diff (lower is better, indicates less noise. But should not suite for metagenomic data)

# 7. Visualization for GC metric 

tool_colors <- c(
  "raw" = "#000000", 
  "fastp" = "#E41a1c",
  "trimmomatic" = "#377EB8",
  "soapnuke" = "#4DAF4A"
)

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)  # For combining plots

# Assuming you've already calculated the 'results' dataframe as in the previous code

 # 7.1. Prepare data for visualization
results_long <- results %>%
  pivot_longer(cols = c(KS_statistic, correlation, TV, SD_Diff), 
               names_to = "metric", values_to = "value")

 # 7.2. Create individual plots for each metric

# KS statistic plot (lower is better)
p_ks <- ggplot(results, aes(x = tool, y = KS_statistic, fill = tool)) +
  geom_boxplot() +
  scale_fill_manual(
    values =tool_colors,
    breaks =c("fastp","trimmomatic","soapnuke"))+
  geom_jitter(width = 0.2, alpha = 0.7) +
  labs(title = "KS Statistic", 
       y = "KS Statistic", x = "") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# Correlation plot (higher is better)
p_cor <- ggplot(results, aes(x = tool, y = correlation, fill = tool)) +
  geom_boxplot() +
  scale_fill_manual(
    values =tool_colors,
    breaks =c("fastp","trimmomatic","soapnuke"))+
  geom_jitter(width = 0.2, alpha = 0.7) +
  labs(title = "Correlation with Raw", 
       y = "Pearson Correlation", x = "") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# Total Variation plot (lower is better, maybe not )
p_tv <- ggplot(results, aes(x = tool, y = TV, fill = tool)) +
  geom_boxplot() +
  scale_fill_manual(
    values =tool_colors,
    breaks =c("fastp","trimmomatic","soapnuke"))+
  geom_jitter(width = 0.2, alpha = 0.7) +
  labs(title = "Total Variation", 
       y = "Total Variation", x = "") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# Standard Deviation of Differences plot (lower is better, maybe not )
p_sd <- ggplot(results, aes(x = tool, y = SD_Diff, fill = tool)) +
  geom_boxplot() +
  scale_fill_manual(
    values =tool_colors,
    breaks =c("fastp","trimmomatic","soapnuke"))+
  geom_jitter(width = 0.2, alpha = 0.7) +
  labs(title = "SD of Differences", 
       y = "Standard Deviation", x = "") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# 7.3. Combine all plots
combined_plot <- (p_ks | p_cor) / (p_tv | p_sd)
p <- combined_plot + plot_annotation(title = "GC Distribution Quality Assessment by Tool")

ggsave(paste0("fastqc_per_gc_ks_tv_sd_cor", "_plot.pdf"), plot = p, 
       width = 12, height = 6, dpi = 600, bg = "white")


# 8. Create a radar chart for a more integrated view (requires data scaling)
# library(fmsb)
# 
# # Prepare data for radar chart (averaging across samples)
# radar_data <- results %>%
#   group_by(tool) %>%
#   summarise(
#     KS = 1 - mean(KS_statistic),  # Invert so higher is better
#     Correlation = mean(correlation),
#     TV = 1 - mean(TV)/max(TV),    # Scale and invert
#     SD = 1 - mean(SD_Diff)/max(SD_Diff)  # Scale and invert
#   ) %>%
#   select(tool, KS, Correlation, TV, SD) %>%
#   as.data.frame()
# 
# # Set row names and prepare for radarchart
# rownames(radar_data) <- radar_data$tool
# radar_data <- radar_data[, -1]
# 
# # Add max and min rows required by radarchart
# radar_data <- rbind(rep(1, ncol(radar_data)), 
#                     rep(0, ncol(radar_data)), 
#                     radar_data)
# 
# # Create radar chart
# colors_border <- c(rgb(0.2,0.5,0.5,0.9), rgb(0.8,0.2,0.5,0.9), rgb(0.7,0.5,0.1,0.9))
# colors_in <- c(rgb(0.2,0.5,0.5,0.4), rgb(0.8,0.2,0.5,0.4), rgb(0.7,0.5,0.1,0.4))
# 
# radarchart(radar_data, axistype = 1,
#            pcol = colors_border, pfcol = colors_in, plwd = 2, plty = 1,
#            cglcol = "grey", cglty = 1, cglwd = 0.8,
#            axislabcol = "grey", 
#            vlcex = 0.8,
#            title = "Overall Tool Performance (Higher is Better)")
# 
# legend("topright", legend = rownames(radar_data[-c(1,2),]), 
#        bty = "n", pch = 20, col = colors_border, text.col = "grey", cex = 1, pt.cex = 2)


# 9. Create a heatmap of performance rankings
# # First, let's create a long format version of the results
# results_long <- results %>%
#   pivot_longer(cols = c(KS_statistic, correlation, TV, SD_Diff), 
#                names_to = "metric", values_to = "value")
# 
# # Now calculate ranks for each metric
# rank_data <- results_long %>%
#   group_by(metric) %>%
#   mutate(rank = case_when(
#     metric == "correlation" ~ rank(-value),  # Higher is better for correlation
#     TRUE ~ rank(value)  # Lower is better for other metrics
#   )) %>%
#   group_by(tool) %>%
#   summarise(avg_rank = mean(rank))
# 
# # Create the heatmap
# ggplot(rank_data, aes(x = tool, y = "Performance", fill = avg_rank)) +
#   geom_tile() +
#   geom_text(aes(label = round(avg_rank, 2)), color = "white", size = 5) +
#   scale_fill_gradient(low = "red", high = "green", name = "Average Rank\n(Lower is Better)") +
#   labs(title = "Average Performance Rank by Tool", x = "Tool", y = "") +
#   theme_minimal() +
#   theme(axis.text.y = element_blank(),
#         axis.ticks.y = element_blank(),
#         plot.title = element_text(hjust = 0.5))



# # Plot GC distributions to visually compare smoothness and shape:
#  library(ggplot2)
# 
# ggplot(data, aes(x = GC.Content, y = Percent, color = tool)) +
#   geom_line() +
#   facet_wrap(~sample_id, scales = "free_y") +
#   labs(title = "GC Distribution by Tool and Sample", x = "GC Content", y = "Percentage")


# 10. Per sequence GC content plot
p <- ggplot(data, aes(x = `GC.Content`, y = Count, color = tool, group = interaction(tool, sample_id))) +
  geom_line() +
  scale_color_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"),
    name = "Processing Tool"
  )+
  labs(title = "Per Sequence GC Content") +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 11, color = "gray30"),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11, color = "black"),
    panel.grid = element_blank()
  )

# Save each plot to a file
ggsave(paste0("fastqc_per_seqGC", "_plot.png"), plot = p, 
       width = 12, height = 6, dpi = 300, bg = "white")




# ===============================
# Part 4:  Duplication levels data
# ===============================
# Statistically evaluate trimming tools not only on sequence duplication levels but also on alignment-based duplicate reads.

# Step 1. Read the data
data <- read.csv("fastqc_dup_levels_df.csv")
data <- data %>%
  # separate "D1_fastp into "D1" and "fastp"
  separate(sample, into = c("sample_id","tool"),sep =  "_", extra = "merge", fill = "right") %>%
  mutate(tool = ifelse(is.na(tool), "raw", tool)) %>%
  group_by(sample_id, tool)

# Step 2. summmarise metrics per sample & tool
dup_metrics <- data %>%
  mutate(
    # Flag high-duplication rows
    is_highdup = grepl(">",Duplication.Level)| as.numeric(Duplication.Level) >=10
  ) %>%
  group_by(sample_id,tool) %>%
  summarise(
    total_dedup = first(total_dedup_percentage),
    level1_pct = Percentage.of.total[Duplication.Level == "1"],
    highdup_pct = sum(Percentage.of.total[is_highdup], na.rm = TRUE),
    .groups = "drop"
  )
# This gives one row per sample * tool,with:
# total_dedup: overall deduplicated %
# level1_pac: %reads appearing only once
# highdup_pct:%highly duplicated reads

# Step 3. Alignment-based duplication metrics


library(dplyr)
library(stringr)
library(tidyr)
library(purrr)
# List only bm2 BAM files
bam_files <- list.files(
  path = "hoststep_outputs",
  pattern = "_bm2_t48\\.bam$",
  full.names = TRUE
)


run_samtools_dup <- function(bam, conda_env = "fastp") {
  # Extract sample + tool from filename
  fname <- basename(bam)
  sample <- stringr::str_extract(fname, "^[^_]+")
  tool <- stringr::str_extract(fname, "(?<=_)[^_]+(?=\\.fq)")
  
  # Create sorted BAM filename
  sorted_bam <- paste0(tools::file_path_sans_ext(bam), "_sorted.bam")
  
  # Check if we need to sort
  if (!file.exists(sorted_bam)) {
    sort_cmd <- sprintf(
      "/home/dell/miniconda3/condabin/conda run -n %s samtools sort --thread 48 -o %s %s",
      conda_env, sorted_bam, bam
    )
    sort_result <- system(sort_cmd, intern = TRUE)
    if (!is.null(attr(sort_result, "status"))) {
      warning("Failed to sort: ", bam)
      return(data.frame(sample = sample, tool = tool))
    }
  }
  
  # Index the sorted BAM
  bai_file <- paste0(sorted_bam, ".bai")
  if (!file.exists(bai_file)) {
    index_cmd <- sprintf(
      "/home/dell/miniconda3/condabin/conda run -n %s samtools index -@ 48 %s",
      conda_env, sorted_bam
    )
    index_result <- system(index_cmd, intern = TRUE)
    if (!is.null(attr(index_result, "status"))) {
      warning("Failed to index: ", sorted_bam)
      return(data.frame(sample = sample, tool = tool))
    }
  }
  
  # Create a temporary output file for markdup
  temp_output <- tempfile(fileext = ".bam")
  
  # Construct samtools markdup command with both input and output files
  markdup_cmd <- sprintf(
    "/home/dell/miniconda3/condabin/conda run -n %s samtools markdup --thread 48 -s %s %s 2>&1",
    conda_env, sorted_bam, temp_output
  )
  
  # Run command and capture all output
  out <- system(markdup_cmd, intern = TRUE, ignore.stderr = FALSE)
  
  # Clean up the temporary output file
  if (file.exists(temp_output)) {
    file.remove(temp_output)
  }
  
  # Check if command was successful
  if (!is.null(attr(out, "status"))) {
    warning("Markdup failed for: ", sorted_bam)
    return(data.frame(sample = sample, tool = tool))
  }
  
  # Parse the output correctly
  # Combine all output lines into a single string
  output_text <- paste(out, collapse = " ")
  
  # Extract the statistics using appropriate patterns
  read <- as.numeric(stringr::str_extract(output_text, "READ\\s+(\\d+)", group = 1))
  examined <- as.numeric(stringr::str_extract(output_text, "EXAMINED\\s+(\\d+)", group = 1))
  duplicate_total <- as.numeric(stringr::str_extract(output_text, "DUPLICATE TOTAL\\s+(\\d+)", group = 1))
  
  # Calculate duplication rate
  duplication_rate <- ifelse(examined > 0, duplicate_total / examined, NA)
  
  # Create result dataframe
  result <- data.frame(
    sample = sample,
    tool = tool,
    total_reads = read,
    examined_reads = examined,
    duplicate_reads = duplicate_total,
    duplication_rate = duplication_rate
  )
  
  return(result)
}

# Run without safely() since we're handling errors internally
library(purrr)
dup_stats <- map_df(bam_files, run_samtools_dup)

# View the results
print(dup_stats)

# Extracts:
#   
# READ: Total reads processed
# 
# EXAMINED: Reads examined for duplicates
# 
# DUPLICATE TOTAL: Total duplicate reads found
# 
# Calculates the duplication rate as duplicate_total / examined


# Intergrate with FastQC-based metrics

colnames(dup_stats) <- c("sample_id","tool","total_reads","examined_reads","duplicate_reads","duplication_rate")
dup_eval <- dup_metrics %>%
  left_join(dup_stats,by= c("sample_id","tool"))

write_csv(dup_eval,"fastqc_dup_eval_df.csv")

# Step 4. Statistical evaluation 

# Friedman test (non-parametric ANOVA for repeated measures)

# *** Total deduplication percentage ***
friedman.test(total_dedup ~ tool | sample_id, data = dup_metrics)

# Friedman rank sum test
# 
# data:  total_dedup and tool and sample_id
# Friedman chi-squared = 55.843, df = 3, p-value = 4.538e-12

# Pairwise comparsions if significant
pairwise.wilcox.test(dup_metrics$total_dedup,dup_metrics$tool,
                     paired = TRUE, p.adjust.method = "BH")


# Pairwise comparisons using Wilcoxon signed rank exact test 
# 
# data:  dup_metrics$total_dedup and dup_metrics$tool 
# 
#              fastp  raw     soapnuke
# raw         1.5e-08 -       -       
# soapnuke    1.5e-08 7.2e-06 -       
# trimmomatic 1.5e-08 0.9911  0.0085  

# P value adjustment method: BH 


# *** level1_pct ***
friedman.test(level1_pct ~ tool | sample_id, data = dup_metrics)

# Friedman rank sum test
# 
# data:  level1_pct and tool and sample_id
# Friedman chi-squared = 64.586, df = 3, p-value = 6.151e-14

# Pairwise comparsions if significant

pairwise.wilcox.test(dup_metrics$level1_pct,dup_metrics$tool,
                     paired = TRUE, p.adjust.method = "BH")


# Pairwise comparisons using Wilcoxon signed rank exact test 
# 
# data:  dup_metrics$level1_pct and dup_metrics$tool 
# 
#               fastp   raw     soapnuke
# raw         1.1e-08 -       -       
#   soapnuke    1.1e-08 1.1e-08 -       
#   trimmomatic 1.1e-08 0.90190 0.00018 
# 
# P value adjustment method: BH 

# *** highdup_pct ***
friedman.test(highdup_pct ~ tool | sample_id, data = dup_metrics)

# --Friedman rank sum test
# 
# data:  highdup_pct and tool and sample_id
# Friedman chi-squared = 51.471, df = 3, p-value = 3.882e-11


# --Pairwise comparsions if significant

pairwise.wilcox.test(dup_metrics$highdup_pct,dup_metrics$tool,
                     paired = TRUE, p.adjust.method = "BH")


# Pairwise comparisons using Wilcoxon signed rank exact test 
# 
# data:  dup_metrics$level1_pct and dup_metrics$tool 
# 
#                fastp   raw soapnuke
# raw         1.5e-08 -   -       
#   soapnuke    1.5e-08 0.8 -       
#   trimmomatic 1.5e-08 0.8 0.8     
# 
# P value adjustment method: BH 


# *** duplication_rate after alignment***
dup_eval <- read.csv("fastqc_dup_eval_df.csv")
dup_eval <- dup_eval[!is.na(dup_eval$duplication_rate),]

friedman.test(duplication_rate ~ tool | sample_id, data = dup_eval)

# Friedman rank sum test
# 
# data:  duplication_rate and tool and sample_id
# Friedman chi-squared = 42.071, df = 2, p-value = 7.317e-10

pairwise.wilcox.test(dup_eval$duplication_rate,dup_eval$tool,
                     paired = TRUE, p.adjust.method = "BH")

# Pairwise comparisons using Wilcoxon signed rank exact test 
# 
# data:  dup_eval$duplication_rate and dup_eval$tool 
# 
#              fastp   soapnuke
# soapnuke    1.1e-08 -       
#   trimmomatic 0.17    1.1e-08 
# 
# P value adjustment method: BH 



# Step 4. Visualization

tool_colors <- c(
  "raw" = "#000000", 
  "fastp" = "#E41a1c",
  "trimmomatic" = "#377EB8",
  "soapnuke" = "#4DAF4A"
)
library(ggplot2)

# Boxplot of deduplication percentage
library(ggplot2)
library(ggpubr) # For stat_compare_means

# Data is in a long format dataframe 'df' with columns:

p <- ggplot(dup_metrics, aes(x = tool, y = total_dedup, group = sample_id, color = tool)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  scale_color_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"))+
  theme_minimal() +
  labs(title = "Comparison of Tools by Deduplication Rate",
       y = "Total Deduplicated Percentage (%)", x = "")+
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# Save each plot to a file
ggsave(paste0("fastqc_totaldedup_pct", "_plot.pdf"), plot = p, 
       width = 12, height = 6, dpi = 600, bg = "white")

# Scatter plot of Level1 percentage
p <- ggplot(dup_metrics, aes(x = tool, y = level1_pct, group = sample_id, color = tool)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  scale_color_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"))+
  theme_minimal() +
  labs(title = "Comparison of Tools by Deduplication Rate",
       y = "Level 1 Percentage (%)", x = "")+
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# Save each plot to a file
ggsave(paste0("fastqc_level1_pct", "_plot.pdf"), plot = p, 
       width = 12, height = 6, dpi = 600, bg = "white")

# Scatter plot of High duplication percentage
p <- ggplot(dup_metrics, aes(x = tool, y = highdup_pct, group = sample_id, color = tool)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  scale_color_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"))+
  theme_minimal() +
  labs(title = "Comparison of Tools by Deduplication Rate",
       y = "High duplication Percentage (%)", x = "")+
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# Save each plot to a file
ggsave(paste0("fastqc_highdup_pct", "_plot.pdf"), plot = p, 
       width = 12, height = 6, dpi = 600, bg = "white")

# Duplication levels distribution
p <- ggplot(data, aes(x = `Duplication.Level`, y = `Percentage.of.total`, color = tool, group = interaction(tool, sample_id))) +
  geom_line() +
  scale_color_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"),
    name = "Processing Tool"
  ) +
  labs(title = "Sequence Duplication Levels") +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 11, color = "gray30"),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11, color = "black"),
    panel.grid = element_blank()
  )

# Save each plot to a file
ggsave(paste0("fastqc_dup_level", "_plot.png"), plot = p, 
       width = 12, height = 6, dpi = 300, bg = "white")

# Biological aligment---->Duplication level distribution  

library(ggplot2)
library(ggpubr) # For stat_compare_means


p <- ggplot(dup_eval, aes(x = tool, y = duplication_rate, group = sample_id, color = tool)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  scale_color_manual(
    values =tool_colors,
    breaks =c("fastp","trimmomatic","soapnuke"))+
  theme_minimal() +
  labs(title = "Measurement Values by Tool (Paired by Sample)",
       subtitle = "Friedman test p < 0.05",
       y = "Duplicated Rate", x = "")+
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        legend.position = "none")

# Save each plot to a file
ggsave(paste0("fastqc_dup_alignment", "_plot.pdf"), plot = p, 
       width = 12, height = 6, dpi = 600, bg = "white")


# ===============================
# Part 5:  Total sequences, mapped and unmapped reads 
# ===============================

# STEP 1. Read the data
data <- read.csv("fastqc_total_sequences.csv")
data <- data %>%
  # separate "D1_fastp into "D1" and "fastp"
  separate(sample, into = c("sample_id","tool"),sep =  "_", extra = "merge", fill = "right") %>%
  mutate(tool = ifelse(is.na(tool), "raw", tool)) %>%
  group_by(sample_id, tool)


# STEP 2. Statistical comparsion (Friedman test since same samples across tools)

friedman.test(total_sequences ~ tool | sample_id, data = data)
# Friedman rank sum test
# 
# data:  total_sequences and tool and sample_id
# Friedman chi-squared = 84, df = 3, p-value < 2.2e-16

# Pairwise comparsions if significant
pairwise.wilcox.test(data$total_sequences,data$tool,
                     paired = TRUE, p.adjust.method = "BH")

#               fastp   raw     soapnuke
# raw         7.5e-09 -       -       
#   soapnuke    7.5e-09 7.5e-09 -       
#   trimmomatic 7.5e-09 7.5e-09 7.5e-09 

# STEP 3. Plot it
tool_colors <- c(
  "raw" = "#000000", 
  "fastp" = "#E41a1c",
  "trimmomatic" = "#377EB8",
  "soapnuke" = "#4DAF4A"
)

# Total sequences
p <- ggplot(data, aes(x = sample_id, y = total_sequences, fill = tool)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(
    values =tool_colors,
    breaks =c("raw","fastp","trimmomatic","soapnuke"))+
  labs(title = "Total Sequences Before & After Processing", y = "Total Sequences") +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 11, color = "gray30"),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11, color = "black"),
    panel.grid = element_blank()
  )
  theme(axis.text.x = element_text(angle= 45, hjust = 1))

  # Save each plot to a file
  ggsave(paste0("fastqc_total_sequences", "_plot.png"), plot = p, 
         width = 12, height = 6, dpi = 600, bg = "white")

 # STEP 4. The number of unmapped reads after aligners
  
  # Load required libraries
  library(ShortRead)
  library(dplyr)
  library(stringr)
  
  # Set the directory containing your files
  directory_path <- "hoststep_outputs"  # Replace with your actual directory path
  
  # Get all files with the specified pattern (excluding files with extra parts in the name)
  files <- list.files(directory_path, pattern = "\\.fq\\.gz$", full.names = TRUE)
  
  # Filter files to only include those with the pattern: xx_xx.fq_xx.fq.gz
  # This excludes files like D9_fastp.fq_bt2_human.fq.gz
  files <- files[grepl("^[^_]+_[^_]+\\.fq_[^_]+\\.fq\\.gz$", basename(files))]
  
  # Function to count reads in a FASTQ file
  count_reads_fastq <- function(fastq_file) {
    return(countFastq(fastq_file)$records)
  }
  
  # Initialize an empty data frame
  results <- data.frame(
    sample_id = character(),
    tool = character(),
    aligntool = character(),
    reads_count = numeric(),
    stringsAsFactors = FALSE
  )
  
  # Process each file
  for (file in files) {
    # Extract filename without path
    filename <- basename(file)
    
    # Parse the filename to extract components
    # Pattern: sampleid_tool.fq_aligntool.fq.gz
    parts <- strsplit(filename, "_|\\.fq_|\\.fq\\.gz")[[1]]
    
    if (length(parts) >= 3) {
      sample_id <- parts[1]
      tool <- parts[2]
      aligntool <- parts[3]
      
      # Count reads in the file
      reads_count <- count_reads_fastq(file)
      
      # Add to results
      results <- rbind(results, data.frame(
        sample_id = sample_id,
        tool = tool,
        aligntool = aligntool,
        reads_count = reads_count,
        stringsAsFactors = FALSE
      ))
    } else {
      warning(paste("Filename", filename, "does not match expected pattern"))
    }
  }
  
  # Print the results
  print(results)
  
  # Save the results to a CSV file if desired
  write.csv(results, "fastqc_alignedunmapped_read_counts.csv", row.names = FALSE)
  
  # STEP 5 PLOT IT with lowest and highest the number of unmapped reads generate by bt2 bm2 and bbmap
  
  # Load required libraries
  library(ggplot2)
  library(dplyr)
  
  # Read the CSV file
  data <- read.csv("fastqc_alignedunmapped_read_counts.csv")
  
  # For each sample_id and tool combination, get the min and max values
  range_data <- data %>%
    group_by(sample_id, tool) %>%
    summarise(
      min_reads = min(reads_count),
      max_reads = max(reads_count),
      .groups = 'drop'
    )
  # For better readability with many samples, add faceting by sample type
  range_data <- range_data %>%
    mutate(sample_type = ifelse(grepl("^D", sample_id), "DNA", "RNA"))
  
  # Create faceted version
  p <- ggplot(range_data, aes(x = sample_id, color = tool)) +
    geom_linerange(
      aes(ymin = min_reads, ymax = max_reads),
      position = position_dodge(width = 0.7),
      size = 1
    ) +
    geom_point(
      aes(y = min_reads),
      position = position_dodge(width = 0.7),
      shape = 1,
      size = 2
    ) +
    geom_point(
      aes(y = max_reads),
      position = position_dodge(width = 0.7),
      shape = 19,
      size = 2
    ) +
    scale_color_manual(
      values =tool_colors,
      breaks =c("fastp","trimmomatic","soapnuke"))+
    facet_grid(~ sample_type, scales = "free_x", space = "free_x") +
    labs(
      title = "Range of Unmapped Reads by Sample and Tool",
      subtitle = "Open circles show minimum values, filled circles show maximum values",
      x = "Sample ID",
      y = "Unmapped Reads",
      color = "Tool"
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.title = element_text(size = 15, face = "bold"),
      plot.subtitle = element_text(size = 11, color = "gray30"),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black"),
    )

  # Save each plot to a file
  ggsave(paste0("fastqc_align_unmapped_reads", "_plot.pdf"), plot = p, 
         width = 12, height = 6, dpi = 600, bg = "white")
  
  
  
  # STEP 6 For the human genome mapped reads analysis 
  
  # Read the data
  data <- read.csv("./hr_results/alignment_benchmark.csv")
  
  data <- data[,c("sample","aligner","total_reads","align_rate_percent","mapq30_rate_percent")]
  data <- unique(data)
  
  # Split the sample column into sample_id and tool
  data <- data %>%
    mutate(
      sample_id = sub("_.*", "", sample),  # Extract everything before the first underscore
      tool = sub(".*_", "", sample)         # Extract everything after the last underscore
    ) %>%
    mutate(
      tool = sub("\\.fq", "", tool)         # Remove the ".fq" extension from tool
    )
  
  # Verify the result
  head(data[c("sample", "sample_id", "tool")])
  
  # If you want to reorder the columns
  data <- data %>%
    select(sample_id, tool, everything(), -sample)
  
  # Step 7 Non-parametric statistical tests
  
  # 1. Kruskal-Wallis test for alignment rate
  kruskal_align <- kruskal.test(align_rate_percent ~ tool, data = data)
  print("Kruskal-Wallis test for alignment rate:")
  print(kruskal_align)
  # 
  # Kruskal-Wallis rank sum test
  # 
  # data:  align_rate_percent by tool
  # Kruskal-Wallis chi-squared = 32.849, df = 2, p-value = 7.361e-08
  
  # 2. Kruskal-Wallis test for MAPQ30 rate
  kruskal_mapq30 <- kruskal.test(mapq30_rate_percent ~ tool, data = data)
  print("Kruskal-Wallis test for MAPQ30 rate:")
  print(kruskal_mapq30)
  # Kruskal-Wallis rank sum test
  # 
  # data:  mapq30_rate_percent by tool
  # Kruskal-Wallis chi-squared = 0.58451, df = 2, p-value = 0.7466
  
  
  
  
  # 3. Post-hoc Dunn's test if Kruskal-Wallis is significant
  if (kruskal_align$p.value < 0.05) {
    dunn_align <- dunnTest(align_rate_percent ~ tool, data = data, method = "bonferroni")
    print("Dunn's post-hoc test for alignment rate:")
    print(dunn_align)
  }
  # [1] "Dunn's post-hoc test for alignment rate:"
  # Dunn (1964) Kruskal-Wallis multiple comparison
  # p-values adjusted with the Bonferroni method.
  # 
  # Comparison          Z      P.unadj        P.adj
  # 1       fastp - soapnuke  5.0689766 3.999603e-07 1.199881e-06
  # 2    fastp - trimmomatic  4.8509334 1.228818e-06 3.686455e-06
  # 3 soapnuke - trimmomatic -0.2180433 8.273954e-01 1.000000e+00
  # Warning message:
  #   tool was coerced to a factor. 
  
  if (kruskal_mapq30$p.value < 0.05) {
    dunn_mapq30 <- dunnTest(mapq30_rate_percent ~ tool, data = data, method = "bonferroni")
    print("Dunn's post-hoc test for MAPQ30 rate:")
    print(dunn_mapq30)
  }
  # Non data
  

  
  # 4. Wilcoxon rank-sum tests (Mann-Whitney U tests) for pairwise comparisons
  # Create all pairwise combinations
  trimmingtools <- unique(data$tool)
  pairs <- combn(trimmingtools, 2, simplify = FALSE)
  
  # Alignment rate pairwise comparisons
  trimmingtools_pairwise_results <- data.frame()
  for (pair in pairs) {
    group1 <- data %>% filter(tool == pair[1]) %>% pull(align_rate_percent)
    group2 <- data %>% filter(tool == pair[2]) %>% pull(align_rate_percent)
    
    test_result <- wilcox.test(group1, group2, exact = FALSE)
    
    trimmingtools_pairwise_results <- rbind(trimmingtools_pairwise_results, 
                                    data.frame(comparison = paste(pair[1], "vs", pair[2]),
                                               p.value = test_result$p.value))
  }
  
  # Adjust p-values for multiple comparisons
  trimmingtools_pairwise_results$p.adj <- p.adjust(trimmingtools_pairwise_results$p.value, method = "bonferroni")
  
  print("Pairwise Wilcoxon tests for alignment rate:")
  print(trimmingtools_pairwise_results)
  
  # comparison      p.value        p.adj
  # 1       fastp vs soapnuke 6.089094e-07 1.826728e-06
  # 2    fastp vs trimmomatic 8.717421e-07 2.615226e-06
  # 3 soapnuke vs trimmomatic 7.716164e-01 1.000000e+00
  
  # MAPQ30 rate pairwise comparisons
  mapq30_pairwise_results <- data.frame()
  for (pair in pairs) {
    group1 <- data %>% filter(tool == pair[1]) %>% pull(mapq30_rate_percent)
    group2 <- data %>% filter(tool == pair[2]) %>% pull(mapq30_rate_percent)
    
    test_result <- wilcox.test(group1, group2, exact = FALSE)
    
    mapq30_pairwise_results <- rbind(mapq30_pairwise_results, 
                                     data.frame(comparison = paste(pair[1], "vs", pair[2]),
                                                p.value = test_result$p.value))
  }
  
  # Adjust p-values for multiple comparisons
  mapq30_pairwise_results$p.adj <- p.adjust(mapq30_pairwise_results$p.value, method = "bonferroni")
  
  print("Pairwise Wilcoxon tests for MAPQ30 rate:")
  print(mapq30_pairwise_results)
  # 
  # comparison   p.value p.adj
  # 1       fastp vs soapnuke 0.4802960     1
  # 2    fastp vs trimmomatic 0.8702263     1
  # 3 soapnuke vs trimmomatic 0.5562282     1
  
  
  
  # STEP 8 PLOT IT with lowest and highest the align_rate_percent generate by bt2 bm2 and bbmap
  
  
  # Load required libraries
  library(ggplot2)
  library(dplyr)
  
  # For each sample_id and tool combination, get the min and max values of align_rate_percent
  range_data <- data %>%
    group_by(sample_id, tool) %>%
    summarise(
      min_rate = min(align_rate_percent),
      max_rate = max(align_rate_percent),
      .groups = 'drop'
    )
  # For better readability with many samples, add faceting by sample type
  range_data <- range_data %>%
    mutate(sample_type = ifelse(grepl("^D", sample_id), "DNA", "RNA"))
  
  # Create faceted version
  p <- ggplot(range_data, aes(x = sample_id, color = tool)) +
    geom_linerange(
      aes(ymin = min_rate, ymax = max_rate),
      position = position_dodge(width = 0.7),
      size = 1
    ) +
    geom_point(
      aes(y = min_rate),
      position = position_dodge(width = 0.7),
      shape = 1,
      size = 2
    ) +
    geom_point(
      aes(y = max_rate),
      position = position_dodge(width = 0.7),
      shape = 19,
      size = 2
    ) +
    scale_color_manual(
      values =tool_colors,
      breaks =c("fastp","trimmomatic","soapnuke"))+
    facet_grid(~ sample_type, scales = "free_x", space = "free_x") +
    labs(
      title = "Range of Align Rate Percent by Sample and Tool",
      subtitle = "Open circles show minimum values, filled circles show maximum values",
      x = "Sample ID",
      y = "Align Rate Percent (%)",
      color = "Tool"
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.title = element_text(size = 15, face = "bold"),
      plot.subtitle = element_text(size = 11, color = "gray30"),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black"),
    )
  
  # Save each plot to a file
  ggsave(paste0("fastqc_align_humanmapped_alignrate", "_plot.pdf"), plot = p, 
         width = 12, height = 6, dpi = 600, bg = "white")
  
  # STEP 8 PLOT IT with lowest and highest the MAPQ30 generate by bt2 bm2 and bbmap
  # For each sample_id and tool combination, get the min and max values of align_rate_percent
  range_data <- data %>%
    group_by(sample_id, tool) %>%
    summarise(
      min_rate = min(mapq30_rate_percent),
      max_rate = max(mapq30_rate_percent),
      .groups = 'drop'
    )
  # For better readability with many samples, add faceting by sample type
  range_data <- range_data %>%
    mutate(sample_type = ifelse(grepl("^D", sample_id), "DNA", "RNA"))
  
  # Create faceted version
  p <- ggplot(range_data, aes(x = sample_id, color = tool)) +
    geom_linerange(
      aes(ymin = min_rate, ymax = max_rate),
      position = position_dodge(width = 0.7),
      size = 1
    ) +
    geom_point(
      aes(y = min_rate),
      position = position_dodge(width = 0.7),
      shape = 1,
      size = 2
    ) +
    geom_point(
      aes(y = max_rate),
      position = position_dodge(width = 0.7),
      shape = 19,
      size = 2
    ) +
    scale_color_manual(
      values =tool_colors,
      breaks =c("fastp","trimmomatic","soapnuke"))+
    facet_grid(~ sample_type, scales = "free_x", space = "free_x") +
    labs(
      title = "Range of MAPQ30 Rate Percent  by Sample and Tool",
      subtitle = "Open circles show minimum values, filled circles show maximum values",
      x = "Sample ID",
      y = "MAPQ30 Rate Percent (%)",
      color = "Tool"
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.title = element_text(size = 15, face = "bold"),
      plot.subtitle = element_text(size = 11, color = "gray30"),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black"),
    )
  
  # Save each plot to a file
  ggsave(paste0("fastqc_align_humanmapped_mapq30", "_plot.pdf"), plot = p, 
         width = 12, height = 6, dpi = 600, bg = "white")
  
  
  
  # ===============================
  # Part 6:  Time, Speed and memory 
  # =============================== 
  # STEP 1. Read the data
  data <- read.csv("qc_time_speed_results.csv")
  data$file <- sub("\\.fq\\.gz$", "", data$file)
  
  # STEP 2. Tradeoff Scatter Plot
  library(ggplot2)
  
  p <- ggplot(data, aes(x=time_sec, y= throughput_reads_per_sec,
                   color = tool, size = mem_gb, shape =  factor(threads))) +
    geom_point(alpha=0.7)+
    scale_color_manual(
      values =tool_colors,
      breaks =c("fastp","trimmomatic","soapnuke"))+
    scale_x_log10()+
    scale_y_log10()+
    labs(title = "Runtine vs Throughput (Memory = bubble size, Shape = threads)",
         x= "Time (sec, log scale)",
         y= "Throughput (reads/sec, log scale)",
         size = "Memory (GB)",
         shape = "Threads")+
    theme_minimal()+
    theme(
      plot.title = element_text(size = 15, face = "bold"),
      plot.subtitle = element_text(size = 11, color = "gray30"),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black")
    )
  # Save each plot to a file
  ggsave(paste0("fastqc_time_memory_speed", "_plot.png"), plot = p, 
         width = 12, height = 6, dpi = 600, bg = "white")
  
  

 # STEP 3. RADAR PLOT FOR TIME THROUGHPUT AND MEMEORY
  library(dplyr)
  library(tidyr)
  library(fmsb)
  library(ggplot2)
  library(ggradar)
  
  # Read data
  data <- read.csv("qc_time_speed_results.csv")
  data$file <- sub("\\.fq\\.gz$", "", data$file)
  
  # Aggregate data by tool and threads (calculate mean metrics)
  agg_data <- data %>%
    group_by(tool, threads) %>%
    summarise(
      time_sec = mean(time_sec),
      mem_gb = mean(mem_gb),
      throughput = mean(throughput_reads_per_sec),
      .groups = 'drop'
    )
  
  # Normalize metrics across all data, not within thread groups
  agg_data_normalized <- agg_data %>%
    mutate(
      time_norm = 1 - ((time_sec - min(time_sec)) / (max(time_sec) - min(time_sec))),
      mem_norm = 1 - ((mem_gb - min(mem_gb)) / (max(mem_gb) - min(mem_gb))),
      throughput_norm = (throughput - min(throughput)) / (max(throughput) - min(throughput))
    ) %>%
    select(tool, threads, time_norm, mem_norm, throughput_norm)
  
  # Create radar plots for each thread count
  for(thread_count in c(16, 32, 48)) {
    # Prepare data for radar plot
    plot_data <- agg_data_normalized %>%
      filter(threads == thread_count) %>%
      select(-threads) %>%
      rename(
        Time = time_norm,
        Memory = mem_norm,
        Throughput = throughput_norm
      )
    
    # Create radar plot
    p <- ggradar(
      plot_data,
      values.radar = c("0", "0.5", "1"),
      grid.min = 0,
      grid.mid = 0.5,
      grid.max = 1,
      plot.title = paste("Performance Comparison -", thread_count, "Threads"),
      legend.title = "Tool",
      legend.position = "bottom"
    ) +
      scale_color_manual(values = c("fastp" = "#E41a1c",
                                      "trimmomatic" = "#377EB8",
                                      "soapnuke" = "#4DAF4A")) +
      theme(legend.position = "bottom")
    
    print(p)
    # Save each plot to a file
    ggsave(paste0("fastqc", thread_count, "_radar_plot.pdf"), plot = p, 
           width = 12, height = 6, dpi = 300)
    
  }
 
  

  
  # ==== RANK COMPARISON ==== 
  
  
  #*********************************************
  #*
  #* Qualtiy Metrics (*0.4)
  # ===============================
  # Part 1:  Per base quality data (1,0,3)
  # ===============================  
  # ===============================
  # Part 2:  Per base content data (3,0,0)
  # ===============================
  # ===============================
  # Part 3:  Per sequence GC content data (0,3,1)
  # ===============================
  # ===============================
  # Part 4:  Duplication levels data (3,0,1)
  # ===============================
  
  #*********************************************
  #*
  #* Downstream impact (*0.4)
  # ===============================
  # Part 5:  Total sequences and Unmapped reads (0,1,3)
  # ===============================
  
  #*********************************************
  #*
  #* Performance (*0.2)
  # ===============================
  # Part 6:  Time, Speed and memory (1,0,3)
  # =============================== 
  
  
  
  
  
  fastp 2.8+0+0.2=3
  soapnuke 1.2+0.4+0=1.6
  trimmomatics 2+1.2+0.6=3.8
  
  
  
  
  
