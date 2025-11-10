
# Define measure

# Alignment-quality proxies 

# % Reads mapped to host, %uniquely mapped (e.g. MAPQ >/ 30)

# MAPQ distrubution; fraction secondary/ supplementary; soft-clip rates 



#*********************************************
#*
#* Downstream impact
# ===============================
# Part 1:  Cleaned reads
# ===============================

library(reshape2)
library(dplyr)
library(viridisLite)
library(pheatmap)  # Better heatmap package

# Step 1 make plot for illustration 
# Read your data
data <- read.csv("./hr_results/fastqc_alignedunmapped_read_counts.csv")

# Add sample type information
data$sample_type <- ifelse(grepl("^D", data$sample_id), "D-samples", "R-samples")

# Reshape data to wide format
wide_data <- dcast(data, sample_id + tool + sample_type ~ aligntool, value.var = "reads_count")

# Fixed combined heatmap function
create_combined_heatmap <- function(wide_data) {
  # Create annotation first before modifying the data
  annotation_info <- wide_data %>% 
    select(sample_id, tool, sample_type) %>%
    mutate(sample_tool = paste(sample_id, tool, sep = " | "))
  
  # Create a larger matrix with all tools
  combined_mat <- wide_data %>% 
    mutate(sample_tool = paste(sample_id, tool, sep = " | ")) %>%
    select(sample_tool, bbmap, bm2, bt2) %>%
    as.data.frame()
  
  rownames(combined_mat) <- combined_mat$sample_tool
  combined_mat <- as.matrix(combined_mat[, -1])  # Remove sample_tool column
  
  # Create annotation data frame
  annotation_row <- data.frame(
    Tool = annotation_info$tool,
    SampleType = annotation_info$sample_type,
    row.names = annotation_info$sample_tool
  )
  
  # Define colors for annotations
  ann_colors <- list(
    Tool = c("fastp" = "#1f77b4", "soapnuke" = "#2ca02c", "trimmomatic" = "#d62728"),
    SampleType = c("D-samples" = "#7f7f7f", "R-samples" = "#bcbd22")
  )
  
  # Create the heatmap
  pheatmap(combined_mat,
           main = "Combined Heatmap: All Tools\n(Row-scaled)",
           color = viridis(100),
           scale = "row",
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           annotation_row = annotation_row,
           annotation_colors = ann_colors,
           fontsize_row = 14,
           fontsize_col = 18,
           angle_col = 45,
           #border_color = 'gray50',
           border_color = NA,
           show_rownames = TRUE,
           treeheight_row = 50,
           treeheight_col = 30)
}

# Create combined heatmap
p <- create_combined_heatmap(wide_data)

ggsave(paste0("hr_qualitied_cleand_heatmap", "_plot.pdf"), plot = p, 
       width = 12, height = 16, dpi = 600, bg = "white")



# Step 2 Statistical analysis 

library(FSA)   

# 2.1 Load libraries
library(tidyverse)
library(ggpubr)   # For publication-ready plots
library(rstatix)  # For non-parametric tests
library(FSA)      # For Dunn's test
library(effsize)  # For Effect sizes 
# Read and prepare data
df <- read.csv("./hr_results/fastqc_alignedunmapped_read_counts.csv")
df <- df %>%
  mutate(sample_type = ifelse(grepl("^D", sample_id), "D", "R"),
         sample_type = as.factor(sample_type),
         tool = as.factor(tool),
         aligntool = as.factor(aligntool))

# View data structure
glimpse(df)

# 2.2 Descriptive Statistics (Non-parametric focused)
# Median and IQR (more appropriate for non-normal data)
desc_stats <- df %>%
  group_by(sample_type, tool, aligntool) %>%
  summarise(
    n = n(),
    median = median(reads_count),
    Q1 = quantile(reads_count, 0.25),
    Q3 = quantile(reads_count, 0.75),
    IQR = IQR(reads_count),
    .groups = 'drop'
  )

print(desc_stats)

# 2.3 Kruskal-Wallis Tests for Main Effects
cat("=== KRUSKAL-WALLIS TESTS FOR MAIN EFFECTS ===\n")

# Test for tool effect
kruskal_tool <- kruskal.test(reads_count ~ tool, data = df)
cat("Tool effect:\n")
print(kruskal_tool)

# Kruskal-Wallis rank sum test
# 
# data:  reads_count by tool
# Kruskal-Wallis chi-squared = 65.477, df = 2, p-value = 6.052e-15

# Test for aligntool effect  
kruskal_align <- kruskal.test(reads_count ~ aligntool, data = df)
cat("\nAligntool effect:\n")
print(kruskal_align)

# Kruskal-Wallis rank sum test
# 
# data:  reads_count by aligntool
# Kruskal-Wallis chi-squared = 1.4132, df = 2, p-value = 0.4933


# Test for sample_type effect
kruskal_type <- kruskal.test(reads_count ~ sample_type, data = df)
cat("\nSample type effect:\n")
print(kruskal_type)

# Kruskal-Wallis rank sum test
# 
# data:  reads_count by sample_type
# Kruskal-Wallis chi-squared = 32.2, df = 1, p-value = 1.391e-08

# 2.4 Post-hoc Dunn's Tests with Bonferroni Correction

cat("=== POST-HOC DUNN'S TESTS ===\n")

# Dunn's test for tool comparisons
if(kruskal_tool$p.value < 0.05) {
  cat("\nTool pairwise comparisons:\n")
  dunn_tool <- dunnTest(reads_count ~ tool, data = df, method = "bonferroni")
  print(dunn_tool)
}
# Tool pairwise comparisons:
#   Dunn (1964) Kruskal-Wallis multiple comparison
# p-values adjusted with the Bonferroni method.
# 
# Comparison          Z      P.unadj        P.adj
# 1       fastp - soapnuke -7.2049538 5.806352e-13 1.741906e-12
# 2    fastp - trimmomatic -6.7921535 1.104719e-11 3.314158e-11
# 3 soapnuke - trimmomatic  0.4128004 6.797529e-01 1.000000e+00


# Dunn's test for aligntool comparisons
if(kruskal_align$p.value < 0.05) {
  cat("\nAligntool pairwise comparisons:\n")
  dunn_align <- dunnTest(reads_count ~ aligntool, data = df, method = "bonferroni")
  print(dunn_align)
}



# Compare sample types
if(kruskal_type$p.value < 0.05) {
  cat("\nSample type comparison:\n")
  dunn_type <- dunnTest(reads_count ~ sample_type, data = df, method = "bonferroni")
  print(dunn_type)
}

# Sample type comparison:
#   Dunn (1964) Kruskal-Wallis multiple comparison
# p-values adjusted with the Bonferroni method.
# 
# Comparison         Z      P.unadj        P.adj
# 1      D - R -5.674541 1.390614e-08 1.390614e-08

# 2.5 Friedman Test for Repeated Measures (since same samples measured with different tools)

# Friedman test - accounts for the fact that same sample_id is measured with different tools
cat("=== FRIEDMAN TEST (REPEATED MEASURES) ===\n")

# Reshape data for Friedman test (wide format)
df_wide <- df %>%
  select(sample_id, tool, reads_count) %>%
  pivot_wider(names_from = tool, values_from = reads_count)

# Friedman test comparing tools across samples
friedman_result <- friedman.test(as.matrix(df_wide[, -1]))  # Exclude sample_id column
print(friedman_result)

# Friedman rank sum test
# 
# data:  as.matrix(df_wide[, -1])
# Friedman chi-squared = 119.79, df = 2, p-value < 2.2e-16


# Post-hoc Nemenyi test for Friedman
if(friedman_result$p.value < 0.05) {
  cat("\nPost-hoc Nemenyi test:\n")
  # Using PMCMRplus package for Nemenyi test
  if(!require(PMCMRplus)) {
    install.packages("PMCMRplus")
    library(PMCMRplus)
  }
  friedman_align_matrix <- as.matrix(df_wide[, -1])
  nemenyi_result <- frdAllPairsNemenyiTest(friedman_align_matrix)
  print(nemenyi_result)
}

# 2.6 Effect Size for Non-parametric Tests
cat("=== EFFECT SIZES ===\n")

# Epsilon-squared for Kruskal-Wallis (similar to R-squared)
epsilon_squared <- function(kruskal_result) {
  H <- kruskal_result$statistic
  n <- length(kruskal_result$data)
  epsilon_sq <- H / (n - 1)
  return(epsilon_sq)
}

cat("Tool effect size (epsilon-squared):", epsilon_squared(kruskal_tool), "\n")
cat("Aligntool effect size:", epsilon_squared(kruskal_align), "\n")
cat("Sample type effect size:", epsilon_squared(kruskal_type), "\n")

# Cliff's Delta for pairwise comparisons (more robust than Cohen's d for non-normal data)
# Example: Cliff's Delta for tool comparisons
cat("\nCliff's Delta for tool comparisons:\n")
tools <- unique(df$tool)
for(i in 1:(length(tools)-1)) {
  for(j in (i+1):length(tools)) {
    tool1_data <- df$reads_count[df$tool == tools[i]]
    tool2_data <- df$reads_count[df$tool == tools[j]]
    cliff_delta <- cliff.delta(tool1_data, tool2_data)
    cat(paste0(tools[i], " vs ", tools[j], ": delta = ", 
               round(cliff_delta$estimate, 3), 
               ", magnitude = ", cliff_delta$magnitude, "\n"))
  }
}







# 2.7. Visualization for Non-parametric Analysis
# Boxplots+vinlin

boxviolin_plot<- ggplot(df, aes(x = tool, y = reads_count, fill = sample_type)) +
  geom_violin(alpha = 0.7, position = position_dodge(0.8)) +
  geom_boxplot(width = 0.2, alpha = 0.8, position = position_dodge(0.8)) +
  scale_y_log10(
    breaks = c(1e5, 3e5, 1e6, 3e6, 1e7, 3e7),
    labels = c("100K", "300K", "1M", "3M", "10M", "30M")
  ) +
  facet_wrap(~ aligntool) +
  labs(y = "Read Count", x = "Tool") +
  theme_bw()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 0, hjust = 1),
    panel.grid.major = element_line(color = "grey85"),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )
ggsave(paste0("./hr_results/alignment_boxviolin", "_plot.pdf"), plot = boxviolin_plot,
       width = 12, height = 16, dpi = 600, bg = "white")





#*********************************************
#*
#* Downstream impact
# ===============================
# Part 2:  Align rate and MAPQ 30 
# ===============================

library(ggplot2)
library(dplyr)
library(tidyr)
library(viridis)  # For better color scales

# Step 1 plot it 
# Read the data
data <- read.csv("./hr_results/alignment_benchmark.csv")


#data_tt <- read.csv("./hr_results/fastqc_total_sequences.csv")


# Extract sample_id and tool from the sample column
data <- data %>%
  mutate(
    sample_id = sub("_.*", "", sample),  # Extract everything before the first underscore
    tool = sub(".*_", "", sample)         # Extract everything after the last underscore
  ) %>%
  mutate(
    tool = sub("\\.fq", "", tool)         # Remove the ".fq" extension from tool
  )


# Assume data is already subset & cleaned as before
# Reorder samples if they are D0, D1, D2... so days are in correct order
#data$sample_id <- factor(data$sample_id, levels = mixedsort(unique(data$sample_id)))

# dot_plot <- ggplot(data, aes(x = aligner, y = sample_id)) +
#   geom_point(aes(size = align_rate_percent, fill = mapq30_rate_percent),
#              shape = 21, color = "black", alpha = 0.8) +
#   facet_grid(. ~ tool) +
#   scale_fill_viridis_c(name = "MAPQ30 Rate (%)", option = "C") +
#   scale_size_continuous(name = "Alignment Rate (%)", range = c(3, 12)) +
#   labs(title = "Alignment performance across samples and aligners",
#        x = "Aligner", y = "Sample") +
#   theme_minimal(base_size = 14) +
#   theme(
#     legend.position = "right",
#     axis.text.x = element_text(angle = 30, hjust = 1),
#     panel.grid.major = element_line(color = "grey85"),
#     panel.grid.minor = element_blank(),
#     axis.text = element_text(size = 14, color = "black"),
#     axis.title = element_text(size = 16, face = "bold"),
#     plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
#     plot.subtitle = element_text(size = 14, hjust = 0.5)
#   ) +
#   coord_fixed(ratio = 0.5)   # keeps circles proportional
# ggsave(paste0("alignment_alignrate_mapq30_dot", "_plot.pdf"), plot = dot_plot, 
#        width = 12, height = 16, dpi = 600, bg = "white")

# Create alignment rate categories
dot_plot <- ggplot(data, aes(x = aligner, y = sample_id)) +
  geom_point(aes(shape = cut(align_rate_percent, breaks = c(0, 80, 90, 95, 98, 100)),
                 fill = mapq30_rate_percent, size = cut(align_rate_percent, breaks = c(0, 80, 90, 95, 98, 100))),
             color = "black", alpha = 0.8) +
  facet_grid(. ~ tool) +
  scale_fill_viridis_c(name = "MAPQ30 Rate (%)", option = "C") +
  scale_shape_manual(name = "Alignment Rate (%)",
                     values = c(21, 22, 23, 24, 25),  # Different shapes
                     labels = c("<80%", "80-90%", "90-95%", "95-98%", ">98%")) +
  scale_size_manual(name = "Alignment Rate (%)",
                    values = c(4, 5, 6, 7, 8),  # Slightly different sizes
                    labels = c("<80%", "80-90%", "90-95%", "95-98%", ">98%")) +
  labs(title = "Alignment performance across samples and aligners",
       x = "Aligner", y = "Sample") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 30, hjust = 1),
    panel.grid.major = element_line(color = "grey85"),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  coord_fixed(ratio = 0.5)

ggsave(paste0("alignment_alignrate_mapq30_dot", "_plot.pdf"), plot = dot_plot,
       width = 12, height = 16, dpi = 600, bg = "white")

# Step 2  non-parametric approach using Kruskal-Wallis test and Dunn's post-hoc test for alingers 

# Load required libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(FSA)  # For Dunn's test
library(ggpubr) # For adding p-values to plots

# Read the data
data <- read.csv("./hr_results/alignment_benchmark.csv")

# Check the structure of the data
head(data)
summary(data)

# Non-parametric statistical tests

# 1. Kruskal-Wallis test for alignment rate
kruskal_align <- kruskal.test(align_rate_percent ~ aligner, data = data)
print("Kruskal-Wallis test for alignment rate:")
print(kruskal_align)
# 
# Kruskal-Wallis rank sum test
# 
# data:  align_rate_percent by aligner
# Kruskal-Wallis chi-squared = 4.3344, df = 2, p-value = 0.1145




# 2. Kruskal-Wallis test for MAPQ30 rate
kruskal_mapq30 <- kruskal.test(mapq30_rate_percent ~ aligner, data = data)
print("Kruskal-Wallis test for MAPQ30 rate:")
print(kruskal_mapq30)

# 3. Post-hoc Dunn's test if Kruskal-Wallis is significant
if (kruskal_align$p.value < 0.05) {
  dunn_align <- dunnTest(align_rate_percent ~ aligner, data = data, method = "bonferroni")
  print("Dunn's post-hoc test for alignment rate:")
  print(dunn_align)
}
# Non data 

if (kruskal_mapq30$p.value < 0.05) {
  dunn_mapq30 <- dunnTest(mapq30_rate_percent ~ aligner, data = data, method = "bonferroni")
  print("Dunn's post-hoc test for MAPQ30 rate:")
  print(dunn_mapq30)
}
# 1] "Dunn's post-hoc test for MAPQ30 rate:"
# Dunn (1964) Kruskal-Wallis multiple comparison
# p-values adjusted with the Bonferroni method.
# 
# Comparison         Z      P.unadj        P.adj
# 1    bbmap - bowtie2 -3.498928 4.671333e-04 1.401400e-03
# 2   bbmap - bwa-mem2  4.016607 5.904196e-05 1.771259e-04
# 3 bowtie2 - bwa-mem2  7.515535 5.667865e-14 1.700359e-13

# Create visualizations

tool_colors <- c("bowtie2" = "#FF3EBD", "bwa-mem2" = "#B6FFC1", "bbmap" = "#00F5F0")

# Violin plots to show distribution density
p1 <- ggplot(data, aes(x = aligner, y = align_rate_percent, fill = aligner)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.1, alpha = 0.8) +
  scale_fill_manual(values = tool_colors) +
  stat_summary(fun = median, geom = "point", shape = 18, size = 3, color = "red") +
  labs(title = "Alignment Rate Distribution by Aligner",
       x = "Aligner",
       y = "Alignment Rate (%)") +
  theme_minimal() +
  theme(
  legend.position = "none",
  axis.text.x = element_text(angle = 0, hjust = 1),
  panel.grid.major = element_line(color = "grey85"),
  panel.grid.minor = element_blank(),
  axis.text = element_text(size = 14, color = "black"),
  axis.title = element_text(size = 16, face = "bold"),
  plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
   )

ggsave("./hr_results/alignment_rateviolin_plot.pdf", plot = p1, 
       width = 8, height = 12, dpi = 600, bg = "white")

p2 <- ggplot(data, aes(x = aligner, y = mapq30_rate_percent, fill = aligner)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.1, alpha = 0.8) +
  scale_fill_manual(values = tool_colors) +
  stat_summary(fun = median, geom = "point", shape = 18, size = 3, color = "red") +
  labs(title = "MAPQ30 Rate Distribution by Aligner",
       x = "Aligner",
       y = "MAPQ30 Rate (%)") +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 0, hjust = 1),
    panel.grid.major = element_line(color = "grey85"),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

ggsave("./hr_results/alignment_mapq30violin_plot.pdf", plot = p2, 
       width = 8, height = 12, dpi = 600, bg = "white")


# 4. Wilcoxon rank-sum tests (Mann-Whitney U tests) for pairwise comparisons
# Create all pairwise combinations
aligners <- unique(data$aligner)
pairs <- combn(aligners, 2, simplify = FALSE)

# Alignment rate pairwise comparisons
align_pairwise_results <- data.frame()
for (pair in pairs) {
  group1 <- data %>% filter(aligner == pair[1]) %>% pull(align_rate_percent)
  group2 <- data %>% filter(aligner == pair[2]) %>% pull(align_rate_percent)
  
  test_result <- wilcox.test(group1, group2, exact = FALSE)
  
  align_pairwise_results <- rbind(align_pairwise_results, 
                                  data.frame(comparison = paste(pair[1], "vs", pair[2]),
                                             p.value = test_result$p.value))
}

# Adjust p-values for multiple comparisons
align_pairwise_results$p.adj <- p.adjust(align_pairwise_results$p.value, method = "bonferroni")

print("Pairwise Wilcoxon tests for alignment rate:")
print(align_pairwise_results)

# 
# comparison    p.value     p.adj
# 1 bowtie2 vs bwa-mem2 0.04393682 0.1318104
# 2    bowtie2 vs bbmap 0.15718646 0.4715594
# 3   bwa-mem2 vs bbmap 0.50902955 1.0000000

# MAPQ30 rate pairwise comparisons
mapq30_pairwise_results <- data.frame()
for (pair in pairs) {
  group1 <- data %>% filter(aligner == pair[1]) %>% pull(mapq30_rate_percent)
  group2 <- data %>% filter(aligner == pair[2]) %>% pull(mapq30_rate_percent)
  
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
# comparison      p.value        p.adj
# 1 bowtie2 vs bwa-mem2 2.436168e-10 7.308503e-10
# 2    bowtie2 vs bbmap 2.878047e-06 8.634141e-06
# 3   bwa-mem2 vs bbmap 2.026939e-07 6.080816e-07

#*********************************************
#*
#* Compute efficiency (*0.2)
# ===============================
# Part 3:  Time, Speed,memory and index size (1,0,3)
# ===============================


library(ggplot2)
library(dplyr)
library(tidyr)
library(ggradar)

# Read the alignment benchmark data
data <- read.csv("./hr_results/alignment_benchmark.csv")

# Convert memory from MB to GB and create tool column
data <- data %>%
  mutate(
    mem_gb = max_mem_mb / 1024,
    tool = aligner,
    throughput_reads_per_sec = throughput_reads_per_sec,
    time_sec = elapsed_sec
  )

# Tradeoff Scatter Plot
tool_colors <- c("bowtie2" = "#FF3EBD", "bwa-mem2" = "#B6FFC1", "bbmap" = "#00F5F0")

p <- ggplot(data, aes(x = time_sec, y = throughput_reads_per_sec,
                      color = tool, size = mem_gb, shape = factor(threads))) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = tool_colors) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "Runtime vs Throughput (Memory = bubble size, Shape = threads)",
       x = "Time (sec, log scale)",
       y = "Throughput (reads/sec, log scale)",
       size = "Memory (GB)",
       shape = "Threads") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11, color = "black")
  )

ggsave("./hr_results/alignment_time_memory_speed_plot.png", plot = p, 
       width = 12, height = 6, dpi = 600, bg = "white")

# Radar Plots
agg_data <- data %>%
  group_by(tool, threads) %>%
  summarise(
    time_sec = mean(time_sec),
    mem_gb = mean(mem_gb),
    throughput = mean(throughput_reads_per_sec),
    .groups = 'drop'
  )

agg_data_normalized <- agg_data %>%
  mutate(
    time_norm = 1 - ((time_sec - min(time_sec)) / (max(time_sec) - min(time_sec))),
    mem_norm = 1 - ((mem_gb - min(mem_gb)) / (max(mem_gb) - min(mem_gb))),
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
  
  p_radar <- ggradar(
    plot_data,
    values.radar = c("0", "0.5", "1"),
    grid.min = 0,
    grid.mid = 0.5,
    grid.max = 1,
    plot.title = paste("Alignment Performance Comparison -", thread_count, "Threads"),
    legend.title = "Aligner",
    legend.position = "bottom"
  ) +
    scale_color_manual(values = tool_colors)
  
  ggsave(paste0("./hr_results/alignment_radar_", thread_count, "_threads.pdf"), 
         plot = p_radar, width = 8, height = 8, dpi = 300)
}
