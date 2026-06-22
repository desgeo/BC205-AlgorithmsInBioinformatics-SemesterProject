library(dplyr)
library(ggplot2)
library(data.table)

# Read gene annotation file
gene_info <- fread("../data/SupplementaryFile2_Gene_features_Complete_Table_hg38_240725.tsv", data.table = FALSE)


# Load noise regulated genes data

# CHX
enhanced_genes_chx <- fread("../data/gene_lists/final_noise_enhanced_genes_CHX.txt", data.table = FALSE)
repressed_genes_chx <- fread("../data/gene_lists/final_noise_repressed_genes_CHX.txt", data.table = FALSE)
# Add GeneID column
colnames(enhanced_genes_chx)[1]  <- "Gene_Name"
colnames(repressed_genes_chx)[1] <- "Gene_Name"
# Convert to capital letters so that files match
enhanced_genes_chx$Gene_Name   <- toupper(enhanced_genes_chx$Gene_Name)
repressed_genes_chx$Gene_Name  <- toupper(repressed_genes_chx$Gene_Name)

# SonKD
enhanced_genes_sonkd <- fread("../data/gene_lists/final_noise_enhanced_genes_sonkd.txt", data.table = FALSE)
repressed_genes_sonkd <- fread("../data/gene_lists/final_noise_repressed_genes_sonkd.txt", data.table = FALSE)
# Add GeneID column
colnames(enhanced_genes_sonkd)[1]  <- "Gene_Name"
colnames(repressed_genes_sonkd)[1] <- "Gene_Name"
# Convert to capital letters so that files match
enhanced_genes_sonkd$Gene_Name <- toupper(enhanced_genes_sonkd$Gene_Name)
repressed_genes_sonkd$Gene_Name<- toupper(repressed_genes_sonkd$Gene_Name)


# Add a column named "Status" to separate after binding

# CHX
enhanced_genes_chx$Status <- "Noise Enhanced"
repressed_genes_chx$Status <- "Noise Repressed"

# SonKD
enhanced_genes_sonkd$Status <- "Noise Enhanced"
repressed_genes_sonkd$Status <- "Noise Repressed"


# Bind lists in one table

# CHX
all_results_chx <- rbind(
  enhanced_genes_chx %>% select(Gene_Name, Status),
  repressed_genes_chx %>% select(Gene_Name, Status)
)

# SonKD
all_results_sonkd <- rbind(
  enhanced_genes_sonkd %>% select(Gene_Name, Status),
  repressed_genes_sonkd %>% select(Gene_Name, Status)
)


# Merge with gene features

# CHX 
annotated_data_chx <- inner_join(all_results_chx, gene_info, by = c("Gene_Name" = "Gene.name"))

# SonKD
annotated_data_sonkd <- inner_join(all_results_sonkd, gene_info, by = c("Gene_Name" = "Gene.name"))


# Add "Experiment" column
annotated_data_chx$Experiment <- "CHX"
annotated_data_sonkd$Experiment <- "SonKD"


# Combine all data 
combined_data <- rbind(annotated_data_chx, annotated_data_sonkd)



# Comparison by experiment (separately)


# Output directory
output_dir <- "../results_annotation"

# Gene length
plot_length <- ggplot(combined_data, aes(x=Status, y=log10(Gene_length), fill=Status)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
  facet_wrap(~Experiment) +
  theme_minimal() +
  scale_fill_brewer(palette = "Set2") + 
  labs(title = "Gene Length Distribution",
       x = "Noise Status",
       y = "Log10 Gene Length (bp)")

ggsave(filename = file.path(output_dir, "../results_annotation/plot_gene_length_distribution.png"), 
       plot = plot_length, width = 8, height = 6, dpi = 300)


# Transcript number
plot_transcripts <- ggplot(combined_data, aes(x = Status, y = Transcript.count, fill = Status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  coord_cartesian(ylim = c(0, 30)) +
  facet_wrap(~Experiment) +
  theme_minimal() +
  scale_fill_brewer(palette = "Pastel1") +
  labs(title = "Number of transcripts per category", 
       x = "Noise Ststus", 
       y = "Transcript Count")

ggsave(filename = file.path(output_dir, "../results_annotation/plot_transcript_count.png"), 
       plot = plot_transcripts, width = 8, height = 6, dpi = 300)


# Chromosome distribution
main_chromosomes <- c(paste0("chr", 1:22), "chrX", "chrY")
filtered_chrom_data <- combined_data %>% 
  filter(Chromosome.scaffold.name %in% main_chromosomes)

plot_chromosomes <- ggplot(filtered_chrom_data, aes(x = Chromosome.scaffold.name, fill = Status)) +
  geom_bar(position = "dodge") +
  facet_wrap(~Experiment, ncol = 1) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Number of regulated genes per chromosome", 
       x = "Chromosome", 
       y = "Number of genes")

ggsave(filename = file.path(output_dir, "../results_annotation/plot_chromosome_distribution.png"), 
       plot = plot_chromosomes, width = 10, height = 7, dpi = 300)




# Separate genes per category (enhanced vs repressed)

# Get GeneIDs for each category
enhanced_chx   <- annotated_data_chx$Gene_Name[annotated_data_chx$Status == "Noise Enhanced"]
enhanced_sonkd <- annotated_data_sonkd$Gene_Name[annotated_data_sonkd$Status == "Noise Enhanced"]

repressed_chx   <- annotated_data_chx$Gene_Name[annotated_data_chx$Status == "Noise Repressed"]
repressed_sonkd <- annotated_data_sonkd$Gene_Name[annotated_data_sonkd$Status == "Noise Repressed"]


# Find common genes for both experiment in each category
common_enhanced  <- intersect(enhanced_chx, enhanced_sonkd)
common_repressed <- intersect(repressed_chx, repressed_sonkd)


# Get gene info for these genes
common_enhanced_features  <- gene_info %>% filter(Gene.name %in% common_enhanced)
common_repressed_features <- gene_info %>% filter(Gene.name %in% common_repressed)


# Save results
fwrite(common_enhanced_features, file = file.path(output_dir, "../results_annotation/common_noise_enhanced_genes.tsv"), sep = "\t")
fwrite(common_repressed_features, file = file.path(output_dir, "../results_annotation/common_noise_repressed_genes.tsv"), sep = "\t")

