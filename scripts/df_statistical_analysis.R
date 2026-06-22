


# Function to read the .txt files and add the labels
read_and_label <- function(file_path, category, condition) {
  genes <- readLines(file_path)
  
  if(length(genes)==0) return(NULL)
  
  data.frame(
    Gene.name = genes,
    List_Category = category,
    Experiment_Condition = condition,
    stringsAsFactors = FALSE
  )
}


# Read CHX files
chx_mean_down <- read_and_label("../data/gene_lists/final_mean_down_genes_CHX.txt", "mean_down", "CHX")
chx_mean_up <- read_and_label("../data/gene_lists/final_mean_up_genes_CHX.txt", "mean_up", "CHX")
chx_mean_un <- read_and_label("../data/gene_lists/final_mean_unregulated_genes_CHX.txt", "mean_down", "CHX")
chx_ne   <- read_and_label("../data/gene_lists/final_noise_enhanced_genes_CHX.txt", "noise_enhanced", "CHX")
chx_nr   <- read_and_label("../data/gene_lists/final_noise_repressed_genes_CHX.txt", "noise_repressed", "CHX")


# Read SonKD files
sonkd_mean_down <- read_and_label("../data/gene_lists/final_mean_down_genes_sonkd.txt", "mean_down", "sonkd")
sonkd_mean_up   <- read_and_label("../data/gene_lists/final_mean_up_genes_sonkd.txt", "mean_up", "sonkd")
sonkd_mean_un   <- read_and_label("../data/gene_lists/final_mean_unregulated_genes_sonkd.txt", "mean_unregulated", "sonkd")
sonkd_ne   <- read_and_label("../data/gene_lists/final_noise_enhanced_genes_sonkd.txt", "noise_enhanced", "sonkd")
sonkd_nr   <- read_and_label("../data/gene_lists/final_noise_repressed_genes_sonkd.txt", "noise_repressed", "sonkd")


# Combine all the lists vertically in a dataframe
all_genes <- rbind(
  chx_mean_down, chx_mean_up, chx_mean_un, chx_ne, chx_nr,
  sonkd_mean_down, sonkd_mean_up, sonkd_mean_un, sonkd_ne, sonkd_nr
)

# Gene.name column --> capital letters to match annotation file
all_genes$Gene.name <- toupper(all_genes$Gene.name)


# Read annotation file .tsv
features <- read.delim("../data/SupplementaryFile2_Gene_features_Complete_Table_hg38_240725.tsv", 
                       stringsAsFactors = FALSE)

# Make sure Gene.names are all Capital in annotation file too
features$Gene.name <- toupper(features$Gene.name)


# Combine all_genes with features in a single DataFrame
final_dataset <- merge(all_genes, features, by = "Gene.name")


# Check results
print("Dimensions of final DataFrame:")
print(dim(final_dataset))


print("Gene distribution per category and per condition:")
print(table(final_dataset$List_Category, final_dataset$Experiment_Condition))


# Save final dataframe to a .tsv file
write.table(final_dataset, file = "../data/final_annotated_dataset.tsv")
print("Final dataset successfully saved in file 'final_annotated_dataset.tsv'.")



