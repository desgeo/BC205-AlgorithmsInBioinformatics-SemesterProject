library(ggplot2)
library(ggpubr)
library(dplyr)

# Load final dataset
df <- read.table("../data/final_annotated_dataset.tsv", header = TRUE, stringsAsFactors = FALSE)

# Convert categories and conditions to factors
df$List_Category <- as.factor(df$List_Category)
df$Experiment_Condition <- as.factor(df$Experiment_Condition)

# Define the 5 features of interest
features <- c("Transcript.count", "gc_content_gene", "EXS_events", "INTR_events", "gc_content_intron")
feature_labels <- c("Transcript Counts", "Gene GC Content", "Exon Events", "Intron Events", "Intron GC Content")


# ==============================================================================
# FIGURE 1: Faceted Boxplots per Condition
# ==============================================================================
create_split_plot <- function(data, feature_col, feature_name) {
  if (!feature_col %in% colnames(data)) {
    warning(paste("Column", feature_col, "was not found in the dataset."))
    return(NULL)
  }
  
  # Create Boxplot 
  p <- ggboxplot(data, x = "List_Category", y = feature_col,
                 fill = "List_Category", palette = "npg",
                 outlier.shape = 16, outlier.size = 0.5, 
                 ylab = feature_name, xlab = "",
                 facet.by = "Experiment_Condition") + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          legend.position = "none") +
    stat_compare_means(method = "kruskal.test", label.y.npc = "top", size = 3)
  
  return(p)
}


# ==============================================================================
# FIGURE 2: Grouped Boxplots for Common Genes
# ==============================================================================
create_common_genes_plot <- function(data, feature_col, feature_name) {
  if (!feature_col %in% colnames(data)) return(NULL)
  
  # Map categories on the X-axis and compare the 2 conditions using different fill colors
  p <- ggboxplot(data, x = "List_Category", y = feature_col,
                 fill = "Experiment_Condition", palette = "jco",
                 outlier.shape = 16, outlier.size = 0.5,
                 ylab = feature_name, xlab = "",
                 legend = "right", legend.title = "Condition") + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))
  
  return(p)
}


# ==============================================================================
# EXECUTE FIGURE 1: 5 Plots for All Genes
# ==============================================================================
print("Creating Figure 1 (all genes per condition)...")
plot_list_fig1 <- list()

for (i in seq_along(features)) {
  plot_list_fig1[[i]] <- create_split_plot(df, features[i], feature_labels[i])
}
plot_list_fig1 <- Filter(Negate(is.null), plot_list_fig1) # Remove missing features

if (length(plot_list_fig1) > 0) {
  # Combine the 5 plots (3 rows, 2 columns)
  figure1 <- ggarrange(plotlist = plot_list_fig1, ncol = 2, nrow = 3, labels = "AUTO")
figure1_annotated <- annotate_figure(figure1,
				                                            top = text_grob("Figure 1: Genomic Features Distribution Across Categories", color = "black", face = "bold", size = 16),
									                                           bottom = text_grob("Boxplots representing the distribution of five genomic features for all genes.\nGlobal Kruskal-Wallis p-values are displayed at the top of each panel to indicate overall statistical significance.", color = "black", hjust = 0.5, size = 11))
  ggsave("../results_annotation//Figure_1_All_Genes_Panel.png", plot = figure1_annotated, width = 14, height = 16, bg = "white")
  print("Figure 1 successfully saved as: 'Figure_1_All_Genes_Panel.png'")
}


# ==============================================================================
# EXECUTE FIGURE 2: 5 Plots for Common Genes Only
# ==============================================================================
print("Creating Figure 2 (common genes only)...")

# Identify genes in each condition
genes_chx <- df$Gene.name[df$Experiment_Condition == "CHX"]
genes_sonkd <- df$Gene.name[df$Experiment_Condition == "sonkd"]

# Find common genes across conditions
common_genes <- intersect(genes_chx, genes_sonkd)
print(paste(length(common_genes), "common genes found between the 2 conditions."))

# Filter the dataset to retain only common genes
df_common <- df %>% filter(Gene.name %in% common_genes)

plot_list_fig2 <- list()

for (i in seq_along(features)) {
  plot_list_fig2[[i]] <- create_common_genes_plot(df_common, features[i], feature_labels[i])
}
plot_list_fig2 <- Filter(Negate(is.null), plot_list_fig2)

if (length(plot_list_fig2) > 0) {
  # Combine the 5 plots
  figure2 <- ggarrange(plotlist = plot_list_fig2, ncol = 2, nrow = 3, labels = "AUTO", common.legend = TRUE)
figure2_annotated <- annotate_figure(figure2,
				                                            top = text_grob("Figure 2: Feature Comparisons for Common Genes (CHX vs sonkd)", color = "black", face = "bold", size = 16),
									                                           bottom = text_grob("Direct comparison of genomic features between CHX and sonkd conditions.\nOnly genes common to both datasets (N = 8,803) are included in this analysis.", color = "black", hjust = 0.5, size = 11))
  ggsave("../results/Figure_2_Common_Genes_Panel.png", plot = figure2_annotated, width = 14, height = 16, bg = "white")
  print("Figure 2 successfully saved as: 'Figure_2_Common_Genes_Panel.png'")
}


# ==============================================================================
# STATISTICAL ANALYSIS
# ==============================================================================
print("Running statistical analysis and saving to 'statistical_results.txt'...")

sink("../results/statistical_results.txt")

cat("================================================================\n")
cat("DETAILED RESULTS OF STATISTICAL TESTS\n")
cat("================================================================\n\n")

# 1. Statistics for all genes (per condition: CHX & sonkd)
for (cond in c("CHX", "sonkd")) {
  cat("################################################################\n")
  cat("CONDITION:", cond, "\n")
  cat("################################################################\n\n")
  
  df_cond <- df %>% filter(Experiment_Condition == cond)
  
  for (i in seq_along(features)) {
    feat <- features[i]
    if (feat %in% colnames(df_cond)) {
      cat("--- Feature:", feature_labels[i], "(", feat, ") ---\n")
      
      # LEVEL 1: Global Test (Kruskal-Wallis)
      cat("\n[LEVEL 1] Global Test (Kruskal-Wallis Test)\n")
      form <- as.formula(paste(feat, "~ List_Category"))
      kw <- kruskal.test(form, data = df_cond)
      print(kw)
      
      # LEVEL 2: Pairwise Comparisons (Post-hoc Mann-Whitney U tests)
      # Executed only if there is a statistically significant global difference
      if (kw$p.value < 0.05) {
        cat("--> Kruskal-Wallis is significant (p < 0.05). Executing Pairwise Wilcoxon (with Benjamini-Hochberg FDR)...\n")
        pw <- pairwise.wilcox.test(df_cond[[feat]], df_cond$List_Category, p.adjust.method = "BH", exact = FALSE)
        print(pw)
      } else {
        cat("--> No statistically significant difference was found globally (p >= 0.05).\n")
      }
      
      # LEVEL 3: One-vs-Rest (Mann-Whitney U with FDR correction)
      cat("\n[LEVEL 3] One-vs-Rest Comparisons (Mann-Whitney U with FDR correction)\n")
      
      ovr_pvals <- c()
      cat_names <- unique(df_cond$List_Category)
      
      for (cat_target in cat_names) {
        # Create a temporary column defining 'Target' vs 'Rest'
        df_cond$OvR_Group <- ifelse(df_cond$List_Category == cat_target, as.character(cat_target), "Rest")
        
        # Check if both groups exist to perform the comparison
        if (length(unique(df_cond$OvR_Group)) == 2) {
          form_ovr <- as.formula(paste(feat, "~ OvR_Group"))
          wt_ovr <- wilcox.test(form_ovr, data = df_cond, exact = FALSE)
          ovr_pvals <- c(ovr_pvals, wt_ovr$p.value)
        } else {
          ovr_pvals <- c(ovr_pvals, NA)
        }
      }
      
      # Correct p-values for multiple comparisons
      ovr_padj <- p.adjust(ovr_pvals, method = "BH")
      
      # Print One-vs-Rest results
      for (j in seq_along(cat_names)) {
        if (!is.na(ovr_pvals[j])) {
          cat("  * ", as.character(cat_names[j]), " vs Rest | p-value = ", format.pval(ovr_pvals[j]), 
              " | FDR padj = ", format.pval(ovr_padj[j]), "\n", sep="")
        }
      }
      cat("\n----------------------------------------------------------------\n\n")
    }
  }
}

# 2. Statistics for common genes (CHX vs sonkd per category)
cat("################################################################\n")
cat("COMMON GENES: CHX vs sonkd PER CATEGORY\n")
cat("################################################################\n\n")

for (i in seq_along(features)) {
  feat <- features[i]
  if (feat %in% colnames(df_common)) {
    cat("--- Feature:", feature_labels[i], "(", feat, ") ---\n")
    
    # Compare CHX vs sonkd for each category separately
    for (cat_name in unique(df_common$List_Category)) {
      df_sub <- df_common %>% filter(List_Category == cat_name)
      
      # Verify data exists in both conditions before testing
      conditions_present <- unique(df_sub$Experiment_Condition)
      if (length(conditions_present) == 2 && nrow(df_sub) > 2) {
        form_wt <- as.formula(paste(feat, "~ Experiment_Condition"))
        wt <- wilcox.test(form_wt, data = df_sub, exact = FALSE)
        cat("Category:", as.character(cat_name), "| Wilcoxon p-value (CHX vs sonkd):", format.pval(wt$p.value), "\n")
      } else {
        cat("Category:", as.character(cat_name), "| Insufficient data for comparison.\n")
      }
    }
    cat("\n")
  }
}

sink() # Close the output file
print("Statistical analysis completed. Check file: 'statistical_results.txt'.")
print("---------------------------------------------------")
