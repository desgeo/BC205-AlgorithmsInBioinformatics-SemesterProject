library(data.table)
library(BASiCS)
library(dplyr)

# Function to read quickly and convert to count matrix
load_and_format <- function(file_path) {
  # Load the data
  df <- fread(file_path, data.table = FALSE)
  rownames(df) <- df[,1]
  counts <- as.matrix(df[,-1])
  
  # Calculate total counts per cell
  total_counts <- colSums(counts)
  
  # Calculate mitochondrial percentage per cell
  mito_genes <- grep("^mt-", rownames(counts), value = TRUE)
  if(length(mito_genes) > 0) {
    mito_counts <- colSums(counts[mito_genes, , drop=FALSE])
    pct_mito <- (mito_counts / total_counts) * 100
  } else {
    pct_mito <- rep(0, ncol(counts))
  }
  
  # QC filter: apply paper's filtering, 
  # total RNA count > 4000 and mitochondrial genes <5%
  keep_cells <- (total_counts > 4000) & (pct_mito < 5)
  counts_filtered <- counts[, keep_cells, drop=FALSE]
  
  # Keep only genes that have at least one count in at least three cells 
  counts_filtered <- counts_filtered[rowSums(counts_filtered > 0) >= 3, ]
  
  return(counts_filtered)
}


# Data loading

# 1st experiment (full path to server location)
counts_cnt <- load_and_format("../data/raw_counts/cnt_raw_counts.csv.gz")
counts_chx3h <- load_and_format("../data/raw_counts/chx_3h_raw_counts.csv.gz")
counts_chx6h <- load_and_format("../data/raw_counts/chx_6h_raw_counts.csv.gz")

# Find common genes in all 3 files to be comparable
common_genes_chx <- intersect(rownames(counts_cnt),
                              intersect(rownames(counts_chx3h), rownames(counts_chx6h)))

counts_cnt <- counts_cnt[common_genes_chx,]
counts_chx3h <- counts_chx3h[common_genes_chx,]
counts_chx6h <- counts_chx6h[common_genes_chx,]


# Create BASiCS items (Tech = FALSE -> regression mode)
Data_cnt <- newBASiCS_Data(Counts = counts_cnt, Tech = FALSE)
Data_chx3h <- newBASiCS_Data(Counts = counts_chx3h, Tech = FALSE)
Data_chx6h <- newBASiCS_Data(Counts = counts_chx6h, Tech = FALSE)


# Execute MCMC (Markov Chain Monte Carlo)
N_iter <- 3000 # number of total iterations
Burn_in <- 750 # throw first random steps until convergence to real distribution
Thinning <- 10 # because 2 consecutive steps look alike, keep 1 out of 10 samples


print("Running MCMC for Control...")
MCMC_cnt <- BASiCS_MCMC(Data_cnt, N = N_iter, Burn = Burn_in, Thin = Thinning, Regression = TRUE, WithSpikes = FALSE)

saveRDS(MCMC_cnt, "../data/MCMC_objects/MCMC_cnt.rds")

print("Running MCMC for CHX 3h...")
MCMC_chx3h <- BASiCS_MCMC(Data_chx3h, N = N_iter, Burn = Burn_in, Thin = Thinning, Regression = TRUE, WithSpikes = FALSE)

saveRDS(MCMC_chx3h, "../data/MCMC_objects/MCMC_chx3.rds")

print("Running MCMC for CHX 6h...")
MCMC_chx6h <- BASiCS_MCMC(Data_chx6h, N = N_iter, Burn = Burn_in, Thin = Thinning, Regression = TRUE, WithSpikes = FALSE)

saveRDS(MCMC_chx6h, "../data/MCMC_objects/MCMC_chx6.rds")
