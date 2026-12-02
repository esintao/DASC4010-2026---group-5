library(curatedMetagenomicData)
library(SummarizedExperiment)

options(timeout = max(1200, getOption("timeout")))

# --- 1. Download YachidaS_2019 pathway_abundance ---
pw_list <- curatedMetagenomicData(
  "YachidaS_2019.pathway_abundance",
  dryrun = FALSE
)
pw_tse <- pw_list[[1]]
pw_mat <- as.matrix(assay(pw_tse))

# --- 2. Optional: remove HUMAnN special summary rows (e.g., UNMAPPED / UNINTEGRATED) ---
drop_special <- rownames(pw_mat) %in% c("UNMAPPED", "UNINTEGRATED")
pw_mat <- pw_mat[!drop_special, , drop = FALSE]

# --- 3. Filter pathways by prevalence across samples ---
# Keep pathways present (> 0) in at least 10% of samples (adjust min_prevalence as needed)
min_prevalence <- 0.10
n_samples <- ncol(pw_mat)
prevalence <- rowSums(pw_mat > 0, na.rm = TRUE) / n_samples

pw_filt <- pw_mat[prevalence >= min_prevalence, , drop = FALSE]

cat("Original pathways:", nrow(pw_mat), "\n")
cat("Filtered pathways (>0 in >=", min_prevalence * 100, "% samples):", nrow(pw_filt), "\n")

# --- 4. Export as CSV (rows = pathway_id, columns = samples) ---
pw_df <- cbind(
  data.frame(pathway_id = rownames(pw_filt), stringsAsFactors = FALSE),
  as.data.frame(pw_filt, check.names = FALSE)
)

write.csv(pw_df, file = "pathway_abundance_filtered.csv", row.names = FALSE)
cat("Saved pathway_abundance_filtered.csv to:", getwd(), "\n")