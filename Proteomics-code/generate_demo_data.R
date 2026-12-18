# Run from the Proteomics-code directory: Rscript generate_demo_data.R
# Completely synthetic data; no real donor information is used.
set.seed(422)
dir.create("demo_data", showWarnings = FALSE)
groups <- expand.grid(Diagnosis = c("AD", "Normal"),
                      Group = c("E2", "E3", "E4"),
                      replicate = seq_len(20),
                      stringsAsFactors = FALSE)
n <- nrow(groups)
ids <- sprintf("SIM_%03d", seq_len(n))
MEG.meta <- data.frame(
  Mayo.ID = ids,
  Diagnosis = groups$Diagnosis,
  Group = groups$Group,
  Sex = rep(c("F", "M"), each = 6, length.out = n),
  Age = runif(n, 60, 95),
  new.PMI = runif(n, 2, 24),
  Final_Braak = ifelse(groups$replicate %% 2 == 0, 2L, 5L),
  row.names = ids,
  stringsAsFactors = FALSE
)

# Four correlated blocks of proteins; independent noise within each block.
# This is a demonstration of the normalized input stage, not TMT simulation.
latent <- matrix(rnorm(n * 4), nrow = n, ncol = 4)
latent[, 1] <- latent[, 1] + 0.7 * (MEG.meta$Diagnosis == "AD")
latent[, 2] <- latent[, 2] + 0.5 * (MEG.meta$Group == "E4")
protein_block <- rep(seq_len(4), each = 30)
p <- length(protein_block)
MEG.data <- 10 + latent[, protein_block, drop = FALSE] +
  matrix(rnorm(n * p, sd = 0.30), nrow = n, ncol = p) +
  outer((MEG.meta$Age - 75) / 10, runif(p, -0.2, 0.2)) +
  outer((MEG.meta$new.PMI - 12) / 10, runif(p, -0.2, 0.2)) +
  outer(as.numeric(MEG.meta$Sex == "M"), runif(p, -0.2, 0.2))
dimnames(MEG.data) <- list(ids, sprintf("PROT_%03d", seq_len(p)))

# Three synthetic lipid blocks driven by shared latent factors.
lipid_block <- rep(seq_len(3), each = 20)
lipid.data <- 8 + latent[, lipid_block, drop = FALSE] +
  matrix(rnorm(n * length(lipid_block), sd = 0.40), nrow = n)
dimnames(lipid.data) <- list(ids, sprintf("LIPID_%03d", seq_len(ncol(lipid.data))))

# Mock upstream lipid module eigengenes, calculated from the simulated lipids.
lipid.ME <- vapply(seq_len(3), function(k) {
  prcomp(lipid.data[, lipid_block == k, drop = FALSE],
         center = TRUE, scale. = TRUE)$x[, 1]
}, numeric(n))
dimnames(lipid.ME) <- list(ids, paste0("LME_", 1:3))

stopifnot(identical(rownames(MEG.data), rownames(MEG.meta)),
          identical(rownames(MEG.data), rownames(lipid.data)),
          identical(rownames(MEG.data), rownames(lipid.ME)),
          all(table(MEG.meta$Diagnosis, MEG.meta$Group) == 20))
save(MEG.data, MEG.meta, file = "demo_data/Norm.data.meta.Rdata")
write.csv(lipid.data, "demo_data/lipidData.csv")
write.csv(lipid.ME, "demo_data/lipidME.csv")
message("Created synthetic inputs: 120 samples, 120 proteins, 60 lipids, 3 lipid MEs.")
