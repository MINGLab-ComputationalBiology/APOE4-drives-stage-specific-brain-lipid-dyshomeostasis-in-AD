# ==============================================================================
# Human Brain Proteomics-Lipidomics Integration Pipeline
# ==============================================================================
set.seed(0422)
demo_mode <- identical(Sys.getenv("PROTEOMICS_DEMO", "0"), "1")
ncores <- if (demo_mode) 1L else 20L
use_parallel <- !demo_mode
# Covariate adjustment
load('Norm.data.meta.Rdata')###include MEG.data(normalized data after batch removal and TMT correction) MEG.meta(meta information)
library(lme4)
MEG.meta <- MEG.meta[!is.na(MEG.meta$new.PMI), ]
MEG.meta <- MEG.meta[MEG.meta$Group %in% c('E2', 'E3', 'E4'), ]
MEG.meta$Sex <- factor(MEG.meta$Sex)
MEG.meta$AOD <- MEG.meta$Age
MEG.meta$PMI <- MEG.meta$new.PMI
rownames(MEG.meta) <- MEG.meta$Mayo.ID
MEG.data <- MEG.data[MEG.meta$Mayo.ID, ]

MEG.data.t <- t(MEG.data)
expr<- apply(MEG.data.t,1,function(x, AOD,PMI,Sex)
  {resid(lmer(x ~ AOD+PMI+(1|Sex),REML=F,control = lme4::lmerControl(calc.derivs = FALSE,check.conv.singular = .makeCC(action = "ignore",tol = 1e-400),
                                                      check.rankX = "stop.deficient")))+ mean(x)}
             , AOD=MEG.meta$AOD,Sex=MEG.meta$Sex,PMI=MEG.meta$PMI)# prevents over-correcting proteins with minimal sex effects

table(rownames(expr) == rownames(MEG.meta))

# Sensitivity check: compare LMMvs. OLS linear model 
expr_lm <- apply(MEG.data.t, 1, function(x, AOD, PMI, Sex) resid(lm(x ~ AOD + PMI + Sex)) + mean(x),
                 AOD = MEG.meta$AOD, Sex = MEG.meta$Sex, PMI = MEG.meta$PMI)
global_cor <- stats::cor(as.vector(expr), as.vector(expr_lm))
prot_cors  <- sapply(seq_len(ncol(expr)), function(i) stats::cor(expr[, i], expr_lm[, i]))
cat(round(global_cor, 6))#0.9999233 
cat(round(min(prot_cors), 6), "/", round(median(prot_cors), 6))
# 0.9912857/0.9984073
rm(expr_lm) # remove temporary comparison matrix and proceed with selected LMM matrix

#Check residual covariate associations after LMM adjustment
p_values_aod <- c()
p_values_pmi <- c()
p_values_sex <- c()

expr_d <- as.data.frame(expr)
protein_names <- colnames(expr_d)

for (protein in protein_names) {
  protein_expression <- expr_d[, protein]
  cor_test_aod <- cor.test(protein_expression, MEG.meta$AOD, 
                           method = "pearson", use = "pairwise.complete.obs")
  p_values_aod <- c(p_values_aod, cor_test_aod$p.value)
  cor_test_pmi <- cor.test(protein_expression, MEG.meta$PMI, 
                           method = "pearson", use = "pairwise.complete.obs")
  p_values_pmi <- c(p_values_pmi, cor_test_pmi$p.value)
  valid_samples_sex <- !is.na(MEG.meta$Sex)
  if (length(unique(MEG.meta$Sex[valid_samples_sex])) > 1 &&
      sum(MEG.meta$Sex[valid_samples_sex] == "F") >= 2 &&
      sum(MEG.meta$Sex[valid_samples_sex] == "M") >= 2) {
    t_test_sex <- t.test(protein_expression[valid_samples_sex] ~ MEG.meta$Sex[valid_samples_sex])
    p_values_sex <- c(p_values_sex, t_test_sex$p.value)
  } else {
    p_values_sex <- c(p_values_sex, NA)
  }
}

results_df <- data.frame(
  Protein = protein_names,
  P_Value_AOD = p_values_aod,
  P_Value_PMI = p_values_pmi,
  P_Value_Sex = p_values_sex,
  stringsAsFactors = FALSE
)
results_df$Adjusted_P_Value_AOD <- p.adjust(results_df$P_Value_AOD, method = "fdr")
results_df$Adjusted_P_Value_PMI <- p.adjust(results_df$P_Value_PMI, method = "fdr")
results_df$Adjusted_P_Value_Sex <- p.adjust(results_df$P_Value_Sex, method = "fdr")
#save 
MEGENA.adj <- as.data.frame(expr)
save(MEGENA.adj, MEG.meta,file = 'MEG.adj.meta.Rdata')

#limma
library(limma)
load('MEG.adj.meta.Rdata')
all_de_protein_results_list <- list()
###compare Diagnosis-APOE
MEG.meta$condition=paste0(MEG.meta$Diagnosis,'.',MEG.meta$Group)
common_samples <- intersect(rownames(MEGENA.adj), rownames(MEG.meta))
MEGENA.adj_aligned <- MEGENA.adj[common_samples, ]
metadata_aligned <- MEG.meta[common_samples, ]
metadata_aligned$condition <- factor(metadata_aligned$condition)
design <- model.matrix(~0 + condition, data = metadata_aligned)
colnames(design) <- gsub("condition", "", colnames(design)) 
mat <- t(as.matrix(MEGENA.adj_aligned))
fit <- lmFit(mat, design)
contrast.matrix <- makeContrasts(
  AD.E4_vs_E2 = AD.E4 - AD.E2,
  AD.E2_vs_E3 = AD.E2 - AD.E3,
  AD.E4_vs_E3 = AD.E4 - AD.E3,
  Normal.E4_vs_E2 = Normal.E4 - Normal.E2,
  Normal.E2_vs_E3 = Normal.E2 - Normal.E3,
  Normal.E4_vs_E3 = Normal.E4 - Normal.E3,
  AD_vs_Normal.E4 = AD.E4 - Normal.E4,
  AD_vs_Normal.E3 = AD.E3 - Normal.E3,
  AD_vs_Normal.E2 = AD.E2 - Normal.E2,
  levels = design 
)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
for (contrast_name in colnames(contrast.matrix)) {
  de_results <- topTable(fit2, coef = contrast_name, number = Inf, adjust.method = "fdr")
  de_results$compare=contrast_name
  all_de_protein_results_list[[contrast_name]] <- de_results
}
###compare Diagnosis
MEG.meta$condition=paste0(MEG.meta$Diagnosis)
common_samples <- intersect(rownames(MEGENA.adj), rownames(MEG.meta))
MEGENA.adj_aligned <- MEGENA.adj[common_samples, ]
metadata_aligned <- MEG.meta[common_samples, ]
metadata_aligned$condition <- factor(metadata_aligned$condition)
design <- model.matrix(~0 + condition, data = metadata_aligned)
design
colnames(design) <- gsub("condition", "", colnames(design)) 
mat <- t(as.matrix(MEGENA.adj_aligned))
fit <- lmFit(mat, design)
contrast.matrix <- makeContrasts(
  AD_vs_Normal= AD - Normal,
  levels = design 
)
contrast.matrix
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
for (contrast_name in colnames(contrast.matrix)) {
  de_results <- topTable(fit2, coef = contrast_name, number = Inf, adjust.method = "fdr")
  de_results$compare=contrast_name
  all_de_protein_results_list[[contrast_name]] <- de_results}

###compare APOE group
MEG.meta$condition=paste0(MEG.meta$Group)
common_samples <- intersect(rownames(MEGENA.adj), rownames(MEG.meta))
MEGENA.adj_aligned <- MEGENA.adj[common_samples, ]
metadata_aligned <- MEG.meta[common_samples, ]
metadata_aligned$condition <- factor(metadata_aligned$condition)
design <- model.matrix(~0 + condition, data = metadata_aligned)
design
colnames(design) <- gsub("condition", "", colnames(design)) 
mat <- t(as.matrix(MEGENA.adj_aligned))
fit <- lmFit(mat, design)
contrast.matrix <- makeContrasts(
  E4_vs_E2 = E4 - E2,
  E2_vs_E3 = E2 - E3,
  E4_vs_E3 = E4 - E3,
  levels = design 
)
contrast.matrix
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
for (contrast_name in colnames(contrast.matrix)) {
  de_results <- topTable(fit2, coef = contrast_name, number = Inf, adjust.method = "fdr")
  de_results$compare=contrast_name
  all_de_protein_results_list[[contrast_name]] <- de_results
}
saveRDS(all_de_protein_results_list,'DEP.limma.rds')

###MEGENA for Proteomics
library(MEGENA)
library(KDA)
load('MEG.adj.meta.Rdata')#include MEGENA.adj(adjusted data) MEG.meta(meta information)
ijw <- calculate.rho.signed(datExpr = as.matrix(t(MEGENA.adj)), n.perm = 10, estimator = "pearson", FDR.cutoff = 0.05)$signif.ijw
el <- calculate.PFN(ijw[,1:3],doPar = use_parallel,num.cores = ncores)
g <- graph.data.frame(el,directed = F)
MEGENA.output <- do.MEGENA(g,mod.pval = 0.05,hub.pval = 0.05,remove.unsig = TRUE,
                           min.size = 10,max.size = vcount(g)/2,
                           doPar = use_parallel, num.cores = ncores, n.perm = 100,
                           save.output = TRUE)
summary.output <- MEGENA.ModuleSummary(MEGENA.output, mod.pvalue = 0.05, hub.pvalue = 0.05,
                                       min.size = 10,max.size = vcount(g)/2,output.sig = TRUE)
module.table <- summary.output$module.table
colnames(module.table)[1] <- "id"
save(ijw,el,g,MEGENA.output,module.table,summary.output, file ='MEGENA_output.RData')
#Key driver
run_kda <- function(target_modules, el, MEGENA.output, g, output_dir = NULL, save_snp = FALSE) {
  node.module <- module_convert_to_table(MEGENA.output, max.size = vcount(g)/2)
  cnet <- as.matrix(el[, 1:2])
  list_df <- data.frame(id = as.character(node.module[[1]]), module = as.character(node.module$module))
  list_df <- list_df[list_df$module %in% target_modules, ]
  if (!is.null(output_dir) && !dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  res_list <- list()
  for (em in unique(list_df$module)) {
    genes <- unique(na.omit(list_df$id[list_df$module == em]))
    genes <- genes[genes != ""]
    expandNet <- getSubnetworkLinkPairs(linkpairs = cnet, subnetNodes = genes)
    if (is.null(expandNet) || nrow(expandNet) == 0) next
    ret <- keydriverInSubnetwork(linkpairs = expandNet, signature = genes, directed = FALSE, nlayers = 1,
                                 enrichedNodes_percent_cut = -1, FET_pvalue_cut = 0.05, boost_hubs = TRUE,
                                 dynamic_search = TRUE, bonferroni_correction = TRUE, expanded_network_as_signature = FALSE)
    if (is.null(ret[[1]]) || nrow(ret[[1]]) == 0) next
    fkd <- cbind(module = em, as.data.frame(ret[[1]]))
    res_list[[em]] <- fkd
    if (!is.null(output_dir)) {
      prefix <- file.path(output_dir, paste0("Protein_L0_KD_", gsub("[: ]", "-", em)))
      write.table(fkd, paste0(prefix, "_keydriver.xls"), sep = "\t", quote = FALSE, row.names = FALSE)
      if (save_snp) {
        allnodes <- union(expandNet[, 1], expandNet[, 2])
        write.table(expandNet, paste0(prefix, ".pair"), sep = "\t", quote = FALSE, row.names = FALSE)
        nodeprop <- configureNodeVisualization(allnodes = allnodes, signature = genes, kdaMatrix = ret[[1]])
        makeSNP(netpairsWtype = expandNet, edgecolorlevels = "grey", highlightNodes = nodeprop[[1]],
                kdaMatrix = ret[[3]], normColor = "grey", highColor = nodeprop[[2]][, 1],
                normShape = "circle", highShape = nodeprop[[2]][, 2], normNodeSize = "40",
                highNodeSize = nodeprop[[2]][, 3], normFontSize = "12", highFontSize = nodeprop[[2]][, 4],
                legendtable = nodeprop[[3]], snafile = paste0(prefix, ".snp"))
      }
    }
  }
  if (length(res_list) == 0) return(NULL)
  res_df <- do.call(rbind, res_list)
  rownames(res_df) <- NULL
  if (!is.null(output_dir)) write.table(res_df, file.path(output_dir, "Protein_L0_KDx_combined.xls"), sep = "\t", quote = FALSE, row.names = FALSE)
  res_df
}
target_module <- "c1_400"
if (demo_mode) {
  available_modules <- summary.output$modules
  if (length(available_modules) == 0) {stop("No significant modules detected.")}
  target_module <- names(available_modules)[which.max(lengths(available_modules))]}
kda_PM400 <- run_kda(target_modules = target_module,el = el,MEGENA.output = MEGENA.output,g = g)
saveRDS(kda_PM400,if (demo_mode) "kda_demo.rds" else "kda_PM400.rds")
           
##MEs
library(WGCNA)
module_convert_to_wgcn <- function(MEGENA.output,mod.pval,hub.pval,min.size,max.size)
{     
  summary.output <- MEGENA.ModuleSummary(MEGENA.output,mod.pvalue = mod.pval,hub.pvalue = hub.pval,
                                         min.size = min.size,max.size = max.size,annot.table = NULL,symbol.col = NULL,id.col = NULL,
                                         output.sig = TRUE)
  
  modules <- summary.output$modules
  #####
  is.annted <- any(sapply(modules,function(x) length(grep("\\|",x)) > 0))
  df <- mapply(FUN = function(x,y) data.frame(id = x,module = rep(y,length(x))),x = modules,y = as.list(names(modules)),SIMPLIFY = FALSE)
  df <- do.call('rbind.data.frame',df)
  if (is.annted)
  {
    df <- data.frame(id = df[[1]],gene.symbol = gsub("\\|(.*)","",as.character(df[[1]])),gene.symbol2 = gsub("^(.*)\\|","",as.character(df[[1]])),
                     module = df[[2]])
  }
  if (!is.null(summary.output$module.table))
  {
    modtbl <- summary.output$module.table
    df <- cbind.data.frame(df[,-ncol(df)],module.parent = modtbl$module.parent[match(df$module,modtbl$module.id)],module = df[[ncol(df)]])
    rm(modtbl)
    colnames(df)[1] <- "id"
  }
  if (!is.null(MEGENA.output$node.summary))
  {
    colnames(df)[1] <- "id"
    hubs <- lapply(MEGENA.output$hub.output$module.degreeStat,function(x,hp) as.character(x[[1]])[which(x$pvalue < hp)],hp = hub.pval)
    hvec <- rep(NA,nrow(df))
    for (j in 1:length(hubs)) hvec[which(df[[1]] %in% hubs[[j]] & df$module == names(hubs)[j])] <- "hub"
    df <- cbind.data.frame(df[,-ncol(df)],node.degree = MEGENA.output$node.summary$node.degree[match(df$id,MEGENA.output$node.summary$id)],
                           node.strength = MEGENA.output$node.summary$node.strength[match(df$id,MEGENA.output$node.summary$id)],is.hub = hvec,
                           module = df[[ncol(df)]]);
    rm(MEGENA.output,summary.output)
  }
  rownames(df) <- NULL
  return(df)
}
wgcna <- module_convert_to_wgcn(MEGENA.output=MEGENA.output,mod.pval=0.05, hub.pval=0.05, min.size = 10, max.size = vcount(g)/2)
wgca <- split(wgcna, wgcna$module)
all_modules_MEs <- data.frame(row.names = rownames(MEGENA.adj))
for (module_name in names(wgca)) {
  current_module_genes <- wgca[[module_name]]
  temp_module_colors <- rep("grey", ncol(MEGENA.adj))
  names(temp_module_colors) <- colnames(MEGENA.adj)
  temp_module_colors[current_module_genes$id] <- module_name 
  current_MEs <- moduleEigengenes(MEGENA.adj, colors = temp_module_colors, verbose = 0, excludeGrey = TRUE)$eigengenes

  if (paste0("ME", module_name) %in% colnames(current_MEs)) {
    all_modules_MEs[[paste0("ME_", module_name)]] <- current_MEs[[paste0("ME", module_name)]]
  } else {
    warning(paste("ME for", module_name, "was not calculated as expected. Filling with NA."))
    all_modules_MEs[[paste0("ME_", module_name)]] <- NA
  }
}
saveRDS(all_modules_MEs,'all_modules_MEs.rds')


###Proteomics-Lipidomics analysis
library(Hmisc)
load('MEG.adj.meta.Rdata')#include MEGENA.adj(adjusted data) MEG.meta(meta information)
Protein.ME=readRDS('all_modules_MEs.rds')#Protein-Module MEs
lipid.data=read.csv("lipidData.csv",row.names = 1)
lipid.ME=read.csv("lipidME.csv",row.names = 1)

common_samples <- rownames(lipid.data)
MEG.meta <- MEG.meta[match(common_samples, MEG.meta$Mayo.ID), ]
lipid.ME <- lipid.ME[common_samples, , drop = FALSE]
Protein.ME <- Protein.ME[common_samples, , drop = FALSE]
Protein.data <- MEGENA.adj[common_samples, , drop = FALSE]

MEG.meta$apoe.diag=paste0(MEG.meta$Diagnosis,'.',MEG.meta$Group)
MEG.meta$BRAAK=ifelse(MEG.meta$Final_Braak<=3,0,1)

calc_cor_generic <- function(x, y, x_col_name, y_col_name, group_var, group_level) {
  if (nrow(x) < 5) return(NULL) 
  res <- rcorr(as.matrix(x), as.matrix(y), type = "spearman")
  r_mat <- res$r[colnames(x), colnames(y), drop = FALSE]
  p_mat <- res$P[colnames(x), colnames(y), drop = FALSE]
  df <- data.frame(
    VarX = rep(rownames(r_mat), ncol(r_mat)),
    VarY = rep(colnames(r_mat), each = nrow(r_mat)),
    r = as.vector(r_mat),
    p = as.vector(p_mat),
    stringsAsFactors = FALSE
  )
  colnames(df)[1] <- x_col_name
  colnames(df)[2] <- y_col_name
  df <- df[!is.na(df$r), ]
  if (nrow(df) == 0) return(NULL)
  df$adj_p <- p.adjust(df$p, method = "BH")
  df$Grouping_Var <- group_var
  df$Group_Level <- group_level
  return(df)
}

run_comparison_pipeline <- function(x, y, x_col_name, y_col_name, meta, group_vars) {
  sub_list <- list()
  sub_list[["Overall_All"]] <- calc_cor_generic(x, y, x_col_name, y_col_name, "Overall", "All")
  for (gv in group_vars) {
    levels <- na.omit(unique(meta[[gv]]))
    for (lvl in levels) {
      idx <- which(meta[[gv]] == lvl)
      name <- paste(gv, lvl, sep = "_")
      sub_list[[name]] <- calc_cor_generic(
        x = x[idx, , drop = FALSE], 
        y = y[idx, , drop = FALSE], 
        x_col_name = x_col_name, 
        y_col_name = y_col_name, 
        group_var = gv, 
        group_level = as.character(lvl)
      )
    }
  }
  sub_list <- sub_list[!sapply(sub_list, is.null)]
  return(sub_list)
}
group_variables <- c("Diagnosis", "BRAAK", "Group", "apoe.diag")

final_results_list <- list(
  lipidME_ProteinME = run_comparison_pipeline(
    x = lipid.ME, y = Protein.ME, 
    x_col_name = "LipidModule", y_col_name = "ProteinModule", 
    meta = MEG.meta, group_vars = group_variables
  ),
  lipidME_ProteinData = run_comparison_pipeline(
    x = lipid.ME, y = Protein.data, 
    x_col_name = "LipidModule", y_col_name = "Protein", 
    meta = MEG.meta, group_vars = group_variables
  ),
  ProteinME_LipidData = run_comparison_pipeline(
    x = lipid.data, y = Protein.ME, 
    x_col_name = "Lipid", y_col_name = "ProteinModule", 
    meta = MEG.meta, group_vars = group_variables
  ),
  LipidData_ProteinData = run_comparison_pipeline(
    x = lipid.data, y = Protein.data, 
    x_col_name = "Lipid", y_col_name = "Protein", 
    meta = MEG.meta, group_vars = group_variables
  )
)

saveRDS(final_results_list, file = 'cor_analysis_results.rds')




