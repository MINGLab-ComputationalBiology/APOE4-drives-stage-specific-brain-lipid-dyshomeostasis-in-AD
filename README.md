# APOE4-drives-stage-specific-brain-lipid-dyshomeostasis-in-AD
This is the gibhub page showing scripts we used in the "APOE4 drives stage-specific brain lipid dyshomeostasis in Alzheimer’s disease" manuscript.
BioRxiv : https://www.biorxiv.org/content/10.64898/2026.12.01.770658v1
        
        

Repository structure
Lipidomics-code: Data processing, differential lipid analysis, MEGENA network analysis, module association analysis, pathway enrichment analysis, multi-omics integration, and mediation analysis.
Proteomics-code: Proteomics data analysis and lipidomics-proteomics integration.
Lipid disc scRNA-seq: Data preprocessing, quality control, normalization, integration, clustering, cell-type annotation, differential gene expression, and pathway enrichment analysis.

## System requirements

All analyses were performed using R.

The main R packages include:

Lipidomics: sva, limma, MEGENA, WGCNA, igraph, emmeans, clusterProfiler, nebula, and mediation.
Proteomics: lme4, limma, MEGENA, KDA, WGCNA, and Hmisc.
scRNA-seq: Seurat, SeuratWrappers, celda, DoubletFinder, glmGamPoi, harmony, MAST, and clusterProfiler.
Additional R package dependencies are specified in the individual scripts. No non-standard hardware is required.

## Installation guide

Download or clone this repository and install the required R packages from CRAN, Bioconductor, or their respective GitHub repositories.

## Data availability and reproducibility

Details of the datasets, computational workflows, and analytical methods are provided in the associated manuscript. The scripts in this repository are provided to facilitate reproducibility of the reported computational analyses.

## License

This repository is distributed under the MIT License.

## Contact

For questions regarding the code, please contact the corresponding authors of the manuscript.
