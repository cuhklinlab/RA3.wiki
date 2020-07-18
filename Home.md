# RA3 on Single Cell Chromatin Accessibility Sequencing (scCAS) data guided by reference data


## What is RA3?

RA3 is a R/Bioconductor package for the integrative analysis of scCAS data, which could be used to extract effective latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference. The name RA3 refers to reference-guided analysis of scCAS data. 

RA3 characterizes the high-dimensional sparse scCAS data as three components, including shared biological variation in single-cell and reference data, unique biological variation in single cells that separates distinct or rare cell types from the other cells, and other variations such as technical variation. It could use reference built from bulk ATAC-seq data, bulk DNase-seq data, an accessibility annotation tool (Chen et al., 2019[1]), aggregated scATAC-seq data, etc. 

## Installation
Install the released version of RA3 package using devtools from Github:
```r
install.packages("devtools")
devtools::install_github("cuhklinlab/RA3")
```

Package Seurat is needed for current version of RA3. Install Seurat using the following chunk, or check [here](https://satijalab.org/seurat/install.html).
```r
# Enter commands in R (or R studio, if installed)
install.packages('Seurat')
```

### Troubleshooting dependencies
At this point, there might be some missing dependencies from CRAN or Bioconductor. 

To install missing dependencies from Bioconductor, use the following chunk:
```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c('chromVAR', 'motifmatchr', 'SummarizedExperiment', 'BSgenome.Hsapiens.UCSC.hg19', 'slingshot', 'JASPAR2016')) 
```

It will take a few minutes to install the RA3 package, mainly for preparing the embedded demo-data. 
## Running RA3

In this vignette, we will show two example using RA3 for integrative analysis. Running RA3 uses main function `runRA3`.

First, load package RA3:

```r
library(RA3)
```

We would use main function `runRA3()` to estimate a RA3 model, the input data consists of two parts: **sc_data** referring to scCAS data and **ref_data** as reference data.


## A. RA3 on scCAS data guided by aggregating single-cell data

In this example, we show a case using an established pseudo-bulk reference data for RA3, by averaging single cells of the same ground-truth biological cell type. 

### Input data

Here we load the already established pseudo-bulk reference data *forebrain_bulk_mat* as reference data for RA3, and *forebrain_sc_mat* as scCAS count matrix. To investigate the influence of incomplete reference data, we left out MG and OC cells in constructing the pseudo-bulk reference data. 

```r
sc_data <- forebrain_sc_mat
ref_data <- forebrain_bulk_mat
cell_label <- forebrain_label_mat
```
### Build and interpret model

We use `runRA3()` to establish the model with input data: *forebrain_sc_mat*, *forebrain_bulk_mat* and default parameters: K2 = 5, K3 = 5. This chunk will take around 60 seconds on a standard MacBook Pro computer (8 GB RAM, 4 cores@2.4 GHz).

```r
set.seed(2020)
result <- runRA3(sc_data, ref_data)
```

runRA3 returns a list with estimated parameters and latent variables contained in RA3 model:

* **H**: the extracted latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference.

* **Other Parameters**: **W**, **Beta**, **Gamma**, **A**, **sigma_s** are estimated essential parameters in RA3 model, **lgp** refers to the largest log posterior value when EM algorithm converges.

### Visualization

#### Visualization of latent features obtained by PCA and bulk projection approach

First we normalize data with TF-IDF by the data-preprocess function `Dataprep` of RA3:

```r
data_nml <- Dataprep(sc_data, ref_data)
sc_data_nml <- data_nml$sc_data
ref_data_nml <- data_nml$ref_data
```

We use PCA to obtain the latent features on the normalized single-cell data, the t-SNE visualization is displayed by following:

```r
library(ggplot2)
theme_set(theme_gray() +
              theme(
                axis.line = element_line(size=0.5),
                panel.background = element_rect(fill=NA,size=rel(20)),
                panel.grid.minor = element_line(colour = NA),
                axis.text = element_text(size=16),
                axis.title = element_text(size=18)
              )
  )

pca_tsne <- RA3_pcatsne(sc_data_nml, rand_seed=2020)

ggplot(pca_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "pca tsne")
```
![Visualization of PCA](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_pca.png)

Then we score each cell by the identified PCs of variation in pseudo-bulk ATAC-seq samples, and deploy t-SNE directly onto the obtained scores. As expected, the bulk projection approach cannot distinguish MG and OC cells. 

```r
bulk_tsne <- RA3_RefProj(ref_data_nml,sc_data_nml)

ggplot(bulk_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title="bulk projection tsne")
```
![Visualization of Bulk Projection](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_bulk.png)

#### Visualization of RA3

Finally, we present the t-SNE visualization of latent features extracted by RA3, guided by the aggregating single cell data. RA3 successfully detected the directions that lead to good separation of MG and OC cells, and RA3 led to improved separation of all the cell types.


```r
set.seed(2020)
H2_tsne <- Rtsne::Rtsne(t(result$H))$Y
H2_tsne <- as.data.frame(H2_tsne)
colnames(H2_tsne) <- c('tsne1', 'tsne2')
ggplot(H2_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "RA3 tsne")
```
![Visualization of RA3](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_RA3.png)

RA3 introduces a spike-and-slab setting which detects directions that lead to good separation of the cells but not the direction with large variation considering the technical variation is strong. An intuitive understanding is that the direction which separates a small number of cells from the rest more likely captures biological variation, given that the rare cell types in single-cell data are likely missing in bulk data.

## B. RA3 on scCAS data guided by abundant bulk data

In this example we want to show RA3 could take advantages of abundant bulk data. Here we use scCAS count matrix *donorBM0828_sc_mat* and reference data  *donorBM0828_bulk_mat* included by package RA3. The scCAS data are collected human hematopoietic cells with donor code “BM0828” from the Bone marrow dataset presented in Buenrostro et al., 2018[2], and bulk data refers to the bulk hematopoietic ATAC-seq samples including all relevant cell lines.

### Input data

The input data should be **count matrix**. Load data:

```r
sc_data <- donorBM0828_sc_mat
ref_data <- donorBM0828_bulk_mat
cell_label <- donorBM0828_label_mat
```

### Build and interpret model

We use `runRA3()` to establish the model with input data: forebrain_sc_mat, forebrain_bulk_mat and default parameters: K2 = 5, K3 = 5. This chunk will take around 270 seconds on a standard MacBook Pro computer (8 GB RAM, 4 cores@2.4 GHz).

```r
set.seed(2020)
result <- runRA3(sc_data, ref_data)
```

runRA3 returns a list with estimated parameters and latent variables contained in RA3 model:

* **H**: the extracted latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference.

* **Other Parameters**: **W**, **Beta**, **Gamma**, **A**, **sigma_s** are estimated essential parameters in RA3 model, **lgp** refers to the largest log posterior value when EM algorithm converges.

### Visualization

**Note: To fully run this tutorial, some packages are suggested to be installed using following chunk:**
```r
install.packages(c("vegan", "hash", "RColorBrewer","gplots"))
```

#### Visualization of latent features obtained by PCA and bulk projection approach

First we normalize data with TF-IDF by the data-preprocess function `Dataprep` of RA3:

```r
data_nml <- Dataprep(sc_data, ref_data)
sc_data_nml <- data_nml$sc_data
ref_data_nml <- data_nml$ref_data
```

To illustrate RA3's effectiveness, we first use PCA to obtain the latent features on the normalized single-cell data, which shows unsatisfactory performance that only slightly separates cells of CLP and MEP from the other cells.

This step is to set the color palette for the visualization plots. Here we use the colors specified in the original study of human hematopoietic cells. One may choose to use default palettes for other datasets.

```r
library(ggplot2)

# Set color palette same as the original study of human hematopoietic cells
cellTypeAll_U <- c('CLP','CMP','GMP','HSC','LMPP','MEP','MPP')
legend_cellType_color_rgb <- c("#98D9E9", "#FFC179", "#FFA300", "#00441B", "#00AF99", "#F6313E", "#46A040")
color_map <- hash::hash(cellTypeAll_U, legend_cellType_color_rgb)
cells_colors_rgb <- hash::values(color_map, keys=cell_label )

# Set color palette, using default palettes like 'Dark2' from RColorBrewer. 
# cellTypeAll_U <- c('CLP','CMP','GMP','HSC','LMPP','MEP','MPP')
# legend_cellType_color_rgb <- RColorBrewer::brewer.pal(length(unique(cell_label)), name="Dark2")
# color_map <- hash::hash(cellTypeAll_U, legend_cellType_color_rgb)
# cells_colors_rgb <- hash::values(color_map, keys=cell_label)
    
# Configuration for the plot
theme_set(theme_gray() +
            theme(
              axis.line = element_line(size=0.5),
              panel.background = element_rect(fill=NA,size=rel(20)),
              panel.grid.minor = element_line(colour = NA),
              axis.text = element_text(size=16),
              axis.title = element_text(size=18)
            )
)
```

Deploy PCA on the normalized single-cell data:

```r
pca_tsne <- RA3_pcatsne(sc_data_nml, rand_seed=2020)

ggplot(pca_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "pca tsne") + scale_color_manual(values = legend_cellType_color_rgb)
```
![Visualization of PCA](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_pca.png)

#### Visualization of RA3

We use a t-SNE for visualization of the RA3-obtained latent features ![equation](https://latex.codecogs.com/svg.latex?H).

```r
set.seed(2020)
H_tsne <- Rtsne::Rtsne(t(result$H))$Y
H_tsne <- as.data.frame(H_tsne)
colnames(H_tsne) <- c('tsne1', 'tsne2')
ggplot(H_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "RA3 tsne") + scale_color_manual(values = legend_cellType_color_rgb)
```
![Visualization of RA3](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_RA3.png)

### Cell clustering

Cell clustering could be deployed on the low dimensional representation output by RA3. Function `RA3_clustering` uses package Seurat's louvain clustering method.

```r
Seurat_louvain <- RA3_clustering(result$H, length(unique(cell_label)))
```
### Downstream analysis

Other than data visualization and cell clustering, the output of RA3 can also be implemented in downstream analyses including trajectory inference and motif enrichment analysis. 

#### Trajectory inference

We implemented Slingshot[3] for the trajectory inference. The inputs for Slingshot include the low-dimensional representation provided by RA3 and the cluster labels obtained from RA3 +  Louvain clustering, and the output for Slingshot are the smooth curves representing the estimated cell lineages. 

To do trajectory inference, one can simpily use function `RA3_TrajInf`. For documentation of this function, try `? RA3_TrajInf`. 

```r
trajinf <- RA3_TrajInf(result$H, Seurat_louvain, rand_seed = 2020)
```

Based on the estimated curve, one can visualize the estimated cell lineages using following chunk.

```r
# Plot cell lineage
slingshot::plot(trajinf$tsne,pch=20,col=cells_colors_rgb ,xlab="tsne1",ylab="tsne2")
slingshot::lines(trajinf$sds.new, lwd = 3)
par(xpd=TRUE)
legend( "bottomleft",legend=cellTypeAll_U , pch=20,
       col=legend_cellType_color_rgb, box.lty=0)
```
![Visualization of RA3](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/traj.png)

#### Motif enrichment analysis

For the motif enrichment analysis, we first obtained the cluster labels by RA3 + Louvain clustering, and then identified the cluster-specific peaks by the hypothesis testing procedure in scABC[4]. We selected the top 1000 peaks with the smallest p-values for each cluster, and then applied chromVAR[5] to infer the enriched transcription factor (TF) binding motifs within these peaks. Visualization of the top 50 most variable TF binding motifs is shown.

To do motif analysis, use function `RA3_motif`. This function needs peak information for scCAS data. We have *donorBM0828_peak_vec* in RA3 package as a demo, which contains peak information for scATAC-seq data donorBM0828.

```r
peaks <- donorBM0828_peak_vec
louvain <- as.numeric(Seurat_louvain) 

result_motif <- RA3_motif(peaks, cell_label, louvain, sc_data, cluster_peak_num=1000, motif_num=50)
```

Based on the chromVAR deviations, one can make the heatmap using following chunks.

```r
# Set color for the heatmap
suppressPackageStartupMessages({
  library(gplots) 
  library(RColorBrewer)
  library(vegan)
})
scalebluered <- colorRampPalette(c("blue", "white", "red"), space = "rgb")(256)
cols = brewer.pal(7, "Dark2")[1:7]
rowcols_louvain = cols[as.numeric(Seurat_louvain) ]  
rowcols_louvain = rowcols_louvain[result_motif$metaDataInd]

cellTypeAll_U <- c('CLP','CMP','GMP','HSC','LMPP','MEP','MPP')
legend_cellType_color_rgb <- c("#98D9E9", "#FFC179", "#FFA300", "#00441B", "#00AF99", "#F6313E", "#46A040")
color_map <- hash::hash(cellTypeAll_U, legend_cellType_color_rgb)
cells_colors_rgb <- hash::values(color_map, keys=cell_label)
cells_colors_rgb = cells_colors_rgb[result_motif$metaDataInd]
label = cellTypeAll_U

d = vegdist(result_motif$top_devs, method = "euclidean", na.rm = TRUE)
col.clus = hclust(d, "centroid")
```

Plot the heatmap using true labels.

```r
heatmap.2(t(result_motif$top_devs), dendrogram='column', Rowv=FALSE, Colv=as.dendrogram(col.clus), trace='none', col = scalebluered, density.info = "none", RowSideColors = cells_colors_rgb, margin = c(10, 1))
legend("bottomleft", legend = label, 
       col = legend_cellType_color_rgb, border=FALSE, bty="n", y.intersp = 0.7, cex=0.7, pch = 15)
```
![Visualization of motif analysis using true labels](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/heat_1.png)

Plot the heatmap using estimated labels.

```r
heatmap.2(t(result_motif$top_devs), dendrogram='column', Rowv=FALSE, Colv=as.dendrogram(col.clus), trace='none', col = scalebluered, density.info = "none", RowSideColors = rowcols_louvain, margin = c(10, 1))
legend("bottomleft", legend = c(paste0("cluster ", 1:7)), 
       col = cols, border=FALSE, bty="n", y.intersp = 0.7, cex=0.7, pch = 15)
```
![Visualization of motif analysis using estimated labels](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/heat_2.png)

# SessionInfo
```{r, eval=FALSE}
sessionInfo()
```

```{r}
# R version 4.0.2 (2020-06-22)
# Platform: x86_64-apple-darwin17.0 (64-bit)
# Running under: macOS Catalina 10.15.4
# 
# Matrix products: default
# BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib
# LAPACK: /Library/Frameworks/R.framework/Versions/4.0/Resources/lib/libRlapack.dylib
# 
# locale:
# [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
# 
# attached base packages:
# [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
# [1] vegan_2.5-6        lattice_0.20-41    permute_0.9-5      gplots_3.0.4       RA3_0.1.0          hash_2.2.6.1      
# [7] RColorBrewer_1.1-2 ggplot2_3.3.2     
# 
# loaded via a namespace (and not attached):
#   [1] backports_1.1.8                   chromVAR_1.10.0                   plyr_1.8.6                       
#   [4] igraph_1.2.5                      lazyeval_0.2.2                    splines_4.0.2                    
#   [7] BiocParallel_1.22.0               listenv_0.8.0                     usethis_1.6.1                    
#  [10] GenomeInfoDb_1.24.2               TFBSTools_1.26.0                  digest_0.6.25                    
#  [13] htmltools_0.5.0                   GO.db_3.11.4                      gdata_2.18.0                     
#  [16] fansi_0.4.1                       JASPAR2016_1.16.0                 magrittr_1.5                     
#  [19] memoise_1.1.0                     BSgenome_1.56.0                   cluster_2.1.0                    
#  [22] ROCR_1.0-11                       remotes_2.1.1                     globals_0.12.5                   
#  [25] Biostrings_2.56.0                 readr_1.3.1                       annotate_1.66.0                  
#  [28] matrixStats_0.56.0                R.utils_2.9.2                     prettyunits_1.1.1                
#  [31] princurve_2.1.4                   colorspace_1.4-1                  blob_1.2.1                       
#  [34] ggrepel_0.8.2                     xfun_0.15                         dplyr_1.0.0                      
#  [37] callr_3.4.3                       crayon_1.3.4                      RCurl_1.98-1.2                   
#  [40] jsonlite_1.7.0                    TFMPvalue_0.0.8                   survival_3.2-3                   
#  [43] zoo_1.8-8                         ape_5.4                           glue_1.4.1                       
#  [46] gtable_0.3.0                      zlibbioc_1.34.0                   XVector_0.28.0                   
#  [49] leiden_0.3.3                      DelayedArray_0.14.0               pkgbuild_1.0.8                   
#  [52] future.apply_1.6.0                SingleCellExperiment_1.10.1       BiocGenerics_0.34.0              
#  [55] scales_1.1.1                      DBI_1.1.0                         miniUI_0.1.1.1                   
#  [58] Rcpp_1.0.5                        viridisLite_0.3.0                 xtable_1.8-4                     
#  [61] reticulate_1.16                   rsvd_1.0.3                        bit_1.1-15.2                     
#  [64] tsne_0.1-3                        stats4_4.0.2                      DT_0.14                          
#  [67] htmlwidgets_1.5.1                 httr_1.4.1                        nabor_0.5.0                      
#  [70] ellipsis_0.3.1                    Seurat_3.1.5                      ica_1.0-2                        
#  [73] pkgconfig_2.0.3                   XML_3.99-0.4                      R.methodsS3_1.8.0                
#  [76] farver_2.0.3                      uwot_0.1.8                        tidyselect_1.1.0                 
#  [79] labeling_0.3                      rlang_0.4.7                       reshape2_1.4.4                   
#  [82] later_1.1.0.1                     AnnotationDbi_1.50.1              munsell_0.5.0                    
#  [85] tools_4.0.2                       cli_2.0.2                         DirichletMultinomial_1.30.0      
#  [88] generics_0.0.2                    RSQLite_2.2.0                     devtools_2.3.0                   
#  [91] ggridges_0.5.2                    stringr_1.4.0                     fastmap_1.0.1                    
#  [94] fs_1.4.2                          processx_3.4.3                    knitr_1.29                       
#  [97] bit64_0.9-7                       fitdistrplus_1.1-1                caTools_1.18.0                   
# [100] purrr_0.3.4                       RANN_2.6.1                        KEGGREST_1.28.0                  
# [103] pbapply_1.4-2                     future_1.18.0                     nlme_3.1-148                     
# [106] mime_0.9                          R.oo_1.23.0                       poweRlaw_0.70.6                  
# [109] pracma_2.2.9                      compiler_4.0.2                    rstudioapi_0.11                  
# [112] plotly_4.9.2.1                    png_0.1-7                         testthat_2.3.2                   
# [115] tibble_3.0.2                      stringi_1.4.6                     ps_1.3.3                         
# [118] desc_1.2.0                        CNEr_1.24.0                       Matrix_1.2-18                    
# [121] vctrs_0.3.1                       pillar_1.4.6                      lifecycle_0.2.0                  
# [124] lmtest_0.9-37                     RcppAnnoy_0.0.16                  data.table_1.12.8                
# [127] cowplot_1.0.0                     bitops_1.0-6                      irlba_2.3.3                      
# [130] httpuv_1.5.4                      patchwork_1.0.1                   rtracklayer_1.48.0               
# [133] GenomicRanges_1.40.0              R6_2.4.1                          promises_1.1.1                   
# [136] gridExtra_2.3                     KernSmooth_2.23-17                IRanges_2.22.2                   
# [139] sessioninfo_1.1.1                 codetools_0.2-16                  pkgload_1.1.0                    
# [142] assertthat_0.2.1                  MASS_7.3-51.6                     gtools_3.8.2                     
# [145] seqLogo_1.54.3                    SummarizedExperiment_1.18.1       rprojroot_1.3-2                  
# [148] withr_2.2.0                       sctransform_0.2.1                 GenomicAlignments_1.24.0         
# [151] Rsamtools_2.4.0                   S4Vectors_0.26.1                  GenomeInfoDbData_1.2.3           
# [154] mgcv_1.8-31                       parallel_4.0.2                    hms_0.5.3                        
# [157] motifmatchr_1.10.0                grid_4.0.2                        tidyr_1.1.0                      
# [160] BSgenome.Hsapiens.UCSC.hg19_1.4.3 slingshot_1.6.1                   Rtsne_0.15                       
# [163] Biobase_2.48.0                    shiny_1.5.0                  
```

# References

1. Chen, S., Wang, Y. & Jiang, R. Openanno: annotating genomic regions with chromatin accessibility. bioRxiv 596627 (2019).

2. Buenrostro, J. D. et al. Integrated single-cell analysis maps the continuous regulatory landscape of human hematopoietic differentiation. Cell 173, 1535–1548 e16 (2018).

3. Street, K. et al. Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. BMC genomics 19, 477 (2018).

4. Zamanighomi, M. et al. Unsupervised clustering and epigenetic classification of single cells. Nat Commun 9, 2410 (2018).

5. Schep, A. N., Wu, B., Buenrostro, J. D. & Greenleaf, W. J. chromvar: inferring transcription-factor-associated accessibility from single-cell epigenomic data. Nature methods 14, 975–978 (2017).

