# RA3 on Single Cell Chromatin Accessibility Sequencing (scCAS) data guided by reference data


## What is RA3?

RA3 is a R/Bioconductor package for the integrative analysis of scCAS data, which could be used to extract effective latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference. The name RA3 refers to reference-guided analysis of scCAS data. 

RA3 characterizes the high-dimensional sparse scCAS data as three components, including shared biological variation in single-cell and reference data, unique biological variation in single cells that separates distinct or rare cell types from the other cells, and other variations such as technical variation. It could use reference built from bulk ATAC-seq data, bulk DNase-seq data, an accessibility annotation tool (Chen et al., 2019[1]), aggregated scATAC-seq data, etc. 

## Installation
You can install the released version of package RA3 from Github:
```javascript
devtools::install_github("cuhklinlab/RA3")
```

## Running RA3

In this vignette, we will show two example using RA3 for integrative analysis. Running RA3 uses main function `runRA3`.

First, load package RA3:

```javascript
library(RA3)
```

We would use main function `runRA3()` to estimate a RA3 model, the input data consists of two parts: **sc_data** referring to scCAS data and **ref_data** as reference data.


## A. RA3 on scCAS data guided by aggregating single-cell data

In this example, we show a case using an established pseudo-bulk reference data for RA3, by averaging single cells of the same ground-truth biological cell type. 

### Input data

Here we load the already established pseudo-bulk reference data *forebrain_bulk_mat* as reference data for RA3, and *forebrain_sc_mat* as scCAS count matrix. To investigate the influence of incomplete reference data, we left out MG and OC cells in constructing the pseudo-bulk reference data. 

```javascript
sc_data <- forebrain_sc_mat
ref_data <- forebrain_bulk_mat
```
### Build and interpret model

We use `runRA3()` to establish the model with input data: *forebrain_sc_mat*, *forebrain_bulk_mat* and default parameters: K2 = 5, K3 = 5. This chunk will take around 60 seconds on a standard MacBook Pro computer (8 GB RAM, 4 cores@2.4 GHz).

```javascript
set.seed(2020)
result <- runRA3(sc_data, ref_data)
```

runRA3 returns a list with estimated parameters and latent variables contained in RA3 model:

* **H**: the extracted latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference.

* **Other Parameters**: **W**, **Beta**, **Gamma**, **A**, **sigma_s** are estimated essential parameters in RA3 model, **lgp** refers to the largest log posterior value when EM algorithm converges.

### Visualization

#### Visualization of latent features obtained by PCA and bulk projection approach

First we normalize data with TF-IDF by the data-preprocess function `Dataprep` of RA3:

```javascript
data_nml <- Dataprep(sc_data, ref_data)
sc_data_nml <- data_nml$sc_data
ref_data_nml <- data_nml$ref_data
cell_label <- forebrain_label_mat
```

We use PCA to obtain the latent features on the normalized single-cell data, the t-SNE visualization is displayed by following:

```javascript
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
res_pca <- irlba::irlba(t(sc_data_nml), nv=10)
score_pca <- res_pca$u %*% diag(res_pca$d)
set.seed(2020)
pca_tsne <- Rtsne::Rtsne(score_pca)$Y
pca_tsne <- as.data.frame(pca_tsne)
colnames(pca_tsne) <- c('tsne1','tsne2')
ggplot(pca_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "pca tsne")
```
![Visualization of PCA](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_1.png)

Then we score each cell by the identified PCs of variation in pseudo-bulk ATAC-seq samples, and deploy t-SNE directly onto the obtained scores. As expected, the bulk projection approach cannot distinguish MG and OC cells. 
```javascript
res_bulk <- prcomp(ref_data_nml, center = T, retx = T)
coeff_bulk <- res_bulk$rotation
set.seed(2020)
bulk_tsne <- Rtsne::Rtsne(t(sc_data_nml) %*% coeff_bulk)$Y
bulk_tsne <- as.data.frame(bulk_tsne)
colnames(bulk_tsne) <- c('tsne1','tsne2')
ggplot(bulk_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title="bulk projection tsne")
```
![Visualization of Bulk Projection](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_2.png)

#### Visualization of RA3

Finally, we present the t-SNE visualization of latent features extracted by RA3, guided by the aggregating single cell data. RA3 successfully detected the directions that lead to good separation of MG and OC cells, and RA3 led to improved separation of all the cell types.


```javascript
set.seed(2020)
H2_tsne <- Rtsne::Rtsne(t(result$H))$Y
H2_tsne <- as.data.frame(H2_tsne)
colnames(H2_tsne) <- c('tsne1', 'tsne2')
ggplot(H2_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "RA3 tsne")
```
![Visualization of RA3](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_3.png)

RA3 introduces a spike-and-slab setting which detects directions that lead to good separation of the cells but not the direction with large variation considering the technical variation is strong. An intuitive understanding is that the direction which separates a small number of cells from the rest more likely captures biological variation, given that the rare cell types in single-cell data are likely missing in bulk data.

## B. RA3 on scCAS data guided by abundant bulk data

In this example we want to show RA3 could take advantages of abundant bulk data. Here we use scCAS count matrix *donorBM0828_sc_mat* and reference data  *donorBM0828_bulk_mat* included by package RA3. The scCAS data are collected human hematopoietic cells with donor code “BM0828” from the Bone marrow dataset presented in Buenrostro et al., 2018[2], and bulk data refers to the bulk hematopoietic ATAC-seq samples including all relevant cell lines.

### Input data

The input data should be **count matrix**. Load data:

```javascript
sc_data <- donorBM0828_sc_mat
ref_data <- donorBM0828_bulk_mat
cell_label <- donorBM0828_label_mat
```

### Build model
The main parameters for running function `runRA3`:

* **K2**, **K3** are the number of components contained in the second part ![equation](https://latex.codecogs.com/svg.latex?W_2%20%5Ctimes%20H_2) and third part ![equation](https://latex.codecogs.com/svg.latex?W_3%20%5Ctimes%20H_3) of RA3 model, the default value is set as K2 = 5, K3 = 5.

### Interpret model
To run RA3 model, you only need to run the function `runRA3`. This chunk will take around 270 seconds on a standard MacBook Pro computer (8 GB RAM, 4 cores@2.4 GHz).

```javascript
set.seed(2020)
result <- runRA3(sc_data, ref_data)
```

runRA3 returns a list with estimated parameters and latent variables contained in RA3 model:

* **H**: the extracted latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference.

* **Other Parameters**: **W**, **Beta**, **Gamma**, **A**, **sigma_s** are estimated essential parameters in RA3 model, **lgp** refers to the largest log posterior value when EM algorithm converges.

### Visualization

#### Visualization of latent features obtained by PCA and bulk projection approach

First we normalize data with TF-IDF by the data-preprocess function `Dataprep` of RA3:

```javascript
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
# legend_cellType_color_rgb <- brewer.pal(length(unique(cell_label)), name="Dark2")
# color_map <- hash(cellTypeAll_U, legend_cellType_color_rgb)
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

```javascript
res_pca <- irlba::irlba(t(sc_data_nml), nv=10)
score_pca <- res_pca$u %*% diag(res_pca$d)
set.seed(23)
pca_tsne <- Rtsne::Rtsne(score_pca)$Y
pca_tsne <- as.data.frame(pca_tsne)
colnames(pca_tsne) <- c('tsne1','tsne2')
ggplot(pca_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "pca tsne") + scale_color_manual(values = legend_cellType_color_rgb)
```
![Visualization of PCA](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_1.png)

#### Visualization of RA3

We use a t-SNE for visualization of the RA3-obtained latent features ![equation](https://latex.codecogs.com/svg.latex?H).

```javascript
set.seed(23)
H_tsne <- Rtsne::Rtsne(t(result$H))$Y
H_tsne <- as.data.frame(H_tsne)
colnames(H_tsne) <- c('tsne1', 'tsne2')
ggplot(H_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 20, position = ggplot2::position_jitter()) + labs(title = "RA3 tsne") + scale_color_manual(values = legend_cellType_color_rgb)
```
![Visualization of RA3](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_3.png)

### Cell clustering

Cell clustering could be deployed on the low dimensional representation output by RA3. Function `RA3_clustering` uses package Seurat's louvain clustering method.

```javascript
Seurat_louvain <- RA3_clustering(result$H, length(unique(cell_label)))
```
### Downstream analysis

Other than data visualization and cell clustering, the output of RA3 can also be implemented in downstream analyses including trajectory inference and motif enrichment analysis. 

#### Trajectory inference

We implemented Slingshot[3] for the trajectory inference. The inputs for Slingshot include the low-dimensional representation provided by RA3 and the cluster labels obtained from RA3 +  Louvain clustering, and the output for Slingshot are the smooth curves representing the estimated cell lineages. 

To do trajectory inference, one can simpily use function `RA3_TrajInf`. For documentation of this function, try `? RA3_TrajInf`. 

```javascript
trajinf <- RA3_TrajInf(result$H, Seurat_louvain, rand_seed = 22)
```

Based on the estimated curve, one can visualize the estimated cell lineages using following chunk.

```javascript
# Load necessary packages
suppressPackageStartupMessages({
  library(RColorBrewer)
  library(hash)
  library(ggplot2)
  })

# Plot cell lineage
slingshot::plot(trajinf$tsne,pch=20,col=cells_colors_rgb ,xlab="tsne1",ylab="tsne2")
slingshot::lines(trajinf$sds.new, lwd = 3)
par(xpd=TRUE)
legend( "topright",legend=cellTypeAll_U , pch=20,
       col=legend_cellType_color_rgb, box.lty=0)
```
![Visualization of Trajectory Inference](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/traj.png)


#### Motif enrichment analysis

For the motif enrichment analysis, we first obtained the cluster labels by RA3 + Louvain clustering, and then identified the cluster-specific peaks by the hypothesis testing procedure in scABC[4]. We selected the top 1000 peaks with the smallest p-values for each cluster, and then applied chromVAR[5] to infer the enriched transcription factor (TF) binding motifs within these peaks. Visualization of the top 50 most variable TF binding motifs is shown.

To do motif analysis, use function `RA3_motif`. This function needs peak information for scCAS data. We have *donorBM0828_peak_vec* in RA3 package as a demo, which contains peak information for scATAC-seq data donorBM0828.

```javascript
peaks <- donorBM0828_peak_vec
louvain <- as.numeric(Seurat_louvain) 

result_motif <- RA3_motif(peaks, cell_label, louvain, sc_data, cluster_peak_num=1000, motif_num=50)
```

Based on the chromVAR deviations, one can make the heatmap using following chunks.

```javascript
# Set color for the heatmap
suppressPackageStartupMessages({
  library(gplots) 
  library(RColorBrewer)
  library(hash)
  library(vegan)

})
scalebluered <- colorRampPalette(c("blue", "white", "red"), space = "rgb")(256)
cols = brewer.pal(7, "Dark2")[1:7]
rowcols_louvain = cols[as.numeric(Seurat_louvain) ]  
rowcols_louvain = rowcols_louvain[result_motif$metaDataInd]

cellTypeAll_U <- c('CLP','CMP','GMP','HSC','LMPP','MEP','MPP')
legend_cellType_color_rgb <- c("#98D9E9", "#FFC179", "#FFA300", "#00441B", "#00AF99", "#F6313E", "#46A040")
color_map <- hash(cellTypeAll_U, legend_cellType_color_rgb)
cells_colors_rgb <- hash::values(color_map, keys=cell_label)
cells_colors_rgb = cells_colors_rgb[result_motif$metaDataInd]
label = cellTypeAll_U

d = vegdist(result_motif$top_devs, method = "euclidean", na.rm = TRUE)
col.clus = hclust(d, "centroid")
```

Plot the heatmap using estimated labels.

```javascript
heatmap.2(t(result_motif$top_devs), dendrogram='column', Rowv=FALSE, Colv=as.dendrogram(col.clus), trace='none', col = scalebluered, density.info = "none", RowSideColors = cells_colors_rgb, margin = c(10, 1))
legend("bottomleft", legend = label, 
       col = legend_cellType_color_rgb, border=FALSE, bty="n", y.intersp = 0.7, cex=0.7, pch = 15)
```
![Visualization of motif analysis using estimated labels](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/heat_1.png)

Plot the heatmap using true labels.

```javascript
# Plot using true labels
heatmap.2(t(result_motif$top_devs), dendrogram='column', Rowv=FALSE, Colv=as.dendrogram(col.clus), trace='none', col = scalebluered, density.info = "none", RowSideColors = rowcols_louvain, margin = c(10, 1))
legend("bottomleft", legend = c(paste0("cluster ", 1:7)), 
       col = cols, border=FALSE, bty="n", y.intersp = 0.7, cex=0.7, pch = 15)
```
![Visualization of motif analysis using true labels](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/heat_2.png)

# References

1. Chen, S., Wang, Y. & Jiang, R. Openanno: annotating genomic regions with chromatin accessibility. bioRxiv 596627 (2019).

2. Buenrostro, J. D. et al. Integrated single-cell analysis maps the continuous regulatory landscape of human hematopoietic differentiation. Cell 173, 1535–1548 e16 (2018).

3. Street, K. et al. Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. BMC genomics 19, 477 (2018).

4. Zamanighomi, M. et al. Unsupervised clustering and epigenetic classification of single cells. Nat Commun 9, 2410 (2018).

5. Schep, A. N., Wu, B., Buenrostro, J. D. & Greenleaf, W. J. chromvar: inferring transcription-factor-associated accessibility from single-cell epigenomic data. Nature methods 14, 975–978 (2017).

