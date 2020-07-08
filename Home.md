# RA3 on Single Cell ATAC data guided by reference data

## Installation
You can install the released version of package RA3 from Github:
```javascript
devtools::install_github("cuhklinlab/RA3")
```
## What is RA3?

RA3 is a R/Bioconductor package for the integrative analysis of scATAC-seq data, which could be used to extract effective latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference. The name RA3 refers to reference-guided analysis of scATAC-seq data. 

RA3 characterizes the high-dimensional sparse scATAC-seq data as three components, including shared biological variation in single-cell and reference data, unique biological variation in single cells that separates distinct or rare cell types from the other cells, and other variations such as technical variation. It could use reference built from bulk ATAC-seq data, bulk DNase-seq data, an accessibility annotation tool (Chen et al., 2019), aggregated scATAC-seq data, etc. 

## Running RA3

In this vignette, we will show two example using RA3 for integrative analysis. Running RA3 uses main function `runRA3`.


## A. RA3 on scATAC data guided by abundant bulk data

In this example we want to show RA3 could take advantages of abundant bulk data. Here we use scATAC-seq count matrix *donorBM0828_sc_mat* and reference data  *donorBM0828_bulk_mat* included by package RA3. The scATAC-seq data are collected human hematopoietic cells with donor code “BM0828” from the Bone marrow dataset presented in Buenrostro et al., 2018, and bulk data refers to the bulk hematopoietic ATAC-seq samples of four parent types in differentiation tree, including HSC, MPP, LMPP and CMP.

### Input data

First, laod package RA3:

```javascript
library(RA3)
```

We would use main function `runRA3()` to estimate a RA3 model, the input data consists of two parts: **sc_data** refering to single cell ATAC-seq data and **ref_data** as reference data. The input data should be **count matrix**. Load data:

```javascript
sc_data <- donorBM0828_sc_mat
ref_data <- donorBM0828_bulk_mat
```

### Build model
The main parameters for running function `runRA3`:

* **K2**, **K3** are the number of compomnents contained in the second part ![equation](https://latex.codecogs.com/svg.latex?W_2%20%5Ctimes%20H_2) and third part ![equation](https://latex.codecogs.com/svg.latex?W_3%20%5Ctimes%20H_3) of RA3 model, the default value is set as K2 = 5, K3 = 5.

* **normalize** is a logical indicator for whether the output estimated ![equation](https://latex.codecogs.com/svg.latex?W) should be normalized through each components, corresponding scale would be mupltiplied to ![equation](https://latex.codecogs.com/svg.latex?H).

* **ttest** is a logcial indicator deciding whether a one sample t-test should be done for the output estimated ![equation](https://latex.codecogs.com/svg.latex?H_2), which would select most significantly informative components contained in ![equation](https://latex.codecogs.com/svg.latex?H).

### Interpret model
To run RA3 model, you only need to run the function `runRA3`. This chunk will take around 190 seconds on a standard MacBook Pro computer (8 GB RAM, 4 cores@2.4 GHz).

```javascript

result <- runRA3(sc_data, ref_data)
```

runRA3 returns a list with estimated parameters and latent vatiables contained in RA3 model:

* **H**: the extracted latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference.

* **Other Parameters**: **W**, **Beta**, **Gamma**, **A**, **sigma_s** are estimated essential parameters in RA3 model, **lgp** refers to the largest log posterior value when EM algorithm converges.

### Downstream analysis: Visualization

#### Visualization of latent features obtained by PCA and Bulk-projected scores

First we normalize data with TF-IDF by the data-preprocess function `Dataprep` of RA3:

```javascript
data_nml <- Dataprep(sc_data, ref_data)
sc_data_nml <- data_nml$sc_data
ref_data_nml <- data_nml$ref_data
```

To illustrate RA3's effectiveness, we first use PCA to obtain the latent features on the normalized single-cell data, which shows unsatisfactory performance that only slightly separates cells of CLP and MEP from the other cells. 

```javascript
library(ggplot2)
res_pca <- irlba::irlba(t(sc_data_nml), nv=10)
score_pca <- res_pca$u %*% diag(res_pca$d)
pca_tsne <- Rtsne::Rtsne(score_pca)$Y
pca_tsne <- as.data.frame(pca_tsne)
colnames(pca_tsne) <- c('tsne1','tsne2')
cell_label <- donorBM0828_label_mat
ggplot(pca_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 10, position = ggplot2::position_jitter()) + labs(title = "pca tsne")
```
![Visualization of PCA](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_1.png)

Then we score each cell by the identified PCs of variation in bulk ATAC-seq samples, and deploy t-SNE directly onto the obtained scores. However, this reference guided approach still can not even distinguish CLP from the other cells while simple PCA can.

```javascript
res_bulk <- prcomp(ref_data_nml, center = T, retx = T)
coeff_bulk <- res_bulk$rotation
bulk_tsne <- Rtsne::Rtsne(t(sc_data_nml) %*% coeff_bulk)$Y
bulk_tsne <- as.data.frame(bulk_tsne)
colnames(bulk_tsne) <- c('tsne1','tsne2')
ggplot(bulk_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 10, position = ggplot2::position_jitter()) + labs(title="bulk projection tsne")
```
![Visualization of Bulk Projection](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_2.png)

#### Visualization of RA3

We use a t-SNE for visualization of the RA3-obtained latent features ![equation](https://latex.codecogs.com/svg.latex?H).

```javascript
H_tsne <- Rtsne::Rtsne(t(result$H[1: (nrow(result$H)-5), ]))$Y
H_tsne <- as.data.frame(H_tsne)
colnames(H_tsne) <- c('tsne1', 'tsne2')
ggplot(H_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label), shape = 10, position = ggplot2::position_jitter()) + labs(title = "RA3 tsne")
```
![Visualization of RA3](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/A_3.png)

RA3 introduces a spike-and-slab setting which detects directions that lead to good separation of the cells but not the direction with large variation considering the technical variation is strong. The first sparse component in spike-and-slab setting successfully detects cells of CLP, and RA3 thus achieves superior performance than other reference-guided approaches. An intuitive understanding is that the direction which separates a small number of cells from the rest more likely captures biological variation, given that the rare cell types in single-cell data are likely missing in bulk data.

## B. RA3 on scATAC data guided by aggregating single-cell data

Besides using abundant bulk data as reference, we also display an example which established a pseudo-bulk reference data by averaging single cells of the same ground-truth biological cell type. 

### Input data

Here we load the already established pseudo-bulkk reference data *forebrain_bulk_mat* as reference data for RA3, and *forebrain_sc_mat* as scATAC-seq count matrix. To investigate the influence of incomplete reference data, we left out MG and OC cells in constructing the pseudo-bulk reference data. As expected, the bulk projection approach cannot distinguish MG and OC cells (). The spike-and-slab prior in RA3 successfully detected the directions that lead to good separation of MG and OC cells, and RA3 led to improved separation of all the cell types.

```javascript
sc_data2 <- forebrain_sc_mat
ref_data2 <- forebrain_bulk_mat
```
### Build and interpret model

We use `runRA3()` to establish the model with input data: *forebrain_sc_mat*, *forebrain_bulk_mat* and defaut parameters: K2 = 5, K3 = 5, normalize = TRUE, ttest = TRUE. This chunk will take around 60 seconds on a standard MacBook Pro computer (8 GB RAM, 4 cores@2.4 GHz).

```javascript
result2 <- runRA3(sc_data2, ref_data2)
```

runRA3 returns a list with estimated parameters and latent vatiables contained in RA3 model:

* **H**: the extracted latent features of single cells for downstream analyses such as visualization, clustering, and trajectory inference.

* **Other Parameters**: **W**, **Beta**, **Gamma**, **A**, **sigma_s** are estimated essential parameters in RA3 model, **lgp** refers to the largest log posterior value when EM algorithm converges.

### Downstream analysis: Visualization

#### Visualization of latent features obtained by PCA and Bulk-projected scores

First we normalize data with TF-IDF by the data-preprocess function `Dataprep` of RA3:

```javascript
data2 <- Dataprep(sc_data2, ref_data2)
sc_data2_nml <- data2$sc_data
ref_data2_nml <- data2$ref_data
```

We use PCA to obtain the latent features on the normalized single-cell data, the t-SNE visualization is displayed by following:

```javascript
library(ggplot2)
res2_pca <- irlba::irlba(t(sc_data2_nml), nv=10)
score2_pca <- res2_pca$u %*% diag(res2_pca$d)
pca2_tsne <- Rtsne::Rtsne(score2_pca)$Y
pca2_tsne <- as.data.frame(pca2_tsne)
colnames(pca2_tsne) <- c('tsne1','tsne2')
cell_label2 <- forebrain_label_mat
ggplot(pca2_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label2), shape = 10, position = ggplot2::position_jitter()) + labs(title = "pca tsne")
```
![Visualization of PCA](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_1.png)

Then we score each cell by the identified PCs of variation in pseudo-bulk ATAC-seq samples, and deploy t-SNE directly onto the obtained scores.

```javascript
res2_bulk <- prcomp(ref_data2_nml, center = T, retx = T)
coeff2_bulk <- res2_bulk$rotation
bulk2_tsne <- Rtsne::Rtsne(t(sc_data2_nml) %*% coeff2_bulk)$Y
bulk2_tsne <- as.data.frame(bulk2_tsne)
colnames(bulk2_tsne) <- c('tsne1','tsne2')
ggplot(bulk2_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label2), shape = 10, position = ggplot2::position_jitter()) + labs(title="bulk projection tsne")
```
![Visualization of Bulk Projection](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_2.png)

#### Visualization of RA3

Finally, we present the t-SNE visualization of latent features extracted by RA3, guided by the aggregatting single cell data.

```javascript
H2_tsne <- Rtsne::Rtsne(t(result2$H[1: (nrow(result2$H)-5), ]))$Y
H2_tsne <- as.data.frame(H2_tsne)
colnames(H2_tsne) <- c('tsne1', 'tsne2')
ggplot(H2_tsne) + geom_point(aes(tsne1, tsne2, colour = cell_label2), shape = 10, position = ggplot2::position_jitter()) + labs(title = "RA3 tsne")
```
![Visualization of RA3](https://github.com/cuhklinlab/RA3/blob/master/doc/figs/B_3.png)

# References

1. Chen, S., Wang, Y. & Jiang, R. Openanno: annotating genomic regions with chromatin accessibility. bioRxiv 596627 (2019).

2. Buenrostro, J. D. et al. Integrated single-cell analysis maps the continuous regulatory landscape of human hematopoietic differentiation. Cell 173, 1535–1548 e16 (2018).



