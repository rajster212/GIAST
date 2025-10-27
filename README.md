# GIAST: Graph-based Integration and Analysis of Spatial Transcriptomics

> *An R-based pipeline for integrating, analyzing, and visualizing spatial transcriptomics datasets using graph-theoretic methods.*

---

## Overview
**GIAST** (Graph-based Integration and Analysis of Spatial Transcriptomics) is an R toolkit designed to integrate multiple **Visium (compatible with spatial transcriptomics datasets just need to change peramters) ** and perform **distance-aware clustering, correlation, and visualization, and statistical analysis of relative changes in shared regions**.

---

## General Features
- Flexible integration of samples such as pair-wise and across condition(s) using seurat objects
- Various perameters with optimized defaults already set 
- Quality control, normalization, preprocessing, dimensionality reduction via PCA and PCA projection
- Hybrid graph generation using physical distance-weighted (within sampples) and transcriptionally similar nearest-neighbor (across samples) graph generation  
- Network, heatmaps and other visualizations utilizing custom color palettes for consistency with PDF exports
- Statistical Analysis of changes in relative distance across samples/conditions visualized

---

## Installation
You can install GIAST by cloning this repository and sourcing the R script:

```bash
git clone https://github.com/rajster212/GIAST.git
cd GIAST
```
---

## Data Input Requirements

All input datasets must be **valid Seurat objects** containing gene expression matrices and metadata.  
Each Seurat object should include:
- **RNA assay** with count or normalized data  
- **Cell metadata** (e.g., cluster labels, condition, tissue region)  
- *(Optional for Visium data)* **spatial coordinates** in the `images` slot  

If your raw data are not yet in Seurat format, you can create Seurat objects manually as shown below:

### Example: Converting Raw Matrices to Seurat Objects

```r
# Load Seurat
library(Seurat)

# Example using a raw count matrix (genes x cells)
counts <- read.csv("sample1_counts.csv", row.names = 1)

# Create Seurat object
sample1 <- CreateSeuratObject(counts = counts)

# (Optional) Add metadata, e.g., condition or tissue label
sample1$condition <- "control"

# If working with Visium data (from spaceranger output)
sample1_spatial <- Load10X_Spatial(data.dir = "path/to/spaceranger_output")

# Normalize and identify variable features
sample1 <- NormalizeData(sample1)
sample1 <- FindVariableFeatures(sample1)

# Save for later use or integration
saveRDS(sample1, "sample1_seurat.rds")



---
## Dependencies
Ensure the following R packages are installed:

```r
install.packages(c(
  "M3Drop",
  "ggplot2",
  "Seurat",
  "hdf5r",
  "tidyverse",
  "spatstat",
  "igraph",
  "wordspace",
  "Matrix",
  "spdep",
  "pheatmap",
  "matrixStats"
))
```

---

## Usage Example

```r
#Read in seurat objects
Sample1 <- readRDS("HealthySample1.rds")
Sample2 <- readRDS("HealthySample2.rds")
Sample3 <- readRDS("DiseasedSample1.rds")
Sample4 <- readRDS("DiseasedSample2.rds")

seurat_list <- list(Sample1, Sample2, Sample3, Sample4)
ConditionsVector <- c("healthy","healthy","diseased", "diseased")

seurat_list <- GIAST(seurat_list, ConditionsVector)
```
---

## Main Functions (Summary)
| Function | Description |
|-----------|--------------|
| `GIAST()` | Runs standard tool pipeline with default peramters and corresponding functions to generate output as seen in the example (All main functions mentioned below)|
| `preprocessing()` | Quality control, normalization, dimensionality reduction and PCA projection|
| `similarityMatrix()` | Generates similiarity matrix pairwise between all samples based on preprocessing|
| `clustering()` | Generates hybrid graph and louvain clustering using optimized GIAST Pipeline to identify shared and distinct regions|
| `distanceMeasurement()` | Conductions the correct type statistical analysis based on input|
| `distanceHeatmapPlot()` | Visualizes relative distance and significance statistical information into a heatmap|
| `ddistanceGraphPlot()` | Visualizes relative distance and significance statistical information into a network/graph|

---


## Contact
**Author:** Siraj Elzagallaai
**Email:** SirajElzagallaai@gmail.com
**Institution:** Andrews Lab @ Western Univeristy - Bioinformatics
**Location:** London, Ontario
