library("M3Drop")
library(ggplot2)
library(Seurat)
library("hdf5r")
library(tidyverse)
library(spatstat)
library(igraph)
library(wordspace)
library(Matrix)
Csparse_validate = "CsparseMatrix_validate"

#' Identifying Physical Nearest Neighbours
#'
#' @description
#' Provides an adjacency matrix of physical neighbhours Based on a Visium Sample
#' 
#' @details
#' Creates a distance matrix between all visium spots on a sample.
#' Determines a max distance threshold based on average between the average distance of each spot and its 6th neighbour and the minimum distance of any spot to its 7th neighbour.
#' Using the distance threshold, any two spots where the distance is less than this threshold will have a value of 1 in the adjacency matrix.
#' ORA is performed with a hypergeometric test against a specified background and applies a FDR multiple testing correction, after filtering provided pathways for terms with a reasonable number of genes attributed to it.
#' @param Liver2 Seurat object of visium sample
#' @param avg_n_neighbours average number of neighbors in specific technology (Visium = 6)
#' @param min_dist minimum distance
#' @param max_dist Maximum distance threshold between two spots to be identified as physical neighbours
#' @return Adjacency+dist+matrix = An adjacency matrix based on physical neighbours of a Visium sample.
#' @examples
#' 
#' @export
# #6,12
get_direct_neighbours2 <- function(Liver2, avg_n_neighbours=6, max_dist=NULL) {
  require(spdep)
  distances <- as.matrix(dist(Liver2@images$slice1@coordinates[,4:5]))
  if (is.null(max_dist)) {
    # calculate appropriate threshold for given average number of neighbours.
    neighbour_distances <- apply(distances, 1, function(x){sort(x)[avg_n_neighbours+1]}) # +1 to account for self-self
    next_neighbour_distances <- apply(distances, 1, function(x){sort(x)[avg_n_neighbours+2]})
    max_dist = (min(next_neighbour_distances)+ median(neighbour_distances))/2
  }
  my_neighbours <- (distances < max_dist)
  Adjacency_dist_matrix <- my_neighbours *1
  diag(Adjacency_dist_matrix) <- 0
  return(Adjacency_dist_matrix);
}

#' Identifying Mutual Nearest Neighbours
#'
#' @description
#' Finds Mutual Nearest Neighbours between two Visium samples by returning an Adjacency Matrix
#' 
#' @details
#' Creates an adjacency matrix to identify a specific number (K) of the most transcriptionally similar spots for each spot on one sample to spots on a second spatial transcriptomics sample (called nearest neighbours).
#' This adjacency matrix is generated for both samples, and a third adjacency matrix is used to store spots that are both similar to each other (called mutual nearest neighbours)
#' @param Sim A similarity matrix where the rows are spots from one sample and the columns are spots from a second sample scored based on transcriptional similarity using Spearman Correlation.
#' @param K An integer representing the most transcriptionally similar spots to identify for each spot (number of nearest neighbours).
#' @return Adj = Adjacency matrix representing mutual nearest neighbours
#' @examples
#' @export
MNN <- function (Sim, K){
  Adj <- Sim[] #Creates a matrix the same size as the similarity matrix
  Adj[]<- 0 #set to 0
  Adj2 <- Sim[]#Creates a matrix the same size as the similarity matrix
  Adj2[]<- 0 #set to 0
  #goes through each column and finds the k highest similiarty values and puts 1 in the corresponding adj matrix
  for (i in 1:ncol(Sim)) {
    col <- Sim[,i]
    list<- sort(col, decreasing = TRUE)[1:K]#sort by decreasing takes the 1-k highest values to add 1 to the corresponding
    k <- which(col %in% list)
    Adj[k,i] <-  Adj[k,i] + 1
  }
  #goes through each crow and finds the k highest similiarty values and puts 1 in the corresponding adj matrix
  for (i in 1:nrow(Sim)) {
    row <- Sim[i,]
    list<- sort(row, decreasing = TRUE)[1:K] #sort by decreasing takes the 1-k highest values to add 1 to the corresponding
    k <- which(row %in% list)
    Adj[i,k] <-  Adj[i,k] + 1
  }
  Adj[Adj==1] = 0
  Adj[Adj==2] = 1
  
  return(Adj)
}

#' Preprocessing pipeline
#'
#' @description
#' performs preprocessing on a list of Seurat objects of varying length
#' 
#' @details
#' Adds prefix to cell barcode with sample ID (Sample_#).
#' Uses sctransform for normalization and applies it on all samples in the list.
#' For each possible combination of pairs between samples runs PCA using shared highly variable genes between samples and projects PCA other sample in pair.
#' 
#' @param seurat_list List of Seurat objects containing all Visium samples.
#' @param regressMT If TRUE then during we regress expression of mitochondrial related features from samples.
#' @param numberOfPCA Number of principal components to use for PCA.
#' @return A list containing two items:
#' seurat_list = A list of Seurat objects containing all Visium samples, now preprocessed.
#' projected_matrices = A list of matrices containing PCA projections between two samples with all possible combinations of pairs. 
#' @examples
#' @export
preprocessing <- function(seurat_list, regressMT, numberOfPCA = 20){
  
  # Loop through the Seurat objects in the list
  for (i in seq_along(seurat_list)) {
    # Get the current Seurat object
    obj <- seurat_list[[i]]
    # Add prefix to each cell barcode (colnames represent cell barcodes)
    obj<- RenameCells(obj, new.names = paste0("Sample", i, "_", colnames(obj)))
    
    # Update the object in the list
    seurat_list[[i]] <- obj
  }
  
  # sctransform all seurat objects
  for (i in 1:length(seurat_list)) {
    if (regressMT == TRUE){  ####################################### WAS  if (numberOfPCA == TRUE){ 
      seurat_list[[i]] <- PercentageFeatureSet(seurat_list[[i]], pattern = "^MT-", col.name = "percent.mt")
      seurat_list[[i]] <- SCTransform(seurat_list[[i]], assay = "spatial",vars.to.regress = "percent.mt", verbose = FALSE)
      #pb <- PercentageFeatureSet(pb, pattern = "^MT-", col.name = "percent.mt")
      #pb <- SCTransform(pb, assay = "spatial", vars.to.regress = "percent.mt", verbose = FALSE, variable.features.n = NULL)
    }else {
      seurat_list[[i]] <- SCTransform(seurat_list[[i]], assay = "spatial", verbose = FALSE)
    }
  }
  
  hvg_list <- list()
  # Find the intersecting HVGs between all Seurat objects
  hvg_list <- lapply(seurat_list, function(obj) {
    return(obj@assays$SCT@var.features)
  })
  # 
  # intersect_HVGS <- Reduce(intersect, hvg_list)  # Find the intersection of all HVGs
  
  # Combine all HVGs into a single vector
  all_hvgs <- unlist(hvg_list)
  
  #Use table() to count occurrences of each HVG
  hvg_count <- table(all_hvgs)
  
  # Filter HVGs that appear in at least two objects
  common_hvgs <- as.vector(names(hvg_count[hvg_count >= 2]))
  
  projected_matrices <- list()
  
  for (i in 1:(length(seurat_list) - 1)) {
    for (j in (i + 1):length(seurat_list)) {
      
      
      # Filter the common_hvgs to only those present in both objects
      common_hvgs_i <- rownames(seurat_list[[i]]@assays$SCT@scale.data)
      common_hvgs_j <- rownames(seurat_list[[j]]@assays$SCT@scale.data)
      
      # Find the HVGs that are in both objects
      shared_hvgs <- intersect(common_hvgs, intersect(common_hvgs_i, common_hvgs_j))
      
      
      # Check if numberOfPCA is 0
      if (numberOfPCA == 0) {
        # Return the count matrices for shared HVGs
        count_matrix_i <- seurat_list[[i]]@assays$SCT@counts[shared_hvgs, ]
        count_matrix_j <- seurat_list[[j]]@assays$SCT@counts[shared_hvgs, ]
        
        # Store results in the list with the same format and naming
        projected_matrices[[paste0("proj_", i, "_onto_", j)]] <- count_matrix_i
        projected_matrices[[paste0("proj_", j, "_onto_", i)]] <- count_matrix_j
        next # Skip the rest of the loop and move to the next iteration
      }
      
      
      seurat_list[[i]] <- RunPCA(seurat_list[[i]], features = shared_hvgs, npcs = numberOfPCA)
      seurat_list[[j]] <- RunPCA(seurat_list[[j]], features = shared_hvgs, npcs = numberOfPCA)
      
      # Get PCA components from object i
      pca_u_i <- seurat_list[[i]]@reductions$pca@cell.embeddings
      pca_v_i <- seurat_list[[i]]@reductions$pca@feature.loadings
      
      
      # Get scale data from object j for projection using only shared HVGs
      to_project_j <- seurat_list[[j]]@assays$SCT@scale.data[shared_hvgs,]
      to_project_j <- to_project_j[match(rownames(pca_v_i), rownames(to_project_j)),]
      
      # Project object j's scaled data onto object i's PCA components
      proj_embedding_j_onto_i <- t(to_project_j) %*% pca_v_i
      
      # Do the reverse projection: project object i's scale data onto object j's PCA components
      pca_u_j <- seurat_list[[j]]@reductions$pca@cell.embeddings
      pca_v_j <- seurat_list[[j]]@reductions$pca@feature.loadings
      to_project_i <- seurat_list[[i]]@assays$SCT@scale.data[shared_hvgs,]
      to_project_i <- to_project_i[match(rownames(pca_v_j), rownames(to_project_i)),]
      
      proj_embedding_i_onto_j <- t(to_project_i) %*% pca_v_j
      
      # Combine embeddings: first embedding of object i and projection of object j, and vice versa
      combined_matrix1 <- cbind(pca_u_i, proj_embedding_i_onto_j)
      combined_matrix2 <- cbind(proj_embedding_j_onto_i, pca_u_j)
      
      # Store results in the list
      projected_matrices[[paste0("proj_", i, "_onto_", j)]] <- combined_matrix1
      projected_matrices[[paste0("proj_", j, "_onto_", i)]] <- combined_matrix2
    }
  }
  results <- list(seurat_list = seurat_list, projected_matrices = projected_matrices)
  return (results)
}

#' Similarity Matrix generation
#'
#' @description
#' Generates a similarity matrix from either projected PCA or normalized expression between two Spatial samples.
#' 
#' @details
#' Takes projected pca matrices generated for each pair of Seurat object (refer to preprocessing function) and calculates the similarity matrix between them, indicated most similar spots across samples.
#' Type of measurement used to determine similarity can be changed via the "method" parameter (euclidean, cosine, pearson and spearman) with the default method being spearman.
#' @param seurat_list list of Seurat objects containing all Visium samples.
#' @param projected_matrices A list of matrices containing PCA projections between two samples with all possible combinations of pairs. 
#' @param method type of measurement used to determine similarity between sample spots (euclidean, cosine, pearson and spearman) with the default method being spearman.
#' @return result_similarity = a list of similarity matrix between two samples with all possible combinations of pairs. 
#' @examples
#' @export
similarityMatrix <- function(seurat_list, projected_matrices, method = "spearman"){
  ## similarity matrix -> sparse matrix 2:
  result_similarity <- list()
  
  # Loop through the pairs of matrices
  for (i in 1:(length(seurat_list) - 1)) {
    for (j in (i + 1):length(seurat_list)) {
      
      # Extract the combined PCA embeddings (matrix1 and matrix2)
      combined_matrix1 <- projected_matrices[[paste0("proj_", i, "_onto_", j)]]
      combined_matrix2 <- projected_matrices[[paste0("proj_", j, "_onto_", i)]]
      
      # combined_matrix1 and combined_matrix2 are dense here
      
      if (method == "euclidean"){
        t <- dist.matrix(combined_matrix1, combined_matrix2, method = "euclidean")
        result_sim <- 1/t
        #t <- dist(matrix1, matrix2, method = "euclidean")
      } else if (method == "cosine"){
        t <- dist.matrix(combined_matrix1, combined_matrix2, method = "cosine")
        result_sim <- 1/t
      } else if (method == "pearson"){
        result_sim <- cor(t(combined_matrix1), t(combined_matrix2), method = "pearson")
      } else if (method == "spearman"){
        result_sim <- cor(t(combined_matrix1), t(combined_matrix2), method = "spearman")
      }
      
      # Calculate Spearman correlation directly with dense matrices
      #result_sim <- cor(t(combined_matrix1), t(combined_matrix2), method = "spearman")
      
      #skipping this step::::::# After computing the similarity matrix, convert it to a sparse matrix
      #sparse_spearman_sim <- as(spearman_sim, "sparseMatrix")
      
      # Store the result in the list as a sparse matrix
      result_similarity[[paste0("spearman_sim_", i, "_", j)]] <- result_sim#sparse_spearman_sim
    }
  }
  return(result_similarity)
}

#' Clustering
#'
#' @description
#' Clustering spots across samples to identify shared and unique regions.
#' 
#' @details
#' Using MNN function to identify mutual nearest neighbors between each pair of visium samples generating an adjacency matrix.
#' Also identifies physical nearest neighbours for each sample based on Spatial coordinates  generating an adjacency matrix.
#' Combines all these adjacency matrices together and converts to a graph applying louvain clustering.
#' Plot Spatial dimplots of all sampes based on clusters using a colour palette.
#' @param seurat_list list of Seurat objects containing all Visium samples.
#' @param result_similarity a list of similarity matrix between two samples with all possible combinations of pairs.
#' @param pdfSpatialDimplots option to save Spatial dimplot of visium samples with spot cluster labels under specific name, default is NULL and will not save a pdf.
#' @param PhysicalRatio weighting that will be put on physical neighbor edges; default is 0.75
#' @return seurat_list a list of Seurat objects containing all Visium samples, now containing a metadata column with cluster IDs for each spot in each sample.
#' @examples
#' @export
clustering <- function(seurat_list, spearman_similarity, pdfSpatialDimplots = NULL, PhysicalRatio = 0.75){
  # seurat_list <- peprocOut$seurat_list
  # spearman_similarity <- sim
  # pdfSpatialDimplots = NULL
  # PhysicalRatio = 0.75
  
  adj <- list()
  OptValue <- 4.7 #average value of MNN using synthetic data used as a minimum.
  
  #### *****************
  for (i in 1:length(spearman_similarity)) {
    K <- 10
    Optimize <- TRUE
    #K <- 25 #Set the K value perameter
    while(Optimize == TRUE){
      adj[[i]] <- MNN(spearman_similarity[[i]], K) #runs the function above
      if (mean(rowSums(adj[[i]])) >= OptValue){
        Optimize <- FALSE
      } else{
        K <- K + 5
        
      }
    }
  }
  print("K")
  print(K)
  
  # normalize_adj_matrix <- function(adj_matrix) {
  #   row_sums <- rowSums(adj_matrix)  # Compute row sums
  #   row_sums[row_sums == 0] <- 1  # Avoid division by zero
  #   return(sweep(adj_matrix, 1, row_sums, FUN = "/"))  # Proper row-wise division
  # }
  #check: rowSums(A_normalized)
  startTime <- Sys.time()
  normalize_adj_matrix <- function(adj_matrix) {
    row_sums <- rowSums(adj_matrix)
    row_sums[row_sums == 0] <- 1  # Avoid division by zero for rows with all zeros
    return(adj_matrix / row_sums)
  }
  
  # normalize_whole_matrix <- function(sparse_mat, target_sum) {
  #   mat_sum <- sum(sparse_mat)
  #   if (mat_sum == 0) return(sparse_mat)  # Avoid division by zero
  #   return(sparse_mat * (target_sum / mat_sum))
  # }
  
  target_sum <- 1
  # K <- 15 #was 10
  i <- 1
  for (i in 1:length(spearman_similarity)) {
    adj[[i]] <- MNN(spearman_similarity[[i]], K)
    #adj[[i]] <- adj[[i]][5:8, 5:8]
    adj[[i]] <- normalize_adj_matrix(adj[[i]])
    #adj[[i]] <- normalize_whole_matrix(adj[[i]], target_sum)
    adj[[i]] <- as(adj[[i]], "sparseMatrix")
  }
  
  
  ####Chedcking how many rows are identical in spearman similarity matrix:
  #max_sum <- max(rowSums(adj[[1]]))
  #rows_with_max_sum <- which(rowSums(adj[[1]]) == max_sum)
  #spearman_similarity[[1]][813,]
  #top_17_values <- sort( spearman_similarity[[1]][813,], decreasing = TRUE)[1:17]
  
  # normalize_sparse_matrix_to_fixed_sum <- function(sparse_mat, target_sum) {
  #   row_sums <- rowSums(sparse_mat)  # Get current row sums
  #   row_sums[row_sums == 0] <- 1  # avoid dividing by 0
  #   scaling_factors <- target_sum / row_sums  # Compute the same scaling factor for each row
  #   return(sparse_mat * scaling_factors)  # Scale each row
  # }
  
  # normalize_whole_matrix <- function(sparse_mat, target_sum) {
  #   mat_sum <- sum(sparse_mat)
  #   if (mat_sum == 0) return(sparse_mat)  # Avoid division by zero
  #   return(sparse_mat * (target_sum / mat_sum))
  # }
  normalize_whole_matrix <- function(sparse_mat, PhysicalRatio) {
    target_sum <- (length(seurat_list) - 1) * nrow(sparse_mat) * PhysicalRatio # Compute new target sum
    mat_sum <- sum(sparse_mat)  # Compute current total sum
    
    if (mat_sum == 0) return(sparse_mat)  # Avoid division by zero
    
    return(sparse_mat * (target_sum / mat_sum))  # Scale matrix
  }
  
  
  
  target_sum <- length(adj) #* row the physlica distance matrix#length(seurat_list)#length(adj)  # All rows should sum to 10
  
  distance_matrices <- list()
  for (i in 1:length(seurat_list)) {
    
    sparceDistance_matrices <-  get_direct_neighbours2(seurat_list[[i]])
    #sparceDistance_matrices <- sparceDistance_matrices[5:8, 5:8]
    #sparceDistance_matrices <- normalize_sparse_matrix_to_fixed_sum(sparceDistance_matrices, target_sum)
    sparceDistance_matrices <- normalize_whole_matrix(sparceDistance_matrices, PhysicalRatio)
    distance_matrices[[i]] <- as(sparceDistance_matrices, "sparseMatrix") 
  }
  print(PhysicalRatio)
  print(mean(rowSums(adj[[1]])))
  print(mean(rowSums(distance_matrices[[1]])))
  
  # adj <- lapply(adj, fix_matrix)
  # distance_matrices <- lapply(distance_matrices, fix_matrix)
  
  names(adj) <- names(spearman_similarity)
  p <- 1
  for (i in 1:length(distance_matrices)){
    rowout <- NULL
    r <- 1
    for(j in 1:length(distance_matrices)){
      this_mat <- NULL
      if (i == j){
        this_mat <- distance_matrices[[i]]
      } else if (j > i){
        this_mat<- adj[[paste0("spearman_sim_", i, "_", j)]] #flipped?
      } else if (j < i){
        this_mat <- t(adj[[paste0("spearman_sim_", j, "_", i)]]) #flipped?
      }
      if (r == 1){
        rowout <- this_mat
        r <- r + 1
      } else{
        rowout <- cbind(rowout,this_mat)
      }
    }
    if (p == 1){
      out <- rowout
      p <- p+1
    } else{
      out <- rbind(out,rowout)
    }
  }
  
  print(identical(rownames(out), colnames(out)))
  
  network <- graph_from_adjacency_matrix(out, mode="undirected", weighted = TRUE)
  #Check: graph is weighted, keep undirected.undiredcted error: Error in graph.adjacency.sparse(adjmatrix, mode = mode, weighted = weighted,  :
  #Please supply a symmetric matrix if you want to create a weighted graph with mode=UNDIRECTED.
  
  #network <- graph_from_adjacency_matrix(out, mode="directed", weighted = TRUE)
  
  is_weighted(network)  # Should return TRUE
  
  E(network)$weight
  
  # louvain clustering ww weight
  final_cluster <- cluster_louvain(network, weights = E(network)$weight, resolution = 0.7) #0.6
  # print("TESTTT")
  # #Test:
  # # 1) Table of cluster sizes (sorted, easy to eyeball)
  # sz <- sizes(final_cluster)                                # named vector: names are cluster IDs (1..K)
  # size_tbl <- data.frame(
  #   cluster = as.integer(names(sz)),
  #   size    = as.integer(sz)
  # )
  # size_tbl <- size_tbl[order(-size_tbl$size), ]             # sort by size, desc
  # print(size_tbl, row.names = FALSE)
  # 
  # 
  # 
  
  
  ##switching (due to Adj rows and columns bieng wrong for matching to Test 1 and 2 physical distance matrix):
  #final_cluster <- cluster_louvain(network, resolution = 0.8)
  
  slicename <- list()
  for (i in 1:length(seurat_list)){
    slicename[[i]] <- final_cluster$names
    makeMatch <- match(colnames(seurat_list[[i]]), slicename[[i]])
    seurat_list[[i]]@meta.data$LouvainCluster <- final_cluster$membership[makeMatch]
    seurat_list[[i]]@meta.data$newClusters <- as.character(seurat_list[[i]]@meta.data$LouvainCluster)
    print(paste0("analysis:", i))
    print(range(makeMatch))
  }
  
  endTime <- Sys.time()
  GiastTime <- endTime - startTime
  print(length(final_cluster$names))
  
  adj_matrix_names <- names(adj)
  
  for (sim_name in adj_matrix_names) {
    
    # Extract the indices of Seurat objects from the matrix name
    parts <- strsplit(sim_name, "_")[[1]]
    i <- as.numeric(parts[3])  # First Seurat object index
    j <- as.numeric(parts[4])  # Second Seurat object index
    
    # Get the corresponding similarity matrix
    sim_matrix <- adj[[sim_name]]
    
    # Compute row sums and column sums
    row_sums <- rowSums(sim_matrix)  # Row sums (for object i)
    col_sums <- colSums(sim_matrix)  # Column sums (for object j)
    
    # Store row sums in the metadata of the first Seurat object (i)
    seurat_list[[i]]@meta.data[[paste0("sum_", j)]] <- row_sums
    
    # Store column sums in the metadata of the second Seurat object (j)
    seurat_list[[j]]@meta.data[[paste0("sum_", i)]] <- col_sums
  }
  
  # You can inspect the updated metadata in the Seurat objects
  head(seurat_list[[1]]@meta.data)
  head(seurat_list[[2]]@meta.data)
  
  
  for (i in seq_along(seurat_list)) {
    
    # Get the metadata for the current Seurat object
    metadata <- seurat_list[[i]]@meta.data
    
    # Find all columns that start with "sum_" (these are the relevant columns)
    sum_columns <- grep("^sum_", colnames(metadata), value = TRUE)
    
    # Check if there are any sum columns, if not skip to the next object
    if (length(sum_columns) == 0) {
      next
    }
    
    # Subset the metadata to include only the sum columns
    sum_data <- metadata[, sum_columns, drop = FALSE]
    
    # Calculate the maximum value per spot (row) across the sum columns
    max_per_spot <- apply(sum_data, 1, max)
    sum <- apply(sum_data, 1, sum)
    min_values <- apply(sum_data, 1, min)
    mean_values <- apply(sum_data, 1, mean)
    median_values <- apply(sum_data, 1, median)
    
    # Add this information back to the metadata as a new column
    seurat_list[[i]]@meta.data$max_sum_value <- max_per_spot
    seurat_list[[i]]@meta.data$rowsum <- sum
    seurat_list[[i]]@meta.data$min_values <- min_values
    seurat_list[[i]]@meta.data$mean_values <- mean_values
    seurat_list[[i]]@meta.data$median_values <- median_values
  }
  
  myColor <- c(
    "#7FC97F", "#BEAED4", "#FDC086", "#FFFF99", "#386CB0", "#F0027F", "#BF5B17",
    "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D",
    "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00",
    "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#FBB4AE", "#B3CDE3", "#CCEBC5", "#DECBE4",
    "#FED9A6", "#FFFFCC", "#E5D8BD", "#FDDAEC", "#F2F2F2", "#B3E2CD", "#FDCDAC", "#CBD5E8",
    "#F4CAE4", "#E6F5C9", "#FFF2AE", "#F1E2CC", "#CCCCCC", "#E41A1C", "#377EB8", "#4DAF4A",
    "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF", "#66C2A5", "#FC8D62",
    "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#8DD3C7", "#FFFFB3",
    "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5", "#D9D9D9", "#BC80BD",
    "#CCEBC5", "#FFED6F", "#000100", "#c7b6c4", "#d5afa5", "#485021", "#455d14", "#000000",
    "#605857", "#171519", "#234105", "#9e0208", "#a8b6f7", "#f1eacf", "#5f0025", "#004f08",
    "#1a0430", "#8e6833", "#7c83bc", "#6b724f", "#cb4b16", "#8fb2a4", "#819190", "#de6dac",
    "#325955", "#413839", "#645394", "#2a1a0e", "#4a766a", "#9f1f5c", "#48a497", "#a8625d",
    "#5f687b", "#7d8547", "#8c6239", "#3e594c", "#0F9000", "#008600", "#008E0A", "#009613",
    "#009E1D", "#00A627", "#00AE31", "#00B63B", "#00BE45", "#00C64F", "#00CE59", "#00D663",
    "#00DE6D", "#00E677", "#00EE81", "#00F68B", "#00FE95", "#0AFF9E", "#24FFA7", "#3EFFB0",
    "#58FFB9", "#72FFC2", "#8CFFCB", "#A6FFD4", "#C0FFDD", "#DAFFE6", "#F4FFEF", "#FEFFF8",
    "#F9F7FF", "#F4EFFF", "#EFE7FF", "#EADFFF", "#E5D7FF", "#E0CFFF", "#DBC7FF", "#D6BFFF",
    "#D1B7FF", "#CCAFFF", "#C7A7FF", "#C29FFF", "#BD97FF", "#B88FFF", "#B387FF", "#AE7FFF",
    "#A977FF", "#A46FFF", "#9F67FF", "#9A5FFF", "#9557FF", "#904FFF", "#8B47FF", "#863FFF",
    "#8137FF", "#7C2FFF", "#7727FF", "#721FFF", "#6D17FF", "#680FFF", "#6307FF", "#5E00FE",
    "#5900F4", "#5400EA", "#4F00E0", "#4A00D6", "#4500CC", "#4000C2", "#3B00B8", "#3600AE",
    "#3100A4", "#2C009A", "#270090", "#220086", "#1D007C", "#180072", "#130068", "#0E005E",
    "#090054", "#04004A", "#000040", "#00004A", "#000054", "#00005E", "#000068", "#000072",
    "#00007C", "#000086", "#000090", "#00009A", "#0000A4", "#0000AE", "#0000B8", "#0000C2",
    "#0000CC", "#0000D6", "#0000E0", "#0000EA", "#0000F4", "#0000FE", "#0500FF", "#0F00FF",
    "#1900FF", "#2300FF", "#2D00FF", "#3700FF", "#4100FF", "#4B00FF", "#5500FF", "#5F00FF",
    "#6900FF", "#7300FF", "#7D00FF", "#8700FF", "#9100FF", "#9B00FF", "#A500FF", "#AF00FF",
    "#B900FF", "#C300FF", "#CD00FF", "#D700FF", "#E100FF", "#EB00FF", "#F500FF", "#FF00FF",
    "#FF00F5", "#FF00EB", "#FF00E1", "#FF00D7", "#FF00CD", "#FF00C3", "#FF00B9", "#FF00AF",
    "#FF00A5", "#FF009B", "#FF0091", "#FF0087", "#FF007D", "#FF0073", "#FF0069", "#FF005F",
    "#FF0055", "#FF004B", "#FF0041", "#FF0037", "#FF002D", "#FF0023", "#FF0019", "#FF000F",
    "#FF0005", "#FF0000", "#F50000", "#EB0000", "#E10000", "#D70000", "#CD0000", "#C30000",
    "#B90000", "#AF0000", "#A50000", "#9B0000", "#910000", "#870000", "#7D0000", "#730000",
    "#690000", "#5F0000", "#550000", "#4B0000", "#410000", "#370000", "#2D0000", "#230000",
    "#190000", "#0F0000", "#050000"
  )
  
  
  
  unique_clusters <- list()
  
  # Loop through each Seurat object to extract unique clusters
  for (i in seq_along(seurat_list)) {
    # Extract the metadata
    unique_clusters[[i]] <- seurat_list[[i]]@meta.data$newClusters
  }
  
  # combine all unique clusters across all objects:
  all_unique_clusters <- unique(unlist(unique_clusters))
  print("All unique clusters across all objects:")
  print(all_unique_clusters)
  
  # Check if there are enough colors in the palette
  if (length(all_unique_clusters) > length(myColor)) {
    stop("Not enough colors in the palette for the number of unique clusters.")
  }
  # Create a named vector to map clusters to colors
  cluster_colors <- setNames(myColor[1:length(all_unique_clusters)], all_unique_clusters)
  
  # Apply the colors to each slice
  for (i in seq_along(seurat_list)) {
    seurat_list[[i]]@meta.data$color <- cluster_colors[seurat_list[[i]]@meta.data$newClusters]
    seurat_list[[i]]@meta.data$newClusters[seurat_list[[i]]@meta.data$rowsum<0] <- paste0("nolandmarks", i ) #was: 3
    Idents(seurat_list[[i]]) <- seurat_list[[i]]@meta.data$newClusters
  }
  # Use SpatialDimPlot with the color palette
  if (!is.null(pdfSpatialDimplots)){
    #pdf(paste0("", i ,".pdf"))
    for (i in seq_along(seurat_list)) {
      pdf(paste0("pdfSpatialDimplotsJuly", i ,".pdf"))
      print(SpatialDimPlot(seurat_list[[i]], cols = cluster_colors) + ggtitle(paste0("Liver Slice", i)))
      #print(SpatialDimPlot(seurat_list[[i]]))
      dev.off()
    }
  }
  
  results <- list(seurat_list = seurat_list, myColor = myColor)
  return(results)
}

#' Calculate relative distances
#'
#' @description
#' Calculates relative distances between samples 
#' 
#' @details
#' @param seur_obj Seurat object.
#' @param cluster_column Metadata column name that contains clusters
#' @param landmark_column_name Metadata column name that contains clusters
#' @param landmark_clusters list of landmark cluster labels.
#' @return A list containing two items:
calculate_relative_distances <- function(seur_obj, cluster_column, landmark_column_name, landmark_clusters) {
  # first calculate all pairwise distances
  physical_distances <- as.matrix(dist(seur_obj@images$slice1@coordinates[,2:3]))
  
  adjacency_matrix <- get_direct_neighbours2(seur_obj)
  
  # now calculate distance from each spot to the closest spot of each landmark cluster
  spot2landmarks <- matrix(-1, nrow=nrow(physical_distances), ncol=length(landmark_clusters))
  for (i in 1:length(landmark_clusters)) {
    c <- landmark_clusters[i]
    landmark_spots <- rownames(seur_obj@meta.data)[seur_obj@meta.data[,landmark_column_name]==c]
    if (length(landmark_spots) == 0) {stop(paste("Error: cluster", c, "contains no cells."))}
    if (length(landmark_spots) > 1) {
      # Filter landmark spots to those with at least one adjacent spot in the same cluster
      adjacent_landmark_spots <- landmark_spots[apply(adjacency_matrix[landmark_spots, landmark_spots], 1, sum) > 0]
      if (length(adjacent_landmark_spots) > 1) {
        closest_distance <- apply(physical_distances[, colnames(physical_distances) %in% adjacent_landmark_spots], 1, min)
      } else if (length(adjacent_landmark_spots) == 1) {
        closest_distance <- physical_distances[, colnames(physical_distances) == adjacent_landmark_spots]
      } else{
        closest_distance <- apply(physical_distances[,colnames(physical_distances) %in% landmark_spots], 1, min)
      }
    } else {
      closest_distance <- physical_distances[,colnames(physical_distances) == landmark_spots]
    }
    if (is.matrix(closest_distance)) {
      warning("Warning:Closest Distance is a Matrix??? This should never happen...")
      closest_distance <- as.vector(closest_distance)
    }
    spot2landmarks[,i] <- closest_distance
  }
  if (is.null(nrow(spot2landmarks))) {
    stop("Error: spot2landmarks is not a matrix when it should be.")
  }
  if (nrow(spot2landmarks) != length(rownames(physical_distances))) {
    stop("Error:Mismatch in number of rows between spot2landmarks and physical_distances rownames")
  }
  if (ncol(spot2landmarks) != length(landmark_clusters)) {
    stop("Error:Mismatch in number of columns between spot2landmarks and landmark_clusters")
  }
  rownames(spot2landmarks) <- rownames(physical_distances)
  colnames(spot2landmarks) <- landmark_clusters
  return(spot2landmarks)
}
my_colMeans <- function(x) {
  if (!is.null(nrow(x))) {
    if (nrow(x) > 1) {
      return(Matrix::colMeans(x))
    }
  }
  return(x);
}
my_colSums <- function(x) {
  if (!is.null(nrow(x))) {
    if (nrow(x) > 1) {
      return(Matrix::colSums(x))
    }
  }
  return(x);
}
my_colVVars <- function(x) {
  if (!is.null(nrow(x))) {
    if (nrow(x) > 1) {
      return(matrixStats::colVars(x))
    }
  }
  return(rep(0, length(x))); # Cannot calculate variance if only 1 value
}


#' grouping and column means
#'
#' @description
#' performance various types of calculatetions based on peramters input
#' 
#' @details
#' Calculates either the mean, sum or vasriance of a matrix based on groups assigned
#' @param MAT matrix to perform calculations on.
#' @param group_labs grouping peramters
#' @param type type of calculation to conduct; mean, sum or variance
#' @param max.term.size pathways must have fewer than this number of genes to be tested.
#' @param seed random seed that will be set at the start of this function, this ensure complete reproducibility.
#' @param nperm the number of permutations used to estimate p-values, it is recommended to use at least 30,000 to ensure reproducible results.
#' @return returns either a vector or value.
group_colmeans <- function(MAT, group_labs, type=c("mean", "sum", "var")) {
  require(matrixStats)
  d <- split(seq(nrow(MAT)), group_labs);
  if (type[1] == "mean") {
    if (ncol(MAT) > 1) {
      print("1")
      mus <- t(sapply(d, function(group) my_colMeans(MAT[group,])))
    } else {
      mus <- sapply(d, function(group) mean(MAT[group,])) # if ncol is just 1, then colMeans is just the mean
      print("2")
    }
  } else if (type[1] == "sum") {
    if (ncol(MAT) > 1) {
      mus <- t(sapply(d, function(group) my_colSums(MAT[group,])))
    } else {
      mus <- sapply(d, function(group) sum(MAT[group,])) # if ncol is just 1, then colSums is just the sum
    }
  } else if (type[1] == "var") {
    if (ncol(MAT) > 1) {
      mus <- t(sapply(d, function(group) my_colVVars(MAT[group,])))
    } else {
      mus <- sapply(d, function(group) {
        # if ncol is just 1, then colVars is just the variance
        if(length(group) > 1) {
          var(MAT[group,]) 
        } else {
          return(0)
        }})
    }
  }
  return(mus);
}






#' calculate change in postion
#'
#' @description
#' statistical analysis for ALL spots between 2 samples
#' 
#' @details
#' Calculates either the mean, sum or vasriance of a matrix based on groups assigned
#' @param seur_obj1 Seurat object for slice1
#' @param seur_obj2 Seurat object for slice2
#' @param cluster_column1 name of the metadata column for seur_obj1 containing the clusters of interest
#' @param cluster_column2 name of the metadata column for seur_obj2 containing the clusters of interest
#' @param landmark_column_name names of the metadata column found in both seur_obj1 and seur_obj2 containing the landmark_clusters. This can be the same as the cluster_column.
#' @param landmark_clusters names of the clusters found in the landmark_column to use as landmarks
#' @return a list of 4 matrices between shared clusters for both slices containing distance values between them (total of 2), welch t value and another p values.
calculate_change_in_postion <- function(seur_obj1, seur_obj2, cluster_column1, cluster_column2, landmark_column_name, landmark_clusters){
  # source cluster = distance from this cluster to other clusters, means and vars are calculated across all spots in this cluster, degrees of freedom are calculated based on the number of cells in this cluster
  # target cluster = distance to this cluster, means and variances are calculated for each of these clusters.
  
  # Error Catching
  if (length(unique(seur_obj1@meta.data[,cluster_column1]))==1) {stop("Error: Seurat1 only has 1 cluster.")}
  if (length(unique(seur_obj2@meta.data[,cluster_column2]))==1) {stop("Error: Seurat2 only has 1 cluster.")}
  
  # calculate the distance from each spot in each slice to each of the landmarks (closest point)
  spot2landmarks1 <- calculate_relative_distances(seur_obj1, cluster_column1, landmark_column_name, landmark_clusters) # rows = spots of seur1, columns = landmarks
  spot2landmarks2 <- calculate_relative_distances(seur_obj2, cluster_column2, landmark_column_name, landmark_clusters) # rows = spots of seur2, columns = landmarks
  
  # calculate summary statistics for the distance of each cluster in seur_obj1 to each of the landmarks
  mus1 <- group_colmeans(spot2landmarks1, seur_obj1@meta.data[,cluster_column1], type="mean") # rows = clusters seur1, cols = landmarks
  vars1 <- group_colmeans(spot2landmarks1, seur_obj1@meta.data[,cluster_column1], type="var") # rows = clusters seur1, cols = landmarks
  ns1 <- c(table(seur_obj1@meta.data[,cluster_column1])) # Number of cells in each cluster of seur1 # "c(" converts this into a vector rather than a table while keeping the cluster names.
  
  out1 <- cbind(mus1, vars1, ns1); # rows = clusters of seur1, columns = means(ncol=landmarks), vars(ncol=landmarks), ns
  if (is.null(nrow(out1))) {
    warning("Warning: out1 is not a matrix when it should be one - Fixing.")
    out1 <- matrix(out1, nrow=1)
  }
  colnames(out1) <- c(paste("mus",landmark_clusters, sep="_"), paste("var",landmark_clusters, sep="_"), "n_cells")
  
  # calculate summary statistics for the distance of each cluster in seur_obj2 to each of the landmarks			
  mus2 <- group_colmeans(spot2landmarks2, seur_obj2@meta.data[,cluster_column2], type="mean") # rows = clusters seur2, cols = landmarks
  vars2 <- group_colmeans(spot2landmarks2, seur_obj2@meta.data[,cluster_column2], type="var") # rows = clusters seur2, cols = landmarks
  ns2 <- c(table(seur_obj2@meta.data[,cluster_column2])) # Number of cells in each cluster of seur2 # "c(" converts this into a vector rather than a table while keeping the cluster names.
  out2 <- cbind(mus2, vars2, ns2);
  if (is.null(nrow(out2))) {
    warning("Warning: out2 is not a matrix when it should be one  - Fixing.")
    out2 <- matrix(out2, nrow=1)
  }
  colnames(out2) <- c(paste("mus",landmark_clusters, sep="_"), paste("var",landmark_clusters, sep="_"), "n_cells")
  
  # identify clusters shared between seur_obj1 and seur_obj2 - we can only do the test for these
  common_clusters <- intersect(rownames(out1), rownames(out2)) # clusters of seur1 that are also clusters of seur2
  vars1[vars1==0] <- 0.001; vars2[vars2==0] <- 0.001; # avoid Divided by 0 errors
  
  # Manually calculate T-test from : https://en.wikipedia.org/wiki/Student%27s_t-test
  # vars1[,common_clusters] -> rows = target cluster, columns = source cluster
  # t(vars1) -> rows = source cluster, columns = target cluster
  
  # when we multiply / divide a matrix by a vector, we multiply/divide row 1 (matrix) by value 1 (vector)
  # t(vars1)*ns1 + t(vars2)*ns2 = matrix rows = source cluster, columns = target cluster
  
  # unequal sample sizes but similar variances
  
  if (is.null(nrow(vars1))) {
    warning("Warning: vars1 is not a matrix when it should be - Fixing.")
    tmp <- names(vars1)
    vars1 <- matrix(vars1, ncol=1)
    rownames(vars1) <- tmp
    colnames(vars1) <- landmark_clusters
  }
  if (is.null(nrow(mus1))) {
    warning("Warning: mus1 is not a matrix when it should be - Fixing.")
    tmp <- names(mus1)
    mus1 <- matrix(mus1, ncol=1)
    rownames(mus1) <- tmp
    colnames(mus1) <- landmark_clusters
  }
  if (is.null(nrow(mus2))) {
    warning("Warning: mus2 is not a matrix when it should be - Fixing.")
    tmp <- names(mus2)
    mus2 <- matrix(mus2, ncol=1)
    rownames(mus2) <- tmp
    colnames(mus2) <- landmark_clusters
  }
  if (is.null(nrow(vars2))) {
    warning("Warning: vars2 is not a matrix when it should be - Fixing.")
    tmp <- names(vars2)
    vars2 <- matrix(vars2, ncol=1)
    rownames(vars2) <- tmp
    colnames(vars2) <- landmark_clusters
  }
  S_delta1 <- vars1[common_clusters,]/as.vector(ns1[common_clusters]) # matrix: rows = seur1,  columns = landmarks
  S_delta2 <- vars2[common_clusters,]/as.vector(ns2[common_clusters]) # matrix: rows = seur2, columns = landmarks
  S_delta <- sqrt(S_delta1+S_delta2)
  
  Welch_T_value <- (mus1[common_clusters,] - mus2[common_clusters,])/S_delta
  df_numerator <- (S_delta1+S_delta2)^2 
  df_denominator1 <- (vars1[common_clusters,]/ns1[common_clusters])^2/(ns1[common_clusters]-1)
  df_denominator2 <- (vars2[common_clusters,]/ns2[common_clusters])^2/(ns2[common_clusters]-1)
  deg_freedom <- df_numerator/(df_denominator1 + df_denominator2) # different for each individual test
  
  #Sp_denominator <- ns1[common_clusters]+ns2[common_clusters]-2 # this depends only on the source cluster, not the target cluster
  #Sp <- sqrt(Sp_numerator/Sp_denominator) # matrix, rows = source cluster, columns = target cluster
  
  # Let's use Welch's t-test instead! Doesn't assume similar variances!
  #Sp_numerator <- t(vars1[,common_clusters])*as.vector(ns1[common_clusters]-1) + t(vars2[,common_clusters])*as.vector(ns2[common_clusters]-1) # matrix: rows = source cluster, columns = target cluster
  #Sp_denominator <- ns1[common_clusters]+ns2[common_clusters]-2 # this depends only on the source cluster, not the target cluster
  #Sp <- sqrt(Sp_numerator/Sp_denominator) # matrix, rows = source cluster, columns = target cluster
  
  #err_factor <- sqrt(1/as.vector(ns1[common_clusters])+1/as.vector(ns2[common_clusters]))
  #deg_freedom <- (as.vector(ns1[common_clusters])+as.vector(ns2[common_clusters])-2)
  
  #T_value <- t(mus1[,common_clusters]-mus2[,common_clusters])/(Sp*err_factor)
  
  # use "pt" function to translate T-values into p-values.
  p_value <- Welch_T_value; # rows = source, columns = target
  if (is.null(nrow(Welch_T_value))) {
    warning("Warning: Welch_T_value is not a matrix when it should be - Compensating.")
    for (i in 1:length(Welch_T_value)) {
      p <- pt( abs(Welch_T_value[i]), df=deg_freedom[i], lower.tail=FALSE)*2
      p_value[i] <- p
    }
    
  } else {
    
    for (i in 1:nrow(Welch_T_value)) {
      for(j in 1:ncol(Welch_T_value)) {
        p <- pt( abs(Welch_T_value[i,j]), df=deg_freedom[i,j], lower.tail=FALSE)
        p_value[i,j] <- p
      }
    }
  }
  # return results
  return(list(cluster2landmarks1=out1, cluster2landmarks2=out2, T_values=Welch_T_value, p_values=p_value))
}




#' Calculate change in postion across conditions
#' @description
#' statistical analysis for grouped spatial transcriptomics samples between 2 conditions
#' 
#' @details
#' Calculates either the mean, sum or vasriance of a matrix based on groups assigned
#' @param seurat_list matrix to perform calculations on.
#' @param ConditionsVector vector labeling the condition of each sample (same size as seurat list)
#' @param cluster_column name of the metadata column for seur_obj2 containing the clusters of interest
#' @param landmark_column_name names of the metadata column found in both seur_obj1 and seur_obj2 containing the landmark_clusters. This can be the same as the cluster_column.
#' @param landmark_clusters names of the clusters found in the landmark_column to use as landmarks
#' @return a list of 4 matrices between shared clusters for both conditions containing distance values between them (total of 2), welch t value and another p values.
calculate_change_in_postion_across_conditions <- function(seurat_list,ConditionsVector,cluster_column,landmark_column_name,landmark_clusters){
  # -- Error Catching --
  for (i in seq_along(seurat_list)){  # fix the loop here
    if (length(unique(seurat_list[[i]]@meta.data[, cluster_column])) == 1) {
      stop(paste0("Error: Seurat object ", i, " only has 1 cluster."))
    }
  }
  
  # -- Calculate distances and group means for each slice --
  spot2landmarks <- list()
  mus <- list()
  for (i in seq_along(seurat_list)){
    spot2landmarks[[i]] <- calculate_relative_distances(
      seurat_list[[i]],
      cluster_column,
      landmark_column_name,
      landmark_clusters
    )
    # Group means of distances by cluster
    mus[[i]] <- group_colmeans(
      spot2landmarks[[i]],
      seurat_list[[i]]@meta.data[, cluster_column],
      type="mean"
    )
  }
  
  # -- Identify which slices belong to each condition --
  unique_conditions <- unique(ConditionsVector)
  condition_groups <- lapply(unique_conditions, function(cond) {
    which(ConditionsVector == cond)
  })
  names(condition_groups) <- unique_conditions
  
  # -- Align row/column names in 'mus' so they match (common_names) --
  for (i in seq_along(mus)) {
    mat <- mus[[i]]
    common_names <- intersect(rownames(mat), colnames(mat))
    mus[[i]] <- mat[common_names, common_names, drop = FALSE]
  }
  
  # -- Compute mean and variance across slices for each condition --
  mean_matrix_list <- list()
  variance_matrix_list <- list()
  numberofsamples <- list()
  
  # Loop over conditions and compute (1) mean matrix, (2) variance matrix
  for (k in seq_along(condition_groups)){
    idx <- condition_groups[[k]]
    
    # Reinitialize to zero for this condition
    tmp_mean <- matrix(0, nrow = nrow(mus[[1]]), ncol = ncol(mus[[1]]),
                       dimnames = dimnames(mus[[1]]))
    
    # Sum up all slices that belong to this condition
    for (i in idx) {
      tmp_mean <- tmp_mean + mus[[i]]
    }
    current_mean <- tmp_mean / length(idx)
    mean_matrix_list[[k]] <- current_mean
    
    # Compute variance
    tmp_var <- matrix(0, nrow = nrow(mus[[1]]), ncol = ncol(mus[[1]]),
                      dimnames = dimnames(mus[[1]]))
    for (i in idx) {
      tmp_var <- tmp_var + (mus[[i]] - current_mean)^2
    }
    current_variance <- tmp_var / length(idx)
    variance_matrix_list[[k]] <- current_variance
    
    # Store sample size
    numberofsamples[[k]] <- length(idx)
  }
  
  # For simplicity, assume we only want to compare the first two conditions
  mus1 <- mean_matrix_list[[1]]
  mus2 <- mean_matrix_list[[2]]
  vars1 <- variance_matrix_list[[1]]
  vars2 <- variance_matrix_list[[2]]
  ns1  <- numberofsamples[[1]]
  ns2  <- numberofsamples[[2]]
  
  # Avoid zero variance
  vars1[vars1 == 0] <- 0.001
  vars2[vars2 == 0] <- 0.001
  
  # -- Welch's t-test manual calculation --
  common_clusters <- intersect(rownames(mus1), rownames(mus2))
  
  # S_delta is the denominator for the T value
  S_delta1 <- vars1[common_clusters, ] / ns1
  S_delta2 <- vars2[common_clusters, ] / ns2
  S_delta  <- sqrt(S_delta1 + S_delta2)
  
  Welch_T_value <- (mus1[common_clusters, ] - mus2[common_clusters, ]) / S_delta
  
  # Degrees of freedom
  df_numerator <- (S_delta1 + S_delta2)^2
  df_denominator1 <- (vars1[common_clusters, ] / ns1)^2 / (ns1 - 1)
  df_denominator2 <- (vars2[common_clusters, ] / ns2)^2 / (ns2 - 1)
  deg_freedom <- df_numerator / (df_denominator1 + df_denominator2)
  
  # P-values (two-sided)
  p_value <- Welch_T_value
  for (i in 1:nrow(Welch_T_value)) {
    for (j in 1:ncol(Welch_T_value)) {
      p_value[i, j] <- 2 * pt(abs(Welch_T_value[i,j]),
                              df = deg_freedom[i,j],
                              lower.tail = FALSE)
    }
  }
  
  return(list(condition_mean_1 = mus1,condition_mean_2 = mus2,T_values= Welch_T_value,p_values= p_value))
}



#' distance Measurement
#'
#' @description
#' decides what type of statistical analysis to conduct based on content of seurat list and ensures correct formats.
#' 
#' @param seurat_list list of spatial transcriptomic samples
#' @param ConditionsVector Vector of same sized to seurat list to assign any potential conditions
#' @param myColor Custom Colour pallete for clear visuals
#' @return corresponding proper statistical analysis based on input (different functions) 
distanceMeasurement <- function(seurat_list, ConditionsVector, myColor){
  
  # Initialize an empty list to store groups of indices for each unique condition
  condition_groups <- list()
  unique_conditions <- unique(ConditionsVector)
  # Loop through each unique condition and find where it appears in the conditions vector
  for (cond in unique_conditions) {
    # Find indices where the condition appears (no need to know the names)
    indices <- which(ConditionsVector == cond)
    
    # Store the indices in the condition_groups list
    condition_groups[[cond]] <- indices
  }
  
  
  if (length(ConditionsVector) != length(seurat_list)) {
    print(length(ConditionsVector) )
    print(length(seurat_list))
    stop("Error: The length of the conditions vector does not match the number of Seurat objects in the list.")
  } else if (length(seurat_list) < 2){
    stop("Error: Atleast two Seurat objects are required.")
  } else if (length(seurat_list) == 2){
    seur_obj1 <- seurat_list[[1]]
    seur_obj2 <- seurat_list[[2]]
    cluster_column1 <- "newClusters"
    cluster_column2 <- "newClusters"
    landmark_column_name <- "newClusters"
    unique <- unique(seurat_list[[1]]@meta.data$newClusters)
    unique2 <- unique(seurat_list[[2]]@meta.data$newClusters)
    sharedCluster <- intersect(unique, unique2)
    landmark_clusters <- sharedCluster
    landmark_clustersOrig <- sharedCluster
    tool_shared_cluster<- sharedCluster
    test123 <- calculate_change_in_postion(seur_obj1, seur_obj2, cluster_column1, cluster_column2, landmark_column_name, landmark_clusters)
    distanceOut1 <- test123
    
    return(test123)
    
  } else if ((length(seurat_list) > 2) && (all(ConditionsVector == ConditionsVector[1]))){
    distanceOut <- list()
    l <- 1
    #warning("Warning: pairwise heatmaps will be generated across all samples.")
    for (i in 1:(length(seurat_list) - 1)) {
      
      for (j in (i + 1):length(seurat_list)) {
        seur_obj1 <- seurat_list[[i]]
        seur_obj2 <- seurat_list[[j]]
        cluster_column1 <- "newClusters"
        cluster_column2 <- "newClusters"
        landmark_column_name <- "newClusters"
        unique <- unique(seurat_list[[i]]@meta.data$newClusters)
        unique2 <- unique(seurat_list[[j]]@meta.data$newClusters)
        sharedCluster <- intersect(unique, unique2)
        landmark_clusters <- sharedCluster
        landmark_clustersOrig <- sharedCluster
        tool_shared_cluster<- sharedCluster
        test123 <- calculate_change_in_postion(seur_obj1, seur_obj2, cluster_column1, cluster_column2, landmark_column_name, landmark_clusters)
        distanceOut[[l]] <- test123
        l <- l + 1
      }
    }
  } else if ((length(seurat_list) > 2) && (length(condition_groups) == 2 )){
    print("condition 0!")
    cluster_column <- "newClusters"
    landmark_column_name <- "newClusters"
    cluster_list <- list()
    for (i in seq_along(seurat_list)) {
      # Assuming clusters are stored in the 'seurat_clusters' column in the meta.data
      clusters <- seurat_list[[i]]@meta.data$newClusters
      
      # Store unique clusters for the current Seurat object
      cluster_list[[i]] <- unique(clusters)
    }
    
    # Find the intersection of clusters across all Seurat objects
    landmark_clusters <- Reduce(intersect, cluster_list)
    
    print("condition 1!")
    print(cluster_column)
    print(landmark_column_name)
    print(landmark_clusters)
    test <- calculate_change_in_postion_across_conditions(seurat_list, ConditionsVector, cluster_column, landmark_column_name, landmark_clusters)
    
    #printing:
    list_str <- capture.output(print(test))
    
    # Write to a text file
    write(list_str, file = paste0("distanceinfo-2.txt"))
    
    ###test
    
    
    # print("condition 0!")
    # cluster_column <- "type"
    # landmark_column_name <- "type"
    # cluster_list <- list()
    # for (i in seq_along(seurat_list)) {
    #   # Assuming clusters are stored in the 'seurat_clusters' column in the meta.data
    #   clusters <- seurat_list[[i]]@meta.data$type
    # 
    #   # Store unique clusters for the current Seurat object
    #   cluster_list[[i]] <- unique(clusters)
    # }
    # 
    # # Find the intersection of clusters across all Seurat objects
    # landmark_clusters <- Reduce(intersect, cluster_list)
    # test <- calculate_change_in_postion_across_conditions(seurat_list, ConditionsVector, cluster_column, landmark_column_name, landmark_clusters)
    # 
    # #printing:
    # list_str <- capture.output(print(test))
    # 
    # # Write to a text file
    # write(list_str, file = paste0("distanceinfo-2.txt"))
    return(test)
  }
  ## more than two conditions.......
}

# distanceMeasurementType <- function(seurat_list, heatmapPlot = TRUE){
#
# }





#' Distance Heatmap
#'
#' @description
#' Visualizes relative distance and significance statistical information into a heatmap
#' 
#' @param test sample
#' @param seurat_list list of spatial transcriptomic samples
#' @param myColor Custom Colour pallete for clear visuals
#' @return heatmap printed to a custom name pdf
distanceHeatmapPlot <- function(test, seurat_list, color_palette, pdfheatmapPlot = "DistanceHeatmap.pdf"){
  
  
  Dmatrix1 <- t(test[[1]])
  matched_cols <- colnames(Dmatrix1) %in% rownames(Dmatrix1)
  subset_Dmatrix1 <- Dmatrix1[rownames(Dmatrix1), matched_cols]
  subset_Dmatrix1<- subset_Dmatrix1[, rownames(subset_Dmatrix1)]
  
  Dmatrix2 <- t(test[[2]])
  matched_cols <- colnames(Dmatrix2) %in% rownames(Dmatrix2)
  subset_Dmatrix2 <- Dmatrix2[rownames(Dmatrix2), matched_cols]
  subset_Dmatrix2 <- subset_Dmatrix2[, rownames(subset_Dmatrix2)]
  
  difference_matrix <- subset_Dmatrix2 - subset_Dmatrix1
  
  
  ### significance matrix
  
  p_value_matrix <- test[[4]]
  
  p_value_matrix <- p_value_matrix[rownames(subset_Dmatrix2), colnames(subset_Dmatrix2)]
  
  
  signif_matrix <- matrix("", nrow = nrow(p_value_matrix), ncol = ncol(p_value_matrix))
  signif_matrix[p_value_matrix < 0.05] <- "*"
  signif_matrix[p_value_matrix < 0.01] <- "**"
  signif_matrix[p_value_matrix < 0.001] <- "***"
  rownames(signif_matrix) <- rownames(p_value_matrix)
  colnames(signif_matrix) <- colnames(p_value_matrix)
  
  ###
  
  # Define colors for the annotations
  
  # Identify used cluster names
  used_clusters <- union(rownames(subset_Dmatrix1), colnames(subset_Dmatrix2))
  
  # Filter the color palette to include only used clusters
  filtered_color_palette <- color_palette[used_clusters]
  
  annotation <- data.frame(Slice1 = factor(rownames(subset_Dmatrix1), levels = names(color_palette)))
  rownames(annotation) <- rownames(subset_Dmatrix1)
  
  annotation2 <- data.frame(Slice2 = factor(rownames(subset_Dmatrix2), levels = names(color_palette)))
  rownames(annotation2) <- rownames(subset_Dmatrix2)
  
  ann_colors <- list(
    Slice1 = filtered_color_palette,
    Slice2 = filtered_color_palette
  )
  
  
  library(pheatmap)
  # Generate the heatmap with p-values annotation and unified cluster annotations
  pdf (paste0("CustomName-", pdfheatmapPlot))
  print(pheatmap(difference_matrix,
                 cluster_rows = FALSE,
                 cluster_cols = FALSE,
                 display_numbers = signif_matrix,
                 number_color = "white",
                 fontsize_number = 10,
                 main = "Distance between landmarks",
                 color = colorRampPalette(c("red", "blue"))(50),
                 annotation_row = annotation2,
                 annotation_col = annotation,
                 annotation_colors = ann_colors, annotation_legend = TRUE))
  dev.off()
  
  
  
}




#'  helper: build one global named colour map
#'
#' @description
#' Uses the union of all identity levels across seurat_list.
#' if levels look numeric, they’re sorted numerically so "0","1","2",... map to myCols[1], myCols[2], myCols[3], ...
#'  
#' @param seurat_list list of spatial transcriptomic samples
#' @param myColor Custom Colour pallete for clear visuals
#' @return sort clusters to custom color pallete

build_cluster_colors <- function(seurat_list, myCols) {
  stopifnot(is.list(seurat_list), is.character(myCols), length(myCols) > 0)
  
  # collect all levels across objects (as characters)
  all_levels <- unique(unlist(lapply(seurat_list, function(o) levels(Seurat::Idents(o)))))
  if (length(all_levels) == 0L) {
    stop("No cluster identities found in seurat_list.")
  }
  
  # try to detect numeric-looking labels and sort numerically if possible
  nums <- suppressWarnings(as.integer(sub(".*?(\\d+)\\s*$", "\\1", all_levels)))
  if (!anyNA(nums) && length(nums) == length(all_levels)) {
    ord <- order(nums)              # numeric order (0,1,2,...)
    all_levels <- all_levels[ord]
  } else {
    # otherwise keep discovered order; you can switch to sort(all_levels) if preferred
    all_levels <- all_levels
  }
  
  if (length(myCols) < length(all_levels)) {
    stop(sprintf("Palette has %d colours but %d cluster levels were found.",
                 length(myCols), length(all_levels)))
  }
  
  # EXACT pattern you like:
  # cluster_colors <- setNames(myCols[1:length(cluster_levels)], cluster_levels)
  cluster_colors <- stats::setNames(myCols[seq_along(all_levels)], all_levels)
  return(cluster_colors)
}
#spatial plots: use the same named map everywhere
plotSeuratListWithPalette <- function(seurat_list, myCols, filename = "Seurat1.pdf") {
  cluster_colors <- build_cluster_colors(seurat_list, myCols)
  
  grDevices::pdf(filename)
  on.exit({ if (!is.null(dev.list())) grDevices::dev.off() }, add = TRUE)
  
  for (i in seq_along(seurat_list)) {
    obj <- seurat_list[[i]]
    lev <- levels(Seurat::Idents(obj))
    if (length(lev) == 0L) {
      warning(sprintf("Object %d has no identity levels; skipping.", i))
      next
    }
    
    # pass the full named vector; Seurat/ggplot will use the names that match 'lev'
    p_list <- Seurat::SpatialDimPlot(obj, combine = FALSE, cols = cluster_colors)
    for (p in p_list) print(p)
  }
  
  invisible(invisible(NULL))
}



#' Distance Graph Plot
#'
#' @description
#' Visualizes relative distance and significance statistical information into a network/graph
#' 
#' @param test sample
#' @param seurat_list list of spatial transcriptomic samples
#' @param myColor Custom Colour pallete for clear visuals
#' @param min_p_for_edge smallest p value to assign an edge between nodes
#' @param node_threshold size ratio determinant
#' @return graph printed to a custom name pdf
distanceGraphPlot <- function(test, seurat_list, myCols,filename = "distance_network.pdf",min_p_for_edge = 0.05,node_threshold = 10) {
  
  # one global map; the network will subset by names it actually uses
  cluster_colors <- build_cluster_colors(seurat_list, myCols)
  
  # edge heatmap palette (unchanged)
  heat_colours <- grDevices::colorRampPalette(c("red", "blue"))(50)
  
  # --- align matrices ---
  D1 <- t(test[[1]]); D1 <- D1[rownames(D1), colnames(D1)]
  D2 <- t(test[[2]]); D2 <- D2[rownames(D2), colnames(D2)]
  diff_mat <- D2 - D1
  
  pmat <- test[[4]][rownames(D2), colnames(D2)]
  signif_mat <- matrix("", nrow = nrow(pmat), ncol = ncol(pmat), dimnames = dimnames(pmat))
  signif_mat[pmat < 0.05]  <- "*"
  signif_mat[pmat < 0.01]  <- "**"
  signif_mat[pmat < 0.001] <- "***"
  
  used_clusters <- union(rownames(D1), colnames(D2))
  
  # --- edges: two nearest per row ---
  diag(diff_mat) <- NA
  edges_df <- data.frame(from=character(0), to=character(0),
                         value=numeric(0), p=numeric(0), signif=character(0),
                         stringsAsFactors = FALSE)
  for (i in seq_len(nrow(diff_mat))) {
    rn <- rownames(diff_mat)[i]
    rv <- diff_mat[i, ]
    nearest <- utils::head(order(rv, na.last = NA), 2)
    for (j in nearest) {
      cn <- colnames(diff_mat)[j]
      val <- rv[j]
      pp  <- pmat[rn, cn]; if (is.na(pp)) pp <- 1
      edges_df <- rbind(edges_df,
                        data.frame(from = rn, to = cn, value = val, p = pp,
                                   signif = signif_mat[rn, cn],
                                   stringsAsFactors = FALSE))
    }
  }
  # dedupe undirected
  undirected_key <- function(a,b) paste(pmin(a,b), pmax(a,b), sep="||")
  edges_df$key <- with(edges_df, undirected_key(from,to))
  edges_df <- edges_df[!duplicated(edges_df$key), ]
  
  # --- edge colours (value red↔blue + p-based alpha) ---
  vmin <- min(diff_mat, na.rm = TRUE)
  vmax <- max(diff_mat, na.rm = TRUE)
  norm <- if (isTRUE(all.equal(vmin, vmax))) rep(0.5, nrow(edges_df))
  else (edges_df$value - vmin) / (vmax - vmin)
  ci <- pmax(1, pmin(length(heat_colours), round(norm * (length(heat_colours)-1)) + 1))
  base_col <- heat_colours[ci]
  
  a <- edges_df$p; a[!is.finite(a)] <- 1
  alpha <- rep(0.15, length(a)); alpha[a < 0.05] <- 0.50; alpha[a < 0.01] <- 0.75; alpha[a < 0.001] <- 1.0
  blend_with_white <- function(cols, al) {
    m <- grDevices::col2rgb(cols)/255
    al <- pmax(0, pmin(1, al))
    out <- sweep(m, 2, al, `*`) + (1 - rep(al, each=3))
    grDevices::rgb(out[1,], out[2,], out[3,])
  }
  edges_df$colour <- blend_with_white(base_col, alpha)
  
  # --- graph ---
  g <- igraph::graph_from_data_frame(edges_df[, c("from","to")], directed = FALSE,
                                     vertices = data.frame(name = used_clusters, stringsAsFactors = FALSE))
  
  # vertex colours: SUBSET the same named map by vertex names
  v_names <- igraph::V(g)$name
  v_cols  <- unname(cluster_colors[v_names])
  if (anyNA(v_cols)) {
    # if the network includes a label not present in your seurat levels,
    # give it a neutral grey (or handle as you prefer)
    v_cols[is.na(v_cols)] <- "#B3B3B3"
  }
  igraph::V(g)$color       <- v_cols
  igraph::V(g)$frame.color <- "black"
  igraph::V(g)$label       <- sub("^.*?(\\d+)\\s*$", "\\1", v_names)
  
  # edges
  ekey <- undirected_key(igraph::ends(g, igraph::E(g))[,1], igraph::ends(g, igraph::E(g))[,2])
  m    <- match(ekey, edges_df$key)
  igraph::E(g)$color       <- edges_df$colour[m]
  igraph::E(g)$label       <- edges_df$signif[m]
  igraph::E(g)$label.color <- "black"
  igraph::E(g)$label.cex   <- 1.0
  
  # --- draw ---
  draw_colorbar <- function(cols, vmin, vmax, title="Edge difference") {
    usr <- par("usr"); xpd_old <- par("xpd"); par(xpd = NA)
    x0 <- usr[2] + 0.05*(usr[2]-usr[1]); x1 <- usr[2] + 0.10*(usr[2]-usr[1])
    y0 <- usr[3] + 0.10*(usr[4]-usr[3]); y1 <- usr[3] + 0.90*(usr[4]-usr[3])
    n <- length(cols); yy <- seq(y0, y1, length.out = n + 1)
    for (i in 1:n) rect(x0, yy[i], x1, yy[i+1], col = cols[i], border = NA)
    rect(x0, y0, x1, y1, border = "black")
    ticks_y <- c(y0, (y0+y1)/2, y1); ticks_v <- c(vmin, (vmin+vmax)/2, vmax)
    segments(x1, ticks_y, x1 + 0.01*(usr[2]-usr[1]), ticks_y)
    text(x1 + 0.02*(usr[2]-usr[1]), ticks_y, format(ticks_v, digits = 3), adj = 0, cex = 0.8)
    text(x0 + (x1-x0)/2, y1 + 0.05*(usr[4]-usr[3]), title, cex = 0.9, font = 2)
    par(xpd = xpd_old)
  }
  
  grDevices::pdf(filename, width = 7, height = 7)
  on.exit({ if (!is.null(dev.list())) grDevices::dev.off() }, add = TRUE)
  op <- par(mar = c(4, 4, 4, 6)); on.exit(par(op), add = TRUE)
  
  n_nodes <- igraph::vcount(g)
  scale_factor <- if (n_nodes > node_threshold) node_threshold / n_nodes else 1
  vertex_size  <- max(10, 30 * scale_factor)
  layout_fun   <- if (n_nodes > node_threshold) igraph::layout_with_fr(g) else igraph::layout_in_circle(g)
  
  plot(g,
       vertex.size = vertex_size,
       vertex.label.cex = 0.9,
       layout = layout_fun,
       main = "Distance network",
       edge.color = igraph::E(g)$color,
       edge.width = 3,
       edge.label = NA)
  
  #draw_colorbar(heat_colours, vmin, vmax)
  
  #draw_pbar(edges_df$p, title = "p-value (significance)")
  
  ## ===== move legends to PAGE 2 (no helpers) =====
  # open a blank page
  plot.new()
  op2 <- par(mar = c(2, 2, 2, 2)); on.exit(par(op2), add = TRUE)
  
  # work in normalized coordinates
  par(usr = c(0, 1, 0, 1), xpd = NA)
  
  # box coords (left bar = edge diff; right bar = p-value)
  edge_x0 <- 0.20; edge_x1 <- 0.35
  p_x0    <- 0.60; p_x1    <- 0.75
  bar_y0  <- 0.15; bar_y1  <- 0.85
  
  ## ---- LEFT BAR: Edge difference (red -> blue) ----
  edge_cols <- heat_colours  # you already computed this earlier
  n <- length(edge_cols)
  yy <- seq(bar_y0, bar_y1, length.out = n + 1)
  for (i in 1:n) rect(edge_x0, yy[i], edge_x1, yy[i+1], col = edge_cols[i], border = NA)
  rect(edge_x0, bar_y0, edge_x1, bar_y1, border = "black", lwd = 1)
  
  # ticks: vmin, mid, vmax
  edge_ticks_y <- c(bar_y0, (bar_y0 + bar_y1)/2, bar_y1)
  edge_ticks_lab <- c(format(vmin, digits = 3),
                      format((vmin + vmax)/2, digits = 3),
                      format(vmax, digits = 3))
  segments(edge_x1, edge_ticks_y, edge_x1 + 0.01, edge_ticks_y)
  text(edge_x1 + 0.02, edge_ticks_y, edge_ticks_lab, adj = 0, cex = 0.9)
  text((edge_x0 + edge_x1)/2, bar_y1 + 0.05, "Edge difference", cex = 1.0, font = 2)
  
  ## ---- RIGHT BAR: p-value (significance) white -> black, ONLY for p < 0.05 ----
  # get significant p; choose min p for the black end; 0.05 is white
  p_sig <- edges_df$p[is.finite(edges_df$p) & edges_df$p < 0.05]
  p_min <- if (length(p_sig)) max(min(p_sig), .Machine$double.xmin) else 0.001
  p_max <- 0.05
  p_cols <- grDevices::colorRampPalette(c("black","white"))(50)
  
  n2 <- length(p_cols)
  yy2 <- seq(bar_y0, bar_y1, length.out = n2 + 1)
  for (i in 1:n2) rect(p_x0, yy2[i], p_x1, yy2[i+1], col = p_cols[i], border = NA)
  rect(p_x0, bar_y0, p_x1, bar_y1, border = "black", lwd = 1)
  
  # ticks: bottom=min p (black), mid=geometric mean, top=0.05 (white)
  p_ticks_y <- c(bar_y0, (bar_y0 + bar_y1)/2, bar_y1)
  p_mid <- 10^mean(log10(c(p_min, p_max)))
  p_ticks_lab <- c(format(p_min, digits = 2, scientific = TRUE),
                   format(p_mid, digits = 2, scientific = TRUE),
                   "0.05")
  segments(p_x1, p_ticks_y, p_x1 + 0.01, p_ticks_y)
  text(p_x1 + 0.02, p_ticks_y, p_ticks_lab, adj = 0, cex = 0.9)
  text((p_x0 + p_x1)/2, bar_y1 + 0.05, "p-value (significance)", cex = 1.0, font = 2)
  
  # (par and page will close when the device closes as usual)
  ## ===== end PAGE 2 =====
  invisible(NULL)
}


myCols <- c(
  "#7FC97F", "#BEAED4", "#FDC086", "#FFFF99", "#386CB0", "#F0027F", "#BF5B17",
  "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D",
  "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00",
  "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#FBB4AE", "#B3CDE3", "#CCEBC5", "#DECBE4",
  "#FED9A6", "#FFFFCC", "#E5D8BD", "#FDDAEC", "#F2F2F2", "#B3E2CD", "#FDCDAC", "#CBD5E8",
  "#F4CAE4", "#E6F5C9", "#FFF2AE", "#F1E2CC", "#CCCCCC", "#E41A1C", "#377EB8", "#4DAF4A",
  "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF", "#66C2A5", "#FC8D62",
  "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#8DD3C7", "#FFFFB3",
  "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5", "#D9D9D9", "#BC80BD",
  "#CCEBC5", "#FFED6F", "#000100", "#c7b6c4", "#d5afa5", "#485021", "#455d14", "#000000",
  "#605857", "#171519", "#234105", "#9e0208", "#a8b6f7", "#f1eacf", "#5f0025", "#004f08",
  "#1a0430", "#8e6833", "#7c83bc", "#6b724f", "#cb4b16", "#8fb2a4", "#819190", "#de6dac",
  "#325955", "#413839", "#645394", "#2a1a0e", "#4a766a", "#9f1f5c", "#48a497", "#a8625d",
  "#5f687b", "#7d8547", "#8c6239", "#3e594c", "#0F9000", "#008600", "#008E0A", "#009613",
  "#009E1D", "#00A627", "#00AE31", "#00B63B", "#00BE45", "#00C64F", "#00CE59", "#00D663",
  "#00DE6D", "#00E677", "#00EE81", "#00F68B", "#00FE95", "#0AFF9E", "#24FFA7", "#3EFFB0",
  "#58FFB9", "#72FFC2", "#8CFFCB", "#A6FFD4", "#C0FFDD", "#DAFFE6", "#F4FFEF", "#FEFFF8",
  "#F9F7FF", "#F4EFFF", "#EFE7FF", "#EADFFF", "#E5D7FF", "#E0CFFF", "#DBC7FF", "#D6BFFF",
  "#D1B7FF", "#CCAFFF", "#C7A7FF", "#C29FFF", "#BD97FF", "#B88FFF", "#B387FF", "#AE7FFF",
  "#A977FF", "#A46FFF", "#9F67FF", "#9A5FFF", "#9557FF", "#904FFF", "#8B47FF", "#863FFF",
  "#8137FF", "#7C2FFF", "#7727FF", "#721FFF", "#6D17FF", "#680FFF", "#6307FF", "#5E00FE",
  "#5900F4", "#5400EA", "#4F00E0", "#4A00D6", "#4500CC", "#4000C2", "#3B00B8", "#3600AE",
  "#3100A4", "#2C009A", "#270090", "#220086", "#1D007C", "#180072", "#130068", "#0E005E",
  "#090054", "#04004A", "#000040", "#00004A", "#000054", "#00005E", "#000068", "#000072",
  "#00007C", "#000086", "#000090", "#00009A", "#0000A4", "#0000AE", "#0000B8", "#0000C2",
  "#0000CC", "#0000D6", "#0000E0", "#0000EA", "#0000F4", "#0000FE", "#0500FF", "#0F00FF",
  "#1900FF", "#2300FF", "#2D00FF", "#3700FF", "#4100FF", "#4B00FF", "#5500FF", "#5F00FF",
  "#6900FF", "#7300FF", "#7D00FF", "#8700FF", "#9100FF", "#9B00FF", "#A500FF", "#AF00FF",
  "#B900FF", "#C300FF", "#CD00FF", "#D700FF", "#E100FF", "#EB00FF", "#F500FF", "#FF00FF",
  "#FF00F5", "#FF00EB", "#FF00E1", "#FF00D7", "#FF00CD", "#FF00C3", "#FF00B9", "#FF00AF",
  "#FF00A5", "#FF009B", "#FF0091", "#FF0087", "#FF007D", "#FF0073", "#FF0069", "#FF005F",
  "#FF0055", "#FF004B", "#FF0041", "#FF0037", "#FF002D", "#FF0023", "#FF0019", "#FF000F",
  "#FF0005", "#FF0000", "#F50000", "#EB0000", "#E10000", "#D70000", "#CD0000", "#C30000",
  "#B90000", "#AF0000", "#A50000", "#9B0000", "#910000", "#870000", "#7D0000", "#730000",
  "#690000", "#5F0000", "#550000", "#4B0000", "#410000", "#370000", "#2D0000", "#230000",
  "#190000", "#0F0000", "#050000"
)







#assume all same conditions if no vector




#' GIAST - GRAPH BASED INTEGRATION AND ANALYSIS OF SPATIAL TRANSCRIPTOMICS DATA
#' @param seurat_list a list of spatial transcriptomic seurat objects
#' @param ConditionsVector list of the same size as seurat_list with conditions
#' @return clustered list of seurat object and various different outputs into pdfs
GIAST <- function(seurat_list,ConditionsVector){
  peprocOut <- preprocessing(seurat_list, regressMT = FALSE, numberOfPCA = 15) #15
  sim <- similarityMatrix(peprocOut$seurat_list, peprocOut$projected_matrices, method = "spearman")
  seurat_list <- clustering(peprocOut$seurat_list, sim, pdfSpatialDimplots = "test", PhysicalRatio = 0.75)
  test <- distanceMeasurement(seurat_list$seurat_list, ConditionsVector)
  distanceHeatmapPlot(test, seurat_list$seurat_list, myCols)
  distanceGraphPlot(test, seurat_list$seurat_list, myCols)
  
  return(seurat_list)
}


#Template:

Sample1 <- readRDS("Example2distancemeasureSlice1-2.rds")
Sample2 <- readRDS("Example2distancemeasureSlice1-2.rds")
Sample3 <- readRDS("Example2distancemeasureSlice1-2.rds")
Sample4 <- readRDS("Example2distancemeasureSlice2-2.rds")
Sample5 <- readRDS("Example2distancemeasureSlice2-2.rds")
Sample6 <- readRDS("Example2distancemeasureSlice2-2.rds")

seurat_list <- list(Sample1, Sample2, Sample3, Sample4, Sample5 ,Sample6)
ConditionsVector <- c("healthy","healthy","healthy","diseased","diseased", "diseased")

seurat_list <- GIAST(seurat_list, ConditionsVector)
