process SCDBLFINDER {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    tuple val(meta), path(matrix_dir)
    val tool_type
    val doublet_rate
    val clusters
    val aggregate_features
    val n_neighbors
    val training_samples
    val max_depth
    val verbosity
    val output_format

    output:
    tuple val(meta), path("${prefix}_scdblfinder")           , emit: scdblfinder_dir
    tuple val(meta), path("${prefix}_doublet_results.csv")    , emit: doublet_results
    tuple val(meta), path("${prefix}_doublet_summary.txt")    , emit: doublet_summary
    tuple val(meta), path("${prefix}_doublet_plots.pdf")      , emit: doublet_plots
    tuple val(meta), path("${prefix}_filtered_matrix")        , emit: filtered_matrix, optional: true
    tuple val(meta), path("${prefix}_seurat_object.rds")      , emit: seurat_object, optional: true
    path "versions.yml"                                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id

    """
    Rscript <<EOF
library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)
library(ggplot2)
library(dplyr)
library(readr)
library(Matrix)

# Set up logging
log_file <- "${prefix}_scdblfinder_log.txt"
writeLines(paste("Starting scDblFinder for sample:", "${prefix}"), log_file)
writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

# Function to read matrices from different quantification tools
read_quantification_matrices <- function(matrix_dir, tool_type, prefix) {
    writeLines(paste("Reading", tool_type, "matrix from:", matrix_dir), log_file, append = TRUE)
    
    if (tool_type == "cellranger") {
        # CellRanger format
        counts <- Read10X(data.dir = matrix_dir)
        if (is.list(counts)) {
            counts <- counts[[1]]  # Take the first (usually Gene Expression) if multiple modalities
        }
    } else if (tool_type == "starsolo") {
        # STARsolo format - Matrix Market
        matrix_file <- file.path(matrix_dir, "matrix.mtx")
        barcodes_file <- file.path(matrix_dir, "barcodes.tsv")
        features_file <- file.path(matrix_dir, "features.tsv")
        
        # Check alternative file names
        if (!file.exists(matrix_file)) {
            matrix_file <- file.path(matrix_dir, "matrix.mtx.gz")
        }
        if (!file.exists(barcodes_file)) {
            barcodes_file <- file.path(matrix_dir, "barcodes.txt")
        }
        if (!file.exists(features_file)) {
            features_file <- file.path(matrix_dir, "genes.txt")
        }
        
        counts <- readMM(matrix_file)
        barcodes <- readLines(barcodes_file)
        features <- read.table(features_file, sep = "\\t", header = FALSE, stringsAsFactors = FALSE)
        
        if (ncol(features) >= 2) {
            colnames(features) <- c("gene_id", "gene_symbol")
        } else {
            colnames(features) <- c("gene_id")
            features\$gene_symbol <- features\$gene_id
        }
        
        rownames(counts) <- features\$gene_symbol
        colnames(counts) <- barcodes
        counts <- as(counts, "dgCMatrix")
        
    } else if (tool_type == "simpleaf") {
        # Simpleaf format - Alevin output
        matrix_file <- file.path(matrix_dir, "alevin", "quants_mat.mtx")
        barcodes_file <- file.path(matrix_dir, "alevin", "quants_mat_cols.txt")
        features_file <- file.path(matrix_dir, "alevin", "quants_mat_rows.txt")
        
        if (!file.exists(matrix_file)) {
            matrix_file <- file.path(matrix_dir, "alevin", "quants_mat.mtx.gz")
        }
        
        counts <- readMM(matrix_file)
        barcodes <- readLines(barcodes_file)
        features <- readLines(features_file)
        
        rownames(counts) <- features
        colnames(counts) <- barcodes
        counts <- as(counts, "dgCMatrix")
        
    } else if (tool_type == "kallisto") {
        # Kallisto-bustools format - Matrix Market
        matrix_file <- file.path(matrix_dir, "matrix.mtx")
        barcodes_file <- file.path(matrix_dir, "barcodes.txt")
        features_file <- file.path(matrix_dir, "genes.txt")
        
        if (!file.exists(matrix_file)) {
            matrix_file <- file.path(matrix_dir, "matrix.mtx.gz")
        }
        
        counts <- readMM(matrix_file)
        barcodes <- readLines(barcodes_file)
        features <- readLines(features_file)
        
        rownames(counts) <- features
        colnames(counts) <- barcodes
        counts <- as(counts, "dgCMatrix")
    }
    
    writeLines(paste("Matrix dimensions:", nrow(counts), "x", ncol(counts)), log_file, append = TRUE)
    return(counts)
}

# Function to convert Seurat to SingleCellExperiment
seurat_to_sce <- function(seurat_obj) {
    writeLines("Converting Seurat object to SingleCellExperiment...", log_file, append = TRUE)
    
    # Create SingleCellExperiment object
    sce <- as.SingleCellExperiment(seurat_obj)
    
    writeLines(paste("SingleCellExperiment created with", ncol(sce), "cells and", nrow(sce), "genes"), log_file, append = TRUE)
    
    return(sce)
}

# Function to convert SingleCellExperiment back to Seurat
sce_to_seurat <- function(sce, original_seurat_obj) {
    writeLines("Converting SingleCellExperiment back to Seurat...", log_file, append = TRUE)
    
    # Extract doublet information from SCE
    doublet_class <- sce\$scDblFinder.class
    doublet_score <- sce\$scDblFinder.score
    
    # Add to original Seurat object
    original_seurat_obj\$scDblFinder.class <- doublet_class
    original_seurat_obj\$scDblFinder.score <- doublet_score
    
    return(original_seurat_obj)
}

# Function to preprocess Seurat object
preprocess_seurat <- function(counts, prefix) {
    writeLines("Creating and preprocessing Seurat object...", log_file, append = TRUE)
    
    # Create Seurat object
    seurat_obj <- CreateSeuratObject(counts = counts, project = prefix)
    
    # Normalize data
    seurat_obj <- NormalizeData(seurat_obj)
    
    # Find variable features
    seurat_obj <- FindVariableFeatures(seurat_obj)
    
    # Scale data
    seurat_obj <- ScaleData(seurat_obj)
    
    # Run PCA
    seurat_obj <- RunPCA(seurat_obj)
    
    # Run UMAP for visualization
    seurat_obj <- RunUMAP(seurat_obj, dims = 1:30, verbose = FALSE)
    
    writeLines(paste("Seurat object preprocessed with", ncol(seurat_obj), "cells and", nrow(seurat_obj), "genes"), log_file, append = TRUE)
    
    return(seurat_obj)
}

# Function to run scDblFinder
run_scdblfinder <- function(seurat_obj, doublet_rate, clusters, aggregate_features, 
                           n_neighbors, training_samples, max_depth, verbosity) {
    writeLines("Running scDblFinder...", log_file, append = TRUE)
    
    # Convert to SingleCellExperiment
    sce <- seurat_to_sce(seurat_obj)
    
    # Prepare clustering information if available
    clusters_param <- NULL
    if (!is.null(clusters) && clusters != "" && clusters != "none") {
        if (clusters %in% colnames(seurat_obj@meta.data)) {
            clusters_param <- seurat_obj@meta.data[[clusters]]
            writeLines(paste("Using clustering column:", clusters, "with", length(unique(clusters_param)), "clusters"), log_file, append = TRUE)
        } else {
            writeLines(paste("Warning: Clustering column", clusters, "not found. Running without cluster information."), log_file, append = TRUE)
        }
    }
    
    # Prepare parameters
    scdblfinder_params <- list(
        doublet_rate = ${doublet_rate}
    )
    
    if (!is.null(clusters_param)) {
        scdblfinder_params\$clusters <- clusters_param
    }
    
    aggregate_features_val <- "${aggregate_features}"
    if (aggregate_features_val != "" && aggregate_features_val != "none") {
        scdblfinder_params\$aggregateFeatures <- aggregate_features_val
    }
    
    n_neighbors_val <- ${n_neighbors}
    if (!is.null(n_neighbors_val) && n_neighbors_val > 0) {
        scdblfinder_params\$nNeighbors <- n_neighbors_val
    }
    
    training_samples_val <- ${training_samples}
    if (!is.null(training_samples_val) && training_samples_val > 0) {
        scdblfinder_params\$training_samples <- training_samples_val
    }
    
    max_depth_val <- ${max_depth}
    if (!is.null(max_depth_val) && max_depth_val > 0) {
        scdblfinder_params\$max_depth <- max_depth_val
    }
    
    verbosity_val <- ${verbosity}
    if (!is.null(verbosity_val)) {
        scdblfinder_params\$verbosity <- verbosity_val
    }
    
    writeLines(paste("Running scDblFinder with parameters:", paste(names(scdblfinder_params), collapse = ", ")), log_file, append = TRUE)
    
    # Run scDblFinder
    sce <- do.call(scDblFinder, c(list(sce), scdblfinder_params))
    
    # Convert back to Seurat
    seurat_obj <- sce_to_seurat(sce, seurat_obj)
    
    # Count doublets and singlets
    doublet_counts <- table(seurat_obj\$scDblFinder.class)
    writeLines(paste("Doublet detection results:", paste(names(doublet_counts), doublet_counts, collapse = ", ")), log_file, append = TRUE)
    
    return(seurat_obj)
}

# Function to create doublet plots
create_doublet_plots <- function(seurat_obj, prefix) {
    pdf_file <- paste0(prefix, "_doublet_plots.pdf")
    pdf(pdf_file, width = 15, height = 10)
    
    # UMAP plot colored by doublet classification
    if ("umap" %in% names(seurat_obj@reductions)) {
        p1 <- DimPlot(seurat_obj, reduction = "umap", group.by = "scDblFinder.class") +
            labs(title = paste("UMAP - Doublet Classification -", prefix)) +
            scale_color_manual(values = c("singlet" = "gray80", "doublet" = "red"))
        print(p1)
    } else {
        # PCA plot if UMAP not available
        p1 <- DimPlot(seurat_obj, reduction = "pca", group.by = "scDblFinder.class") +
            labs(title = paste("PCA - Doublet Classification -", prefix)) +
            scale_color_manual(values = c("singlet" = "gray80", "doublet" = "red"))
        print(p1)
    }
    
    # Violin plot of doublet scores
    if ("scDblFinder.score" %in% colnames(seurat_obj@meta.data)) {
        p2 <- VlnPlot(seurat_obj, features = "scDblFinder.score", group.by = "scDblFinder.class") +
            labs(title = paste("Doublet Scores -", prefix)) +
            theme(legend.position = "none")
        print(p2)
    }
    
    # Feature scatter plot
    if ("scDblFinder.score" %in% colnames(seurat_obj@meta.data)) {
        p3 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "scDblFinder.score", 
                           group.by = "scDblFinder.class") +
            labs(title = paste("UMI Counts vs Doublet Score -", prefix))
        print(p3)
    }
    
    # Score distribution
    if ("scDblFinder.score" %in% colnames(seurat_obj@meta.data)) {
        p4 <- ggplot(seurat_obj@meta.data, aes(x = scDblFinder.score, fill = scDblFinder.class)) +
            geom_histogram(bins = 50, alpha = 0.7, position = "identity") +
            labs(title = paste("Doublet Score Distribution -", prefix),
                 x = "Doublet Score", y = "Number of Cells", fill = "Classification") +
            theme_minimal()
        print(p4)
    }
    
    dev.off()
    
    writeLines(paste("Doublet plots saved to:", pdf_file), log_file, append = TRUE)
}

# Function to filter doublets
filter_doublets <- function(seurat_obj) {
    writeLines("Filtering out doublets...", log_file, append = TRUE)
    
    # Get initial cell count
    initial_cells <- ncol(seurat_obj)
    
    # Filter out doublets
    seurat_obj <- subset(seurat_obj, subset = scDblFinder.class == "singlet")
    
    # Get final cell count
    final_cells <- ncol(seurat_obj)
    
    writeLines(paste("Filtered cells:", initial_cells, "->", final_cells, 
                    "(", round((final_cells/initial_cells)*100, 2), "% retained)"), log_file, append = TRUE)
    
    return(seurat_obj)
}

# Function to save doublet results
save_doublet_results <- function(seurat_obj, prefix, output_format) {
    # Create scDblFinder directory
    scdblfinder_dir <- paste0(prefix, "_scdblfinder")
    dir.create(scdblfinder_dir, showWarnings = FALSE)
    
    # Save doublet results
    doublet_results <- seurat_obj@meta.data
    doublet_results\$cell_id <- rownames(doublet_results)
    
    # Select relevant columns
    result_cols <- c("cell_id", "nFeature_RNA", "nCount_RNA")
    if ("scDblFinder.score" %in% colnames(doublet_results)) {
        result_cols <- c(result_cols, "scDblFinder.score")
    }
    if ("scDblFinder.class" %in% colnames(doublet_results)) {
        result_cols <- c(result_cols, "scDblFinder.class")
    }
    
    doublet_results <- doublet_results[, result_cols]
    
    csv_file <- paste0(prefix, "_doublet_results.csv")
    write_csv(doublet_results, csv_file)
    writeLines(paste("Doublet results saved to:", csv_file), log_file, append = TRUE)
    
    # Save filtered matrix if requested
    if ("filtered" %in% output_format || length(grep("filtered", output_format)) > 0) {
        filtered_dir <- paste0(prefix, "_filtered_matrix")
        dir.create(filtered_dir, showWarnings = FALSE)
        
        # Save filtered matrix in Matrix Market format
        writeMM(seurat_obj@assays\$RNA@counts, file.path(filtered_dir, "matrix.mtx"))
        writeLines(colnames(seurat_obj), file.path(filtered_dir, "barcodes.tsv"))
        writeLines(rownames(seurat_obj), file.path(filtered_dir, "features.tsv"))
        
        writeLines(paste("Filtered matrix saved to:", filtered_dir), log_file, append = TRUE)
    }
    
    # Save Seurat object if requested
    if ("seurat" %in% output_format || length(grep("seurat", output_format)) > 0) {
        rds_file <- paste0(prefix, "_seurat_object.rds")
        saveRDS(seurat_obj, rds_file)
        writeLines(paste("Seurat object saved to:", rds_file), log_file, append = TRUE)
    }
    
    return(doublet_results)
}

# Function to create doublet summary
create_doublet_summary <- function(seurat_obj, doublet_results, prefix) {
    summary_file <- paste0(prefix, "_doublet_summary.txt")
    
    # Count doublets and singlets
    doublet_counts <- table(seurat_obj\$scDblFinder.class)
    total_cells <- sum(doublet_counts)
    singlet_cells <- doublet_counts["singlet"]
    if (is.na(singlet_cells)) {
        singlet_cells <- 0
    }
    doublet_cells <- doublet_counts["doublet"]
    if (is.na(doublet_cells)) {
        doublet_cells <- 0
    }
    
    # Calculate percentages
    singlet_percent <- round((singlet_cells / total_cells) * 100, 2)
    doublet_percent <- round((doublet_cells / total_cells) * 100, 2)
    
    # Calculate score statistics
    score_stats <- ""
    if ("scDblFinder.score" %in% colnames(seurat_obj@meta.data)) {
        scores <- seurat_obj\$scDblFinder.score
        score_stats <- paste(
            "",
            "Doublet Score Statistics:",
            paste("  - Mean:", round(mean(scores, na.rm = TRUE), 4)),
            paste("  - Median:", round(median(scores, na.rm = TRUE), 4)),
            paste("  - Min:", round(min(scores, na.rm = TRUE), 4)),
            paste("  - Max:", round(max(scores, na.rm = TRUE), 4)),
            paste("  - SD:", round(sd(scores, na.rm = TRUE), 4)),
            "",
            sep = "\\n"
        )
    }
    
    summary_text <- paste(
        "scDblFinder Doublet Detection Summary",
        "====================================",
        paste("Sample ID:", prefix),
        paste("Total cells analyzed:", total_cells),
        paste("Singlets detected:", singlet_cells, "(", singlet_percent, "%)"),
        paste("Doublets detected:", doublet_cells, "(", doublet_percent, "%)"),
        "",
        "Parameters Used:",
        paste("  - Expected doublet rate:", ${doublet_rate}),
        paste("  - Clusters:", ifelse("${clusters}" == "" || "${clusters}" == "none", "Not used", "${clusters}")),
        paste("  - Aggregate features:", ifelse("${aggregate_features}" == "" || "${aggregate_features}" == "none", "Default", "${aggregate_features}")),
        paste("  - N neighbors:", ifelse(${n_neighbors} == 0, "Default", ${n_neighbors})),
        paste("  - Training samples:", ifelse(${training_samples} == 0, "Default", ${training_samples})),
        paste("  - Max depth:", ifelse(${max_depth} == 0, "Default", ${max_depth})),
        paste("  - Verbosity:", ifelse(${verbosity} == 0, "Default", ${verbosity})),
        score_stats,
        sep = "\\n"
    )
    
    writeLines(summary_text, summary_file)
    writeLines(paste("Doublet summary saved to:", summary_file), log_file, append = TRUE)
}

# Main execution
tryCatch({
    # Read input data
    counts <- read_quantification_matrices("${matrix_dir}", "${tool_type}", "${prefix}")
    
    # Preprocess Seurat object
    seurat_obj <- preprocess_seurat(counts, "${prefix}")
    
    # Run scDblFinder
    seurat_obj <- run_scdblfinder(
        seurat_obj, ${doublet_rate}, "${clusters}", "${aggregate_features}", 
        ${n_neighbors}, ${training_samples}, ${max_depth}, ${verbosity}
    )
    
    # Create doublet plots
    create_doublet_plots(seurat_obj, "${prefix}")
    
    # Save results before filtering
    doublet_results <- save_doublet_results(seurat_obj, "${prefix}", "${output_format}")
    
    # Filter doublets
    seurat_obj_filtered <- filter_doublets(seurat_obj)
    
    # Save filtered results
    save_doublet_results(seurat_obj_filtered, paste0("${prefix}", "_filtered"), "${output_format}")
    
    # Create summary
    create_doublet_summary(seurat_obj, doublet_results, "${prefix}")
    
    writeLines("scDblFinder completed successfully!", log_file, append = TRUE)
    
}, error = function(e) {
    writeLines(paste("Error during scDblFinder:", e\$message), log_file, append = TRUE)
    stop(e)
})
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-scdblfinder: \$( Rscript -e "cat(as.character(packageVersion('scDblFinder')))" )
        r-singlecellexperiment: \$( Rscript -e "cat(as.character(packageVersion('SingleCellExperiment')))" )
        r-matrix: \$( Rscript -e "cat(as.character(packageVersion('Matrix')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${prefix}_scdblfinder
    mkdir -p ${prefix}_filtered_matrix
    touch ${prefix}_filtered_matrix/matrix.mtx
    touch ${prefix}_filtered_matrix/barcodes.tsv
    touch ${prefix}_filtered_matrix/features.tsv
    touch ${prefix}_doublet_results.csv
    touch ${prefix}_doublet_summary.txt
    touch ${prefix}_doublet_plots.pdf
    touch ${prefix}_seurat_object.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: "5.0.1"
        r-scdblfinder: "1.16.0"
        r-singlecellexperiment: "1.20.0"
        r-matrix: "1.5.0"
        r-ggplot2: "3.3.6"
    END_VERSIONS
    """
}
