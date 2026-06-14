process DROPLETUTILS_AMBIENT_REMOVAL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-dropletutils:1.14.1--r42hdfd78af_0' :
        'biocontainers/r-dropletutils:1.14.1--r42hdfd78af_0' }"

    input:
    tuple val(meta), path(matrix_dir)
    val tool_type
    val method
    val by_cluster
    val clustering_column
    val min_detections
    val ambient_method
    val pval_threshold
    val num_barcodes
    val num_features
    val group_ambient
    val round_to_int
    val verbose

    output:
    tuple val(meta), path("${prefix}_dropletutils_corrected")     , emit: corrected_matrix
    tuple val(meta), path("${prefix}_dropletutils_results.csv")  , emit: results_csv
    tuple val(meta), path("${prefix}_dropletutils_summary.txt")  , emit: summary_txt
    tuple val(meta), path("${prefix}_dropletutils_plots.pdf")     , emit: plots_pdf
    tuple val(meta), path("${prefix}_dropletutils_log.txt")      , emit: log_txt
    tuple val(meta), path("${prefix}_seurat_object.rds")          , emit: seurat_object, optional: true
    path "versions.yml"                                               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id

    """
    Rscript <<EOF
library(DropletUtils)
library(Seurat)
library(SingleCellExperiment)
library(ggplot2)
library(dplyr)
library(readr)
library(Matrix)

# Set up logging
log_file <- "${prefix}_dropletutils_log.txt"
writeLines(paste("Starting DropletUtils ambient RNA removal for sample:", "${prefix}"), log_file)
writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

# Function to read matrices from different quantification tools
read_quantification_matrices <- function(matrix_dir, tool_type) {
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

# Function to convert to SingleCellExperiment
create_sce <- function(counts, prefix) {
    writeLines("Creating SingleCellExperiment object...", log_file, append = TRUE)
    
    # Create SingleCellExperiment object
    sce <- SingleCellExperiment(list(counts = counts))
    
    writeLines(paste("SingleCellExperiment created with", ncol(sce), "cells and", nrow(sce), "genes"), log_file, append = TRUE)
    
    return(sce)
}

# Function to add clustering information if available
add_clustering_info <- function(sce, clustering_column) {
    if (!is.null(clustering_column) && clustering_column != "" && clustering_column != "none") {
        writeLines(paste("Attempting to add clustering information from column:", clustering_column), log_file, append = TRUE)
        
        # Try to get clustering from Seurat object if available
        # If we have a Seurat object stored, we can extract clustering
        # For now, we'll create a simple clustering based on cell barcodes if needed
        # In practice, this would come from a previous Seurat analysis
    }
    
    return(sce)
}

# Function to estimate ambient RNA profile
estimate_ambient_profile <- function(sce, method, by_cluster, num_barcodes, num_features, group_ambient) {
    writeLines("Estimating ambient RNA profile...", log_file, append = TRUE)
    
    # Prepare parameters for estimateAmbience
    amb_params <- list()
    
    if (!is.null(method) && method != "" && method != "default") {
        amb_params\$method <- "${method}"
    }
    
    if (!is.null(num_barcodes) && num_barcodes > 0) {
        amb_params\$num_barcodes <- ${num_barcodes}
    }
    
    if (!is.null(num_features) && num_features > 0) {
        amb_params\$num_features <- ${num_features}
    }
    
    if (!is.null(group_ambient) && group_ambient != "" && group_ambient != "none") {
        amb_params\$group_ambient <- group_ambient
    }
    
    # Estimate ambient profile
    if (length(amb_params) > 0) {
        ambient_profile <- do.call(estimateAmbience, c(list(sce), amb_params))
    } else {
        ambient_profile <- estimateAmbience(sce)
    }
    
    writeLines(paste("Ambient profile estimated for", length(ambient_profile), "features"), log_file, append = TRUE)
    writeLines(paste("Top 10 ambient genes:", paste(names(sort(ambient_profile, decreasing = TRUE)[1:10]), collapse = ", ")), log_file, append = TRUE)
    
    return(ambient_profile)
}

# Function to remove ambient RNA
remove_ambient_rna <- function(sce, ambient_profile, method, min_detections, ambient_method, 
                               by_cluster, clustering_column, pval_threshold, round_to_int) {
    writeLines("Removing ambient RNA contamination...", log_file, append = TRUE)
    
    # Prepare parameters for removeAmbience
    remove_params <- list(
        ambient = ambient_profile
    )
    
    if (!is.null(method) && method != "" && method != "default") {
        remove_params\$method <- "${method}"
    }
    
    if (!is.null(min_detections) && min_detections > 0) {
        remove_params\$min_detections <- ${min_detections}
    }
    
    if (!is.null(ambient_method) && ambient_method != "" && ambient_method != "default") {
        remove_params\$ambient_method <- "${ambient_method}"
    }
    
    if (!is.null(pval_threshold) && pval_threshold > 0) {
        remove_params\$pval_threshold <- ${pval_threshold}
    }
    
    if (${by_cluster} && !is.null(clustering_column) && clustering_column != "" && clustering_column != "none") {
        # Get clustering from colData if available
        if (clustering_column %in% colnames(colData(sce))) {
            remove_params\$by.cluster <- colData(sce)[[clustering_column]]
            writeLines(paste("Using cluster information from column:", clustering_column), log_file, append = TRUE)
        }
    }
    
    # Remove ambient RNA
    corrected_sce <- do.call(removeAmbience, c(list(sce), remove_params))
    
    writeLines(paste("Corrected matrix dimensions:", nrow(corrected_sce), "x", ncol(corrected_sce)), log_file, append = TRUE)
    
    # Round to integers if requested
    if (${round_to_int}) {
        writeLines("Rounding corrected counts to integers...", log_file, append = TRUE)
        assay(corrected_sce, "counts") <- round(assay(corrected_sce, "counts"))
    }
    
    return(corrected_sce)
}

# Function to convert SCE back to matrix
sce_to_matrix <- function(sce) {
    counts <- assay(sce, "counts")
    
    # Ensure it's a dgCMatrix
    if (!inherits(counts, "dgCMatrix")) {
        counts <- as(counts, "dgCMatrix")
    }
    
    return(counts)
}

# Function to create diagnostic plots
create_plots <- function(sce_original, sce_corrected, ambient_profile, prefix) {
    pdf_file <- paste0(prefix, "_dropletutils_plots.pdf")
    pdf(pdf_file, width = 12, height = 8)
    
    # Calculate summary statistics
    original_counts <- assay(sce_original, "counts")
    corrected_counts <- assay(sce_corrected, "counts")
    
    # Plot 1: Ambient profile (top genes)
    ambient_sorted <- sort(ambient_profile, decreasing = TRUE)
    top_ambient <- head(ambient_sorted, 20)
    
    plot_data1 <- data.frame(
        gene = names(top_ambient),
        expression = as.numeric(top_ambient)
    )
    
    p1 <- ggplot(plot_data1, aes(x = reorder(gene, expression), y = expression)) +
        geom_col(fill = "steelblue", alpha = 0.7) +
        coord_flip() +
        labs(title = "Top 20 Ambient Genes",
             x = "Gene",
             y = "Estimated Ambient Expression") +
        theme_minimal()
    
    print(p1)
    
    # Plot 2: Total counts per cell before and after
    original_totals <- colSums(original_counts)
    corrected_totals <- colSums(corrected_counts)
    
    plot_data2 <- data.frame(
        before = log10(original_totals + 1),
        after = log10(corrected_totals + 1)
    )
    
    p2 <- ggplot(plot_data2, aes(x = before, y = after)) +
        geom_point(alpha = 0.3, color = "darkblue") +
        geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
        labs(title = "Total Counts per Cell: Before vs After Correction",
             x = "Log10(Total Counts Before)",
             y = "Log10(Total Counts After)") +
        theme_minimal()
    
    print(p2)
    
    # Plot 3: Counts per gene before and after
    original_gene_counts <- rowSums(original_counts)
    corrected_gene_counts <- rowSums(corrected_counts)
    
    plot_data3 <- data.frame(
        before = log10(original_gene_counts + 1),
        after = log10(corrected_gene_counts + 1)
    )
    
    p3 <- ggplot(plot_data3, aes(x = before, y = after)) +
        geom_point(alpha = 0.2, color = "darkgreen") +
        geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
        labs(title = "Total Counts per Gene: Before vs After Correction",
             x = "Log10(Total Counts Before)",
             y = "Log10(Total Counts After)") +
        theme_minimal()
    
    print(p3)
    
    # Plot 4: Reduction in counts (histogram)
    count_reduction <- original_totals - corrected_totals
    reduction_pct <- (count_reduction / original_totals) * 100
    
    plot_data4 <- data.frame(reduction_percent = reduction_pct[reduction_pct > 0])
    
    p4 <- ggplot(plot_data4, aes(x = reduction_percent)) +
        geom_histogram(bins = 50, alpha = 0.7, fill = "orange") +
        labs(title = "Distribution of Count Reduction (%)",
             x = "Count Reduction (%)",
             y = "Number of Cells") +
        theme_minimal()
    
    print(p4)
    
    dev.off()
    
    writeLines(paste("Plots saved to:", pdf_file), log_file, append = TRUE)
}

# Function to save results
save_results <- function(sce_original, sce_corrected, ambient_profile, prefix) {
    # Create results summary
    original_counts <- assay(sce_original, "counts")
    corrected_counts <- assay(sce_corrected, "counts")
    
    original_totals <- colSums(original_counts)
    corrected_totals <- colSums(corrected_counts)
    count_reduction <- original_totals - corrected_totals
    
    results_data <- data.frame(
        barcode = colnames(sce_corrected),
        original_counts = original_totals,
        corrected_counts = corrected_totals,
        count_reduction = count_reduction,
        reduction_percent = (count_reduction / original_totals) * 100,
        stringsAsFactors = FALSE
    )
    
    # Add clustering information if available
    if (ncol(colData(sce_corrected)) > 0) {
        cluster_cols <- colnames(colData(sce_corrected))
        for (col in cluster_cols) {
            results_data[[paste0("cluster_", col)]] <- colData(sce_corrected)[[col]]
        }
    }
    
    # Save results CSV
    csv_file <- paste0(prefix, "_dropletutils_results.csv")
    write_csv(results_data, csv_file)
    writeLines(paste("Results saved to:", csv_file), log_file, append = TRUE)
    
    # Save corrected matrix
    corrected_dir <- paste0(prefix, "_dropletutils_corrected")
    dir.create(corrected_dir, showWarnings = FALSE)
    
    # Convert to matrix and save in Matrix Market format
    corrected_matrix <- sce_to_matrix(sce_corrected)
    
    writeMM(corrected_matrix, file.path(corrected_dir, "matrix.mtx"))
    writeLines(colnames(corrected_matrix), file.path(corrected_dir, "barcodes.tsv"))
    writeLines(rownames(corrected_matrix), file.path(corrected_dir, "features.tsv"))
    
    writeLines(paste("Corrected matrix saved to:", corrected_dir), log_file, append = TRUE)
    
    # Always save as Seurat object for compatibility
    seurat_obj <- CreateSeuratObject(counts = corrected_matrix)
    rds_file <- paste0(prefix, "_seurat_object.rds")
    saveRDS(seurat_obj, rds_file)
    writeLines(paste("Seurat object saved to:", rds_file), log_file, append = TRUE)
    
    return(results_data)
}

# Function to create summary
create_summary <- function(sce_original, sce_corrected, ambient_profile, results_data, prefix) {
    summary_file <- paste0(prefix, "_dropletutils_summary.txt")
    
    original_counts <- assay(sce_original, "counts")
    corrected_counts <- assay(sce_corrected, "counts")
    
    original_totals <- colSums(original_counts)
    corrected_totals <- colSums(corrected_counts)
    
    total_original <- sum(original_counts)
    total_corrected <- sum(corrected_counts)
    total_reduction <- total_original - total_corrected
    reduction_percent <- (total_reduction / total_original) * 100
    
    mean_reduction <- mean(results_data\$reduction_percent, na.rm = TRUE)
    median_reduction <- median(results_data\$reduction_percent, na.rm = TRUE)
    
    summary_text <- paste(
        "DropletUtils Ambient RNA Removal Summary",
        "=======================================",
        paste("Sample ID:", prefix),
        paste("Total cells processed:", ncol(sce_original)),
        paste("Total features:", nrow(sce_original)),
        "",
        "Count Statistics:",
        paste("  - Total counts (original):", format(total_original, scientific = TRUE, digits = 3)),
        paste("  - Total counts (corrected):", format(total_corrected, scientific = TRUE, digits = 3)),
        paste("  - Total counts removed:", format(total_reduction, scientific = TRUE, digits = 3)),
        paste("  - Overall reduction:", round(reduction_percent, 2), "%"),
        "",
        "Per-Cell Statistics:",
        paste("  - Mean counts per cell (original):", round(mean(original_totals), 2)),
        paste("  - Mean counts per cell (corrected):", round(mean(corrected_totals), 2)),
        paste("  - Mean reduction per cell:", round(mean(results_data\$count_reduction), 2)),
        paste("  - Mean reduction percent:", round(mean_reduction, 2), "%"),
        paste("  - Median reduction percent:", round(median_reduction, 2), "%"),
        "",
        "Ambient Profile:",
        paste("  - Number of ambient genes:", length(ambient_profile)),
        paste("  - Mean ambient expression:", round(mean(ambient_profile), 4)),
        paste("  - Max ambient expression:", round(max(ambient_profile), 4)),
        "",
        "Parameters used:",
        paste("  - Method:", ifelse("${method}" == "" || "${method}" == "default", "Default", "${method}")),
        paste("  - By cluster:", ${by_cluster}),
        paste("  - Clustering column:", ifelse("${clustering_column}" == "" || "${clustering_column}" == "none", "Not used", "${clustering_column}")),
        paste("  - Min detections:", ifelse(${min_detections} == 0, "Default", ${min_detections})),
        paste("  - Ambient method:", ifelse("${ambient_method}" == "" || "${ambient_method}" == "default", "Default", "${ambient_method}")),
        paste("  - P-value threshold:", ifelse(${pval_threshold} == 0, "Default", ${pval_threshold})),
        paste("  - Round to integer:", ${round_to_int}),
        "",
        sep = "\\n"
    )
    
    writeLines(summary_text, summary_file)
    writeLines(paste("Summary saved to:", summary_file), log_file, append = TRUE)
}

# Main execution
tryCatch({
    # Read input data based on tool type
    writeLines(paste("Processing", "${tool_type}", "matrix"), log_file, append = TRUE)
    
    # Read matrix
    counts <- read_quantification_matrices("${matrix_dir}", "${tool_type}")
    
    # Create SingleCellExperiment object
    sce_original <- create_sce(counts, "${prefix}")
    
    # Estimate ambient profile
    ambient_profile <- estimate_ambient_profile(
        sce_original, 
        "${method}", 
        ${by_cluster}, 
        ${num_barcodes}, 
        ${num_features}, 
        "${group_ambient}"
    )
    
    # Remove ambient RNA
    sce_corrected <- remove_ambient_rna(
        sce_original,
        ambient_profile,
        "${method}",
        ${min_detections},
        "${ambient_method}",
        ${by_cluster},
        "${clustering_column}",
        ${pval_threshold},
        ${round_to_int}
    )
    
    # Create plots
    create_plots(sce_original, sce_corrected, ambient_profile, "${prefix}")
    
    # Save results
    results_data <- save_results(sce_original, sce_corrected, ambient_profile, "${prefix}")
    
    # Create summary
    create_summary(sce_original, sce_corrected, ambient_profile, results_data, "${prefix}")
    
    writeLines("DropletUtils ambient RNA removal completed successfully!", log_file, append = TRUE)
    
}, error = function(e) {
    writeLines(paste("Error during DropletUtils processing:", e\$message), log_file, append = TRUE)
    stop(e)
})
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-dropletutils: \$( Rscript -e "cat(as.character(packageVersion('DropletUtils')))" )
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-singlecellexperiment: \$( Rscript -e "cat(as.character(packageVersion('SingleCellExperiment')))" )
        r-matrix: \$( Rscript -e "cat(as.character(packageVersion('Matrix')))" )
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${prefix}_dropletutils_corrected
    touch ${prefix}_dropletutils_corrected/matrix.mtx
    touch ${prefix}_dropletutils_corrected/barcodes.tsv
    touch ${prefix}_dropletutils_corrected/features.tsv
    touch ${prefix}_dropletutils_results.csv
    touch ${prefix}_dropletutils_summary.txt
    touch ${prefix}_dropletutils_plots.pdf
    touch ${prefix}_dropletutils_log.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-dropletutils: "1.14.1"
        r-seurat: "5.0.1"
        r-singlecellexperiment: "1.20.0"
        r-matrix: "1.5.0"
    END_VERSIONS
    """
}
