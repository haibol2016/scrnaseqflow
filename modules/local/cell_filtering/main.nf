process EMPTYDROPS_FILTER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-dropletutils:1.14.1--r42hdfd78af_0' :
        'biocontainers/r-dropletutils:1.14.1--r42hdfd78af_0' }"

    input:
    tuple val(meta), path(matrix_dir)  // raw matrix directory
    val lower_threshold
    val fdr_threshold
    val retain_barcodes   // a single numeric specifying the threshold for the total UMI count above which all cell barcodes are assumed to contain cells
    
    output:
    tuple val(meta), path("${prefix}_emptyDrops_filtered")     , emit: filtered_matrix
    tuple val(meta), path("${prefix}_emptyDrops_results.csv")  , emit: results_csv
    tuple val(meta), path("${prefix}_emptyDrops_summary.txt")  , emit: summary_txt
    tuple val(meta), path("${prefix}_emptyDrops_plots.pdf")    , emit: plots_pdf
    tuple val(meta), path("${prefix}_emptyDrops_log.txt")     , emit: log_txt
    path "versions.yml"                                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: meta.id

    """
    Rscript <<EOF
library(DropletUtils)
library(Matrix)
library(ggplot2)
library(dplyr)
library(readr)

# Set up logging
log_file <- "${prefix}_emptyDrops_log.txt"
writeLines(paste("Starting emptyDrops filtering for sample:", "${prefix}"), log_file)
writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

# Function to find file (checks both compressed and uncompressed versions)
find_file <- function(dir, base_name, alternatives = NULL) {
    # Check base name first (uncompressed)
    file_path <- file.path(dir, base_name)
    if (file.exists(file_path)) {
        return(file_path)
    }
    
    # Check compressed version
    file_path_gz <- paste0(file_path, ".gz")
    if (file.exists(file_path_gz)) {
        return(file_path_gz)
    }
    
    # Check alternative names if provided
    if (!is.null(alternatives)) {
        for (alt in alternatives) {
            alt_path <- file.path(dir, alt)
            if (file.exists(alt_path)) {
                return(alt_path)
            }
            alt_path_gz <- paste0(alt_path, ".gz")
            if (file.exists(alt_path_gz)) {
                return(alt_path_gz)
            }
        }
    }
    
    # If not found, return the base path (will cause error later)
    return(file_path)
}

# Function to read Matrix Market format
read_matrix_market <- function(matrix_dir) {
    # Find files (checking both compressed and uncompressed versions)
    matrix_file <- find_file(matrix_dir, "matrix.mtx")
    barcodes_file <- find_file(matrix_dir, "barcodes.tsv", alternatives = c("barcodes.txt"))
    features_file <- find_file(matrix_dir, "features.tsv", alternatives = c("genes.txt"))
    
    writeLines(paste("Reading matrix from:", matrix_file), log_file, append = TRUE)
    writeLines(paste("Reading barcodes from:", barcodes_file), log_file, append = TRUE)
    writeLines(paste("Reading features from:", features_file), log_file, append = TRUE)
    
    # Verify files exist
    if (!file.exists(matrix_file)) {
        stop(paste("Matrix file not found:", matrix_file))
    }
    if (!file.exists(barcodes_file)) {
        stop(paste("Barcodes file not found:", barcodes_file))
    }
    if (!file.exists(features_file)) {
        stop(paste("Features file not found:", features_file))
    }
    
    # Read the matrix (readMM handles .gz files automatically)
    counts <- readMM(matrix_file)
    
    # Read barcodes (readLines handles .gz files automatically)
    barcodes <- readLines(barcodes_file)
    
    # Read features (read.table handles .gz files automatically)
    features <- read.table(features_file, sep = "\\t", header = FALSE, stringsAsFactors = FALSE)
    if (ncol(features) >= 2) {
        colnames(features) <- c("gene_id", "gene_symbol")
    } else {
        colnames(features) <- c("gene_id")
        features\$gene_symbol <- features\$gene_id
    }
    
    # Set row and column names
    rownames(counts) <- features\$gene_symbol
    colnames(counts) <- barcodes
    
    # Convert to sparse matrix
    counts <- as(counts, "dgCMatrix")
    
    writeLines(paste("Matrix dimensions:", nrow(counts), "x", ncol(counts)), log_file, append = TRUE)
    
    return(list(counts = counts, barcodes = barcodes, features = features))
}

# Function to run emptyDrops filtering
run_emptyDrops <- function(counts, lower_threshold, fdr_threshold, retain_barcodes) {
    writeLines(paste("Running emptyDrops with parameters:"), log_file, append = TRUE)
    writeLines(paste("  - Lower threshold:", lower_threshold), log_file, append = TRUE)
    writeLines(paste("  - FDR threshold:", fdr_threshold), log_file, append = TRUE)
    writeLines(paste("  - Retain barcodes:", retain_barcodes), log_file, append = TRUE)
    
    # Run emptyDrops
    e.out <- emptyDrops(
        counts, 
        lower = lower_threshold, 
        retain = retain_barcodes,
        test.ambient = TRUE
    )
    
    # Filter cells based on FDR threshold
    is.cell <- e.out\$FDR <= fdr_threshold
    is.cell[is.na(is.cell)] <- FALSE
   
    writeLines(paste("EmptyDrops completed"), log_file, append = TRUE)
    writeLines(paste("Total droplets tested:", sum(!is.na(e.out\$FDR))), log_file, append = TRUE)
    writeLines(paste("Cells identified:", sum(is.cell, na.rm = TRUE)), log_file, append = TRUE)
    
    return(list(e.out = e.out, is.cell = is.cell))
}

# Function to create summary plots
create_plots <- function(e.out, is.cell, prefix) {
    pdf_file <- paste0(prefix, "_emptyDrops_plots.pdf")
    pdf(pdf_file, width = 12, height = 8)
    
    # Plot 1: Total UMI count vs FDR
    plot_data <- data.frame(
        Total = e.out\$Total,
        FDR = e.out\$FDR,
        is_cell = is.cell
    )
    
    p1 <- ggplot(plot_data, aes(x = Total, y = FDR, color = is_cell)) +
        geom_point(alpha = 0.6) +
        scale_x_log10() +
        scale_y_log10() +
        labs(title = "Total UMI Count vs FDR",
             x = "Total UMI Count (log10)",
             y = "FDR (log10)",
             color = "Is Cell") +
        theme_minimal()
    
    print(p1)
    
    # Plot 2: Distribution of FDR values
    p2 <- ggplot(plot_data, aes(x = FDR, fill = is_cell)) +
        geom_histogram(bins = 50, alpha = 0.7) +
        scale_x_log10() +
        labs(title = "Distribution of FDR Values",
             x = "FDR (log10)",
             y = "Count",
             fill = "Is Cell") +
        theme_minimal()
    
    print(p2)
    
    # Plot 3: Total UMI count distribution
    p3 <- ggplot(plot_data, aes(x = Total, fill = is_cell)) +
        geom_histogram(bins = 50, alpha = 0.7) +
        scale_x_log10() +
        labs(title = "Distribution of Total UMI Counts",
             x = "Total UMI Count (log10)",
             y = "Count",
             fill = "Is Cell") +
        theme_minimal()
    
    print(p3)
    
    dev.off()
    
    writeLines(paste("Plots saved to:", pdf_file), log_file, append = TRUE)
}

# Function to save results
save_results <- function(counts, e.out, is.cell, 
                         barcodes, features, 
                         prefix) {
    # Create results data frame
    results_df <- data.frame(
        barcode = barcodes,
        total_umis = e.out\$Total,
        fdr = e.out\$FDR,
        is_cell = is.cell,
        stringsAsFactors = FALSE
    )
    
    # Save results CSV
    csv_file <- paste0(prefix, "_emptyDrops_results.csv")
    write_csv(results_df, csv_file)
    writeLines(paste("Results saved to:", csv_file), log_file, append = TRUE)
    
    # Filter matrix 
    filtered_counts <- counts[, is.cell]
    filtered_dir <- paste0(prefix, "_emptyDrops_filtered")
    if (!dir.exists(filtered_dir)) {
        dir.create(filtered_dir, showWarnings = FALSE)
    }
    
    # Save filtered matrix in compressed format
    matrix_file <- file.path(filtered_dir, "matrix.mtx.gz")
    barcodes_file <- file.path(filtered_dir, "barcodes.tsv.gz")
    features_file <- file.path(filtered_dir, "features.tsv.gz")
    
    # Write matrix to compressed file (writeMM accepts file connections)
    matrix_con <- gzfile(matrix_file, "w")
    writeMM(filtered_counts, matrix_con)
    close(matrix_con)
    
    # Write barcodes to compressed file
    barcodes_con <- gzfile(barcodes_file, "w")
    writeLines(colnames(filtered_counts), barcodes_con)
    close(barcodes_con)
    
    # Write features to compressed file
    features_con <- gzfile(features_file, "w")
    writeLines(rownames(filtered_counts), features_con)
    close(features_con)
    
    writeLines(paste("Filtered matrix saved to:", filtered_dir, "(compressed)"), log_file, append = TRUE)

    
    return(results_df)
}

# Function to create summary
create_summary <- function(results_df, prefix) {
    summary_file <- paste0(prefix, "_emptyDrops_summary.txt")
    
    total_droplets <- nrow(results_df)
    total_cells <- sum(results_df\$is_cell, na.rm = TRUE)
    median_umis <- median(results_df\$total_umis, na.rm = TRUE)
    median_fdr <- median(results_df\$fdr, na.rm = TRUE)
    
    summary_text <- paste(
        "EmptyDrops Cell Filtering Summary",
        "=================================",
        paste("Sample ID:", prefix),
        paste("Total droplets tested:", total_droplets),
        paste("Cells identified:", total_cells),
        paste("Cell detection rate:", round(total_cells / total_droplets * 100, 2), "%"),
        paste("Median total UMIs:", round(median_umis, 2)),
        paste("Median FDR:", round(median_fdr, 4)),
        "",
        "Parameters used:",
        paste("  - Lower threshold:", "${lower_threshold}"),
        paste("  - FDR threshold:", "${fdr_threshold}"),
        paste("  - Retain barcodes:", "${retain_barcodes}"),
        "",
        sep = "\\n"
    )
    
    writeLines(summary_text, summary_file)
    writeLines(paste("Summary saved to:", summary_file), log_file, append = TRUE)
}

# Main execution
tryCatch({
    # Read input data
    data <- read_matrix_market("${matrix_dir}")
    counts <- data\$counts
    barcodes <- data\$barcodes
    features <- data\$features
    
    # Run emptyDrops
    results <- run_emptyDrops(
        counts, 
        ${lower_threshold}, 
        ${fdr_threshold}, 
        ${retain_barcodes}
    )
    
    e.out <- results\$e.out
    is.cell <- results\$is.cell
    
    # Create plots
    create_plots(e.out, is.cell, "${prefix}")
    
    # Save results
    results_df <- save_results(
        counts, e.out, is.cell,
        barcodes, features, 
        "${prefix}"
    )
    
    # Create summary
    create_summary(results_df, "${prefix}")
    
    writeLines("EmptyDrops filtering completed successfully!", log_file, append = TRUE)
    
}, error = function(e) {
    writeLines(paste("Error during emptyDrops filtering:", e\$message), log_file, append = TRUE)
    stop(e)
})
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-dropletutils: \$( Rscript -e "cat(as.character(packageVersion('DropletUtils')))" )
        r-matrix: \$( Rscript -e "cat(as.character(packageVersion('Matrix')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${prefix}_emptyDrops_filtered
    gzip -c < /dev/null > ${prefix}_emptyDrops_filtered/matrix.mtx.gz
    gzip -c < /dev/null > ${prefix}_emptyDrops_filtered/barcodes.tsv.gz
    gzip -c < /dev/null > ${prefix}_emptyDrops_filtered/features.tsv.gz
    touch ${prefix}_emptyDrops_results.csv
    touch ${prefix}_emptyDrops_summary.txt
    touch ${prefix}_emptyDrops_plots.pdf
    touch ${prefix}_emptyDrops_log.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-dropletutils: \$( Rscript -e "cat(as.character(packageVersion('DropletUtils')))" )
        r-matrix: \$( Rscript -e "cat(as.character(packageVersion('Matrix')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
    END_VERSIONS
    """
}
