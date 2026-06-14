process SEURAT_DIFFERENTIAL_EXPRESSION {
    tag "differential_expression"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    tuple val(algorithm), path(seurat_object)
    val cluster_column
    val condition_column
    val test_use
    val logfc_threshold
    val contrasts   // "condition1-condition2,condition1-condition3"

    output:
    path "Seurat_differential_expression_results*.xlsx"            , emit: de_genes_excel
    path "versions.yml"                        , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    Rscript <<EOF
    library(Seurat)
    library(openxlsx)

    # Set up logging
    log_file <- "seurat_differential_expression_log.txt"
    writeLines(paste("Starting Seurat differential expression analysis"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        writeLines("Reading Seurat object...", log_file, append = TRUE)
        
        seurat_obj <- readRDS(seurat_object_path)
        writeLines(paste("Seurat object loaded with", ncol(seurat_obj), "cells and", nrow(seurat_obj), "genes"), log_file, append = TRUE)
        
        return(seurat_obj)
    }

    # Function to validate metadata columns
    validate_metadata <- function(seurat_obj, cluster_column, condition_column) {
        writeLines("Validating metadata columns...", log_file, append = TRUE)
        
        # Check if cluster column exists
        if (!cluster_column %in% colnames(seurat_obj@meta.data)) {
            stop(paste("Cluster column '", cluster_column, "' not found in Seurat object metadata"))
        }
        
        # Check if condition column exists
        if (!condition_column %in% colnames(seurat_obj@meta.data)) {
            stop(paste("Condition column '", condition_column, "' not found in Seurat object metadata"))
        }
        
        # Get cluster information
        clusters <- unique(seurat_obj@meta.data[[cluster_column]])
       
        # Get condition information
        conditions <- unique(seurat_obj@meta.data[[condition_column]])
        writeLines(paste("Found", length(conditions), "conditions:", paste(conditions, collapse = ", ")), log_file, append = TRUE)
        
        # Check if we have at least 2 conditions
        if (length(conditions) < 2) {
            stop("At least 2 conditions are required for differential expression analysis")
        }
        
        return(list(clusters = clusters, conditions = conditions))
    }

    # Function to perform differential expression analysis
    perform_differential_expression <- function(seurat_obj, cluster_column, 
                                                condition_column, contrasts, 
                                                test_use, logfc_threshold) {
        writeLines("Performing differential expression analysis...", log_file, append = TRUE)
        
        # It is important to join layers and set the default assay to RNA 
        # before performing DE analysis to avoid errors.
        seurat_obj <- JoinLayers(seurat_obj)
        DefaultAssay(seurat_obj) <- "RNA"
        Idents(seurat_obj) <- cluster_column

        # Get all clusters
        clusters <- unique(Idents(seurat_obj))
        cluster_levels <- levels(Idents(seurat_obj))

        seurat_obj\$cluster_condition <- paste(Idents(seurat_obj), 
                                              seurat_obj@meta.data[[condition_column]], sep = "_")
        seurat_obj\$cluster_condition <- factor(seurat_obj\$cluster_condition,
                                            levels = unique(seurat_obj\$cluster_condition))
        Idents(seurat_obj) <- "cluster_condition"
        
        # Perform DE analysis for each cluster for each contrast
        # verify contrasts are valid
        contrasts <- unique(gsub("\\s+", "", unlist(strsplit(contrasts, ","))))
        contrasts_conditions <- unique(trimws(unlist(strsplit(contrasts, "-"))))
        if (!all(contrasts_conditions %in% seurat_obj@meta.data[[condition_column]])) {
            stop(paste("Not all contrast conditions", paste(contrasts_conditions, collapse = ", "), "were found in Seurat object"))
        }

        # perform DE analysis for each contrast
        for (contrast in contrasts) {
            writeLines(paste("Analyzing contrast:", contrast), log_file, append = TRUE)
            contrast_conditions <- gsub("\\s+", "", unlist(strsplit(contrast, "-")))
            deg <- lapply(cluster_levels, function(cluster) {
                tryCatch({
                    DE_genes <- FindMarkers(seurat_obj, 
                                            ident.1 = paste0(cluster, "_", contrast_conditions[1]), 
                                            ident.2 = paste0(cluster, "_", contrast_conditions[2]), 
                                            test.use = test_use, 
                                            logfc.threshold = logfc_threshold)
                    DE_genes
                }, error = function(e) {
                    writeLines(paste("Error finding markers for cluster", cluster, ":", e\$message), log_file, append = TRUE)
                    NULL
                })
            })
            names(deg) <- cluster_levels

            # save DE results
            write.xlsx(deg, file = paste0("Seurat_differential_expression_results_contrast_", 
                    contrast, "_", Sys.time(), ".xlsx"),
                    asTable = FALSE, overwrite = TRUE,
                    rowNames = TRUE, colNames = TRUE,
                    sheetName = substr(names(deg), 1, 31))
        }
    }

    

    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        # Validate metadata
        metadata_info <- validate_metadata(seurat_obj, "${cluster_column}", "${condition_column}")
        
        # Perform differential expression analysis
        de_results <- perform_differential_expression(seurat_obj, "${cluster_column}", "${condition_column}", 
                                                    "${test_use}", ${logfc_threshold}, "${contrasts}")
        writeLines("Seurat differential expression analysis completed successfully!", log_file, append = TRUE)
        
    }, error = function(e) {
        writeLines(paste("Error during Seurat differential expression analysis:", e\$message), log_file, append = TRUE)
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-dplyr: \$( Rscript -e "cat(as.character(packageVersion('dplyr')))" )
        r-readr: \$( Rscript -e "cat(as.character(packageVersion('readr')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
        r-openxlsx: \$( Rscript -e "cat(as.character(packageVersion('openxlsx')))" )
    END_VERSIONS
    """

    stub:
    """
    touch Seurat_differential_expression_results_contrast_condition1-condition2_2024-01-01.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: "5.0.1"
        r-openxlsx: "4.2.5"
    END_VERSIONS
    """
}
