process SEURAT_SUBSET {
    tag "subset"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    tuple val(algorithm), path(seurat_object)
    val cluster_column
    val clusters_to_subset    // comma-separated string like "0,1,2" or "0"

    output:
    path "subsubsetted_seurat_objects/*.rds"    , emit: subsubsetted_objects
    path "versions.yml"                      , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    mkdir -p subsubsetted_seurat_objects

    Rscript <<EOF
    library(Seurat)
    library(ggplot2)
    library(patchwork)

    # Set up logging
    log_file <- "seurat_subset_log.txt"
    writeLines(paste("Starting Seurat subset"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        writeLines("Reading Seurat object...", log_file, append = TRUE)
        seurat_obj <- readRDS(seurat_object_path)
        writeLines(paste("Seurat object loaded with", ncol(seurat_obj), "cells and", nrow(seurat_obj), "genes"), log_file, append = TRUE)
        seurat_obj
    }

    # Function to validate and subset clusters
    subset_clusters <- function(seurat_obj, cluster_column, clusters_to_subset) {
        writeLines("Validating cluster column and subsetting...", log_file, append = TRUE)
        
        # Check if cluster column exists
        if (!cluster_column %in% colnames(seurat_obj@meta.data)) {
            stop(paste("Cluster column '", cluster_column, "' not found in Seurat object metadata"))
        }
        
        # Parse clusters to subset
        clusters_list <- unlist(strsplit(clusters_to_subset, ","))
        clusters_list <- trimws(clusters_list)  # Remove whitespace
        
        # Get available clusters
        available_clusters <- unique(seurat_obj@meta.data[[cluster_column]])
        writeLines(paste("Available clusters:", paste(available_clusters, collapse = ", ")), log_file, append = TRUE)
        writeLines(paste("Clusters to subset:", paste(clusters_list, collapse = ", ")), log_file, append = TRUE)
        
        # Check if all requested clusters exist
        missing_clusters <- setdiff(clusters_list, as.character(available_clusters))
        if (length(missing_clusters) > 0) {
            stop(paste("The following clusters were not found:", paste(missing_clusters, collapse = ", ")))
        }
        
        # Convert clusters_list to match the data type in metadata
        if (is.numeric(available_clusters)) {
            clusters_list <- as.numeric(clusters_list)
        } else if (is.character(available_clusters)) {
            clusters_list <- as.character(clusters_list)
        }
        
        # Subset Seurat object to selected clusters
        seurat_subset <- subset(seurat_obj, subset = get(cluster_column) %in% clusters_list)
        writeLines(paste("Subset Seurat object contains", ncol(seurat_subset), "cells from", length(clusters_list), "cluster(s)"), log_file, append = TRUE)
        
        return(seurat_subset)
    }

    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        # Subset to selected clusters
        seurat_subset <- subset_clusters(seurat_obj, 
                                         "${cluster_column}", 
                                         "${clusters_to_subset}")
        
        # split the seurat object by the original ident and save the subsetted objects
        seurat_list <- SplitObject(seurat_subset, split.by = "orig.ident")
        for (i in seq_along(seurat_list)) {
            saveRDS(seurat_list[[i]], file = file.path("subsubsetted_seurat_objects",
                    paste0(names(seurat_list)[i], "subsetted_seurat_object.rds")))
        }
    }, error = function(e) {
        writeLines(paste("Error during Seurat subset:", e\$message), 
                   log_file, append = TRUE)
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
    END_VERSIONS
    """

    stub:
    """
    mkdir -p subsubsetted_seurat_objects
    touch subsubsetted_seurat_objects/subsetted_seurat_object.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: "5.0.1"
    END_VERSIONS
    """
}

