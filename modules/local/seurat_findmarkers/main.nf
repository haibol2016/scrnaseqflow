process SEURAT_FINDMARKERS {
    tag "Seurat_findmarkers"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    tuple val(algorithm), path(seurat_object)
    val cluster_column
    val wildtype_samples
    val test_use
    val logfc_threshold

    output:
    path "cluster_markers_by_cluster.xlsx"  , emit: cluster_markers_excel
    path "versions.yml"                     , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''


    """
    Rscript <<EOF
    library(Seurat)
    library(openxlsx)

    # Set up logging
    log_file <- "seurat_findmarkers_log.txt"
    writeLines(paste("Starting Seurat marker identification"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        writeLines("Reading Seurat object...", log_file, append = TRUE)
        seurat_obj <- readRDS(seurat_object_path)
        seurat_obj
    }

    # Function to filter for wild type samples only
    filter_wildtype_samples <- function(seurat_obj, wildtype_samples) {
        writeLines("Filtering for wild type samples only...", 
                log_file, append = TRUE)
        
        # Parse wild type samples
        wt_samples <- unlist(strsplit(wildtype_samples, ","))
        wt_samples <- trimws(wt_samples)  # Remove whitespace
        
        # Get available samples
        available_samples <- unique(seurat_obj@meta.data[["orig.ident"]])
        
        # Check which wild type samples are available
        wt_samples_available <- wt_samples[wt_samples %in% available_samples]
        wt_samples_missing <- wt_samples[!wt_samples %in% available_samples]
        
        if (length(wt_samples_missing) > 0) {
            writeLines(paste("Warning: Wild type samples not found:",
             paste(wt_samples_missing, collapse = ", ")), log_file, append = TRUE)
        }
        
        if (length(wt_samples_available) == 0) {
            stop("No wild type samples found in the dataset")
        }
        
        writeLines(paste("Using wild type samples:", paste(wt_samples_available, collapse = ", ")), log_file, append = TRUE)
        
        # Filter Seurat object for wild type samples only
        seurat_wt <- subset(seurat_obj, 
                            subset = orig.ident %in% wt_samples_available)
        writeLines(paste("Wild type filtered object has", ncol(seurat_wt), "cells"), log_file, append = TRUE)
        seurat_wt <- JoinLayers(seurat_wt)
        DefaultAssay(seurat_wt) <- "RNA"
        seurat_wt
    }

    # Function to find cluster markers
    find_cluster_markers <- function(seurat_wt, cluster_column, 
                                     test_use,
                                     logfc_threshold) {
        writeLines("Finding cluster markers...", log_file, append = TRUE)
        
        # Check if cluster column exists
        if (!cluster_column %in% colnames(seurat_wt@meta.data)) {
            stop(paste("Cluster column '", cluster_column, "' not found in Seurat object metadata"))
        }
        
        # Get cluster information
        clusters <- unique(seurat_wt@meta.data[[cluster_column]])
        
        # Set identity to cluster column
        Idents(seurat_wt) <- cluster_column
       
        # Set random seed for reproducibility
        set.seed(1234)
        
        # Find markers for all clusters
        cluster_markers <- lapply(clusters, function(i) {
            markers <- FindMarkers(
                seurat_wt,
                ident.1 = i,
                only.pos = TRUE,
                test.use = test_use,
                logfc.threshold = logfc_threshold
            )
        })
        names(cluster_markers) <- clusters
        cluster_markers
    }

    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        # Filter for wild type samples only
        seurat_wt <- filter_wildtype_samples(seurat_obj, "${wildtype_samples}")
        
        # Find cluster markers
        cluster_markers <- find_cluster_markers(seurat_wt, 
                                               "${cluster_column}", 
                                               "${test_use}", 
                                               "${logfc_threshold}")
        
        # Save cluster markers
        write.xlsx(cluster_markers, 
                   file = "cluster_markers_by_cluster.xlsx",
                   asTable = FALSE,
                   overwrite = TRUE,
                   rowNames = TRUE,
                   colNames = TRUE,
                   sheetName = substr(names(cluster_markers), 1, 31))        
        writeLines("Seurat marker identification completed successfully!", log_file, append = TRUE)
        
    }, error = function(e) {
        writeLines(paste("Error during Seurat marker identification:", e\$message), log_file, append = TRUE)
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-openxlsx: \$( Rscript -e "cat(as.character(packageVersion('openxlsx')))" )
    END_VERSIONS
    """

    stub:
    """
    touch cluster_markers_by_cluster.xls

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: "5.0.1"
        r-openxlsx: "4.2.5"
    END_VERSIONS
    """
}
