process SEURAT_EXPLORATORY_CLUSTERING {
    tag "exploratory_clustering"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    path seurat_object
    val npcs
    val resolution_min
    val resolution_max
    val resolution_step
    val algorithm    // 1 for original Louvain, 2 for Louvain with multilevel refinement, 3 for SLM, 4 for Leiden


    output:
    path "pca_plots.pdf"                  , emit: pca_plots
    path "clustering_UMAP_plots_*.pdf"     , emit: clustering_UMAP_plots
    tuple val(algorithm), path ("serial_clustered_seurat_object.rds") , emit: serial_clustered_object
    path "versions.yml"                    , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    clustering_algorithm = [1: "originalLouvain", 
                            2: "Louvain with multilevel refinement", 
                            3: "SLM", 
                            4: "Leiden"]
    """
    Rscript <<EOF
library(Seurat)

    # Set up logging
    log_file <- "seurat_clustering_log.txt"
    writeLines(paste("Starting Seurat clustering using algorithm:", "${algorithm}"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        seurat_object_file <- list.files(seurat_object_path, 
                          pattern = "\\.rds$", full.names = TRUE)
        if (length(seurat_object_file) == 0) {
            stop("No Seurat object file found")
        } else if (length(seurat_object_file) > 1) {
            stop("Multiple Seurat object files found")
        }
        seurat_obj <- readRDS(seurat_object_file)
        seurat_obj
    }

    # Function to preprocess Seurat object for clustering
    preprocess_seurat_object <- function(seurat_obj, npcs) {
                seurat_obj <- ScaleData(seurat_obj, 
                                vars.to.regress = c("percent.mt", "nCount_RNA"), 
                                verbose = FALSE)
        DefaultAssay(seurat_obj) <- "integrated"

        # run PCA
        seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)
        pdf_file <- paste0("pca_plots.pdf")
        pdf(pdf_file, width = 15, height = 10)
        p1 <- ElbowPlot(seurat_obj, ndims = 50, reduction = "pca")
        print(p1)
        dev.off()

        # run UMAP
        seurat_obj <- RunUMAP(seurat_obj, reduction = "pca", 
                              dims = 1:npcs, verbose = FALSE)
        # find neighbors
        seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", 
                                    dims = 1:npcs, verbose = FALSE)
        seurat_obj
    }

    # Function to perform clustering with different methods
    perform_serial_clustering <- function(seurat_obj, resolution_min, 
                             resolution_max, resolution_step, algorithm = 4) {
        # generate resolution sequence
        resolutions <- seq(from = resolution_min, 
                           to = resolution_max, by = resolution_step)
        if (algorithm %in% c(1, 2, 3, 4)) {
            # Map algorithm number to name
            algorithm_names <- c("1" = "original Louvain",
                               "2" = "Louvain with multilevel refinement",
                               "3" = "SLM",
                               "4" = "Leiden")
            algorithm_name <- algorithm_names[as.character(algorithm)]
            
            writeLines(paste("Performing clustering using algorithm:", 
                    algorithm_name), log_file, append = TRUE)
            
            for (resolution in resolutions) {
                seurat_obj <- FindClusters(seurat_obj, 
                                        algorithm = algorithm,
                                        resolution = resolution,
                                        verbose = FALSE)
                pdf_file <- paste0("clustering_UMAP_plots_",
                                   algorithm_name, "_",
                                   resolution, ".pdf")
                pdf(pdf_file, width = 12, height = 5)
                p1 <- DimPlot(seurat_obj, reduction = "umap",
                             group.by = "ident", 
                             pt.size = 0.5, label = TRUE, repel = TRUE) +
                    labs(title = paste("UMAP - Resolution", resolution,
                    "-", algorithm_name))
                p2 <- DimPlot(seurat_obj, reduction = "umap",
                             group.by = "orig.ident", 
                             pt.size = 0.5) 
                print(p1 + p2) 
                dev.off()
            }
        } else {
            stop(paste("Unknown clustering algorithm:", algorithm))
        }
        seurat_obj
    }

   
    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        # Preprocess Seurat object
        seurat_obj <- preprocess_seurat_object(seurat_obj, ${npcs})

        # Perform serial clustering with different resolutions
        seurat_obj <- perform_serial_clustering(seurat_obj, 
                                     ${resolution_min}, ${resolution_max},
                                     ${resolution_step}, ${algorithm})

        # Save Seurat object
        saveRDS(seurat_obj, file = "serial_clustered_seurat_object.rds")

        writeLines("Seurat serial clustering completed successfully!", log_file, append = TRUE)
        
    }, error = function(e) {
        writeLines(paste("Error during Seurat clustering:", e\$message), log_file, append = TRUE)
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
    END_VERSIONS
    """

    stub:
    """
    touch serial_clustered_seurat_object.rds
    touch pca_plots.pdf
    touch clustering_UMAP_plots_1_0.1.pdf


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
    END_VERSIONS
    """
}
