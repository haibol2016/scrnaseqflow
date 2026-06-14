process SEURAT_FINAL_CLUSTERING {
    tag "final_clustering"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    tuple val(algorithm), path(seurat_object)
    val resolution


    output:
    tuple val(['algorithm': algorithm, 'resolution': resolution]), path ("final_clustered_seurat_object.rds") , emit: final_clustered_object
    path "final_clustering_plots.pdf"        , emit: final_clustering_plots
    path "versions.yml"                      , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    Rscript <<EOF
    library(Seurat)
    library(ggplot2)
    library(patchwork)

    # Set up logging
    log_file <- "seurat_final_clustering_log.txt"
    writeLines(paste("Starting final Seurat clustering using algorithm:", "${algorithm}"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat object and silhouette scores
    read_inputs <- function(seurat_object_path) {
        # Read Seurat object
        seurat_obj <- readRDS(seurat_object_path)
        writeLines(paste("Seurat object loaded with", ncol(seurat_obj), "cells and", nrow(seurat_obj), "genes"), log_file, append = TRUE)
        seurat_obj
    }

    # Function to clean Seurat object and perform final clustering
    perform_final_clustering <- function(seurat_obj, 
                                         resolution, algorithm) {
        writeLines("Cleaning Seurat object and performing final clustering...", log_file, append = TRUE)
        
        # Remove all existing clustering columns
        cluster_cols <- grep("integrated_snn_res\\.|seurat_clusters|kmeans_clusters|hierarchical_clusters", 
                           colnames(seurat_obj@meta.data), value = TRUE)
        
        if (length(cluster_cols) > 0) {
            seurat_obj@meta.data <- seurat_obj@meta.data[, !colnames(seurat_obj@meta.data) %in% cluster_cols]
        }
        
        # Perform final clustering with best resolution
        seurat_obj <- FindClusters(seurat_obj, resolution = resolution, 
                                   algorithm = algorithm, verbose = FALSE)

        writeLines("Final clustering completed successfully", log_file, append = TRUE)
        return(seurat_obj)
    }

    # Function to create final clustering plots
    create_final_clustering_plots <- function(seurat_obj, 
                                              resolution, 
                                              algorithm) {
        pdf_file <- "final_clustering_UMAP_plots.pdf"
        pdf(pdf_file, width = 12, height = 5)
        
        # Plot 1: UMAP colored by seurat clusters
        p1 <- DimPlot(seurat_obj, reduction = "umap", 
                      group.by = "seurat_clusters", 
                      pt.size = 0.5, label = TRUE, repel = TRUE) +
            ggtitle(paste("Final Clusters -", algorithm, 
                         "(Resolution:", resolution, ")")) 
        p2 <- DimPlot(seurat_obj, reduction = "umap", 
                      group.by = "orig.ident", 
                      pt.size = 0.5) 
        print(p1 + p2)
        dev.off()

        # Plot 2: UMAP split by sample (assembled with patchwork)
        pdf_file <- "final_clustering_UMAP_plots_by_sample.pdf"
        pdf(pdf_file, width = 5*min(4, length(unique(seurat_obj\$orig.ident))),
            height = 5*ceiling(length(unique(seurat_obj\$orig.ident))/4))
        p2 <- DimPlot(seurat_obj, reduction = "umap",
                      ncol = min(4, length(unique(seurat_obj\$orig.ident))),
                      group.by = "seurat_clusters", 
                      split.by = "orig.ident",
                      label = TRUE,
                      repel = TRUE,
                      pt.size = 0.5) 
        print(p2)
        dev.off()

        # Plot 3: UMAP split by sample groups
        if ("group" %in% colnames(seurat_obj@meta.data)) {
            pdf_file <- "final_clustering_UMAP_plots_by_group.pdf"
            pdf(pdf_file, width = 5*min(4, length(unique(seurat_obj\$group))),
                height = 5*ceiling(length(unique(seurat_obj\$group))/4))
            p3 <- DimPlot(seurat_obj, reduction = "umap",
                          ncol = min(4, length(unique(seurat_obj\$group))),
                          group.by = "seurat_clusters", 
                          split.by = "group",
                          label = TRUE,
                          repel = TRUE,
                          pt.size = 0.5) 
            print(p3)
            dev.off()
        }

       # plot 4: umap plots showing cell cycle  
       pdf_file <- "final_clustering_UMAP_plots_showing_cell_cycle.pdf"
       pdf(pdf_file, width = 15, height = 5)
       p6 <- DimPlot(seurat_obj,       
                     reduction = "umap",
                     group.by = "Phase",
                     pt.size = 0.5,
                     label = TRUE,
                     repel = TRUE)
       print(p6)
       dev.off()

       # plot 5: umap plots showing metadata columns 2-9
       pdf_file <- "final_clustering_UMAP_plots_showing_metadata_columns_2-9.pdf"
       pdf(pdf_file, width = 10, height = 20)
       p7 <- FeaturePlot(seurat_obj, 
                     features = colnames(seurat_obj@meta.data)[2:9],
                     ncol = 2,
                     reduction = "umap",
                     pt.size = 0.5,
                     label = FALSE,
                     order = TRUE) & theme(text = element_text(size=8),
                                           legend.position = 'right',
                                           axis.title.y.right = element_text(size = 8))
       print(p7)
       dev.off()

        writeLines(paste("Final clustering plots saved to:", pdf_file), log_file, append = TRUE)
    }

    # Main execution
    tryCatch({
        # Read inputs
        seurat_obj <- read_inputs("${seurat_object}")

        # Perform final clustering
        seurat_obj <- perform_final_clustering(seurat_obj, 
                                               ${resolution}, 
                                               "${algorithm}")
        
        # Create final clustering plots
        create_final_clustering_plots(seurat_obj, ${resolution}, 
                                      "${algorithm}")
        saveRDS(seurat_obj, file = "final_clustered_seurat_object.rds")
        writeLines("Final Seurat clustering completed successfully!", log_file, append = TRUE)
        
    }, error = function(e) {
        writeLines(paste("Error during final Seurat clustering:", e\$message), log_file, append = TRUE)
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
    END_VERSIONS
    """

    stub:
    """
    touch final_clustered_seurat_object.rds
    touch final_clustering_UMAP_plots.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
    END_VERSIONS
    """
}
