process SCRAN_FINDMARKERS {
    tag "scran_findmarkers"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bioconductor-scran:1.30.0--r42hdfd78af_0' :
        'biocontainers/bioconductor-scran:1.30.0--r42hdfd78af_0' }"

    input:
    tuple val(algorithm), path(seurat_object)
    val cluster_column
    val wildtype_samples
    val top_n

    output:
    path("Scran_scoreMarkers_by_cluster.xlsx")  , emit: cluster_markers_excel
    path("Scran_top_markers_*.pdf")  , emit: top_markers_plots
    path "versions.yml"                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    Rscript <<EOF
    library(scran)
    library(Seurat)
    library(SingleCellExperiment)
    library(ggplot2)
    library(openxlsx)

    # Set up logging
    log_file <- "scran_findmarkers_log.txt"
    writeLines(paste("Starting scran marker identification"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        writeLines("Reading Seurat object...", log_file, append = TRUE)
        
        seurat_obj <- readRDS(seurat_object_path)
        seurat_obj
    }

    # Function to filter for wild type samples only
    filter_wildtype_samples <- function(seurat_obj, wildtype_samples) {
        writeLines("Filtering for wild type samples only...", log_file, append = TRUE)
        
        # Parse wild type samples
        wt_samples <- unlist(strsplit(wildtype_samples, ","))
        wt_samples <- trimws(wt_samples)  # Remove whitespace

        # Get available samples
        available_samples <- unique(seurat_obj@meta.data[["orig.ident"]])
         
        # Check which wild type samples are available
        wt_samples_available <- wt_samples[wt_samples %in% available_samples]
        wt_samples_missing <- wt_samples[!wt_samples %in% available_samples]
        
        if (length(wt_samples_missing) > 0) {
            writeLines(paste("Warning: Wild type samples not found:", paste(wt_samples_missing, collapse = ", ")), log_file, append = TRUE)
        }
        
        if (length(wt_samples_available) == 0) {
            stop("No wild type samples found in the dataset")
        }
        
        # Filter Seurat object for wild type samples only
        seurat_wt <- subset(seurat_obj, 
                            subset = orig.ident %in% wt_samples_available)
        seurat_wt <- JoinLayers(seurat_wt)
        DefaultAssay(seurat_wt) <- "RNA"
        seurat_wt
    }

    # Function to convert Seurat to SingleCellExperiment
    seurat_to_sce <- function(seurat_obj) {
        writeLines("Converting Seurat object to SingleCellExperiment...", log_file, append = TRUE)
        
        # Create SingleCellExperiment object
        sce <- as.SingleCellExperiment(seurat_obj)      
        sce
    }

    # Function to find cluster markers using pairwise comparison
    find_cluster_markers <- function(sce, cluster_column, block) {
        writeLines("Finding cluster markers using pairwise comparison...", 
        log_file, append = TRUE)
        
        # Check if cluster column exists
        if (!cluster_column %in% colnames(colData(sce))) {
            stop(paste("Cluster column '", cluster_column, "' not found in colData"))
        }
        
        # Get cluster information
        clusters <- as.factor(colData(sce)[[cluster_column]])
        
        # find marker using scran::scoreMarkers
        markers <- scoreMarkers(sce, clusters = clusters, 
                                full.stats = TRUE,
                                block = block)
        
        # reformat markers to a list of dataframes
        markers <- lapply(markers, function(x) {
            x <- as.data.frame(x)
            x\$gene <- rownames(x)
            x <- x[, c("gene", setdiff(colnames(x), "gene"))]
            # Sort by mean AUC (if available) or mean logFC
            if ("mean.AUC" %in% colnames(x)) {
                x <- x[order(x\$mean.AUC, decreasing = TRUE), ]
            } else if ("mean.logFC.cohen" %in% colnames(x)) {
                x <- x[order(abs(x\$mean.logFC.cohen), decreasing = TRUE), ]
            }
            x
        })
        markers
    }

    # plot top n markers for each cluster ordered by mean AUC or mean logFC
    plot_top_markers <- function(seurat_obj, markers_list, top_n) {
        markers_list <- lapply(markers_list, function(x) {
            n_rows <- min(top_n, nrow(x))
            x <- x[1:n_rows, ]
            x\$gene
        })
        
        # violin plot of top n markers for each cluster
        features2plot <- unique(unlist(markers_list))
        if (length(features2plot) > 1) {        
            pdf_file <- "Scran_top_markers_violin_plots_control_samples.pdf"
            pdf(pdf_file, height = max(10, length(features2plot) * 0.25), 
                width = 8)
            p <- VlnPlot(seurat_obj,
                        features = features2plot,
                        pt.size = 0,
                        sort = TRUE,
                        flip = TRUE,
                        stack = TRUE) & theme(legend.position = 'none')
            print(p)
            dev.off()

            # dot plot of top n markers for each cluster
            pdf_file <- "Scran_top_markers_dot_plots_control_samples.pdf"
            pdf(pdf_file, height = max(10, length(features2plot) * 0.25), 
                width = 8)
            p <- DotPlot(seurat_obj,
                        features = features2plot,
                        cols = c("lightblue", "darkred")) & theme(legend.position = 'none')
            print(p)
            dev.off()

            # feature plot of top n markers for each cluster
            # decide number of pages needed
            num_pages <- ceiling(length(features2plot) / 20)
            for (i in seq_len(num_pages)){
                if (i < num_pages){
                    height <- 25
                    indx <- (1+(i-1)*20):(20*i)
                } else {
                    height <- ceiling((length(features2plot) %% 20)/4) * 5
                    indx <- (1+(i-1)*20):length(features2plot)
                }

                pdf(file = paste0("Scran_top_markers_feature_plots_control_samples_part.", i, ".pdf"),
                    height = height, width = 21)
                p <- FeaturePlot(seurat_obj,
                            features = features2plot[indx],
                            reduction = "umap",
                            ncol = 4,
                            pt.size = 0.5,
                            label = FALSE,
                            order = TRUE,
                            min.cutoff = "q10") & theme(text = element_text(size=8),
                                                        legend.position = "right",
                                                        axis.title.y.right = element_text(size = 8))
                print(p)
                dev.off()
            }
        }
    }

    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        # Filter for wild type samples only
        seurat_wt <- filter_wildtype_samples(seurat_obj, 
                                            "${wildtype_samples}")
        
        # Convert to SingleCellExperiment
        sce <- seurat_to_sce(seurat_wt)
        
        # Find cluster markers using pairwise comparison
        if ("block" %in% colnames(colData(sce))) {
            block <- colData(sce)[["block"]]
        } else {
            block <- NULL
        }
        markers_result <- find_cluster_markers(sce, "${cluster_column}", block)
        
        # plot top n markers for each cluster
        plot_top_markers(seurat_wt, markers_result, ${top_n})
        
        # save markers to Excel file
        write.xlsx(markers_result, file = "Scran_scoreMarkers_by_cluster.xlsx", 
                   asTable = FALSE, overwrite = TRUE, 
                   rowNames = TRUE, colNames = TRUE, 
                   sheetName = substr(names(markers_result), 1, 31))
        writeLines("Scran scoreMarkers completed successfully!", log_file, append = TRUE)
        
    }, error = function(e) {
        writeLines(paste("Error during scran marker identification:", e\$message), log_file, append = TRUE)
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-scran: \$( Rscript -e "cat(as.character(packageVersion('scran')))" )
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        bioconductor-singlecellexperiment: \$( Rscript -e "cat(as.character(packageVersion('SingleCellExperiment')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-openxlsx: \$( Rscript -e "cat(as.character(packageVersion('openxlsx')))" )
    END_VERSIONS
    """

    stub:
    """
    touch Scran_scoreMarkers_by_cluster.xlsx
    touch Scran_top_markers_violin_plots_control_samples.pdf
    touch Scran_top_markers_dot_plots_control_samples.pdf
    touch Scran_top_markers_feature_plots_control_samples_part.1.pdf
    touch Scran_top_markers_feature_plots_control_samples_part.2.pdf
    touch Scran_top_markers_feature_plots_control_samples_part.3.pdf
    touch Scran_top_markers_feature_plots_control_samples_part.4.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-scran: "1.30.0"
        r-seurat: "5.0.1"
        bioconductor-singlecellexperiment: "1.20.0"
        r-ggplot2: "3.3.6"
        r-openxlsx: "4.2.5"
    END_VERSIONS
    """
}
