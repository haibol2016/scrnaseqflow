process DOUBLET_FINDER {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    tuple val(meta), path(seurat_object_rds)
    val normalization_method

    output:
    tuple val(meta), path("${prefix}_doublet_plots.pdf")      , emit: doublet_plots
    tuple val(meta), path("${prefix}_doublet_filtered_seurat_object.rds")   , emit: seurat_object
    path "versions.yml"                                       , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id

    """
    Rscript <<EOF
library(Seurat)
library(DoubletFinder)
library(ggplot2)
library(patchwork)

# Set up logging
log_file <- "${prefix}_doubletfinder_log.txt"
writeLines(paste("Starting DoubletFinder for sample:", "${prefix}"), log_file)
writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

# Function to preprocess Seurat object for DoubletFinder
preprocess_seurat <- function(seurat_object_rds, sample_id, 
                              normalization_method = "LogNormalize") {
    writeLines("Preprocessing Seurat object for DoubletFinder...", log_file, append = TRUE)
    
    # Create Seurat object
    seurat_obj <- readRDS(seurat_object_rds)
    
    # Normalize data
    seurat_obj <- NormalizeData(seurat_obj, normalization.method = normalization_method, 
                                scale.factor = 10000, verbose = FALSE)
    
    # Find variable features (default nfeatures = 2000)
    seurat_obj <- FindVariableFeatures(seurat_obj, 
                                       selection.method = "vst", nfeatures = 2000)
    
    # Scale data
    seurat_obj <- ScaleData(seurat_obj,
                            vars.to.regress = c("percent.mt", "nCount_RNA"),
                            verbose = FALSE)
    
    # Run PCA
    seurat_obj <- RunPCA(seurat_obj)
    
    pdf_file <- paste0(sample_id, "_pca_plots.pdf")
    pdf(pdf_file, width = 15, height = 10)
    p1 <- ElbowPlot(seurat_obj, ndims = 50, reduction = "pca")
    print(p1)
    dev.off()

    # Run UMAP
    seurat_obj <- RunUMAP(seurat_obj, dims = 1:40, verbose = FALSE)

    return(seurat_obj)
}

# Function to run DoubletFinder
run_doubletfinder <- function(seurat_obj, doublet_rate = NULL, 
                              pN = 0.25, pK = NULL, nExp = NULL,
                              PCs = 1:40) {
    writeLines("Running DoubletFinder...", log_file, append = TRUE)
    
    # convert SeuratObject V5 to V3 to compatible with DoubletFinder
    seurat_obj_v3 <- seurat_obj
    seurat_obj_v3[["RNA"]] <- as(object = seurat_obj[["RNA"]], Class = "Assay")
    
    # doublet rate
    if (is.null(doublet_rate)) {
        writeLines("Doublet rate not provided, using default value of 0.008 per \
                    1000 recovered cells for 10x Genomics", log_file, append = TRUE)
        doublet_rate <- 0.008
    } else {
        writeLines(paste("Doublet rate provided:", doublet_rate), log_file, append = TRUE)
    }

    # Calculate expected number of doublets if not provided
    if (is.null(nExp) || nExp == 0) {
        nExp <- round(doublet_rate * ncol(seurat_obj_v3)/1000)
        writeLines(paste("Calculated expected doublets:", nExp), log_file, append = TRUE)
    }
    
    # Perform parameter sweep to find optimal pK if not provided
    if (is.null(pK) || pK == 0) {
        writeLines("Performing parameter sweep to find optimal pK...", log_file, append = TRUE)
        sweep.res <- paramSweep(seurat_obj_v3)
        sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
        bcmvn <- find.pK(sweep.stats)
        
        # Select optimal pK
        pK <- as.numeric(as.character(bcmvn\$pK[which.max(bcmvn\$BCmetric)][1]))
        writeLines(paste("Optimal pK found:", pK), log_file, append = TRUE)
    }
    
    # Run DoubletFinder
    seurat_obj_v3 <- doubletFinder(seurat_obj_v3, PCs = PCs, pN = pN, 
                                pK = pK, nExp = nExp)
      
    seurat_obj_v3
}

# Function to create doublet plots
create_doublet_plots <- function(seurat_obj, sample_id) {
    pdf_file <- paste0(sample_id, "_doublet_plots.pdf")
    pdf(pdf_file, width = 11, height = 5)
    
    # Get doublet classification column
    doublet_col <- grep("DF.classifications", colnames(seurat_obj@meta.data), value = TRUE)
    
    # UMAP plot colored by doublet classification
    p1 <- DimPlot(seurat_obj, reduction = "umap", group.by = doublet_col) +
        labs(title = paste("UMAP - Doublet Classification -", sample_id))
    p2 <- DimPlot(seurat_obj, reduction = "umap", group.by = "orig.ident") +
        labs(title = paste("UMAP - Original Identities -", sample_id))
    print(p1 + p2)

    # Violin plot of doublet scores
    score_col <- grep("pANN", colnames(seurat_obj@meta.data), value = TRUE)
    if (length(score_col) > 0) {
        p3 <- VlnPlot(seurat_obj, features = score_col, group.by = doublet_col) +
            labs(title = paste("Doublet Scores -", sample_id))
        p4 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", 
                             feature2 = score_col, group.by = doublet_col) +
            labs(title = paste("UMI Counts vs Doublet Score -", sample_id))
        print(p3 + p4)
    }

    # violin plot of nFeature_RNA and nCount_RNA by doublet classification
    p5 <- VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA"), group.by = doublet_col) +
        labs(title = paste("nFeature_RNA and nCount_RNA -", sample_id))
    p6 <- FeatureScatter(seurat_obj, feature1 = "nFeature_RNA", 
                         feature2 = "nCount_RNA", group.by = doublet_col) +
        labs(title = paste("nFeature_RNA vs nCount_RNA -", sample_id))
    print(p5 + p6)

    dev.off()
}

# Function to filter doublets
filter_doublets <- function(seurat_obj_v5, seurat_obj_v3) {
    
    # Get doublet classification column
    doublet_col <- grep("DF.classifications", colnames(seurat_obj_v3@meta.data), value = TRUE)
    
    # Get initial cell count
    initial_cells <- ncol(seurat_obj_v5)
    
    # Filter out doublets
    seurat_obj_v5 <- seurat_obj_v5[, seurat_obj_v3@meta.data[, doublet_col] == "Singlet"]
    
    # Get final cell count
    final_cells <- ncol(seurat_obj_v5)
    
    writeLines(paste("Filtered cells:", initial_cells, "->", final_cells, 
                    "(", round((final_cells/initial_cells)*100, 2), "% retained)"), 
                    log_file, append = TRUE)
    
    seurat_obj_v5
}

tryCatch({
    # Preprocess Seurat object
    seurat_obj <- preprocess_seurat(seurat_object_rds, sample_id = "${prefix}", 
                                    normalization_method = "${normalization_method}")
    
    # Run DoubletFinder
    seurat_obj_v3 <- run_doubletfinder(seurat_obj)
    
    # Create doublet plots
    create_doublet_plots(seurat_obj_v3, "${prefix}")
    
    # Filter doublets
    seurat_obj_filtered <- filter_doublets(seurat_obj, seurat_obj_v3)
    
    # Save filtered Seurat object
    saveRDS(seurat_obj_filtered, file = "${prefix}_doublet_filtered_seurat_object.rds")
    writeLines("DoubletFinder completed successfully", log_file, append = TRUE)
}, error = function(e) {
    writeLines(paste("Error during DoubletFinder:", e\$message), log_file, append = TRUE)
    stop(e)
})
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-doubletfinder: \$( Rscript -e "cat(as.character(packageVersion('DoubletFinder')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
    END_VERSIONS
    """

    stub:
    """   
    touch ${prefix}_doublet_plots.pdf
    touch ${prefix}_doublet_filtered_seurat_object.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-doubletfinder: \$( Rscript -e "cat(as.character(packageVersion('DoubletFinder')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
    END_VERSIONS
    """
}
