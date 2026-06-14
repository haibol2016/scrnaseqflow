process SEURAT_QC_COMBINED {
    tag "combined"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    val matrix_tuples  // List of tuples: [[meta1, matrix_dir1], [meta2, matrix_dir2], ...]
    val mito_pattern
    val min_features
    val min_counts
    val max_mito_percent
    val remove_mito_genes  // boolean


    output:
    path "combined_seurat_qc"                , emit: qc_dir
    path("split_seurat_objects/*.rds")      , emit: split_seurat_objects
    path "versions.yml"                      , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    
    // Convert boolean to R boolean value (TRUE/FALSE without quotes)
    // When interpolated, 'TRUE' becomes TRUE (R boolean), not 'TRUE' (R string)
    def remove_mito_genes_r = remove_mito_genes ? 'TRUE' : 'FALSE'
    def matrix_dirs= matrix_tuples.collect {it -> it[1].toString() }.join(',')
    def sample_ids = matrix_tuples.collect {it -> it[0].id}.join(',')
    
    """
    mkdir -p combined_seurat_qc
    mkdir -p split_seurat_objects
    
    Rscript <<EOF
library(Seurat)
library(ggplot2)
library(patchwork)
library(Matrix)

matrix_dirs <- unlist(strsplit("${matrix_dirs}", ","))
sample_ids <- unlist(strsplit("${sample_ids}", ","))

# Function to read serialized Seurat object
read_serialized_seurat_object <- function(matrix_dir) {
    matrix_file <- dir(matrix_dir, pattern = ".rds$", full.names = TRUE)
    seurat_obj <- readRDS(matrix_file)
    seurat_obj
}

# Function to perform Seurat QC on combined object
qc <- function(seurat_obj, mito_pattern) {
    mito_genes <- rownames(seurat_obj)[grep(pattern = mito_pattern, 
                                       x = toupper(rownames(seurat_obj)))] 
    seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, features = mito_genes)
    
    # Calculate ribosomal gene percentage
    ribo_genes <- rownames(seurat_obj)[grep(pattern = "^(M)?RP[SL]", 
                                            x = toupper(rownames(seurat_obj))) &
                                       !grepl(pattern = "^RPS6K", 
                                              x = toupper(rownames(seurat_obj)))]
    if (length(ribo_genes) > 0) {
        seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(seurat_obj, features = ribo_genes)
    } else {
        seurat_obj[["percent.ribo"]] <- 0
    }
    
    # Calculate hemoglobin gene percentage (if present)
    hb_genes <- rownames(seurat_obj)[grep(pattern = "^HB[ABEGMQZ]", x = toupper(rownames(seurat_obj)))]
    if (length(hb_genes) > 0) {
        seurat_obj[["percent.hb"]] <- PercentageFeatureSet(seurat_obj, features = hb_genes)
    } else {
        seurat_obj[["percent.hb"]] <- 0
    }

    # Calculate number of genes detected per UMI
    seurat_obj[["log10_genes_per_umi"]] <- log10(seurat_obj\$nFeature_RNA / seurat_obj\$nCount_RNA)
    
    # cell cycle scoring
    s_genes <-  cc_genes\$s.genes
    s_genes <-  rownames(seurat_obj)[toupper(rownames(seurat_obj)) %in% s_genes]
    g2m_genes <- cc_genes\$g2m.genes
    g2m_genes <-  rownames(seurat_obj)[toupper(rownames(seurat_obj)) %in% g2m_genes]
    seurat_obj <- CellCycleScoring(seurat_obj, s.features = s_genes, 
                                   g2m.features = g2m_genes)
    seurat_obj
}


# Function to create QC plots for combined object
create_combined_qc_plots <- function(seurat_obj, mito_pattern, 
                                     min_features, min_counts, max_mito_percent) {
    pdf_file <- "combined_qc_plots.pre_filtering.pdf"
    pdf(pdf_file, width = 10, height = max(10, length(unique(seurat_obj\$orig.ident)) * 1.5))
    
    # Violin plots for QC metrics by sample
    p1 <- VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt",
                                           "percent.ribo", "percent.hb"), 
                   split.by = "orig.ident", ncol = 3, pt.size = 0) 
    print(p1)
    
    # Scatter plots
    p2 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA",
                         feature2 = "percent.mt", group.by = "orig.ident") +
        geom_hline(yintercept = max_mito_percent, linetype = "dashed", color = "red") +
        geom_vline(xintercept = min_counts, linetype = "dashed", color = "red") +
        labs(title = "UMI Counts vs Mitochondrial %", 
             x = "UMI Counts", 
             y = "% Mitochondrial Genes")
    
    p3 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", 
                         feature2 = "nFeature_RNA", group.by = "orig.ident") +
        geom_hline(yintercept = min_features, linetype = "dashed", color = "red") +
        geom_vline(xintercept = min_counts, linetype = "dashed", color = "red") +
        labs(title = "UMI Counts vs Number of Genes", 
             x = "UMI Counts", 
             y = "Number of Genes")

    p4 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA",
                             feature2 = "percent.ribo", group.by = "orig.ident") +
            labs(title = "UMI Counts vs Ribosomal %", 
                 x = "UMI Counts", 
                 y = "% Ribosomal Genes")

    #  ridge plots for number of genes detected per UMI (library complexity)
    p5 <- RidgePlot(seurat_obj, features = "log10_genes_per_umi",
                    group.by = "orig.ident") + 
        labs(title = "Ridge Plot of Number of Genes Detected per UMI", 
             x = "log10(Number of Genes Detected per UMI)")


    print(p2 + p3 + p4 + p5)

    # ridgeplot to visualize the distribution of mitochodrial percentage by sample
    p6 <- RidgePlot(seurat_obj, features = "percent.mt", group.by = "orig.ident")
    print(p6)

    dev.off()
}

filter_combined_cells <- function(seurat_obj, min_features, min_counts,
                                  max_mito_percent, remove_mito_genes_r, mito_pattern) {
    # filter cells based on hard thresholds
    seurat_obj <- subset(seurat_obj, subset = 
        nFeature_RNA > min_features & 
        nCount_RNA > min_counts & 
        percent.mt < max_mito_percent)

    # remove genes expressed in less than 10 cells
    cDat <- LayerData(JoinLayers(seurat_obj), assay = "RNA", layer = "counts")
    selected_f <- rownames(seurat_obj)[rowSums(cDat > 0) > 10]

    # remove mitochondrial genes if requested
    if (remove_mito_genes_r) {
        mito_genes <- rownames(seurat_obj)[grep(pattern = mito_pattern, 
                                        x = toupper(rownames(seurat_obj)))]
        selected_f <- setdiff(selected_f, mito_genes)
    }
    seurat_obj <- subset(seurat_obj, features = selected_f)
    seurat_obj
}

# plot the distribution of the QC metrics post filtering
plot_qc_metrics_post_filtering <- function(seurat_obj) {
    pdf_file <- "combined_qc_plots.post_filtering.pdf"
    pdf(pdf_file, width = max(15, length(unique(seurat_obj\$orig.ident)) * 1.5), height = 5)
    VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt",
                                    "percent.ribo", "percent.hb"), 
            split.by = "orig.ident", ncol = 3, pt.size = 0)
    dev.off()
}

# split the combined seurat object into individual sample seurat objects
split_combined_seurat_object <- function(seurat_obj) {
    for (sample_id in unique(seurat_obj\$orig.ident)) {
        seurat_obj_i <- subset(seurat_obj, subset = orig.ident == sample_id)
        saveRDS(seurat_obj_i, file = file.path("split_seurat_objects", 
                                                paste0(sample_id, "_SeuratObject.rds")))
    }
}

# Main execution
tryCatch({
    # Combine count matrices from all samples
    seurat_objs <- lapply(matrix_dirs, read_serialized_seurat_object)
    if (length(seurat_objs) == 1) {
        seurat_obj <- seurat_objs[[1]]
    } else {
        seurat_obj <- merge(x = seurat_objs[[1]], 
                          y = seurat_objs[2:length(seurat_objs)],
                          add.cell.ids = sample_ids)
    }
    
    # Perform Seurat QC on combined object
    seurat_obj <- qc(seurat_obj, mito_pattern = "${mito_pattern}")
    
    # Create QC plots
    create_combined_qc_plots(seurat_obj, "${mito_pattern}", 
                             ${min_features}, ${min_counts}, ${max_mito_percent})
    
    # Filter cells
    seurat_obj_filtered <- filter_combined_cells(seurat_obj, ${min_features}, ${min_counts},
                                                 ${max_mito_percent}, ${remove_mito_genes_r}, "${mito_pattern}")
    
    # plot the distribution of the QC metrics post filtering
    plot_qc_metrics_post_filtering(seurat_obj_filtered)

    # split the combined seurat object into individual sample seurat objects
    split_combined_seurat_object(seurat_obj_filtered)

}, error = function(e) {
    writeLines(paste("Error during combined Seurat QC:", e\$message))
    stop(e)
})
EOF
    mv *.pdf combined_seurat_qc/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
        r-Matrix: \$( Rscript -e "cat(as.character(packageVersion('Matrix')))" )
        r-jsonlite: \$( Rscript -e "cat(as.character(packageVersion('jsonlite')))" )
    END_VERSIONS
    """

    stub:
    """
    mkdir -p combined_seurat_qc
    touch combined_seurat_qc/combined_qc_plots.pre_filtering.pdf
    touch combined_seurat_qc/combined_qc_plots_post_filtering.pdf
    touch combined_seurat_object.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
        r-Matrix: \$( Rscript -e "cat(as.character(packageVersion('Matrix')))" )
        r-jsonlite: \$( Rscript -e "cat(as.character(packageVersion('jsonlite')))" )
    END_VERSIONS
    """
}
