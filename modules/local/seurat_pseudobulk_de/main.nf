process SEURAT_PSEUDOBULK_DE {
    tag "pseudobulk_de"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    path seurat_object
    val cluster_column
    val condition_column
    val min_cells_per_cluster
    val min_cells_per_condition
    val test_use
    val logfc_threshold
    val pval_threshold
    val random_seed
    val output_format
    val use_sva
    val contrasts

    output:
    path "pseudobulk_de_results.csv"        , emit: pseudobulk_de_results
    path "pseudobulk_de_genes_by_cluster.xlsx" , emit: pseudobulk_de_genes_excel
    path "pseudobulk_de_plots.pdf"          , emit: pseudobulk_de_plots
    path "pseudobulk_de_summary.txt"        , emit: pseudobulk_de_summary
    path "top_pseudobulk_de_genes.csv"      , emit: top_pseudobulk_de_genes
    path "pseudobulk_counts.csv"            , emit: pseudobulk_counts
    path "versions.yml"                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    
    // Convert Groovy boolean to R boolean value (TRUE/FALSE without quotes)
    // When interpolated, 'TRUE' becomes TRUE (R boolean), not 'TRUE' (R string)
    def use_sva_r = use_sva ? 'TRUE' : 'FALSE'

    """
    Rscript <<EOF
    library(Seurat)
    library("SingleCellExperiment")
    library(ggplot2)
    library(enhancedVolcano)
    library(patchwork)
    library(edgeR)
    library(Matrix)
    library(openxlsx)
    library(limma)
    library(sva)
    library(ggfortify)
    library(pheatmap)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        seurat_obj <- readRDS(seurat_object_path)
        seurat_obj
    }

    # Function to validate metadata and filter clusters
    validate_and_filter_clusters <- function(seurat_obj,
                                            cluster_column,
                                            condition_column, 
                                            min_cells_per_cluster, 
                                            min_cells_per_condition) {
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
        
        # Check if we have at least 2 conditions
        if (length(conditions) < 2) {
            stop("At least 2 conditions are required for differential expression analysis")
        }
     
        # Filter clusters based on cell count and condition representation
        valid_clusters <- c()
        
        for (cluster in clusters) {
            cluster_cells <- subset(seurat_obj, subset = cluster_column == cluster)
            cluster_conditions <- unique(cluster_cells@meta.data[[condition_column]])
            
            # Check if cluster has enough cells
            if (ncol(cluster_cells) < min_cells_per_cluster) {
                next
            }
            
            # Check if cluster has cells from multiple conditions
            if (length(cluster_conditions) < 2) {
                next
            }
            
            # Check if at least two conditions have enough cells per cluster 
            condition_counts <- table(cluster_cells@meta.data[[condition_column]])
            
            if (sum(condition_counts >= min_cells_per_condition) < 2) {
                next
            }
            
            valid_clusters <- c(valid_clusters, cluster)
        }
        
        if (length(valid_clusters) == 0) {
            stop("No valid clusters found for pseudobulk analysis")
        }
        return(valid_clusters)
    }

    # adjust expression data for unwanted variation
    get.adj <- function(log_cpm = NULL,
                    design = NULL,
                    meta.data = NULL,
                    n.groups = 2) {
        if (n.groups == ncol(design)) {
            log_cpm
        } else {
            fit <- lmFit(log_cpm, design = design)
            n.cols <- ncol(design)
            nuance.cols <- seq.int(n.cols)[-c(seq.int(n.groups))]
            adj.exp <- log_cpm - fit\$coefficients[, nuance.cols] %*% t(design[, nuance.cols])
            adj.exp
        }
    }

    # Function to create pseudobulk counts
    create_pseudobulk_counts <- function(seurat_obj, cluster_column){
        try(seurat_obj <- JoinLayers(seurat_obj))       
        pseudobulk_data <- AggregateExpression(seurat_obj, 
                                               group.by = c("orig.ident", cluster_column, "group"),
                                               assay = "RNA",
                                               return.seurat = TRUE)
        metadata <- unique(seurat_obj@meta.data[,c("orig.ident", "group")])
        pseudobulk_data <- SplitObject(pseudobulk_data, split.by = cluster_column)
        
        # convert to singlecellexperiment object
        pseudobulk_data <- lapply(pseudobulk_data, function(x) {
            sce <- as.SingleCellExperiment(x)
            sce
        })
        pseudobulk_data
    }
    
    # Function to perform edgeR differential expression for all contrasts for a single cluster
    edgeR_deg <- function(counts,
                        sva = TRUE,
                        cluster_name,
                        contrasts,
                        meta.data = NULL) {
        # filter out genes with low expression
        y <- DGEList(counts = counts, group = meta.data\$group, remove.zeros = TRUE)
        keep <- filterByExpr(y, group = meta.data\$group)
        y <- y[keep, , keep.lib.sizes = FALSE]
        y <- calcNormFactors(y, method = "TMM")
        group <- factor(meta.data\$group, levels = unique(meta.data\$group))
        design <- mod <- model.matrix(~ 0 + group, data = meta.data)
        mod0 <- model.matrix(~ 1, data = meta.data)

        # PCA analysis before SVA
        raw_cpm <- edgeR::cpm(y, normalized.lib.sizes = TRUE, 
                    log = TRUE, prior.count = 0.25)
        pc1 <- prcomp(t(raw_cpm), scale = TRUE, center = TRUE, retx = TRUE)
        pdf(file = paste0("PCA.before.SVA.cluster_", cluster_name, ".pdf"),
                width = 4.5, height = 4.2)
        autoplot(pc1, data = meta.data, colour = 'group', 
                size = 4, label = TRUE)
        dev.off()

        # sva analysis
        if (sva) {
            sva_results <- svaseq(as.matrix(y\$counts), mod, mod0)
            meta.data <- cbind(meta.data, sva_results\$sv)

            formula <- as.formula(paste("~ 0+ group +",
                                        paste(colnames(meta.data)[grepl("^sv", 
                                            colnames(meta.data))],
                                            collapse = "+")))
            design <- model.matrix(formula, data = meta.data)
        }
        colnames(design)[1:length(unique(meta.data\$group))] <- unique(meta.data\$group)
        
        # contrast matrix
        contrasts_full <- makeContrasts(contrasts = contrasts, levels = design)

        # PCA analysis after SVA
        adjusted_cpm <- get.adj(log_cpm = raw_cpm,
                        design = design,
                        meta.data = meta.data,
                        n.groups = length(unique(meta.data\$group)))
        pc2 <- prcomp(t(adjusted_cpm), scale = TRUE, center = TRUE, retx = TRUE)
        pdf(file = paste0("PCA.after.SVA.cluster_", cluster_name, ".pdf"),
                width = 4.5, height = 4.2)
        autoplot(pc2, data = meta.data, colour = 'group', 
                size = 4, label = TRUE)
        dev.off()
        
        # differential expression analysis using edgeR
        y <- estimateDisp(y, design = design)
        fit <- glmFit(y, design = design)

        de_results <- lapply(colnames(contrasts_full), function(.name) {
            result <- glmLRT(fit, contrast = contrasts_full[, .name])
            de <- edgeR::topTags(result, n = Inf, sort.by = "PValue", 
                                 adjust.method = "BH")\$table

            # order by p-value
            de <- de[order(de\$PValue), ]
            de\$contrast <- .name
            de\$cluster <- cluster_name
            de
        })
        names(de_results) <- names(contrasts)
        # save de_results to excel
        write.xlsx(de_results, file = paste0("edgeR_de_results_", cluster_name, ".xlsx"),
                   asTable = FALSE, overwrite = TRUE,
                   rowNames = TRUE, colNames = TRUE,
                   sheetName = substr(names(de_results), 1, 31))
        de_results
    }


    # Function to perform edgeR differential expression
    perform_edgeR_de <- function(pseudobulk_data, 
                                 min_cells_per_condition,
                                 valid_clusters, 
                                 test_use = "lrt", 
                                 sva = TRUE, 
                                 contrasts) {
         # Set random seed for reproducibility
        set.seed(12345)
        
        # filter pseudobulk data to only include valid clusters
        pseudobulk_data <- pseudobulk_data[names(pseudobulk_data) %in% valid_clusters]
        # Perform DE analysis for each cluster
        de_results <- mapply(function(.sce, .cluster) {
            # Get samples for this cluster
            counts <- assays(.sce)\$counts
            meta.data <- colData(.sce)
            num_replicates_per_condition <- table(meta.data\$group)
            # remove group with less than 2 replicates
            invalid_groups <- names(num_replicates_per_condition)[num_replicates_per_condition < 2]
            message(paste("Invalid groups (less than 2 replicates):", paste(invalid_groups, collapse = ", ")))
            if (length(invalid_groups) > 0) {
                valid_samples <- !meta.data\$group %in% invalid_groups
                meta.data <- meta.data[valid_samples, ]
                counts <- counts[, valid_samples]
                
                # filter contrasts to only include valid groups
                invalid_contrasts <- c()
                for (g in invalid_groups) {
                    for (contrast in contrasts) {
                        .contrast <- gsub("\\s+", "", unlist(strsplit(contrast, "-")))
                        if (g %in% .contrast) {
                            invalid_contrasts <- c(invalid_contrasts, contrast)
                        }
                    }
                }
                message(paste("Invalid contrasts:", paste(invalid_contrasts, collapse = ", ")))
                contrasts <- setdiff(contrasts, invalid_contrasts)
            }

            if (length(contrasts) > 0) {
                cluster_de_results <- edgeR_deg(counts,
                                            sva = sva,
                                            cluster_name = .cluster,
                                            contrasts = contrasts,
                                            meta.data = meta.data)   
                cluster_de_results
            }
        }, pseudobulk_data, names(pseudobulk_data), SIMPLIFY = FALSE)

        names(de_results) <- names(pseudobulk_data)
        de_results   # list of lists of data frames: [cluster_name] -> [contrast] -> data frame
    }

    # Function to create pseudobulk DE plots
    create_pseudobulk_de_plots <- function(pseudobulk_data,
                                            pval_threshold, 
                                            logfc_threshold,
                                            de_results) {
        # create volcano plots
        p_volcano_list <- list()
        for (cluster in names(de_results)) {
            cluster_de <- de_results[[cluster]]
            for (contrast in names(cluster_de)) {
                cluster_de_results <- cluster_de[[contrast]]
                p_volcano <- enhancedVolcano(cluster_de_results,
                                    lab = rownames(cluster_de_results),
                                    x = "logFC",
                                    y = "FDR",
                                    title = paste("Pseudobulk Volcano Plot - Cluster", cluster),
                                    subtitle = contrast,
                                    pCutoff = pval_threshold,
                                    FCcutoff = logfc_threshold)
                p_volcano_list[[paste(cluster, contrast, sep = "_")]] <- p_volcano
            }
        }
        
        # save volcano plots to pdf
        pdf(file = "pseudobulk_volcano_plots.pdf", width = 16, 
            height = 5 * ceiling(length(p_volcano_list)/4))
        print(wrap_plots(p_volcano_list, ncol = 4))
        dev.off()

              
        # Pseudobulk counts heatmap
        for (cluster in names(de_results)) {
            cluster_de <- de_results[[cluster]]
            cluster_pseudobulk_counts <- assays(pseudobulk_data[[cluster]])\$counts
            cluster_sample_metadata <- colData(pseudobulk_data[cluster])

            for (contrast in names(cluster_de)) {
                cluster_de_results <- cluster_de[[contrast]]
                # filter genes by FDR and log fold change
                cluster_de_results <- cluster_de_results[!is.na(cluster_de_results\$FDR) & cluster_de_results\$FDR <= pval_threshold & 
                                                        !is.na(cluster_de_results\$logFC) & abs(cluster_de_results\$logFC) >= logfc_threshold, ]
                de_genes <- rownames(cluster_de_results)

                # filter sample involved in the contrast
                sample_related <- cluster_sample_metadata\$group %in% unlist(strsplit(contrast, "-"))
                cluster_pseudobulk_counts <- cluster_pseudobulk_counts[, sample_related]
                cluster_sample_metadata <- cluster_sample_metadata[sample_related, ]

                pdf(file = paste0("pseudobulk_counts_heatmap_cluster_", cluster, "_contrast_", contrast, ".pdf"), 
                    width = 6, height = max(2, 0.01* length(de_genes)))
                pheatmap::pheatmap(
                    log2(cluster_pseudobulk_counts[de_genes, ] + 1),
                    scale = "row",
                    annotation_col = cluster_sample_metadata[, "group", drop = FALSE],
                    cluster_rows = TRUE,
                    cluster_cols = TRUE,
                    show_rownames = FALSE,
                    show_colnames = TRUE,
                    main = paste("Pseudobulk Counts Heatmap - Cluster", cluster),
                    subtitle = contrast
                )
                dev.off()
            }
        }
    }

    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        # Validate metadata and filter clusters
        valid_clusters <- validate_and_filter_clusters(seurat_obj, 
                                                      "${cluster_column}", 
                                                      "${condition_column}", 
                                                       ${min_cells_per_cluster}, 
                                                       ${min_cells_per_condition})
        message(paste("Valid clusters:", paste(valid_clusters, collapse = ", ")))
        
        # Create pseudobulk counts
        pseudobulk_data <- create_pseudobulk_counts(seurat_obj, "${cluster_column}")
        
        # Perform edgeR differential expression
        contrasts <- unique(gsub("\\s+", "", unlist(strsplit("${contrasts}", ","))))
        de_results <- perform_edgeR_de(pseudobulk_data, ${min_cells_per_condition},
                                       valid_clusters, 
                                       "${test_use}", ${use_sva_r}, contrasts)
        
        # Create pseudobulk DE plots
        create_pseudobulk_de_plots(pseudobulk_data, ${pval_threshold},
                                   ${logfc_threshold}, de_results)            
    }, error = function(e) {
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
        r-edger: \$( Rscript -e "cat(as.character(packageVersion('edgeR')))" )
        r-matrix: \$( Rscript -e "cat(as.character(packageVersion('Matrix')))" )
        r-openxlsx: \$( Rscript -e "cat(as.character(packageVersion('openxlsx')))" )
        r-limma: \$( Rscript -e "cat(as.character(packageVersion('limma')))" )
        r-sva: \$( Rscript -e "cat(as.character(packageVersion('sva')))" )
        r-ggfortify: \$( Rscript -e "cat(as.character(packageVersion('ggfortify')))" )
        r-pheatmap: \$( Rscript -e "cat(as.character(packageVersion('pheatmap')))" )
    END_VERSIONS
    """

    stub:
    """
    touch pseudobulk_de_results.csv
    touch pseudobulk_de_genes_by_cluster.xlsx
    touch pseudobulk_de_plots.pdf
    touch pseudobulk_de_summary.txt
    touch top_pseudobulk_de_genes.csv
    touch pseudobulk_counts.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: "5.0.1"
        r-ggplot2: "3.3.6"
        r-patchwork: "1.1.2"
        r-edger: "3.40.2"
        r-matrix: "1.5.0"
        r-openxlsx: "4.2.5"
        r-limma: "3.58.0"
        r-sva: "3.48.0"
        r-ggfortify: "0.4.16"
        r-pheatmap: "1.0.12"
    END_VERSIONS
    """
}
