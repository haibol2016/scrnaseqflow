process FGSEA {
    tag "${meta.id ?: 'gsea'}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-fgsea:1.28.0--r42hdfd78af_0' :
        'biocontainers/r-fgsea:1.28.0--r42hdfd78af_0' }"

    input:
    tuple val(meta), path(de_results)
    val species  // species for msigdbr-latin names
    val gene_col
    val l2fc_col
    val min_size
    val max_size
    val top_n

    output:
    tuple val(meta), path("gsea_results.csv")          , emit: gsea_results
    tuple val(meta), path("gsea_plots.pdf")            , emit: gsea_plots
    path "versions.yml"                                , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    Rscript <<EOF
suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(dplyr)
  library(ggplot2)
  library(readxl)
  library(openxlsx)
  library(patchwork)
})

# Load DE results in a xlsx workbook
# get all sheets in the workbook
get_rank_list <- function(de_results, gene_col, l2fc_col) {
  sheets <- readxl::excel_sheets(de_results)
  rnk_list <- lapply(sheets, function(sheet) {
    rt <- readxl::read_xlsx(de_results, sheet = sheet)
    required_cols <- c(gene_col, l2fc_col)
    if (!all(required_cols %in% colnames(rt))) {
      stop(paste("Some required columns are missing: ", 
           paste(setdiff(required_cols, colnames(rt)), collapse=", ")))
    }
    rt <- rt %>% dplyr::filter(!is.na(.data[[gene_col]]), !is.na(.data[[l2fc_col]]))
    
    # In case duplicates per gene, keep max abs(log2FC) record
    rt <- rt %>% group_by(.data[[gene_col]]) %>% slice_max(order_by = abs(.data[[l2fc_col]]), n = 1, with_ties = FALSE) %>% ungroup()

    ranks <- setNames(rt[[l2fc_col]], rt[[gene_col]])
    ranks <- sort(ranks, decreasing = TRUE)
    ranks
  })
  names(rnk_list) <- sheets
  rnk_list
}

# Fetch all gene sets from msigdbr for a valid species
get_msigdbr <- function(species) {
  # 20 species supported by msigdbr by default
  if (!species %in% msigdbr_species()\$species_name) stop("Invalid species: ", species, " Valid species: ", paste(msigdbr_species()\$species_name, collapse=", "))
  all_gene_sets <- msigdbr(species = species)
  if (nrow(all_gene_sets) == 0) stop("msigdbr returned no gene sets; check species")
  # split by gs_name
  msigdbr_list = split(x = all_gene_sets,
                       f = ifelse(all_gene_sets\$gs_subcollection == "", all_gene_sets\$gs_collection,
                                  paste(all_gene_sets\$gs_collection,
                                        all_gene_sets\$gs_subcollection, sep = "_")))
  
  
  msigdbr_list <- lapply(msigdbr_list, function(.x){
    split(.x\$gene_symbol , f= .x\$gs_name)
  })
  names(msigdbr_list) <- gsub(":", "-", names(msigdbr_list))
  msigdbr_list
}

# Run fgsea
sc_fgsea <- function(rnk,
                     msigdbr_list,
                     cluster_name,  
                     contrast,
                     min_size,
                     max_size,
                     nproc,
                     top_n){
  fgseaRes <-  mapply(function(.pathways, .genes) {
    res <- fgsea(pathways = .pathways,
                 stats    = .genes,
                 minSize  = min_size,
                 eps      = 0.0,
                 nproc = nproc,
                 scoreType = "std",
                 gseaParam = 1,
                 maxSize  = max_size)
    res <- res[order(res\$padj, decreasing = FALSE), ]
    res <- res[res\$padj < 0.1, ]
    res
  }, msigdbr_list,
  MoreArgs = list(.genes =  rnk), SIMPLIFY = FALSE)
  
  names(fgseaRes) <- names(msigdbr_list)
  
  write.xlsx(fgseaRes,
             file = paste0("Cluster_", cluster_name,"_contrast_", 
                            contrast, ".edgeR.fgsea.xlsx"),
             asTable = FALSE, overwrite = TRUE,
             rowNames = FALSE, colNames = TRUE,
             sheetName = substr(names(fgseaRes), 1, 30))
  # plot top n enriched pathways by NES and adjust p-value using bubble plot
  pdf(paste0("Cluster_", cluster_name,"_contrast_", 
             contrast, ".edgeR.fgsea.bubble_plot.pdf"),
      width = 12, height = 10)
  plot_list <- mapply(function(x, y) {
      # keep only the top n enriched pathways by NES and adjust p-value
      x <- x[order(abs(x\$NES), decreasing = TRUE), ]
      top_n <- min(nrow(x), top_n)
      x <- x[1:top_n, ]
      x <- x[order(x\$NES, decreasing = TRUE), ]
      x\$pathway <- factor(x\$pathway, levels = x\$pathway)
      p <- ggplot(x, aes(x = NES, y= pathway, 
                  size = size, color = padj)) +
          geom_point() + ggtitle(y) + theme(plot.title = element_text(hjust = 0.5))
      p
  }, fgseaRes, names(fgseaRes), SIMPLIFY = FALSE)
  print(wrap_plots(plot_list, ncol = 1))
  dev.off()
  fgseaRes
}
tryCatch({
  rnk_list <- get_rank_list("${de_results}", "${gene_col}", "${l2fc_col}")
  cluster_name <- gsub(".*cluster_(.+?)_.*", "\\1", "${de_results}")
  msigdbr_list <- get_msigdbr("${species}")
  fgseaRes <- mapply(function(rnk, rnk_name) {
    sc_fgsea(rnk, msigdbr_list, cluster_name, 
            contrast = rnk_name, 
            min_size = min_size, 
            max_size = max_size, 
            nproc = nproc, 
            top_n = top_n)
  }, rnk_list, names(rnk_list), 
  MoreArgs = list(msigdbr_list = msigdbr_list, 
                  cluster_name = cluster_name, 
                  min_size = ${min_size}, 
                  max_size = ${max_size}, 
                  nproc = ${task.cpus}, 
                  top_n = ${top_n}), 
                  SIMPLIFY = FALSE)  
}, error = function(e) {
  print(e)
  stop("Error in fgsea analysis")
})
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-fgsea: \$( Rscript -e "cat(as.character(packageVersion('fgsea')))" )
        r-msigdbr: \$( Rscript -e "cat(as.character(packageVersion('msigdbr')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-dplyr: \$( Rscript -e "cat(as.character(packageVersion('dplyr')))" )
        r-readxl: \$( Rscript -e "cat(as.character(packageVersion('readxl')))" )
        r-openxlsx: \$( Rscript -e "cat(as.character(packageVersion('openxlsx')))" )
        r-patchwork: \$( Rscript -e "cat(as.character(packageVersion('patchwork')))" )
    END_VERSIONS
    """

    stub:
    """
    touch gsea_results.csv
    touch leading_edge_genes.csv
    touch gsea_plots.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-fgsea: "1.28.0"
        r-msigdbr: "7.5.1"
        r-ggplot2: "3.3.6"
        r-dplyr: "1.0.10"
        r-readxl: "1.4.3"
        r-openxlsx: "4.2.5"
        r-patchwork: "1.1.2"
    END_VERSIONS
    """
}
