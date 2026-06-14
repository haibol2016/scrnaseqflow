process SOUPX_AMBIENT_REMOVAL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container 'docker.io/nemat1976/soupx:v1.6.2'

    input:
    tuple val(meta), path(cellranger_outs_dir)


    output:
    tuple val(meta), path("${prefix}/corrected_matrix.rds")     , emit: corrected_matrix
    path "versions.yml"                                  , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id

    """
    Rscript <<EOF
    library(SoupX)
    ## Helper function
    post_check <- function(sc, out) {
    cntSoggy <- rowSums(sc\$toc > 0)
    cntStrained <- rowSums(out > 0)
    print(tail(sort((cntSoggy - cntStrained)/cntSoggy), n = 20))
    print(tail(sort(rowSums(sc\$toc > out)/rowSums(sc\$toc > 0)), n = 20))
    }


    #' Correct ambient RNA in droplet-based scRNA-seq data by SoupX
    #'
    #' @description This function corrects ambient RNA in droplet-based scRNA-seq data by SoupX.
    #'
    #' @param path_to_outs Top level cellranger output directory (the directory that contains the raw_gene_bc_matrices folder).
    #' @param sample_name  Unique sample name
    #' @param contamination_frac Manually specified contamination fraction in (0, 1). Used only when the automatical estimation
    #'  of contamination fraction fails.
    #'
    #' @returns A table of decimals, ie. original counts with background RNA level removed by SoupX. 



    soupx_correction <- function(path_to_outs = NULL, 
                                sample_name = NULL, 
                                contamination_frac = 0.1) {
    if (is.null(path_to_outs) || is.null(sample_name)) {
        message("`path_to_outs` is a path to the directory that contains \
        the raw_gene_bc_matrices and filtered_gene_bc_matrices folders output by CellRanger.")
        stop("path_to_outs and sample_name must be provided")
    }
    
    sc <- SoupX::load10X(path_to_outs)
    tryCatch({ 
        message("Estimating contamination fraction automatically...")
        sc <- SoupX::autoEstCont(sc)
        out <- SoupX::adjustCounts(sc)  #A modified version of count table, with background contamination removed.
        colnames(out) <- paste0(sample_name, "_", colnames(out))
        
        # Investigating changes in expression: at the fraction of cells that were non-zero 
        # now set to zero after correction.
        post_check(sc, out)
        
        out
    }, error = function(e) {
        message("Error in SoupX::autoEstCont: ", e\$message)
        message("Using manual contamination fraction: ", contamination_frac)
        
        sc <- SoupX::setContaminationFraction(sc, 
                                    contFrac = contamination_frac, 
                                    forceAccept = TRUE)
        out <- SoupX::adjustCounts(sc)
        colnames(out) <- paste0(sample_name, "_", colnames(out))
        
        # Investigating changes in expression: at the fraction of cells that were non-zero 
        # now set to zero after correction.
        post_check(sc, out)
        
        out
    })
    }

    corrected_matrix <-soupx_correction (path_to_outs = "${cellranger_outs_dir}", 
                                sample_name = "${prefix}", 
                                contamination_frac = 0.1)
    saveRDS(corrected_matrix, "${prefix}/corrected_matrix.rds")
    EOF
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-soupx: \$( Rscript -e "cat(as.character(packageVersion('SoupX')))" )
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: meta.id
    """
    mkdir -p ${prefix}
    touch ${prefix}/corrected_matrix.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-soupx: \$( Rscript -e "cat(as.character(packageVersion('SoupX')))" )
    END_VERSIONS
    """
}
