process SEURAT_INTEGRATION {
    tag "integration"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    path seurat_objects  // [[meta, seurat_object_rds], [meta, seurat_object_rds], ...]
    val integration_method // "fpca", "cca", "rpca", "jpca", "rlsi", "harmony"
    val normalization_method // "LogNormalize" or "SCT"
    val nfeatures
    val npcs



    output:
    path "integrated_seurat_object.rds"     , emit: integrated_object
    path "versions.yml"                     , topic: versions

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
    log_file <- "seurat_integration_log.txt"
    writeLines(paste("Starting Seurat integration using method:", "${integration_method}"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat objects from different sources
    read_seurat_objects <- function(seurat_objects_path) {
        writeLines("Reading Seurat objects...", log_file, append = TRUE)
        
        seurat_files <- list.files(seurat_objects_path, 
                                   pattern = "_doublet_filtered_seurat_object\\.rds$", 
                                   full.names = TRUE)
        if (length(seurat_files) == 0) {
            stop("No Seurat object files found")
        }
        writeLines(paste("Found", length(seurat_files), "Seurat object files"), log_file, append = TRUE)
        
       
        names(seurat_files) <- gsub("_doublet_filtered_seurat_object\\.rds$", "", 
                                    basename(seurat_files))
        
        seurat_list <- lapply(seurat_files, function(x) {
            readRDS(x)
        })
        names(seurat_list) <- names(seurat_files)

        seurat_list
    }

    # Function to normalize and find variable features
    normalize_and_find_variable_features <- function(seurat_list, 
                                                     normalization_method, 
                                                     nfeatures, npcs) {
        writeLines(paste("Normalizing data using method:", normalization_method), 
                         log_file, append = TRUE)
        
        if (normalization_method == "SCT") {
            seurat_list <- lapply(seurat_list, function(x) {
                x <- SCTransform(x, verbose = FALSE)
            })
        } else {
            seurat_list <- lapply(seurat_list, function(x) {
                x <- NormalizeData(x, verbose = FALSE)
            })
        }

        seurat_list <- lapply(seurat_list, function(x) {
            x <- FindVariableFeatures(x, selection.method = "vst", 
            nfeatures = nfeatures, verbose = FALSE)
            x <- ScaleData(x, vars.to.regress = c("percent.mt", "nCount_RNA"), 
                           verbose = FALSE)
            x <- RunPCA(x, verbose = FALSE)
            x
        })
        seurat_list
    }   

    # Function to perform integration using different methods
    perform_integration <- function(seurat_list, 
                                    integration_method, 
                                    npcs, nfeatures, 
                                    normalization_method) {
        writeLines(paste("Performing integration using method:", integration_method), 
                  log_file, append = TRUE)
        
        if (integration_method %in% c("fpca", "cca", "rpca", 
                                     "jpca", "rlsi")) {
            # Find integration features
            features <- SelectIntegrationFeatures(object.list = seurat_list, 
                                                 nfeatures = nfeatures)
            # Prepare integration anchors
            anchors <- FindIntegrationAnchors(object.list = seurat_list, 
                                           anchor.features = features,
                                           reduction = integration_method,
                                           dims = 1:npcs)
            
            # Integrate data
            integrated_obj <- IntegrateData(anchorset = anchors,
                                            normalization.method = normalization_method,
                                            dims = 1:npcs,
                                            features.to.integrate = features)
            
        }  else if (integration_method == "harmony") {
            # Harmony integration
            # Merge objects first
            integrated_obj <- merge(seurat_list[[1]], y = seurat_list[-1],
                                    add.cell.ids = names(seurat_list))
            integrated_obj[["RNA"]] <- split(integrated_obj[["RNA"]], f = integrated_obj\$Method)
            
            # normalize the data
            integrated_obj <- NormalizeData(integrated_obj, verbose = FALSE)
            integrated_obj <- FindVariableFeatures(integrated_obj, selection.method = "vst", 
            nfeatures = nfeatures, verbose = FALSE)
            integrated_obj <- ScaleData(integrated_obj, vars.to.regress = c("percent.mt", "nCount_RNA"), 
                                       verbose = FALSE)
            integrated_obj <- RunPCA(integrated_obj, verbose = FALSE)

            integrated_obj <- IntegrateLayers(integrated_obj, 
                                              method = HarmonyIntegration,
                                              orig.reduction = "pca",
                                              new.reduction = "harmony",
                                              verbose = FALSE)
            writeLines("Integration completed successfully", log_file, append = TRUE)
        } else {
            stop(paste("Unknown integration method:", integration_method))
        }
        integrated_obj
    }


    # Main execution
    tryCatch({
        # Read Seurat objects
        seurat_list <- read_seurat_objects("./")
                
        # Normalize and find variable features
        seurat_list <- normalize_and_find_variable_features(seurat_list, 
                                       "${normalization_method}", ${nfeatures}, ${npcs})
        
        # Perform integration
        integrated_obj <- perform_integration(seurat_list,
                                   "${integration_method}", ${npcs}, 
                                   ${nfeatures}, "${normalization_method}")
        
        saveRDS(integrated_obj, file = "integrated_seurat_object.rds")
    }, error = function(e) {
        writeLines(paste("Error during Seurat integration:", e\$message), log_file, append = TRUE)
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
    touch integrated_seurat_object.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
    END_VERSIONS
    """
}
