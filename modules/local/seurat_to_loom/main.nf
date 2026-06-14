process SEURAT_TO_LOOM {
    tag "seurat_to_loom"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    path(seurat_object)
    val subset_group     // subset the Seurat object by a group for scVelo analysis

    output:
    path("seurat.loom"),       emit: loom_file
    path "seurat.umap.csv",    emit: umap_coordinates
    path("seurat.cluster_info.csv"), emit: cluster_info
    path "versions.yml", topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    subset_group = subset_group ?: 'NULL'
    """
    Rscript <<EOF
    library(Seurat)
    library(SeuratDisk)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        seurat_obj <- readRDS(seurat_object_path)
        seurat_obj
    }

    # Function to convert Seurat to loom
    convert_seurat_to_loom <- function(seurat_obj, 
                                       subset_group = NULL, 
                                       output_file = "seurat.loom") {
        # Ensure the Seurat object has the default assay set
        if (is.null(DefaultAssay(seurat_obj))) {
            DefaultAssay(seurat_obj) <- "RNA"
        }

        # check if the required umap reduction and metadata columns exist in the Seurat object
        if (!"umap" %in% names(seurat_obj@reductions)) {
            stop("UMAP reduction not found in Seurat object. Please check the Seurat object.")
        }
        required_cols <- c("seurat_clusters", "group")
        if (!all(required_cols %in% colnames(seurat_obj@meta.data))) {
            stop("Required columns not found in Seurat object metadata. \\
            Please check the Seurat object.")
        }
                
        umap <- as.data.frame(seurat_obj@reductions\$umap@cell.embeddings)
        umap\$Barcode <- rownames(umap)
        colnames(umap)[1:2] <- c("X Coordinate",  "Y Coordinate")
        umap <- umap[, c(3,1,2)]
        write.table(umap, file = "seurat.umap.csv",
                    quote = FALSE, row.names = FALSE, sep = ",")
               
        cluster <- seurat_obj@meta.data[, "seurat_clusters", drop = FALSE]
        cluster\$Barcode <- rownames(cluster)
        cluster <- cluster[, c("Barcode", "seurat_clusters")]
        write.table(cluster, file = "seurat.cluster_info.csv",
                    quote = FALSE, row.names = FALSE, sep = ",")
       
        
        if (!is.null(subset_group)) {
            if ("group" %in% colnames(seurat_obj@meta.data)) {
                seurat_obj <- subset(seurat_obj, subset = get("group") == subset_group)
                print(paste("Subset Seurat object to group:", subset_group, "- Cells:", ncol(seurat_obj)))
            } else {
                stop("subset_group specified but 'group' column not found in metadata. \\
                Please check the Seurat object.")
            }
        }

        # Convert Seurat to loom format
        # SeuratDisk::as.loom() converts Seurat object to loom
        seurat_loom <- SeuratDisk::as.loom(seurat_obj, filename = output_file, 
                            verbose = FALSE, overwrite = TRUE)
        seurat_loom\$close_all()
        print(paste("Successfully converted Seurat object to loom:", output_file))
    }

    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        print(paste("Seurat object loaded. Cells:", ncol(seurat_obj), "Genes:", nrow(seurat_obj)))
        
        # Convert to loom
        output_filename <- "seurat.loom"
        
        subset_group <- NULL
        if ("${subset_group}" != 'NULL') {
            subset_group <- "${subset_group}"
        }
        convert_seurat_to_loom(seurat_obj, subset_group, output_filename)
        
        print("Conversion completed successfully!")
        
    }, error = function(e) {
        print(paste("Error during conversion:", e\$message))
        stop(e)
    })
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-seuratdisk: \$( Rscript -e "cat(as.character(packageVersion('SeuratDisk')))" )
    END_VERSIONS
    """

    stub:
    """
    touch seurat.loom
    touch seurat.umap.csv
    touch seurat.cluster_info.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: "5.0.1"
        r-seuratdisk: "0.0.0.9020"
    END_VERSIONS
    """
}

