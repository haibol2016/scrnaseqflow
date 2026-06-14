process SCCCOMP_ANALYSIS {
    tag "sccomp"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-seurat:5.0.1--r42hdfd78af_0' :
        'biocontainers/r-seurat:5.0.1--r42hdfd78af_0' }"

    input:
    path seurat_object
    val cluster_column
    val condition_column
    val contrasts   // "condition1-condition2,condition1-condition3"

    output:
    path "cluster_wise_composition.csv"        , emit: cluster_wise_composition
    path "sample_wise_composition.csv"        , emit: sample_wise_composition
    path "cell_composition_plots.pdf"         , emit: composition_plots
    path "sccomp_results.csv"                 , emit: sccomp_results
    path "sccomp_plots.pdf"                    , emit: sccomp_plots
    path "versions.yml"                       , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    Rscript <<EOF
    library(Seurat)
    library(ggplot2)
    library(dplyr)
    library(tidyr)
    library(readr)
    library(sccomp)

    # Set up logging
    log_file <- "sccomp_analysis_log.txt"
    writeLines(paste("Starting sccomp analysis"), log_file)
    writeLines(paste("Timestamp:", Sys.time()), log_file, append = TRUE)

    # Function to read Seurat object
    read_seurat_object <- function(seurat_object_path) {
        writeLines("Reading Seurat object...", log_file, append = TRUE)
        seurat_obj <- readRDS(seurat_object_path)
        seurat_obj
    }

    # Function to validate metadata columns
    validate_metadata <- function(seurat_obj, cluster_column = NULL, 
                                  condition_column = NULL) {
        writeLines("Validating metadata columns...", log_file, append = TRUE)
        
        # Check if cluster column exists
        if (is.null(cluster_column) || !cluster_column %in% colnames(seurat_obj@meta.data)) {
            stop(paste("Cluster column '", cluster_column, "' not found."))
        }
        
        # Check if condition column exists (optional for sccomp)
        if (is.null(condition_column) || !condition_column %in% colnames(seurat_obj@meta.data)) {
            stop(paste("Condition column '", condition_column, "' not found."))
        }
    }
    
    ## function to calculate the composition data
    calculate_composition_data <- function(seurat_obj, cluster_column) {
        composition_data <- seurat_obj@meta.data %>%
            group_by(orig.ident, !!sym(cluster_column)) %>%
            summarise(count = n(), .groups = 'drop') %>%
            rename(sample = orig.ident, cluster = !!sym(cluster_column))
        composition_data
    }

    # Function to calculate cluster-wise cell composition per sample
    calculate_cluster_wise_composition <- function(composition_data) {
        writeLines("Calculating cluster-wise cell composition per sample...", log_file, append = TRUE)
        
        # Calculate percentages
        composition_data <- composition_data %>%
            group_by(sample) %>%
            mutate(total_cells = sum(count)) %>%
            mutate(percentage = round(count / total_cells * 100, 3)) %>%
            ungroup()
        
        # Create wide format for easier viewing
        composition_wide <- composition_data %>%
            select(sample, cluster, count, percentage) %>%
            pivot_wider(names_from = cluster, 
                       values_from = c(count, percentage), 
                       values_fill = 0,
                       names_sep = "_")
        list(long = composition_data, wide = composition_wide)
    }

    # Function to calculate sample-wise cell composition per cluster
    calculate_sample_wise_composition <- function(composition_data) {
        writeLines("Calculating sample-wise cell composition per cluster...", log_file, append = TRUE)
        
        # Calculate percentages
        composition_data <- composition_data %>%
            group_by(cluster) %>%
            mutate(total_cells = sum(count)) %>%
            mutate(percentage = round(count / total_cells * 100, 3)) %>%
            ungroup()
            
        # Create wide format for easier viewing
        composition_wide <- composition_data %>%
            select(cluster, sample, count, percentage) %>%
            pivot_wider(names_from = sample, 
                       values_from = c(count, percentage), 
                       values_fill = 0,
                       names_sep = "_")
        
        list(long = composition_data, wide = composition_wide)
    }

    # Function to create exploratory composition plots
    create_composition_plots <- function(cluster_wise_data, sample_wise_data) {
        pdf_file <- "cell_composition_plots.pdf"
        pdf(pdf_file, width = 14, height = 10)
        
        # Plot 1: Cluster composition per sample (stacked bar chart)
        p1 <- ggplot(cluster_wise_data\$long, 
                    aes(x = sample, y = percentage, fill = cluster)) +
            geom_bar(stat = "identity", position = "fill") +
            labs(title = "Cluster Composition Across Samples (Proportion)",
                 x = "Sample", 
                 y = "Proportion of Cells",
                 fill = "Cluster") +
            theme_minimal()
        print(p1)
        
        # Plot 2: Cluster composition per sample (absolute counts)
        p2 <- ggplot(cluster_wise_data\$long, 
                    aes(x = sample, y = count, fill = cluster)) +
            geom_bar(stat = "identity", position = "stack") +
            labs(title = "Cluster Composition Across Samples (Absolute Counts)",
                 x = "Sample", 
                 y = "Number of Cells",
                 fill = "Cluster") +
            theme_minimal()
        print(p2)
        
        # Plot 3: Sample composition per cluster (stacked bar chart)
        p3 <- ggplot(sample_wise_data\$long, 
                    aes(x = cluster, y = percentage, fill = sample)) +
            geom_bar(stat = "identity", position = "fill") +
            labs(title = "Sample Composition Across Clusters (Proportion)",
                 x = "Cluster", 
                 y = "Proportion of Cells",
                 fill = "Sample") +
            theme_minimal()
        print(p3)
        
        # Plot 4: Sample composition per cluster (absolute counts)
        p4 <- ggplot(sample_wise_data\$long, 
                    aes(x = cluster, y = count, fill = sample)) +
            geom_bar(stat = "identity", position = "stack") +
            labs(title = "Sample Composition Across Clusters (Absolute Counts)",
                 x = "Cluster", 
                 y = "Number of Cells",
                 fill = "Sample") +
            theme_minimal()
        print(p4)
        
        # Plot 5: Heatmap of cluster composition per sample
        p5 <- ggplot(cluster_wise_data\$wide, 
                    aes(x = sample, y = cluster, fill = percentage)) +
            geom_tile(color = "white", linewidth = 0.5) +
            scale_fill_gradient(low = "white", high = "steelblue", name = "Percentage") +
            labs(title = "Cluster Composition Heatmap (Percentage)",
                 x = "Sample", 
                 y = "Cluster") +
            theme_minimal() 
        print(p5)
        
        # Plot 6: Heatmap of sample composition per cluster
        p6 <- ggplot(sample_wise_data\$wide, 
                    aes(x = cluster, y = sample, fill = percentage)) +
            geom_tile(color = "white", linewidth = 0.5) +
            scale_fill_gradient(low = "white", high = "coral", name = "Percentage") +
            labs(title = "Sample Composition Heatmap (Percentage)",
                 x = "Cluster", 
                 y = "Sample") +
            theme_minimal()
        print(p6)
        
        dev.off()
        writeLines(paste("Composition plots saved to:", pdf_file), log_file, append = TRUE)
    }

    # Function to perform sccomp differential composition analysis
    # no random effect for the condition column
    perform_sccomp_analysis <- function(seurat_obj, 
                                        cluster_column, 
                                        condition_column,
                                        contrasts) {
        writeLines("Performing sccomp differential composition analysis...", log_file, append = TRUE)
        
        sccomp_result <-  seurat_obj %>%
            sccomp_estimate(
                formula = ~ 0 + !!sym(condition_column),
                .sample = orig.ident,
                .cell_group = !!sym(cluster_column),
                bimodal_mean_variability_association = TRUE,
                # number of available cores to use for the analysis
                cores = max(1, ${task.cpus} - 1)
            ) %>%
            sccomp_remove_outliers(cores = max(1, ${task.cpus} - 1)) %>%
            sccomp_test(contrasts = contrasts)
        sccomp_result
    }

    # Function to create sccomp plots
    create_sccomp_plots <- function(seurat_obj, sccomp_result, 
                                    cluster_column, condition_column) {
        pdf_file <- "sccomp_plots.pdf"
        pdf(pdf_file, width = 12, height = 8)
        
        # boxplot of the differential composition
        p1 <- sccomp_result %>% 
            arrange(as.numeric(!!sym(cluster_column))) %>%
            mutate(!!sym(cluster_column) = factor(!!sym(cluster_column), 
                   levels = sort(unique(!!sym(cluster_column))))) %>%
            sccomp_boxplot(factor = !!sym(condition_column),
                          remove_unwanted_effects = TRUE)
        print(p1)
        
        # plot 1D interval
        p2 <- sccomp_result %>% plot_1D_intervals()
        print(p2)
        
        # plot 2D intervals
        p3 <- sccomp_result %>% plot_2D_intervals()
        print(p3)
        dev.off()
        writeLines(paste("sccomp plots saved to:", pdf_file), log_file, append = TRUE)
    }


    # Main execution
    tryCatch({
        # Read Seurat object
        seurat_obj <- read_seurat_object("${seurat_object}")
        
        # Validate metadata
        validate_metadata(seurat_obj, "${cluster_column}", "${condition_column}")
        
        # Calculate composition data
        composition_data <- calculate_composition_data(seurat_obj, "${cluster_column}")
        
        # Calculate cluster-wise composition
        cluster_wise_data <- calculate_cluster_wise_composition(composition_data)
        
        # Calculate sample-wise composition
        sample_wise_data <- calculate_sample_wise_composition(composition_data)
        
        # Save composition tables
        write_csv(cluster_wise_data\$long, "cluster_wise_composition.csv")
        write_csv(sample_wise_data\$long, "sample_wise_composition.csv")
        
        # Create composition plots
        create_composition_plots(cluster_wise_data, sample_wise_data)
        
        # Perform sccomp analysis
        contrasts = unlist(strsplit("${contrasts}", ","))
        contrasts = trimws(contrasts)
        contrasts = unique(contrasts)
        
        sccomp_output <- perform_sccomp_analysis(seurat_obj, 
                                                "${cluster_column}", 
                                                "${condition_column}",
                                                contrasts = contrasts)
        
        # Save sccomp results
        write_csv(as.data.frame(sccomp_output), "sccomp_results.csv")
        
        # Create sccomp plots
        create_sccomp_plots(seurat_obj, sccomp_output, 
                            "${cluster_column}", "${condition_column}")
        
        writeLines("sccomp analysis completed successfully!", log_file, append = TRUE)
        
    }, error = function(e) {
        writeLines(paste("Error during sccomp analysis:", e\$message), log_file, append = TRUE)
        stop(e)
    })
    EOF


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: \$( Rscript -e "cat(as.character(packageVersion('Seurat')))" )
        r-ggplot2: \$( Rscript -e "cat(as.character(packageVersion('ggplot2')))" )
        r-dplyr: \$( Rscript -e "cat(as.character(packageVersion('dplyr')))" )
        r-tidyr: \$( Rscript -e "cat(as.character(packageVersion('tidyr')))" )
        r-readr: \$( Rscript -e "cat(as.character(packageVersion('readr')))" )
        r-sccomp: \$( Rscript -e "cat(as.character(packageVersion('sccomp')))" )
    END_VERSIONS
    """

    stub:
    """
    touch cluster_wise_composition.csv
    touch sample_wise_composition.csv
    touch cell_composition_plots.pdf
    touch sccomp_results.csv
    touch sccomp_plots.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-seurat: "5.0.1"
        r-ggplot2: "3.3.6"
        r-dplyr: "1.0.10"
        r-tidyr: "1.2.0"
        r-readr: "2.1.4"
        r-sccomp: "1.0.0"
    END_VERSIONS
    """
}

