/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQ_RENAME           } from '../modles/local/fastq_rename/main'
include { FASTQ_TRIM_R1          } from '../modules/local/fastq_trim_r1/main'
include { CELLRANGER_MKGTF       } from '../modules/local/cellranger/mkgtf/main'
include { CELLRANGER_MKREF       } from '../modules/local/cellranger/mkref/main'
include { CELLRANGER_COUNT       } from '../modules/local/cellranger/count/main'
include { VELOCYTO               } from '../modules/local/velocyto/main'
include { SCVELO                 } from '../modules/local/scvelo/main'
include { STAR_MKREF             } from '../modules/local/star/mkref/main'
include { STARSOLO               } from '../modules/local/star/solo/main'
include { SIMPLEAF_INDEX         } from '../modules/local/simpleaf/index/main'
include { SIMPLEAF_QUANT         } from '../modules/local/simpleaf/quant/main'
include { KALLISTO_INDEX         } from '../modules/local/kallisto/index/main'
include { KALLISTO_QUANT         } from '../modules/local/kallisto/quant/main'
include { MATRIX_CONVERSION      } from '../modules/local/matrix_conversion/main'
include { EMPTYDROPS_FILTER      } from '../modules/local/cell_filtering/main'
include { SOUPX_AMBIENT_REMOVAL  } from '../modules/local/ambient_rna_removal/main'
include { SEURAT_QC_COMBINED     } from '../modules/local/seurat_qc_combined/main'
include { DOUBLET_FINDER         } from '../modules/local/doubletfinder/main'
include { SEURAT_INTEGRATION     } from '../modules/local/seurat_integration/main'
include { SEURAT_CLUSTERING      } from '../modules/local/seurat_clustering/main'
include { SEURAT_CLUSTERING_FINAL } from '../modules/local/seurat_clustering_final/main'
include { SEURAT_MARKERS         } from '../modules/local/seurat_markers/main'
include { SEURAT_DIFFERENTIAL_EXPRESSION } from '../modules/local/seurat_differential_expression/main'
include { SEURAT_PSEUDOBULK_DE   } from '../modules/local/seurat_pseudobulk_de/main'
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_scrnaseqflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow SCRNASEQFLOW {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    main:

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()
    
    //
    // MODULE: Prepare genome index using CellRanger mkref (optional)
    //
    if (params.build_genome_index && params.fasta_for_index && params.gtf_for_index) {
        CELLRANGER_MKREF (
            params.fasta_for_index,
            params.gtf_for_index,
            params.genome_name,
            params.ref_version
        )
        ch_versions = ch_versions.mix(CELLRANGER_MKREF.out.versions.first())
    }
    
    //
    // MODULE: Prepare Simpleaf genome index (optional)
    //
    if (params.build_simpleaf_index && params.fasta_for_simpleaf && params.gtf_for_simpleaf) {
        SIMPLEAF_INDEX (
            params.fasta_for_simpleaf,
            params.gtf_for_simpleaf,
            params.simpleaf_genome_name,
            params.simpleaf_sjdb_overhang,
            params.simpleaf_genome_sa_index_nbases,
            params.simpleaf_decoy_paths,
            params.simpleaf_include_introns
        )
        ch_versions = ch_versions.mix(SIMPLEAF_INDEX.out.versions.first())
    }
    
    //
    // MODULE: Prepare kallisto-bustools genome index (optional)
    //
    if (params.build_kallisto_index && params.fasta_for_kallisto && params.gtf_for_kallisto) {
        KALLISTO_INDEX (
            params.fasta_for_kallisto,
            params.gtf_for_kallisto,
            params.kallisto_genome_name,
            params.kallisto_workflow_type,
            params.kallisto_include_introns
        )
        ch_versions = ch_versions.mix(KALLISTO_INDEX.out.versions.first())
    }
    
    //
    // MODULE: Prepare STAR genome index for STARsolo analysis (optional)
    //
    if (params.build_star_index && params.fasta_for_star && params.gtf_for_star) {
        STAR_MKREF (
            params.fasta_for_star,
            params.gtf_for_star,
            params.star_genome_name,
            params.sjdb_overhang,
            params.genome_sa_index_nbases
        )
        ch_versions = ch_versions.mix(STAR_MKREF.out.versions.first())
    }
    
    //
    // MODULE: Process GTF file using CellRanger mkgtf (optional)
    //
    if (!params.skip_gtf_processing && params.gtf) {
        CELLRANGER_MKGTF (
            params.gtf,
            params.gene_biotypes
        )
        ch_versions = ch_versions.mix(CELLRANGER_MKGTF.out.versions.first())
    }
    
    //
    // MODULE: Rename FASTQ files for CellRanger compatibility
    //
    FASTQ_RENAME (
        ch_samplesheet
    )
    ch_versions = ch_versions.mix(FASTQ_RENAME.out.versions.first())
    
    //
    // MODULE: Trim R1 reads based on CellRanger chemistry version (optional)
    //
    if (!params.skip_trimming) {
        FASTQ_TRIM_R1 (
            FASTQ_RENAME.out.renamed_reads,
            params.chemistry_version
        )
        ch_trimmed_reads = FASTQ_TRIM_R1.out.trimmed_reads
        ch_versions = ch_versions.mix(FASTQ_TRIM_R1.out.versions.first())
    } else {
        ch_trimmed_reads = FASTQ_RENAME.out.renamed_reads
    }
    
    //
    // MODULE: Run FastQC
    //
    FASTQC (
        ch_trimmed_reads
    )
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect{it -> it[1]})
    ch_versions = ch_versions.mix(FASTQC.out.versions.first())

    //
    // MODULE: Run CellRanger count for gene expression quantification (optional)
    //
    if (params.run_quantification && params.transcriptome) {
        CELLRANGER_COUNT (
            ch_trimmed_reads,
            params.transcriptome,
            params.chemistry_version,
            params.include_introns
        )
        ch_versions = ch_versions.mix(CELLRANGER_COUNT.out.versions.first())

        // MODULE: Run SoupX ambient RNA removal (optional)
        if (params.run_soupx_correction) {
            SOUPX_AMBIENT_REMOVAL (
                CELLRANGER_COUNT.out.raw_matrix,
                CELLRANGER_COUNT.out.filtered_matrix,
                "cellranger",
                params.soupx_clustering_method,
                params.soupx_contamination_range,
                params.soupx_force_accept,
                params.soupx_manual_contamination,
                params.soupx_round_to_int,
                params.soupx_verbose
            )
            ch_versions = ch_versions.mix(SOUPX_AMBIENT_REMOVAL.out.versions.first())
        }
        
        //
        // MODULE: Run velocyto for RNA velocity analysis (optional)
        //
        if (params.run_velocyto) {
            VELOCYTO (
                CELLRANGER_COUNT.out.bam_file,
                CELLRANGER_COUNT.out.barcodes,
                params.gtf_for_velocyto ?: "${params.transcriptome}/genes/genes.gtf"
            )
            ch_versions = ch_versions.mix(VELOCYTO.out.versions.first())
            
            //
            // MODULE: Run scVelo for improved RNA velocity analysis (optional)
            //
            if (params.run_scvelo) {
                SCVELO (
                    VELOCYTO.out.loom_file,
                    params.min_shared_counts,
                    params.n_top_genes,
                    params.n_pcs,
                    params.n_neighbors,
                    params.scvelo_analysis_mode ?: 'global',
                    params.scvelo_min_corr ?: 0.3,
                    params.scvelo_min_cells_per_lineage ?: 50
                )
                ch_versions = ch_versions.mix(SCVELO.out.versions.first())
            }
        }
    }
    
    //
    // MODULE: Run STARsolo for gene expression quantification (optional)
    //
    if (params.run_starsolo && params.star_index) {
        STARSOLO (
            ch_trimmed_reads,
            params.star_index,
            params.chemistry_version,
            params.solo_type,
            params.solo_cb_start,
            params.solo_cb_len,
            params.solo_umi_start,
            params.solo_umi_len,
            params.solo_cb_whitelist,
            params.solo_features,
            params.solo_multimappers,
            params.solo_cell_filter,
            params.solo_velocyto
        )
        ch_versions = ch_versions.mix(STARSOLO.out.versions.first())

        // MODULE: Run SoupX ambient RNA removal for STARsolo (optional)
        if (params.run_soupx_correction) {
            SOUPX_AMBIENT_REMOVAL (
                STARSOLO.out.raw_matrix,
                STARSOLO.out.filtered_matrix,
                "starsolo",
                params.soupx_clustering_method,
                params.soupx_contamination_range,
                params.soupx_force_accept,
                params.soupx_manual_contamination,
                params.soupx_round_to_int,
                params.soupx_verbose
            )
            ch_versions = ch_versions.mix(SOUPX_AMBIENT_REMOVAL.out.versions.first())
        }
    }
    
    //
    // MODULE: Run Simpleaf for gene expression quantification (optional)
    //
    if (params.run_simpleaf_quant && params.simpleaf_index && params.t2g_map) {
        SIMPLEAF_QUANT (
            ch_trimmed_reads,
            params.simpleaf_index,
            params.t2g_map,
            params.simpleaf_chemistry,
            params.simpleaf_resolution,
            params.simpleaf_threads,
            params.simpleaf_include_introns
        )
        ch_versions = ch_versions.mix(SIMPLEAF_QUANT.out.versions.first())

        // MODULE: Run SoupX ambient RNA removal for Simpleaf (optional)
        if (params.run_soupx_correction) {
            SOUPX_AMBIENT_REMOVAL (
                SIMPLEAF_QUANT.out.raw_matrix,
                SIMPLEAF_QUANT.out.filtered_matrix,
                "simpleaf",
                params.soupx_clustering_method,
                params.soupx_contamination_range,
                params.soupx_force_accept,
                params.soupx_manual_contamination,
                params.soupx_round_to_int,
                params.soupx_verbose
            )
            ch_versions = ch_versions.mix(SOUPX_AMBIENT_REMOVAL.out.versions.first())
        }
    }
    
    //
    // MODULE: Run kallisto-bustools for gene expression quantification (optional)
    //
    if (params.run_kallisto_quant && params.kallisto_index && params.t2g_map) {
        KALLISTO_QUANT (
            ch_trimmed_reads,
            params.kallisto_index,
            params.t2g_map,
            params.kallisto_chemistry,
            params.kallisto_threads,
            params.kallisto_workflow_type,
            params.kallisto_include_introns
        )
        ch_versions = ch_versions.mix(KALLISTO_QUANT.out.versions.first())

        // MODULE: Run SoupX ambient RNA removal for kallisto-bustools (optional)
        if (params.run_soupx_correction) {
            SOUPX_AMBIENT_REMOVAL (
                KALLISTO_QUANT.out.raw_matrix,
                KALLISTO_QUANT.out.filtered_matrix,
                "kallisto",
                params.soupx_clustering_method,
                params.soupx_contamination_range,
                params.soupx_force_accept,
                params.soupx_manual_contamination,
                params.soupx_round_to_int,
                params.soupx_verbose
            )
            ch_versions = ch_versions.mix(SOUPX_AMBIENT_REMOVAL.out.versions.first())
        }
    }
    
    //
    // MODULE: Run Seurat QC (optional)
    //
    if (params.run_seurat_qc) {
        // Collect all filtered matrices for combined QC
        ch_all_filtered_matrices = channel.empty()
        
        // Collect CellRanger outputs
        if (params.run_quantification && params.transcriptome) {
            ch_all_filtered_matrices = ch_all_filtered_matrices.mix(CELLRANGER_COUNT.out.filtered_matrix)
        }
        
        // Collect STARsolo outputs
        if (params.run_starsolo && params.star_index) {
            ch_all_filtered_matrices = ch_all_filtered_matrices.mix(STARSOLO.out.filtered_matrix)
        }
        
        // Collect Simpleaf outputs
        if (params.run_simpleaf_quant && params.simpleaf_index && params.t2g_map) {
            ch_all_filtered_matrices = ch_all_filtered_matrices.mix(SIMPLEAF_QUANT.out.filtered_matrix)
        }
        
        // Collect kallisto-bustools outputs
        if (params.run_kallisto_quant && params.kallisto_index && params.t2g_map) {
            ch_all_filtered_matrices = ch_all_filtered_matrices.mix(KALLISTO_QUANT.out.filtered_matrix)
        }
        
        // Run combined Seurat QC
        // Collect all tuples and pass as a list: [[meta1, dir1], [meta2, dir2], ...]
        SEURAT_QC_COMBINED (
            ch_all_filtered_matrices.collect(),
            params.seurat_tool_type,
            params.seurat_mito_pattern,
            params.seurat_min_features,
            params.seurat_min_counts,
            params.seurat_max_mito_percent,
            params.seurat_output_format
        )
        ch_versions = ch_versions.mix(SEURAT_QC_COMBINED.out.versions.first())
    }

    //
    // MODULE: Run DoubletFinder doublet detection (optional)
    //
    if (params.run_doubletfinder) {
        // Collect all filtered matrices for doublet detection
        ch_all_filtered_matrices_doublet = channel.empty()
        
        // Collect CellRanger outputs
        if (params.run_quantification && params.transcriptome) {
            ch_all_filtered_matrices_doublet = ch_all_filtered_matrices_doublet.mix(CELLRANGER_COUNT.out.filtered_matrix)
        }
        
        // Collect STARsolo outputs
        if (params.run_starsolo && params.star_index) {
            ch_all_filtered_matrices_doublet = ch_all_filtered_matrices_doublet.mix(STARSOLO.out.filtered_matrix)
        }
        
        // Collect Simpleaf outputs
        if (params.run_simpleaf_quant && params.simpleaf_index && params.t2g_map) {
            ch_all_filtered_matrices_doublet = ch_all_filtered_matrices_doublet.mix(SIMPLEAF_QUANT.out.filtered_matrix)
        }
        
        // Collect kallisto-bustools outputs
        if (params.run_kallisto_quant && params.kallisto_index && params.t2g_map) {
            ch_all_filtered_matrices_doublet = ch_all_filtered_matrices_doublet.mix(KALLISTO_QUANT.out.filtered_matrix)
        }
        
        // Run DoubletFinder on each sample
        DOUBLET_FINDER (
            ch_all_filtered_matrices_doublet,
            params.doubletfinder_tool_type,
            params.doubletfinder_doublet_rate,
            params.doubletfinder_pN,
            params.doubletfinder_pK,
            params.doubletfinder_nExp,
            params.doubletfinder_PCs,
            params.doubletfinder_sct,
            params.doubletfinder_output_format
        )
        ch_versions = ch_versions.mix(DOUBLET_FINDER.out.versions.first())
    }

    //
    // MODULE: Run Seurat integration (optional)
    //
    if (params.run_seurat_integration) {
        // Collect all Seurat objects from DoubletFinder for integration
        ch_all_seurat_objects = channel.empty()
        
        // Collect CellRanger outputs
        if (params.run_quantification && params.transcriptome) {
            ch_all_seurat_objects = ch_all_seurat_objects.mix(DOUBLET_FINDER.out.seurat_object)
        }
        
        // Collect STARsolo outputs
        if (params.run_starsolo && params.star_index) {
            ch_all_seurat_objects = ch_all_seurat_objects.mix(DOUBLET_FINDER.out.seurat_object)
        }
        
        // Collect Simpleaf outputs
        if (params.run_simpleaf_quant && params.simpleaf_index && params.t2g_map) {
            ch_all_seurat_objects = ch_all_seurat_objects.mix(DOUBLET_FINDER.out.seurat_object)
        }
        
        // Collect kallisto-bustools outputs
        if (params.run_kallisto_quant && params.kallisto_index && params.t2g_map) {
            ch_all_seurat_objects = ch_all_seurat_objects.mix(DOUBLET_FINDER.out.seurat_object)
        }
        
        // Run Seurat integration
        SEURAT_INTEGRATION (
            ch_all_seurat_objects,
            params.seurat_integration_method,
            params.seurat_integration_normalization,
            params.seurat_integration_nfeatures,
            params.seurat_integration_npcs,
            params.seurat_integration_reduction_name,
            params.seurat_integration_skip_scaling,
            params.seurat_integration_output_format
        )
        ch_versions = ch_versions.mix(SEURAT_INTEGRATION.out.versions.first())
    }

    //
    // MODULE: Run Seurat clustering (optional)
    //
    if (params.run_seurat_clustering) {
        // Run Seurat clustering on integrated object
        SEURAT_CLUSTERING (
            SEURAT_INTEGRATION.out.integrated_object,
            params.seurat_clustering_method,
            params.seurat_clustering_reduction_name,
            params.seurat_clustering_npcs,
            params.seurat_clustering_resolution_min,
            params.seurat_clustering_resolution_max,
            params.seurat_clustering_resolution_step,
            params.seurat_clustering_algorithm,
            params.seurat_clustering_output_format
        )
        ch_versions = ch_versions.mix(SEURAT_CLUSTERING.out.versions.first())
    }

    //
    // MODULE: Run final Seurat clustering (optional)
    //
    if (params.run_seurat_clustering_final) {
        // Run final clustering with best resolution
        SEURAT_CLUSTERING_FINAL (
            SEURAT_CLUSTERING.out.clustered_object,
            SEURAT_CLUSTERING.out.silhouette_scores,
            params.seurat_clustering_method,
            params.seurat_clustering_reduction_name,
            params.seurat_clustering_npcs,
            params.seurat_clustering_algorithm,
            params.seurat_clustering_final_output_format
        )
        ch_versions = ch_versions.mix(SEURAT_CLUSTERING_FINAL.out.versions.first())
    }

    //
    // MODULE: Run Seurat marker identification (optional)
    //
    if (params.run_seurat_markers) {
        // Run marker identification on final clustered object
        SEURAT_MARKERS (
            SEURAT_CLUSTERING_FINAL.out.final_clustered_object,
            params.seurat_markers_cluster_column,
            params.seurat_markers_sample_column,
            params.seurat_markers_wildtype_samples,
            params.seurat_markers_test_use,
            params.seurat_markers_min_pct,
            params.seurat_markers_logfc_threshold,
            params.seurat_markers_only_pos,
            params.seurat_markers_min_cells_group,
            params.seurat_markers_max_cells_per_ident,
            params.seurat_markers_random_seed,
            params.seurat_markers_output_format
        )
        ch_versions = ch_versions.mix(SEURAT_MARKERS.out.versions.first())
    }

    //
    // MODULE: Run Seurat differential expression analysis (optional)
    //
    if (params.run_seurat_differential_expression) {
        // Run differential expression analysis on final clustered object
        SEURAT_DIFFERENTIAL_EXPRESSION (
            SEURAT_CLUSTERING_FINAL.out.final_clustered_object,
            params.seurat_de_cluster_column,
            params.seurat_de_condition_column,
            params.seurat_de_test_use,
            params.seurat_de_min_pct,
            params.seurat_de_logfc_threshold,
            params.seurat_de_only_pos,
            params.seurat_de_min_cells_group,
            params.seurat_de_max_cells_per_ident,
            params.seurat_de_random_seed,
            params.seurat_de_output_format
        )
        ch_versions = ch_versions.mix(SEURAT_DIFFERENTIAL_EXPRESSION.out.versions.first())
    }

    //
    // MODULE: Run Seurat pseudobulk differential expression analysis (optional)
    //
    if (params.run_seurat_pseudobulk_de) {
        // Run pseudobulk DE analysis on final clustered object
        SEURAT_PSEUDOBULK_DE (
            SEURAT_CLUSTERING_FINAL.out.final_clustered_object,
            params.seurat_pseudobulk_de_cluster_column,
            params.seurat_pseudobulk_de_condition_column,
            params.seurat_pseudobulk_de_min_cells_per_cluster,
            params.seurat_pseudobulk_de_min_cells_per_condition,
            params.seurat_pseudobulk_de_test_use,
            params.seurat_pseudobulk_de_logfc_threshold,
            params.seurat_pseudobulk_de_pval_threshold,
            params.seurat_pseudobulk_de_random_seed,
            params.seurat_pseudobulk_de_output_format
        )
        ch_versions = ch_versions.mix(SEURAT_PSEUDOBULK_DE.out.versions.first())
    }

    //
    // MODULE: Run emptyDrops cell filtering (optional)
    //
    if (params.run_emptyDrops_filter) {
        // Filter CellRanger outputs
        if (params.run_quantification && params.transcriptome) {
            EMPTYDROPS_FILTER (
                CELLRANGER_COUNT.out.filtered_matrix,
                params.emptyDrops_lower_threshold,
                params.emptyDrops_fdr_threshold,
                params.emptyDrops_test_ambient,
                params.emptyDrops_retain_barcodes,
                params.emptyDrops_output_format
            )
            ch_versions = ch_versions.mix(EMPTYDROPS_FILTER.out.versions.first())
        }
        
        // Filter STARsolo outputs
        if (params.run_starsolo && params.star_index) {
            EMPTYDROPS_FILTER (
                STARSOLO.out.filtered_matrix,
                params.emptyDrops_lower_threshold,
                params.emptyDrops_fdr_threshold,
                params.emptyDrops_test_ambient,
                params.emptyDrops_retain_barcodes,
                params.emptyDrops_output_format
            )
            ch_versions = ch_versions.mix(EMPTYDROPS_FILTER.out.versions.first())
        }
        
        // Filter Simpleaf outputs
        if (params.run_simpleaf_quant && params.simpleaf_index && params.t2g_map) {
            EMPTYDROPS_FILTER (
                SIMPLEAF_QUANT.out.quant_dir,
                params.emptyDrops_lower_threshold,
                params.emptyDrops_fdr_threshold,
                params.emptyDrops_test_ambient,
                params.emptyDrops_retain_barcodes,
                params.emptyDrops_output_format
            )
            ch_versions = ch_versions.mix(EMPTYDROPS_FILTER.out.versions.first())
        }
        
        // Filter kallisto-bustools outputs
        if (params.run_kallisto_quant && params.kallisto_index && params.t2g_map) {
            EMPTYDROPS_FILTER (
                KALLISTO_QUANT.out.counts_filtered,
                params.emptyDrops_lower_threshold,
                params.emptyDrops_fdr_threshold,
                params.emptyDrops_test_ambient,
                params.emptyDrops_retain_barcodes,
                params.emptyDrops_output_format
            )
            ch_versions = ch_versions.mix(EMPTYDROPS_FILTER.out.versions.first())
        }
    }

    //
    // MODULE: Convert quantification outputs to scanpy-compatible formats (optional)
    //
    if (params.run_matrix_conversion) {
        // Convert CellRanger outputs
        if (params.run_quantification && params.transcriptome) {
            MATRIX_CONVERSION (
                CELLRANGER_COUNT.out.filtered_matrix,
                params.matrix_output_format,
                params.add_gene_symbols,
                params.add_cell_metadata,
                params.sparse_format
            )
            ch_versions = ch_versions.mix(MATRIX_CONVERSION.out.versions.first())
        }
        
        // Convert STARsolo outputs
        if (params.run_starsolo && params.star_index) {
            MATRIX_CONVERSION (
                STARSOLO.out.filtered_matrix,
                params.matrix_output_format,
                params.add_gene_symbols,
                params.add_cell_metadata,
                params.sparse_format
            )
            ch_versions = ch_versions.mix(MATRIX_CONVERSION.out.versions.first())
        }
        
        // Convert Simpleaf outputs
        if (params.run_simpleaf_quant && params.simpleaf_index && params.t2g_map) {
            MATRIX_CONVERSION (
                SIMPLEAF_QUANT.out.quant_dir,
                params.matrix_output_format,
                params.add_gene_symbols,
                params.add_cell_metadata,
                params.sparse_format
            )
            ch_versions = ch_versions.mix(MATRIX_CONVERSION.out.versions.first())
        }
        
        // Convert kallisto-bustools outputs
        if (params.run_kallisto_quant && params.kallisto_index && params.t2g_map) {
            MATRIX_CONVERSION (
                KALLISTO_QUANT.out.counts_filtered,
                params.matrix_output_format,
                params.add_gene_symbols,
                params.add_cell_metadata,
                params.sparse_format
            )
            ch_versions = ch_versions.mix(MATRIX_CONVERSION.out.versions.first())
        }
    }

    //
    // Collate and save software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_'  +  'scrnaseqflow_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    //
    // MODULE: MultiQC
    //
    ch_multiqc_config        = channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        channel.fromPath(params.multiqc_config, checkIfExists: true) :
        channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        channel.empty()

    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )

    emit:multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
