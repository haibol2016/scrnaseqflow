process CELLRANGER_COUNT {
    tag "${prefix}"
    label 'process_high'

    //latest version of cellranger is not available via conda, so we use the nf-core container
    //conda "${moduleDir}/environment.yml"
    container 'nf-core/cellranger:9.0.1'

    input:
    tuple val(meta), path(fastq_files, stageAs: 'fastq_all/*')
    path reference_genome

    output:
    tuple val(meta), path("**/outs/**"),   emit: outs
    path  "versions.yml"             ,     topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "CELLRANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead."
    }

    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id
    
    
    // Create a temporary directory structure for CellRanger
    def fastq_dir = "fastq_all"
    
    // Build cellranger count command
    def count_cmd = []
    count_cmd.add("cellranger count")
    count_cmd.add("--id=${prefix}")
    count_cmd.add("--transcriptome=${reference_genome}")
    count_cmd.add("--fastqs=${fastq_dir}")
    count_cmd.add("--localcores=${task.cpus}")
    count_cmd.add("--localmem=${task.memory ? task.memory.toUnit('GB') : 128}")
    count_cmd.add("${args}")

    """    
    ${count_cmd.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$( cellranger --version | sed 's/cellranger cellranger-//' )
    END_VERSIONS
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "CELLRANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead."
    }

    """
    mkdir -p ${prefix}/outs/filtered_feature_bc_matrix
    mkdir -p ${prefix}/outs/raw_feature_bc_matrix
    touch ${prefix}/outs/web_summary.html
    touch ${prefix}/outs/metrics_summary.csv
    touch ${prefix}/outs/possorted_genome_bam.bam
    touch ${prefix}/outs/possorted_genome_bam.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$( cellranger --version | sed 's/cellranger cellranger-//' )
    END_VERSIONS
    """
}
