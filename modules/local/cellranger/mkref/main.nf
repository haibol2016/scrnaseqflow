process CELLRANGER_MKREF {
    tag "${genome_name}"
    label 'process_high'

    //latest version of cellranger is not available via conda, so we use the nf-core container
    //conda "${moduleDir}/environment.yml"
    container 'nf-core/cellranger:9.0.1'

    input:
    path fasta_file
    path gtf_file
    val  genome_name

    output:
    path "${genome_name}",  emit: reference_genome
    path "versions.yml"   , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "CELLRANGER_MKREF module does not support Conda. Please use Docker / Singularity / Podman instead."
    }

    def args = task.ext.args ?: ''
    
    // Build cellranger mkref command
    def mkref_cmd = []
    mkref_cmd.add("cellranger mkref")
    mkref_cmd.add("--genome=${genome_name}")
    mkref_cmd.add("--fasta=${fasta_file}")
    mkref_cmd.add("--genes=${gtf_file}")
    mkref_cmd.add("--localmem=${task.memory ? task.memory.toUnit('GB') : 64}")
    mkref_cmd.add("--localcores=${task.cpus}")
    mkref_cmd.add("--nthreads=${task.cpus}")
    mkref_cmd.add("${args}")

    """
    ${mkref_cmd.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$( cellranger --version | sed 's/cellranger cellranger-//' )
    END_VERSIONS
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "CELLRANGER_MKREF module does not support Conda. Please use Docker / Singularity / Podman instead."
    }

    """
    mkdir -p ${genome_name}
    touch ${genome_name}/genome.fa
    touch ${genome_name}/genes.gtf
    touch ${genome_name}/genome.fa.fai
    touch ${genome_name}/genes.gtf.idx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$( cellranger --version | sed 's/cellranger cellranger-//' )
    END_VERSIONS
    """
}
