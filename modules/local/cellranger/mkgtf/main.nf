process CELLRANGER_MKGTF {
    tag "${gtf.baseName}"
    label 'process_medium'
    
    //latest version of cellranger is not available via conda, so we use the nf-core container
    //conda "${moduleDir}/environment.yml"
    container 'nf-core/cellranger:9.0.1'

    input:
    path gtf
    
    output:
    path "*.filtered.gtf" ,  emit: filtered_gtf
    path "versions.yml"   ,  topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "CELLRANGER_MKGTF module does not support Conda. Please use Docker / Singularity / Podman instead."
    }

    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: gtf.baseName
    
    // Build cellranger mkgtf command
    def mkgtf_cmd = []
    mkgtf_cmd.add("cellranger mkgtf")
    mkgtf_cmd.add("${gtf}")
    mkgtf_cmd.add("${prefix}.filtered.gtf")
    mkgtf_cmd.add("${args}")

    """
    ${mkgtf_cmd.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$( cellranger --version | sed 's/cellranger cellranger-//' )
    END_VERSIONS
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "CELLRANGER_MKGTF module does not support Conda. Please use Docker / Singularity / Podman instead."
    }

    def prefix = task.ext.prefix ?:gtf.baseName
    """
    touch ${prefix}.filtered.gtf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$( cellranger --version | sed 's/cellranger cellranger-//' )
    END_VERSIONS
    """
}
