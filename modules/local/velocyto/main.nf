process VELOCYTO {
    tag "${prefix}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/velocyto:0.17.17--py39h7cff6bc_0' :
        'quay.io/biocontainers/velocyto:0.17.17--py39h7cff6bc_0' }"

    input:
    tuple val(meta), path(bam_file)
    path(barcodes_file)    // barcode whitelist file, optional for 10X CellRanger output
    path gtf_file          // GTF file in GENCODE/Ensembl format

    output:
    tuple val(meta), path("${prefix}.loom"), emit: loom_file
    path  "versions.yml"                   , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id
    
    // Build velocyto command: https://velocyto.org/velocyto.py/tutorial/cli.html
    def velocyto_cmd = []
    velocyto_cmd.add("velocyto run")
    if (barcodes_file) {
        velocyto_cmd.add("--barcodes ${barcodes_file}")
    }
    velocyto_cmd.add("--outputfolder .")
    velocyto_cmd.add("--samtools-threads ${task.cpus}")
    velocyto_cmd.add("--samtools-memory ${task.memory ? task.memory.toUnit('MB') / task.cpus : 4000}")
    velocyto_cmd.add("${args}")
    velocyto_cmd.add("${bam_file}")
    velocyto_cmd.add("${gtf_file}")  

    """
    ${velocyto_cmd.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        velocyto: \$( velocyto --version )
    END_VERSIONS
    """

    stub:
    """
    touch ${prefix}.loom

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        velocyto: "0.17.17"
    END_VERSIONS
    """
}
