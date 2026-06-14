process TRIM_R1 {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cutadapt:5.0--py39hbcbf7aa_0' :
        'biocontainers/cutadapt:5.2--py310h1fe012e_0' }"

    input:
    tuple val(meta), path(R1_file) // R1_file contains a single R1 file only

    output:
    tuple val(meta), path("trimmed_R1_file/*.fastq.gz"), emit: trimmed_R1_file
    path  "versions.yml"                , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def trimmed_R1_file_dir = "trimmed_R1_file"
    def r1_name = R1_file.getName()
    def R1_LENGTH = 28
    
    //only trim reads to the 28 bp, which is maximal length of the reads for 10x v3 chemistry
    //do not remove adapters
    //do not remove low quality reads
    // Build cutadapt command for R1 trimming
    def cutadapt_cmd = []
    cutadapt_cmd.add("cutadapt")
    cutadapt_cmd.add("${args}")
    cutadapt_cmd.add("-l ${R1_LENGTH}")  // Trim R1 to specified length = 28 bp
    cutadapt_cmd.add("-m ${R1_LENGTH}")  // Minimum read length after trimming = 28 bp
    cutadapt_cmd.add("-q 0 --compression-level 6")  // Quality threshold
    cutadapt_cmd.add("--cores ${task.cpus}")
    cutadapt_cmd.add("-o ${trimmed_R1_file_dir}/${r1_name}")
    cutadapt_cmd.add("${R1_file}")

    """
    mkdir -p ${trimmed_R1_file_dir}
    ${cutadapt_cmd.join(' ')}
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cutadapt: \$( cutadapt --version | sed 's/cutadapt //' )
    END_VERSIONS
    """

    stub:
    def trimmed_R1_file_dir = "trimmed_R1_file"
    def r1_name = R1_file.getName()
    """
    mkdir -p ${trimmed_R1_file_dir}
    echo " " | gzip > ${trimmed_R1_file_dir}/${r1_name}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cutadapt: \$( cutadapt --version | sed 's/cutadapt //' )
    END_VERSIONS
    """
}
