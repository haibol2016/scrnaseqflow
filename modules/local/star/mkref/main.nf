process STAR_MKREF {
    tag "${genome_meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/star:2.7.10a--h9ee0642_0' :
        'biocontainers/star:2.7.10a--h9ee0642_0' }"

    input:
    tuple val(genome_meta), path(fasta_file)
    tuple val(gtf_meta), path(gtf_file) // optional, default empty if not provided
    val sjdb_overhang // required, default 99 if not provided

    output:
    tuple val(genome_meta), path("*_star_index"), emit: star_index
    path "versions.yml"   , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: genome_meta.id
    def memory = task.memory ? "--limitGenomeGenerateRAM ${task.memory.toBytes() -1000000000}" : ""
    // optional argument for --sjdbGTFfile
    def gtf_arg = gtf_file ? "--sjdbGTFfile ${gtf_file}" : ""
    // optimally adjust --sjdbOverhang to max read length - 1
    // nf-core module don't provide sjdb_overhang at all, which is not ideal
    def sjdb_overhang_arg = sjdb_overhang ? "--sjdbOverhang ${sjdb_overhang}" : "--sjdbOverhang 99"
    
    // Build STAR genomeGenerate command
    def star_cmd = []
    star_cmd.add("STAR")
    star_cmd.add("--runMode genomeGenerate")
    star_cmd.add("--genomeDir ${prefix}_star_index")
    star_cmd.add("--genomeFastaFiles ${fasta_file}")
    star_cmd.add("${gtf_arg}")
    star_cmd.add("${sjdb_overhang_arg}")
    star_cmd.add("--runThreadN ${task.cpus}")
    star_cmd.add("${memory}")
    star_cmd.add("${args}")

    """
    ${star_cmd.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$( STAR --version )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: genome_meta.id
    def index_dir = "${prefix}_star_index"
    """
    mkdir -p ${index_dir}
    touch ${index_dir}/Genome
    touch ${index_dir}/SA
    touch ${index_dir}/SAindex
    touch ${index_dir}/chrName.txt
    touch ${index_dir}/chrStart.txt
    touch ${index_dir}/chrLength.txt
    touch ${index_dir}/chrNameLength.txt
    touch ${index_dir}/chrLength.txt
    touch ${index_dir}/chrStart.txt
    touch ${index_dir}/GenomeParameters.txt
    touch ${index_dir}/Log.out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$( STAR --version )
    END_VERSIONS
    """
}
