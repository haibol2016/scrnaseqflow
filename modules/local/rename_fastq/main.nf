process RENAME_FASTQ {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("renamed_reads"), emit: renamed_reads
    path "versions.yml", topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    // CellRanger naming convention: SampleName_S1_L001_R1_001.fastq.gz
    // For single-end: SampleName_S1_L001_R1_001.fastq.gz
    // For paired-end: SampleName_S1_L001_R1_001.fastq.gz, SampleName_S1_L001_R2_001.fastq.gz
    
    def rename_commands = []
    
    if (meta.single_end) {
        // assume reads are in the order of R1, R1, R1, ...
        // this is not possible for single cell RNA-seq data, but it is for bulk RNA-seq data   
        reads.eachWithIndex { file, i ->
            def lane_number = String.format("L%03d", i + 1)
            def new_name = "${prefix}_S1_${lane_number}_R1_001.fastq.gz"
            rename_commands.add("cp ${file} renamed_reads/${new_name}")
        }
    } else {
        // don't assume reads are in the order of R1, R2, R1, R2, ...
        // Lane number increments per pair (every 2 files)

        reads.sort().eachWithIndex { file, i ->
            def lane_number = String.format("L%03d", (i + 2).intdiv(2))
            if ((i + 1) % 2 == 1) {
                // Odd index = R1 (1st, 3rd, 5th file)
                def new_name_r1 = "${prefix}_S1_${lane_number}_R1_001.fastq.gz"
                rename_commands.add("cp ${file} renamed_reads/${new_name_r1}")
            } else {
                // Even index = R2 (2nd, 4th, 6th file)
                def new_name_r2 = "${prefix}_S1_${lane_number}_R2_001.fastq.gz"
                rename_commands.add("cp ${file} renamed_reads/${new_name_r2}")
            }
        }
    }

    """
    mkdir -p renamed_reads
    ${rename_commands.join('\n')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        rename_fastq: "1.0.0"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p renamed_reads
    echo " " | gzip > renamed_reads/${prefix}_S1_L001_R1_001.fastq.gz
    echo " " | gzip > renamed_reads/${prefix}_S1_L001_R2_001.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        rename_fastq: "1.0.0"
    END_VERSIONS
    """
}
