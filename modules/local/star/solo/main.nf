process STARSOLO {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/star:2.7.10a--h9ee0642_0' :
        'biocontainers/star:2.7.10a--h9ee0642_0' }"

    input:
    tuple val(meta), path(fastq_files)
    tuple val(index_meta), path(star_index)
    tuple val(gtf_meta), path(gtf_file) // optional, default empty if not provided
    tuple val(solo_cb_whitelist_meta), path(solo_cb_whitelist_file) // optional, default empty if not provided

    output:
    tuple val(meta), path('*.out.bam')                             , emit: bam, optional:true
    tuple val(meta), path('*.Solo.out')                            , emit: counts
    tuple val(meta), path ("*.Solo.out/Gene*/raw")                 , emit: raw_counts
    tuple val(meta), path ("*.Solo.out/Gene*/filtered")            , emit: filtered_counts, optional:true
    tuple val(meta), path ("*.Solo.out/Gene*/Summary.csv")          , emit: summary_csv
    
    tuple val(meta), path('*Log.final.out')                        , emit: log_final
    tuple val(meta), path('*Log.out')                              , emit: log_out
    tuple val(meta), path('*Log.progress.out')                     , emit: log_progress
    
    tuple val(meta), path('*sortedByCoord.out.bam')  , optional:true, emit: bam_sorted
    tuple val(meta), path('*Aligned.unsorted.out.bam') , optional:true, emit: bam_unsorted
    tuple val(meta), path('*fastq.gz')               , optional:true, emit: fastq_unmapped
    tuple val(meta), path('*.tab')                   , optional:true, emit: sjtab
    path  "versions.yml"                             , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: meta.id
    def gtf_arg = gtf_file ? "--sjdbGTFfile ${gtf_file}" : ""
    def solo_cb_whitelist_arg = solo_cb_whitelist_file ? "--soloCBwhitelist ${solo_cb_whitelist_file}" : ""

    def is_fastq = fastq_files.any {file -> file.name.endsWith('fastq.gz')}
    // if fastq files are provided, collate them into R1 and R2 files
    // if bam or sam files are provided, use them as is
    def (r1_files, r2_files) = is_fastq ? fastq_files.collate(2).transpose() : [fastq_files, []]
    
    // by default, output BAM files sorted by coordinate, which is required for reporting CB and UB
    def out_sam_type = (args.contains('--outSAMtype')) ? '' : '--outSAMtype BAM Unsorted'
    def rename_unsorted_bam = (args =~ /--outSAMtype\s+BAM\s+Unsorted\s+SortedByCoordinate/) ? "mv ${prefix}.Aligned.out.bam ${prefix}.Aligned.unsorted.out.bam" : ''
    
    // Calculate --limitBAMsortRAM: allocate ~60% of total memory to BAM sorting
    // Leave 40% for alignment, barcode/UMI processing, and other STARsolo processes
    // Reserve at least 4GB for other processes to ensure stability
    def bam_sort_ram_arg = ""
    // check if ext.args contains --soloCBwhitelist
    def sam_type_match = args =~ /--outSAMtype\s+(BAM\s+SortedByCoordinate)/
    def needs_sorting = sam_type_match && sam_type_match[0] && sam_type_match[0][1]

    if (task.memory && needs_sorting) {
        def total_bytes = task.memory.toBytes()
        def reserved_bytes = 4L * 1024 * 1024 * 1024  // Reserve 4GB for other processes
        def available_for_sorting = total_bytes - reserved_bytes
        def bam_sort_bytes = (available_for_sorting * 0.6).toLong()  // 60% of available memory
        // Ensure minimum of 2GB for BAM sorting if total memory is very low
        if (bam_sort_bytes < 2L * 1024 * 1024 * 1024) {
            bam_sort_bytes = 2L * 1024 * 1024 * 1024
        }
        bam_sort_ram_arg = "--limitBAMsortRAM ${bam_sort_bytes}"
    }
    
    // Build STARsolo command
    def starsolo_cmd = []
    starsolo_cmd.add("STAR")
    starsolo_cmd.add("--genomeDir ${star_index}")
    starsolo_cmd.add("${gtf_arg}")
    starsolo_cmd.add("--readFilesIn ${r1_files.join(',')} ${r2_files.join(',')}")
    starsolo_cmd.add("--runThreadN ${task.cpus}")
    starsolo_cmd.add("--outFileNamePrefix ${prefix}.")
    starsolo_cmd.add("${out_sam_type}")
    starsolo_cmd.add("${solo_cb_whitelist_arg}")
    
    if (bam_sort_ram_arg) {
        starsolo_cmd.add("${bam_sort_ram_arg}")
    }
          
    // This should be handled when validating the input files
    // all fastq files should be compressed or uncompressed
    // if a mixed of compressed and uncompressed fastq files are provided, error out
    //if (fastq_files.any {file -> file.name.endsWith('.gz')} && fastq_files.any {file -> !file.name.endsWith('.gz')}) {
    //    error "Mixed compressed and uncompressed fastq files are not allowed"
    //}

    def is_bam = fastq_files.any {file -> file.name.endsWith('.bam')}
    def is_sam = fastq_files.any {file -> file.name.endsWith('.sam')}
    def parity = meta.single_end ? 'SE' : 'PE'

    if (is_fastq) {
        starsolo_cmd.add("--readFilesCommand zcat")
    } else if (is_bam || is_sam) {
        starsolo_cmd.add("--readFilesIn samtools view")
        if (is_bam) {
            starsolo_cmd.add("--readFilesType BAM ${parity}")
        } else {
            starsolo_cmd.add("--readFilesType SAM ${parity}")
        }
    } else {
        error "Unsupported file type: ${fastq_files.join(',')}"
    }
    
    starsolo_cmd.add("${args}")   
    """
    ${starsolo_cmd.join(' ')}
    ${rename_unsorted_bam}

    # rename unmapped reads to fastq files
    if [ -f ${prefix}.Unmapped.out.mate1 ]; then
        mv ${prefix}.Unmapped.out.mate1 ${prefix}.unmapped_1.fastq
        gzip ${prefix}.unmapped_1.fastq
    fi
    if [ -f ${prefix}.Unmapped.out.mate2 ]; then
        mv ${prefix}.Unmapped.out.mate2 ${prefix}.unmapped_2.fastq
        gzip ${prefix}.unmapped_2.fastq
    fi
    
    # gzip tsv and mtx files in Solo.out directory to mimic the output of CellRanger
    if [ -d ${prefix}.Solo.out ]; then
        # Backslashes still need to be escaped (https://github.com/nextflow-io/nextflow/issues/67)
        find ${prefix}.Solo.out \\( -name "*.tsv" -o -name "*.mtx" \\) -exec gzip {} \\;
    fi

    if [ -d ${prefix}.Solo.out/Velocyto ]; then
        mv ${prefix}.Solo.out/Velocyto/raw ${prefix}.Solo.out/Velocyto/velocyto_raw
        mv ${prefix}.Solo.out/Velocyto/filtered ${prefix}.Solo.out/Velocyto/velocyto_filtered
    fi
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$( STAR --version )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id 
    """
    # Create Solo.out directory structure
    mkdir -p ${prefix}.Solo.out/Gene/filtered
    mkdir -p ${prefix}.Solo.out/Gene/raw
    mkdir -p ${prefix}.Solo.out/Velocyto/velocyto_raw
    mkdir -p ${prefix}.Solo.out/Velocyto/velocyto_filtered
    
    # Create matrix files for Gene/raw
    echo "%%MatrixMarket matrix coordinate integer general" > ${prefix}.Solo.out/Gene/raw/matrix.mtx
    echo "%" >> ${prefix}.Solo.out/Gene/raw/matrix.mtx
    echo "10 5 25" >> ${prefix}.Solo.out/Gene/raw/matrix.mtx

    # Create barcodes file for Gene/raw
    echo "AAACCCAAGGAGAGAG-1" > ${prefix}.Solo.out/Gene/raw/barcodes.tsv
  
    # Create features file for Gene/raw
    echo -e "ENSG00000186092\tOR4F5\tGene Expression" > ${prefix}.Solo.out/Gene/raw/features.tsv
    
    # Create matrix files for Gene/filtered
    echo "%%MatrixMarket matrix coordinate integer general" > ${prefix}.Solo.out/Gene/filtered/matrix.mtx
    echo "%" >> ${prefix}.Solo.out/Gene/filtered/matrix.mtx
    echo "10 3 15" >> ${prefix}.Solo.out/Gene/filtered/matrix.mtx
    
    # Create barcodes file for Gene/filtered
    echo "AAACCCAAGGAGAGAG-1" > ${prefix}.Solo.out/Gene/filtered/barcodes.tsv
   
    # Create features file for Gene/filtered
    echo -e "ENSG00000186092\tOR4F5\tGene Expression" > ${prefix}.Solo.out/Gene/filtered/features.tsv
    
    # Create Summary.csv
    echo "nUMIs,nGenes,nReads,nReadsGenes,nReadsMapped" > ${prefix}.Solo.out/Gene/Summary.csv
    echo "100,50,200,180,195" >> ${prefix}.Solo.out/Gene/Summary.csv
    
    # Create Velocyto files
    echo "%%MatrixMarket matrix coordinate integer general" > ${prefix}.Solo.out/Velocyto/velocyto_raw/matrix.mtx
    echo "%" >> ${prefix}.Solo.out/Velocyto/velocyto_raw/matrix.mtx
    echo "10 5 25" >> ${prefix}.Solo.out/Velocyto/velocyto_raw/matrix.mtx
    cp ${prefix}.Solo.out/Gene/raw/barcodes.tsv ${prefix}.Solo.out/Velocyto/velocyto_raw/barcodes.tsv
    cp ${prefix}.Solo.out/Gene/raw/features.tsv ${prefix}.Solo.out/Velocyto/velocyto_raw/features.tsv
    
    cp -r ${prefix}.Solo.out/Velocyto/velocyto_raw/* ${prefix}.Solo.out/Velocyto/velocyto_filtered/
    
    # Create BAM files
    touch ${prefix}.Aligned.out.bam
    touch ${prefix}.Aligned.sortedByCoord.out.bam
    touch ${prefix}.Aligned.unsorted.out.bam
    touch ${prefix}.Aligned.toTranscriptome.out.bam
    touch ${prefix}.Aligned.sortedByCoord.out.bam.bai
    
    # Create log files
    echo "STAR alignment log" > ${prefix}.Log.out

    echo "STAR final statistics" > ${prefix}.Log.final.out
    echo "Number of input reads | 1000000" >> ${prefix}.Log.final.out
   
    echo "STAR progress log" > ${prefix}.Log.progress.out
    echo "Progress: 50%" >> ${prefix}.Log.progress.out
    
    # Create optional unmapped FASTQ files
    echo " " |gzip > ${prefix}.unmapped_1.fastq.gz
    echo " " |gzip > ${prefix}.unmapped_2.fastq.gz 

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$( STAR --version )
    END_VERSIONS
    """
}
