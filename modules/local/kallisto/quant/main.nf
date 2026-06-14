process KALLISTO_BUSTOOLS_QUANT {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "docker.io/nemat1976/kallistobustools:v0.0.1"

    input:
    tuple val(meta), path(fastq_files)
    tuple val(meta1), path(kallisto_index)
    path t2g_map
    val technology
    val workflow_type
    path cdna2capture  
    path nascent2capture  // only needed for nac workflow
    path whitelist_file   // optional, if not provided, allowlist will be run
    
    output:
    tuple val(meta), path("*.count")     , emit: count
    path("*.count/*/*mature*mtx")        , emit: mature_matrix
    path("*.count/*/*barcodes.txt")      , emit: mature_barcodes
    path("*.count/*/*genes.txt")         , emit: mature_genes
    path("*.count/*/*nascent*mtx")       , emit: nascent_matrix, optional: true
    path("*.count/*/*ambiguous*mtx")     , emit: ambiguous_matrix, optional: true
    path "versions.yml"                  , topic: versions
       
    when:  
    task.ext.when == null || task.ext.when

    script: 
    def args1 = task.ext.args1 ?: ''
    def prefix = task.ext.prefix ?: meta.id
    def memory = task.memory.toUnit('GB') - 1
    // Build kallisto bus command
    // Running kallisto bus -l gives a list of currently supported single cell technologies
    // List of supported single-cell technologies
    // for how to set custom technology, see:https://pachterlab.github.io/kallisto/manual.html 
    //short name       description
    // ----------       -----------
    //10xv1            10x version 1 chemistry
    //10xv2            10x version 2 chemistry
    //10xv3            10x version 3 chemistry
    //Bulk             Bulk RNA-seq
    //SmartSeq2        Smart-seq2
    //BDWTA            BD Rhapsody WTA
    //CELSeq           CEL-Seq
    //CELSeq2          CEL-Seq version 2
    //DropSeq          DropSeq
    //inDropsv1        inDrops version 1 chemistry
    //inDropsv2        inDrops version 2 chemistry
    //inDropsv3        inDrops version 3 chemistry
    //SCRBSeq          SCRB-Seq
    //SmartSeq3        Smart-seq3
    //SPLiT-seq        SPLiT-seq
    //SureCell         SureCell for ddSEQ
    //Visium           10x Visium Spatial Transcriptomics

    def kallisto_bus_cmd = []
    kallisto_bus_cmd.add("kallisto bus")
    kallisto_bus_cmd.add("-i ${kallisto_index}")
    kallisto_bus_cmd.add("-o ${prefix}.bus")
    kallisto_bus_cmd.add("-x ${technology}")
    kallisto_bus_cmd.add("-t ${task.cpus}")
    kallisto_bus_cmd.add("${args1}")

    kallisto_bus_cmd.add("${fastq_files.join(' ')}")
 
    
    // Build bustools sort command
    // default sort order
    def bustools_sort_cmd = []
    bustools_sort_cmd.add("bustools sort")
    bustools_sort_cmd.add("-o ${prefix}.bus/${prefix}.sorted.bus")
    bustools_sort_cmd.add("-t ${task.cpus}")
    bustools_sort_cmd.add("-m ${memory}G")
    bustools_sort_cmd.add("-T ${prefix}.bus/tmp")
    bustools_sort_cmd.add("${prefix}.bus/output.bus")

    // bustills allowlist to construct the allowlist command
    def bustools_allowlist_cmd = []
    def args2 = task.ext.args2 ?: ''
    if (!whitelist_file) {
        bustools_allowlist_cmd.add("bustools allowlist")
        bustools_allowlist_cmd.add("-o ${prefix}.bus/allowlist.txt")
        bustools_allowlist_cmd.add("${args2}")
        bustools_allowlist_cmd.add("${prefix}.bus/${prefix}.sorted.bus")
        
        // update whitelist_file to the allowlist file
        whitelist_file = "${prefix}.bus/allowlist.txt"
    }
    
    // Buold Bustools inspect command
    def bustools_inspect_cmd = []
    bustools_inspect_cmd.add("bustools inspect")
    bustools_inspect_cmd.add("-o ${prefix}.bus/${prefix}.bus.inspect.json")
    bustools_inspect_cmd.add("--ecmap ${prefix}.bus/matrix.ec")
    bustools_inspect_cmd.add("--onlist ${whitelist_file}")
    bustools_inspect_cmd.add("${prefix}.bus/${prefix}.sorted.bus")

    // Build bustools correct command
    def bustools_correct_cmd = []
    bustools_correct_cmd.add("bustools correct")
    bustools_correct_cmd.add("-o ${prefix}.bus/${prefix}.sorted.corrected.bus")
    bustools_correct_cmd.add("--onlist ${whitelist_file}")
    bustools_correct_cmd.add("${prefix}.bus/${prefix}.sorted.bus")
    
    // Build 2nd bustools sort command, output unfiltered matrix
    def bustools_sort_cmd2 = []
    bustools_sort_cmd2.add("bustools sort")
    bustools_sort_cmd2.add("-o ${prefix}.bus/${prefix}.unfiltered.sorted.bus")
    bustools_sort_cmd2.add("-t ${task.cpus}")
    bustools_sort_cmd2.add("-m ${memory}G")
    bustools_sort_cmd2.add("-T ${prefix}.bus/tmp")
    bustools_sort_cmd2.add("${prefix}.bus/${prefix}.sorted.corrected.bus")

    // Build bustools count command
    // Note: -o specifies output prefix, files will be created as {prefix}.mtx, {prefix}.barcodes.txt, etc.
    def args3 = task.ext.args3 ?: ''
    def bustools_count_cmd = []
    bustools_count_cmd.add("bustools count")
    bustools_count_cmd.add("-o ${prefix}.count/counts_unfiltered/cells_x_genes")
    bustools_count_cmd.add("-g ${t2g_map}")
    bustools_count_cmd.add("-e ${prefix}.bus/matrix.ec")
    bustools_count_cmd.add("-t ${cdna2capture}")
    
    // Handle workflow type
    if (workflow_type == "nac") {
        bustools_count_cmd.add("-s ${nascent2capture}")
    }
    bustools_count_cmd.add("${args3}")
    bustools_count_cmd.add("${prefix}.bus/${prefix}.unfiltered.sorted.bus")
    
    // Rename output files to match expected format (matrix.mtx, barcodes.txt, genes.txt)
    def rename_cmd = """
    # Rename bustools output files to standard names
    if [ -f ${prefix}.count/counts_unfiltered/cells_x_genes.mtx ]; then
        mv ${prefix}.count/counts_unfiltered/cells_x_genes.mtx ${prefix}.count/counts_unfiltered/cells_x_genes.mature.mtx 2>/dev/null || true 
    fi

    if [ -f ${prefix}.count/counts_unfiltered/cells_x_genes.2.mtx ]; then
        mv ${prefix}.count/counts_unfiltered/cells_x_genes.2.mtx ${prefix}.count/counts_unfiltered/cells_x_genes.nascent.mtx 2>/dev/null || true
    fi
    """
    
    """
    mkdir -p ${prefix}.count/counts_unfiltered
    mkdir -p ${prefix}.bus/tmp
   
    # Step 1: Run kallisto bus
    ${kallisto_bus_cmd.join(' ')}
    
    # Step 2: Run bustools sort
    ${bustools_sort_cmd.join(' ')}

    # Step 3: Run bustools allowlist
    ${bustools_allowlist_cmd.join(' ')}

    # Step 4: Run bustools inspect
    ${bustools_inspect_cmd.join(' ')}   
    
    # Step 5: Run bustools correct
    ${bustools_correct_cmd.join(' ')}
    
    # Step 6: Run bustools sort
    ${bustools_sort_cmd2.join(' ')}
    
    # Step 7: Run bustools count
    ${bustools_count_cmd.join(' ')}
    
    # Rename output files to match expected format (matrix.mtx, barcodes.txt, genes.txt)
    ${rename_cmd}
    
    # Remove temporary directory
    rm -rf ${prefix}.bus/tmp

    # Generate versions file
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kallisto: \$(kallisto version | sed 's/kallisto, version //')
        bustools: \$(bustools version | sed 's/bustools, version //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id

    """
    mkdir -p ${prefix}.count/counts_unfiltered
    touch ${prefix}.count/counts_unfiltered/cells_x_genes.mature.mtx
    touch ${prefix}.count/counts_unfiltered/cells_x_genes.barcodes.txt
    touch ${prefix}.count/counts_unfiltered/cells_x_genes.genes.txt
    if [[ "${workflow_type}" == "nac" ]]; then
        touch ${prefix}.count/counts_unfiltered/cells_x_genes.nascent.mtx
        touch ${prefix}.count/counts_unfiltered/cells_x_genes.ambiguous.mtx
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kallisto: \$(kallisto version | sed 's/kallisto, version //')
        bustools: \$(bustools version | sed 's/bustools, version //')
    END_VERSIONS
    """
}
