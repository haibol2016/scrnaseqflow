process SIMPLEAF_QUANT {
    tag "${read_meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/simpleaf:0.19.5--ha6fb395_0':
        'biocontainers/simpleaf:0.19.5--ha6fb395_0' }"
    
    // we don't conside an existing RAD mapping file, which rarely happens in practice
    input:
    tuple val(read_meta), val(chemistry), path(fastq_files) // Reads are assumed to be in the order of sample1_R1, sample1_R2, sample2_R1, sample2_R2, etc.
    tuple val(index_meta), path(simpleaf_index), path(t2g_map)
    tuple val(filter_meta), val(cell_filter), path(whitelist_file), val(expected_number_cellbarcodes)
    val resolution

    output:
    tuple val(read_meta), path("${prefix}/af_map")           , emit: adata_obj
    tuple val(read_meta), path("${prefix}/af_quant")         , emit: quant_dir
    path "versions.yml"                                      , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: read_meta.id
    
    def r1_files = []
    def r2_files = []
    if (read_meta.single_end) { // single-end might only work for specific chemistry
        r1_files = fastq_files instanceof List ? fastq_files : [fastq_files]
    } else { // this is the default for paired-end reads
        (r1_files, r2_files) = fastq_files.collate(2).transpose()
    }
   
    def cell_filter_args = cellFilteringArgs(cell_filter, expected_number_cellbarcodes, whitelist_file)
    
    // Build Simpleaf quant command
    def simpleaf_cmd = []
    simpleaf_cmd.add("simpleaf quant")
    simpleaf_cmd.add("--index ${simpleaf_index}")
    if (t2g_map) {
        simpleaf_cmd.add("--t2g-map ${t2g_map}")
    }
    simpleaf_cmd.add("--chemistry ${chemistry}")
    simpleaf_cmd.add("--resolution ${resolution}")
    simpleaf_cmd.add("--threads ${task.cpus}")
    simpleaf_cmd.add("--output ${prefix}")
    simpleaf_cmd.add("--anndata-out")
    simpleaf_cmd.add("${cell_filter_args}")
    
    // Add read files
    if (!read_meta.single_end) {
        simpleaf_cmd.add("--reads1 ${r1_files.join(',')}")
        simpleaf_cmd.add("--reads2 ${r2_files.join(',')}")
    } else {
        simpleaf_cmd.add("--reads1 ${r1_files.join(',')}")
    }
    
    simpleaf_cmd.add("${args}")

    """
    # export required var
    export ALEVIN_FRY_HOME=.

    # set maximum number of file descriptors for temp files
    ulimit -n 2048

    # prep simpleaf
    simpleaf set-paths

    ${simpleaf_cmd.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alevin-fry: \$(alevin-fry --version | sed -e "s/alevin-fry //g")
        piscem: \$(piscem --version | sed -e "s/piscem //g")
        salmon: \$(salmon --version | sed -e "s/salmon //g")
        simpleaf: \$(simpleaf --version | sed -e "s/simpleaf //g")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix?:'simpleaf_stub'
    meta = [id: 'simpleaf_stub']
    """
    # export required var
    export ALEVIN_FRY_HOME=.

    mkdir -p ${prefix}/{af_map,af_quant} 

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alevin-fry: \$(alevin-fry --version | sed -e "s/alevin-fry //g")
        piscem: \$(piscem --version | sed -e "s/piscem //g")
        salmon: \$(salmon --version | sed -e "s/salmon //g")
        simpleaf: \$(simpleaf --version | sed -e "s/simpleaf //g")
    END_VERSIONS
    """
}

// We have mutual exclusive options for permit list generation.
// 1. 'k' (knee), which is a flag for the knee method and any value provided will be ignored;
// 2. 'f' (forced-cells), which takes an integer indicating the exact number of cells to recover;
// 3. 'e' (expect-cells), which takes an integer indicating the expected number of cells to recover;
// 4. 'x' (explicit-pl), which takes a string indicating the path to a valid permit list;
// 5. 'u' (unfiltered-pl), which takes an empty string (if `chemistry` is defined as "10xv2" or "10xv3"), or a string indicating the path to a valid white list file.
// The difference between (4) and (5) is that (4) contains the exact permit list to filter the observed barcodes, while (5) will use the white list to generate a permit list via barcode correction.

// We have two ways to take these options. `-u` is implied by the presence of the input `whitelist` channel. The options can also be passed as arguments to ext.args. Therefore, we must check two things:
// 1. if there is at least one of the options in the args list, and
// 2. if none of the four options are in the args list, there must be a non-empty whitelist channel.

def cellFilteringArgs(cell_filter_method, number_cb, cb_list) {
    def pl_options = ["knee", "forced-cells", "explicit-pl", 
                      "expect-cells", "unfiltered-pl"]
    // try catch unintentional underscore in method name
    def method = cell_filter_method.replaceAll('_','-')

    if (!method) {
        error "No cell filtering method was provided; cannot proceed."
    } else if (! method in pl_options) {
        error """Invalid cell filtering method, '${method}', was provided; 
         cannot proceed. possible options are ${pl_options.join(',')}.
         """.stripIndent()
    }

    if (method == "unfiltered-pl") {
        return "--${method} ${cb_list}"
    } else if (method == "explicit-pl") {
        return "--${method} ${cb_list}"
    } else if (method == "knee") {
        return "--${method}"
    } else {
        if (!number_cb) {
            error """Could not find the corresponding 'number_cb' field for the cell 
            filtering method '${method}'; please use the following format:
            [method:'${method}',number:3000].""".stripIndent()
        }
        return "--${method} ${number_cb}"
    }
}

