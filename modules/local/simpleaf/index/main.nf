process SIMPLEAF_INDEX {
    tag "${task.process}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/simpleaf:0.19.5--ha6fb395_0':
        'biocontainers/simpleaf:0.19.5--ha6fb395_0' }"

    input:
    tuple val(genome_meta), path(fasta_file), path(gtf_file)
    tuple val(transcripts_meta), path(transcripts_fasta)
    tuple val(probe_meta), path(probe_csv)
    tuple val(feature_meta), path(feature_csv)
    
    output:
    tuple val(meta), path("*/index"), emit: simpleaf_index
    tuple val(meta), path("*/ref"), emit: ref_dir, optional: true
    tuple val(meta), path("*/ref/t2g*.tsv"), emit: t2g_map, optional: true
    path "versions.yml"   , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''


    
    (meta, seq_args) =   input_args(fasta_file, gtf_file, transcripts_fasta,
                                    probe_csv, feature_csv, 
                                    genome_meta, transcripts_meta, 
                                    probe_meta, feature_meta)
    def prefix = task.ext.prefix ?: meta.id

    // manipulate $args based on the reference types
    if (meta['reference'] == 'direct') {
        args = args.replaceAll(/--ref-type\s+[^\s]+/, '')
        args = args.replaceAll(/--spliced\s+[^\s]+/, '')
        args = args.replaceAll(/--unspliced\s+[^\s]+/, '')
        args = args.replaceAll(/--dedup\s+/, '')
        args = args.replaceAll(/--rlen\s+[^\s]+/, '')
        args = args.replaceAll(/--gff3-format\s+/, '')
    } 
    // Build Simpleaf index command
    def simpleaf_cmd = []
    simpleaf_cmd.add("simpleaf index")
    simpleaf_cmd.add("--output ${prefix}")
    simpleaf_cmd.add("--threads ${task.cpus}")
    simpleaf_cmd.add("${args}")
    simpleaf_cmd.add("${seq_args}")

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
    def prefix = task.ext.prefix?:'simpleaf_stub'
    meta = [id: 'simpleaf_stub']
    """
    # export required var, this is needed to get the version of alevin-fry
    export ALEVIN_FRY_HOME=.

    mkdir -p ${prefix}/{ref,index}
  
    # Create t2g mapping files in ref directory
    touch ${prefix}/ref/t2g.tsv
    touch ${prefix}/ref/t2g_3col.tsv
    
    # Create piscem index files in index directory
    # Piscem backend generates these files when using simpleaf index
    touch ${prefix}/index/piscem_idx_cfish.json
    touch ${prefix}/index/piscem_idx.ectab
    touch ${prefix}/index/piscem_idx.sshash
    touch ${prefix}/index/piscem_idx.ctab
    touch ${prefix}/index/piscem_idx.refinfo
    touch ${prefix}/index/simpleaf_index.json
    touch ${prefix}/ref/t2g_3col.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alevin-fry: \$(alevin-fry --version | sed -e "s/alevin-fry //g")
        piscem: \$(piscem --version | sed -e "s/piscem //g")
        salmon: \$(salmon --version | sed -e "s/salmon //g")
        simpleaf: \$(simpleaf --version | sed -e "s/simpleaf //g")
    END_VERSIONS
    """
}

// Functions must be defined at the module level (outside any process block) to be callable from within processes.
// this is needed to get the correct arguments (avoid two types of input) for the simpleaf index command
def input_args(genome_fasta, genome_gtf,
            transcript_fasta, probe_csv, feature_csv,
            genome_meta, transcripts_meta, probe_meta, feature_meta) {
    if (genome_fasta && genome_gtf) {
        return [genome_meta + ['reference' : 'expanded'], "--fasta ${genome_fasta} --gtf ${genome_gtf}"]
    } else if (transcript_fasta) {
        return [transcripts_meta + ['reference' : 'direct'], "--ref-seq ${transcript_fasta}"]
    } else if (probe_csv) {
        return [probe_meta + ['reference' : 'direct'], "--probe-csv ${probe_csv}"]
    } else if (feature_csv) {
        return [feature_meta + ['reference' : 'direct'], "--feature-csv ${feature_csv}"]
    } else {
        error """
                No valid input provided; please provide one of the following option:
                (1) a genome fasta + gtf set (expanded reference)
                (2) a transcript fasta file for reference sequences (direct reference)
                (3) a probes csv file for the probes (gene_id, probe_seq, probe_id, and included (TRUE or FALSE), and
                        an optional column: region (spliced or unspliced) (direct reference)
                (4) a features csv file for the features (3 columns: feature_id, feature_name, sequence) (direct reference)
            """.stripIndent()
    }
}

