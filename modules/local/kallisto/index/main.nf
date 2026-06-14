process KALLISTO_INDEX {
    tag "${genome_meta.id}"
    label 'process_high'
    
    conda "${moduleDir}/environment.yml"
    // Container disabled due to "Illegal instruction" errors on ARM64
    // Use -profile mamba or -profile conda for reliable architecture-specific binaries
    container "docker.io/nemat1976/kallistobustools:v0.0.1"

    input:
    tuple val(genome_meta), path(fasta_file) // compressed fasta file is not supported by gffread
    tuple val(gtf_meta), path(gtf_file) // compressed gtf file is not supported by gffread
    val workflow_type
    path custom_fasta_file   // only needed for 'custom' workflow

    output:
    tuple val(meta), path("*_index.idx")     , emit: kallisto_index
    path "*_t2g.txt"       , emit: t2g_map, optional: true
    path "*_cdna.fasta"    , emit: cdna_fasta, optional: true
    path "*_nascent.fasta" , emit: nascent_fasta, optional: true
    path "*_cdna2capture.txt"   , emit: cdna2capture, optional: true // transcripts ids
    path "*_nascent2capture.txt"   , emit: nascent2capture, optional: true // gene ids
    path "versions.yml"            , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (fasta_file.name.endsWith('.gz') || gtf_file.name.endsWith('.gz')) {
        error "Compressed fasta or gtf files are not supported by gffread"
    }
    
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: genome_meta.id
    meta = genome_meta + ['workflow_type': workflow_type]

    if (workflow_type == 'standard' || workflow_type == 'nac') {
         if (!fasta_file && !gtf_file) {
            error "fasta_file and gtf_file are required for standard and nac workflows"
         }
    } else if (workflow_type == 'custom') {
        if (!custom_fasta_file) {
            error "custom_fasta_file is required for custom workflow"
        }
    }
    // Initialize commands
    def gffread_cmd = []
    def t2g_script = ""
    def intron_cmd = "" 
    if (workflow_type == 'standard' || workflow_type == 'nac') {
        // Extract cDNA sequences from GTF and FASTA using gffread  
        gffread_cmd.add("gffread")
        gffread_cmd.add("-w ${prefix}_cdna.fasta")  
        gffread_cmd.add("-g ${fasta_file}")             
        gffread_cmd.add("${gtf_file}")                   
        
        // Generate transcript-to-gene mapping (t2g.txt) from GTF
        // Format: transcript_id\tgene_id\tgene_name (gene_name is optional)
        t2g_script = """
        awk -F'\\t' 'BEGIN{OFS="\\t"} \\
        \$3=="transcript" { \\
            transcript_id = ""; gene_id = ""; gene_name = ""; \\
            split(\$9, attrs, ";"); \\
            for (i in attrs) { \\
                if (attrs[i] ~ /transcript_id/) { \\
                    # gsub does in place substitution, no return value
                    gsub(/.*transcript_id "/, "", attrs[i]); \\
                    gsub(/".*/, "", attrs[i]); \\
                    transcript_id = attrs[i]; \\
                } \\
                if (attrs[i] ~ /gene_id/) { \\
                    gsub(/.*gene_id "/, "", attrs[i]); \\
                    gsub(/".*/, "", attrs[i]); \\
                    gene_id = attrs[i]; \\
                } \\
                if (attrs[i] ~ /gene_name/) { \\
                    gsub(/.*gene_name "/, "", attrs[i]); \\
                    gsub(/".*/, "", attrs[i]); \\
                    gene_name = attrs[i]; \\
                } \\
            } \\
            # if gene_name is not provided, use gene_id as gene_name
            if (transcript_id && gene_id) { \\
                if (!gene_name) gene_name = gene_id; \\
                print transcript_id, gene_id, gene_name; \\
            } \\
        }' ${gtf_file} | sort -u > ${prefix}_t2g.txt
        """
        
        // Extract nascent transcripts (gene body sequences with introns)
        // Nascent transcript names are gene names (gene_id), as per kb-python manual
        // Use gene features (not transcript features) to capture full gene body including all alternative TSS/TTS
        intron_cmd = """
        # Extract gene coordinates from GTF gene features and create BED file for nascent transcript extraction
        # Format: chr, start (0-based), end, gene_id, score, strand
        # Gene features represent the full genomic span including all alternative transcription start/end sites
        awk -F'\\t' 'BEGIN{OFS="\\t"} \\
        \$3=="gene" { \\
            gene_id = ""; \\
            split(\$9, attrs, ";"); \\
            for (i in attrs) { \\
                if (attrs[i] ~ /gene_id/) { \\
                    gsub(/.*gene_id "/, "", attrs[i]); \\
                    gsub(/".*/, "", attrs[i]); \\
                    gene_id = attrs[i]; \\
                } \\
            } \\
            if (gene_id) { \\
                # GTF is 1-based, BED is 0-based, so subtract 1 from start
                start = \$4 - 1; \\
                end = \$5; \\
                strand = \$7; \\
                print \$1, start, end, gene_id, ".", strand; \\
            } \\
        }' ${gtf_file} | sort -k1,1 -k2,2n > ${prefix}_nascent_genes.bed
        
        # Extract nascent transcript sequences (full gene body with introns) using bedtools
        # Sequence names will be gene_id (as required by kb-python)
        bedtools getfasta -fi ${fasta_file} -bed ${prefix}_nascent_genes.bed -fo ${prefix}_nascent.fasta -name -s
    
        # Generate cDNA to capture mapping from t2g.txt (transcript_id )
        # Format: transcript_id (first t column of t2g.txt)
        cut -f1 ${prefix}_t2g.txt > ${prefix}_cdna2capture.txt
        
        # Generate nascent transcript names (gene_id), used for -s option in bustools count
        # unique gene_id only   
        cut -f2 ${prefix}_t2g.txt | awk 'BEGIN{OFS="\\t"} {if (!seen[\$1]++) print \$1}' > ${prefix}_nascent2capture.txt
        """
    }
    
    // Build kallisto index command
    def kallisto_cmd = []
    kallisto_cmd.add("kallisto index")
    kallisto_cmd.add("-i ${prefix}_index.idx")
    kallisto_cmd.add("-t ${task.cpus}")
    kallisto_cmd.add("${args}")

    if (workflow_type == 'nac' || workflow_type == 'standard') {
        if (!args.contains('--d-list')) {
            kallisto_cmd.add("--d-list ${fasta_file}")
            kallisto_cmd.add("${prefix}_cdna.fasta")
        }
        if (workflow_type == 'nac') {
            kallisto_cmd.add("${prefix}_nascent.fasta")
        } 
    } else if (workflow_type == 'custom') {
        kallisto_cmd.add("${custom_fasta_file}")
    }

    """
    
    if [[ "${workflow_type}" == "standard" || "${workflow_type}" == "nac" ]]; then
        # Extract cDNA sequences from GTF
        ${gffread_cmd.join(' ')}
        
        # Generate transcript-to-gene mapping
        ${t2g_script}
        
        # Handle intron-aware workflows if needed
        ${intron_cmd}
    fi

    # Build kallisto index
    ${kallisto_cmd.join(' ')}
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kallisto: \$(kallisto version | sed 's/kallisto, version //')
        bustools: \$(bustools version | sed 's/bustools, version //')
        gffread: \$(gffread --version)
        bedtools: \$(bedtools --version | sed 's/bedtools v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: genome_meta.id
    meta = genome_meta + ['workflow_type': workflow_type]
    """
    touch ${prefix}_index.idx
    touch ${prefix}_t2g.txt
    touch ${prefix}_cdna.fasta
    touch ${prefix}_cdna2capture.txt
    if [[ "${workflow_type}" == "nac" ]]; then
        touch ${prefix}_nascent2capture.txt
        touch ${prefix}_nascent.fasta
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kallisto: \$(kallisto version | sed 's/kallisto, version //')
        bustools: \$(bustools version | sed 's/bustools, version //')
        gffread: \$(gffread --version)
        bedtools: \$(bedtools --version | sed 's/bedtools v//')
    END_VERSIONS
    """
}
