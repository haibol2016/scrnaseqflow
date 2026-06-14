process COMBINE_LOOM {
    tag "combined_loom"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/loompy:3.0.7--py39h7cff6bc_0' :
        'biocontainers/loompy:3.0.7--py39h7cff6bc_0' }"

    input:
    path(loom_files)
    val output_filename

    output:
    path("${output_filename}"), emit: combined_loom
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // Convert loom_files to a list of file paths
    // Handle both single file and list of files
    def loom_files_list = loom_files instanceof List ? loom_files : [loom_files]
    // Get file names (Nextflow stages files in working directory)
    // Create Python list string with quoted file names
    def loom_files_str = loom_files_list.collect {it-> file(it).getName() }.collect {it -> "'${it}'" }.join(', ')

    """
    python3 <<EOF
import loompy as lp
import os
import sys

def combine_loom_files(loom_files: list[str], output_file: str):
    \"\"\"
    Combine multiple loom files into a single loom file.

    Args:
        loom_files (list): List of paths to input loom files
        output_file (str): Path to the output combined loom file
    \"\"\"
    # Check if input files exist
    for file in loom_files:
        if not os.path.exists(file):
            raise FileNotFoundError(f"Input file not found: {file}")

    # Create output directory if it doesn't exist
    output_dir = os.path.dirname(output_file)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)

    # Combine the loom files
    print(f"Combining {len(loom_files)} loom files...")
    lp.combine(loom_files, output_file)
    print(f"Successfully combined loom files into: {output_file}")

# Main execution
try:
    # Input loom files from Nextflow (staged in working directory)
    loom_files_list = [${loom_files_str}]
    
    if len(loom_files_list) == 0:
        raise ValueError("No loom files provided")
    
    # Combine the files
    combine_loom_files(loom_files_list, "${output_filename}")
    
except Exception as e:
    print(f"Error: {str(e)}")
    sys.exit(1)
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        loompy: \$( python3 -c "import loompy; print(loompy.__version__)" )
    END_VERSIONS
    """

    stub:
    """
    touch ${output_filename}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        loompy: "3.0.7"
    END_VERSIONS
    """
}

