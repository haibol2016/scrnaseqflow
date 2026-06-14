process MATRIX_CONVERSION {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/scanpy:1.9.1--py39h7cff6bc_0' :
        'biocontainers/scanpy:1.9.1--py39h7cff6bc_0' }"

    input:
    tuple val(meta), path(matrix_dir)
    val output_format
    val add_gene_symbols
    val add_cell_metadata
    val sparse_format

    output:
    tuple val(meta), path("${prefix}_converted.h5ad")        , emit: h5ad_file
    tuple val(meta), path("${prefix}_converted.csv")         , emit: csv_file, optional: true
    tuple val(meta), path("${prefix}_converted.tsv")         , emit: tsv_file, optional: true
    tuple val(meta), path("${prefix}_converted.loom")        , emit: loom_file, optional: true
    tuple val(meta), path("${prefix}_conversion_log.txt")   , emit: conversion_log
    path "versions.yml"                                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id
    
    // Determine input file paths
    def matrix_file = "${matrix_dir}/matrix.mtx"
    def barcodes_file = "${matrix_dir}/barcodes.tsv"
    def features_file = "${matrix_dir}/features.tsv"
    
    // Check if files exist and adjust paths accordingly
    def matrix_path = file(matrix_file).exists() ? matrix_file : "${matrix_dir}/matrix.mtx"
    def barcodes_path = file(barcodes_file).exists() ? barcodes_file : "${matrix_dir}/barcodes.txt"
    def features_path = file(features_file).exists() ? features_file : "${matrix_dir}/genes.txt"

    """
    python <<EOF
import scanpy as sc
import pandas as pd
import numpy as np
import scipy.sparse as sp
import scipy.io
import os
import sys
from pathlib import Path

# Set scanpy settings
sc.settings.verbosity = 3
sc.settings.set_figure_params(dpi=80, facecolor='white')

def convert_matrix_to_anndata(matrix_dir, prefix, output_format, add_gene_symbols, add_cell_metadata, sparse_format):
    \"\"\"
    Convert Matrix Market format to AnnData and other formats
    \"\"\"
    
    print(f"Converting matrix from: {matrix_dir}")
    print(f"Sample ID: {prefix}")
    print(f"Output format: {output_format}")
    
    # Determine file paths
    matrix_file = os.path.join(matrix_dir, "matrix.mtx")
    barcodes_file = os.path.join(matrix_dir, "barcodes.tsv")
    features_file = os.path.join(matrix_dir, "features.tsv")
    
    # Check alternative file names
    if not os.path.exists(matrix_file):
        matrix_file = os.path.join(matrix_dir, "matrix.mtx")
    if not os.path.exists(barcodes_file):
        barcodes_file = os.path.join(matrix_dir, "barcodes.txt")
    if not os.path.exists(features_file):
        features_file = os.path.join(matrix_dir, "genes.txt")
    
    print(f"Matrix file: {matrix_file}")
    print(f"Barcodes file: {barcodes_file}")
    print(f"Features file: {features_file}")
    
    # Check if files exist
    if not os.path.exists(matrix_file):
        raise FileNotFoundError(f"Matrix file not found: {matrix_file}")
    if not os.path.exists(barcodes_file):
        raise FileNotFoundError(f"Barcodes file not found: {barcodes_file}")
    if not os.path.exists(features_file):
        raise FileNotFoundError(f"Features file not found: {features_file}")
    
    # Read the matrix using scanpy
    try:
        adata = sc.read_10x_mtx(matrix_dir, var_names='gene_symbols', cache=True)
        print(f"Successfully loaded matrix with scanpy.read_10x_mtx")
    except:
        # Fallback: manual reading
        print("Fallback to manual matrix reading")
        X = scipy.io.mmread(matrix_file).T.tocsr()
        
        # Read barcodes
        barcodes = pd.read_csv(barcodes_file, header=None, names=['barcode'])
        
        # Read features
        features = pd.read_csv(features_file, header=None, sep='\\t')
        if features.shape[1] >= 2:
            features.columns = ['gene_id', 'gene_symbol'] + [f'col_{i}' for i in range(2, features.shape[1])]
        else:
            features.columns = ['gene_id']
            features['gene_symbol'] = features['gene_id']
        
        # Create AnnData object
        adata = sc.AnnData(X=X, obs=barcodes, var=features)
    
    # Set gene names as index
    if 'gene_symbol' in adata.var.columns:
        adata.var_names = adata.var['gene_symbol']
        adata.var_names_unique()
    
    # Add sample metadata
    adata.obs['prefix'] = prefix
    
    # Add gene metadata
    if add_gene_symbols and 'gene_symbol' not in adata.var.columns:
        adata.var['gene_symbol'] = adata.var_names
    
    # Add cell metadata
    if add_cell_metadata:
        adata.obs['n_genes_by_counts'] = (adata.X > 0).sum(axis=1).A1
        adata.obs['total_counts'] = adata.X.sum(axis=1).A1
        adata.obs['pct_counts_mt'] = adata.var_names.str.startswith('MT-').astype(int)
    
    # Convert to sparse format if requested
    if sparse_format and not sp.issparse(adata.X):
        adata.X = sp.csr_matrix(adata.X)
    
    print(f"AnnData object created:")
    print(f"  - Cells: {adata.n_obs}")
    print(f"  - Genes: {adata.n_vars}")
    print(f"  - Matrix shape: {adata.X.shape}")
    print(f"  - Sparse: {sp.issparse(adata.X)}")
    
    # Save in different formats
    output_files = []
    
    # Always save as h5ad
    h5ad_file = f"{prefix}_converted.h5ad"
    adata.write(h5ad_file)
    output_files.append(h5ad_file)
    print(f"Saved h5ad file: {h5ad_file}")
    
    # Save additional formats based on output_format
    if 'csv' in output_format:
        csv_file = f"{prefix}_converted.csv"
        adata.to_df().to_csv(csv_file)
        output_files.append(csv_file)
        print(f"Saved CSV file: {csv_file}")
    
    if 'tsv' in output_format:
        tsv_file = f"{prefix}_converted.tsv"
        adata.to_df().to_csv(tsv_file, sep='\\t')
        output_files.append(tsv_file)
        print(f"Saved TSV file: {tsv_file}")
    
    if 'loom' in output_format:
        loom_file = f"{prefix}_converted.loom"
        adata.write_loom(loom_file)
        output_files.append(loom_file)
        print(f"Saved Loom file: {loom_file}")
    
    return adata, output_files

# Main execution
try:
    adata, output_files = convert_matrix_to_anndata(
        "${matrix_dir}", 
        "${prefix}", 
        "${output_format}", 
        ${add_gene_symbols}, 
        ${add_cell_metadata}, 
        ${sparse_format}
    )
    
    # Write conversion log
    with open("${prefix}_conversion_log.txt", "w") as f:
        f.write("Matrix Conversion Log\\n")
        f.write("===================\\n")
        f.write(f"Sample ID: ${prefix}\\n")
        f.write(f"Input directory: ${matrix_dir}\\n")
        f.write(f"Output format: ${output_format}\\n")
        f.write(f"Add gene symbols: ${add_gene_symbols}\\n")
        f.write(f"Add cell metadata: ${add_cell_metadata}\\n")
        f.write(f"Sparse format: ${sparse_format}\\n")
        f.write(f"\\nAnnData object summary:\\n")
        f.write(f"  - Cells: {adata.n_obs}\\n")
        f.write(f"  - Genes: {adata.n_vars}\\n")
        f.write(f"  - Matrix shape: {adata.X.shape}\\n")
        f.write(f"  - Sparse: {sp.issparse(adata.X)}\\n")
        f.write(f"\\nOutput files generated:\\n")
        for file in output_files:
            f.write(f"  - {file}\\n")
    
    print("Conversion completed successfully!")
    
except Exception as e:
    print(f"Error during conversion: {str(e)}")
    sys.exit(1)
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scanpy: \$( python -c "import scanpy; print(scanpy.__version__)" )
        pandas: \$( python -c "import pandas; print(pandas.__version__)" )
        numpy: \$( python -c "import numpy; print(numpy.__version__)" )
        scipy: \$( python -c "import scipy; print(scipy.__version__)" )
    END_VERSIONS
    """

    stub:
    """
    def prefix = task.ext.prefix ?: meta.id
    touch ${prefix}_converted.h5ad
    touch ${prefix}_conversion_log.txt
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scanpy: "1.9.1"
        pandas: "1.4.2"
        numpy: "1.21.5"
        scipy: "1.8.1"
    END_VERSIONS
    """
}
