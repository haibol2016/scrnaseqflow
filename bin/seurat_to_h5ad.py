import scanpy as sc
import argparse

def convert_seurat_to_h5ad(seurat_obj, output_file):
    """
    Convert a Seurat V5 object with multiple samples to h5ad format
    
    Args:
        seurat_obj: Seurat V5 object
        output_file: Path to save the h5ad file
    """
    # Convert Seurat to AnnData
    adata = sc.read_h5ad(seurat_obj)
    
    # Ensure sample information is preserved
    if 'orig.ident' in adata.obs.columns:
        adata.obs['sample'] = adata.obs['orig.ident']
    
    # Write to h5ad file
    adata.write_h5ad(output_file)
    print(f"Successfully converted Seurat object to h5ad: {output_file}")

def main():
    parser = argparse.ArgumentParser(description='Convert Seurat V5 object to h5ad format')
    parser.add_argument('--input', '-i', required=True,
                      help='Input Seurat object (.h5ad file)')
    parser.add_argument('--output', '-o', required=True,
                      help='Output h5ad file path')
    
    args = parser.parse_args()
    
    try:
        # Load Seurat object
        seurat_obj = args.input
        convert_seurat_to_h5ad(seurat_obj, args.output)
    except Exception as e:
        print(f"Error: {str(e)}")
        exit(1)

if __name__ == "__main__":
    main()
