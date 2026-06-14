process SCVELO {
    tag "${prefix}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/scvelo:0.2.5--py39h7cff6bc_0' :
        'biocontainers/scvelo:0.2.5--py39h7cff6bc_0' }"

    input:
    tuple val(meta), path(velocyto_loom_file)
    path(seurat_object)
    path(seurat_umap_file)
    path(seurat_cluster_file)
    val min_shared_counts
    val min_corr
    val top_n_genes
    val n_pcs
    val n_neighbors

    output:
    tuple val(meta), path("${prefix}_velocity.h5ad"), emit: velocity_data
    tuple val(meta), path("${prefix}_velocity_plots.pdf"), emit: velocity_plots
    tuple val(meta), path("${prefix}_velocity_summary.txt"), emit: velocity_summary
    path  "versions.yml"               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: meta.id

    """
    python3 <<EOF
import scvelo as scv
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# Set scVelo settings
scv.settings.verbosity = 3
scv.settings.presenter_view = True
# Set parameters for plots, including size, color, etc.
scv.set_figure_params(style="scvelo")   # for pretty plots
pl.rcParams["figure.figsize"] = (10,10)
Colorss=['#e6194b', '#3cb44b', '#ffe119', '#4363d8',
         '#f58231', '#911eb4', '#46f0f0', '#f032e6', 
         '#bcf60c', '#fabebe', '#008080', '#e6beff',
         '#9a6324', '#fffac8']

## load loom file converted from seurat object
seurat_loom = scv.read_loom('${seurat_object}')

# make gene_ids compatible with velocyto loom file's gene_ids
seurat_loom.var  = pd.DataFrame(list(zip(seurat_loom.var.index.str.replace(r".+-", ""),
 ["Gene Expression"]* seurat_loom.n_vars)), columns =["gene_ids" , "feature_types"],
 index = seurat_loom.var.index)
seurat_loom.var.index = seurat_loom.var.index.str.replace(r'-', "_")

seurat_loom.obs.index  = seurat_loom.obs.index.str.replace('-1', 'x').str.replace(r'_', ':')

# seurat_loom.obs  = seurat_loom.obs[["age", "genotype", "group"]]

# Read clusters
Clusters_Loupe = pd.read_csv('${seurat_cluster_file}', delimiter=',',index_col=0)
Clusters_Loupe.index = Clusters_Loupe.index.str.replace(r'_', ':').str.replace('-1', 'x')

## Read UMAP embeddings
UMAP_Loupe = pd.read_csv('${seurat_umap_file}', delimiter=',',index_col=0)
UMAP_Loupe.index = UMAP_Loupe.index.str.replace('-1', 'x')

## Import cluster information into epi3p object
seurat_loom.obs['Loupe']=Clusters_Loupe["seurat_clusters"]

## Tansform to Numpy
UMAP_Loupe = UMAP_Loupe.to_numpy()

## Import UMAP information
seurat_loom.obsm["X_umap"]=UMAP_Loupe

# Merge seurat loom and velocyto loom
print(f"Loading loom file: ${velocyto_loom_file}")
# Load the loom file
velocyto_loom = scv.read("${velocyto_loom_file}", cache=True)

# Merge velocyto with cellranger matrix
adata = scv.utils.merge(seurat_loom, velocyto_loom)

# proportion of spliced vs unspliced counts
scv.pl.proportions(adata)
plt.savefig("${prefix}_proportions_of_spliced_vs_unspliced_counts.pdf", dpi=300, 
            bbox_inches='tight', title='Proportion of spliced vs unspliced counts')
plt.close()

# Basic preprocessing
print("Performing basic preprocessing...")
scv.pp.filter_and_normalize(adata, 
                           min_shared_counts=${min_shared_counts}, 
                           n_top_genes=${top_n_genes})
sc.tl.pca(adata)
sc.pp.neighbors(adata, n_pcs=${n_pcs}, n_neighbors=${n_neighbors})
scv.pp.moments(adata, n_pcs=${n_pcs}, n_neighbors=${n_neighbors})

# Estimate RNA velocity using the dynamical mode
print("Estimating RNA velocity...")
scv.tl.recover_dynamics(adata, n_jobs = ${task.cpus})
scv.tl.velocity(adata, mode='dynamical')

# spliced vs unspliced phase portrait
scv.pl.velocity(adata, gene_names=['gene1', 'gene2'])
plt.savefig("${prefix}_spliced_vs_unspliced_phase_portrait.pdf", dpi=300, 
            bbox_inches='tight')
plt.close()


scv.tl.velocity_graph(adata, threshold  = 0.1, n_jobs = ${task.cpus})

# Generate velocity plots
print("Generating velocity plots...")
fig, axes = plt.subplots(2, 2, figsize=(12, 10))

# Velocity plot
scv.pl.velocity_embedding(adata, basis='umap', ax=axes[0,1], title='Velocity Embedding')
scv.pl.velocity_embedding_stream(adata, basis='umap', ax=axes[0,0], title='Velocity Stream')


# Velocity confidence
scv.pl.velocity_confidence(adata, ax=axes[1,0], title='Velocity Confidence')

# Velocity length
scv.pl.scatter(adata, c='velocity_length', colorbar=True, 
               ax=axes[1,1], title='Velocity Length')

# heatmap for top_n genes by velocity variance
top_n_genes = adata.var['fit_likelihood'].sort_values(ascending=False).index[:${top_n_genes}]
scv.pl.heatmap(adata, var_names=top_n_genes, groupby='sample')
plt.savefig('${prefix}_velocity_heatmap.pdf', dpi=300, 
            bbox_inches='tight', title='Top ${top_n_genes} genes by velocity variance')
plt.close()

# Identify important genes that may help explain the velocity field and inferred lineage
scv.tl.rank_dynamical_genes(adata, groupby='clusters', min_corr = ${min_corr})
df = scv.get_df(adata, 'rank_dynamical_genes/names')
df.to_csv('${prefix}_dynamical_genes.csv', index=False)

# plot the top_n genes by velocity variance
kwargs = dict(frameon=False, size = 10, linewidth = 1.5)
for cluster in df.columns:
    scv.pl.scatter(adata, df[cluster][:${top_n_genes}], 
                   basis='umap', ylabel  = cluster, **kwargs)
    plt.savefig('${prefix}_velocity_umap_' + str(cluster) + '.pdf', dpi=300, 
                bbox_inches='tight')
    plt.close()

# Compute velocity confidence (how a velocity vector correlates 
# with its neighboring velocities)
scv.tl.velocity_confidence(adata)
keys = 'velocity_length', 'velocity_confidence'
scv.pl.scatter(adata, c=keys, cmap = 'coolwarm', perc = [5, 95])

# Generate velocity graph and pseudotime


# PAGA velocity graph
# need pyhton-igraph package
adata.uns['neighbors']['distances'] = adata.obsp['distances']
adata.uns['neighbors']['connectivities'] = adata.obsp['connectivities']

scv.pl.paga(adata, groups = 'clusters')
df =scv.get_df(adata, 'paga/transitions_confidence', precision = 2).T
df.style.background_gradient(cmap='Blues').format('{:.2g}')
scv.pl.paga(adata, basis = 'umap', size = 50, alpha = 0.1
            min_edge_width = 2, node_size_scale = 1.5)
plt.savefig('${prefix}_paga_velocity_graph.pdf', dpi=300, 
            bbox_inches='tight')
plt.close()

scv.tl.latent_time(adata)
scv.pl.scatter(adata, color='latent_time', cmap='gnuplot', size = 80)
plt.savefig('${prefix}_latent_time.pdf', dpi=300, 
            bbox_inches='tight')
plt.close()
scv.tl.velocity_pseudotime(adata)
scv.pl.scatter(adata, color='velocity_pseudotime', cmap='gnuplot')
plt.savefig('${prefix}_velocity_pseudotime.pdf', dpi=300, 
            bbox_inches='tight')
plt.close()

adata.write('${prefix}_velocity.h5ad')

print("scVelo analysis completed successfully!")
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scvelo: \$( python3 -c "import scvelo; print(scvelo.__version__)" )
        scanpy: \$( python3 -c "import scanpy; print(scanpy.__version__)" )
        pandas: \$( python3 -c "import pandas; print(pandas.__version__)" )
        numpy: \$( python3 -c "import numpy; print(numpy.__version__)" )
    END_VERSIONS
    """

    stub:
    """
    touch ${prefix}_velocity.h5ad
    touch ${prefix}_velocity_plots.pdf
    touch ${prefix}_velocity_summary.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scvelo: "0.2.5"
        scanpy: "1.9.0"
        pandas: "1.5.0"
        numpy: "1.24.0"
    END_VERSIONS
    """
}
