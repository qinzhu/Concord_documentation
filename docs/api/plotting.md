# Plotting

`concord.pl` is the short name for `concord.plotting`. First fit an encoder, then compute two or three display coordinates from the full embedding. Pass the resulting `obsm` key as `basis`. Use columns from `obs` for annotations.

```python
import concord as ccd

# adata contains obsm["Concord"] and an observation column called "batch".
ccd.ul.run_umap(
    adata, source_key="Concord", result_key="Concord_UMAP",
    n_components=2, metric="cosine", random_state=0,
)
ccd.pl.plot_embedding(
    adata, basis="Concord_UMAP", color_by=["batch"], ncols=1,
    save_path="batches.png", show=False,
)
```

Use `show=False` for noninteractive output. For 3D plots, create three coordinates with `n_components=3` and pass their key to `plot_embedding_3d`. With the Plotly engine, an HTML destination such as `cells.html` becomes `cells_batch.html` when coloring by batch. The function returns a list of Plotly figures. The Matplotlib engine returns a figure and axes pair.

## Cell embeddings and palettes

::: concord.plotting.plot_embedding

::: concord.plotting.plot_embedding_3d

::: concord.plotting.get_color_mapping

::: concord.plotting.plot_all_embeddings

::: concord.plotting.plot_all_embeddings_3d

::: concord.plotting.plot_rotating_embedding_3d_to_mp4

## Expression and latent coordinates

Choose the matrix and observation annotations explicitly. Limit the number of cells before hierarchical clustering or drawing a dense heatmap. Ward linkage requires Euclidean distance. For cosine distances, try average linkage. Use a categorical column for cluster IDs. The 2D helper accepts integer categories and a single annotation name as well as a list.

::: concord.plotting.heatmap_with_annotations

::: concord.plotting.plot_adata_layer_heatmaps

## Feature weights and gradients

An importance mask is learned during fitting when `use_importance_mask=True`. The [gradient utilities](utils.md#interpretation) instead measure how a selected unit changes with its inputs.

::: concord.plotting.visualize_importance_weights

::: concord.plotting.plot_importance_heatmap

::: concord.plotting.plot_top_genes_per_neuron

::: concord.plotting.plot_top_genes_embedding

## Enrichment results

::: concord.plotting.plot_go_enrichment

::: concord.plotting.plot_all_top_enriched_terms

::: concord.plotting.plot_all_top_gsea_results

## Benchmarking and geometry

::: concord.plotting.plot_benchmark_table

::: concord.plotting.plot_trustworthiness

::: concord.plotting.plot_distance_heatmap

::: concord.plotting.plot_geometry_scatter

## Topology

::: concord.plotting.plot_persistence_diagram

::: concord.plotting.plot_persistence_diagrams

::: concord.plotting.plot_betti_curve

::: concord.plotting.plot_betti_curves

::: concord.plotting.plot_betti_statistic

::: concord.plotting.plot_betti_distance
