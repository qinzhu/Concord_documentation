# Data utilities

`concord.ul` is the short name for `concord.utils`. The [offline tutorial](../notebooks/fit_and_project.ipynb) demonstrates feature selection, fitting and projection on a generated count matrix.

## Selecting features

Start from counts for `seurat_v3` or `seurat_v3_paper`. Use log-normalized values for `seurat`. The [Scanpy method](https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.highly_variable_genes.html) determines the ranking. CONCORD returns selected names in input column order. Save this list when comparing fits.

```python
import concord as ccd
import scanpy as sc

# counts is an AnnData with raw counts in X and a complete obs["batch"].
genes = ccd.ul.select_features(
    counts, n_top_features=2000, flavor="seurat_v3",
    batch_key="batch", batch_fallback="pooled",
)
reference = counts.copy()
sc.pp.normalize_total(reference, target_sum=10_000)
sc.pp.log1p(reference)
model = ccd.Concord(reference, input_feature=genes, domain_key="batch", num_workers=0)
```

`batch_key` affects **gene ranking**. It stratifies any subsample and lets Scanpy rank within batches before combining results. `domain_key` affects **training**. It controls how the sampler draws cells. Either can be used independently. Do not select a new gene set on the query.

### Small or nearly constant batches

For the two Seurat v3 methods, the local variance fit can fail when a batch is very small or has too few varying genes. CONCORD checks degenerate inputs before calling the native fit. A successful batch-aware result is used directly.

| Desired behavior | Setting |
| --- | --- |
| Keep all cells and allow recovery | The default `batch_fallback="pooled"` warns on a recognized LOESS failure and retries **once** without batch labels. The sampled cells, retained genes, method and preprocessing stay fixed. |
| Require batch-aware ranking | Set `batch_fallback="raise"`. The error includes the original diagnostic. |
| Intentionally omit tiny batches from ranking | Set `min_batch_size` to a positive number. Sizes are measured after subsampling. Training still uses all cells in the original AnnData. |
| Pool from the outset | Omit `batch_key`. There is no batch retry. |

Pooling can change which genes are selected, particularly when variation is driven by a batch. Review the warning and keep the feature list. A pooled retry after stratification uses the **same sample**, which may differ from a fresh unstratified call. A missing column, missing labels, invalid counts, empty filter or unrelated error still fails. The fallback never switches to a different flavor or silently log-transforms counts.

### Filters, scale and compatibility

1. If `subsample_frac < 1`, sample cells with `random_state`. A batch-aware sample includes at least one cell per group, so its size can differ from the requested fraction.
2. Apply `filter_gene_by_counts` and `min_cells` to the sample. Then apply `min_batch_size` to sampled groups. These filters affect only the working copy.
3. Apply requested transformations to the retained matrix and rank features. For IFF, `grouping` defines the groups. IFF ignores `batch_key` and does not use the Seurat fallback.

| Selection behavior | PyPI 1.0.13 | CONCORD 1.1.0 and 1.1.1 |
| --- | --- | --- |
| Batch-aware Scanpy ranking | Unavailable | Supply `batch_key`. The default is pooled. |
| Minimum detected cells per gene | No default filter | `min_cells=10`. Set zero to disable. |
| Working sample above 100,000 cells | Automatic draw of 50,000 cells | No automatic cap. Use `subsample_frac` explicitly. |

The positional parameters retain the published order. When migrating earlier dev code, pass `min_cells`, `min_batch_size`, `batch_key` and `batch_fallback` by keyword. For exact reproduction of an older fit, reuse its saved gene order. Backed feature selection brings the working AnnData into memory and can load side arrays too.

::: concord.utils.select_features

## Input and annotation

::: concord.utils.list_adata_files

::: concord.utils.read_and_concatenate_adata

::: concord.utils.filter_and_copy_attributes

::: concord.utils.ensure_categorical

The mouse marker lookup in `score_cell_cycle` uses gseapy and sends the marker gene names to BioMart. The human marker list is local.

::: concord.utils.score_cell_cycle

::: concord.utils.generate_synthetic_doublets

## Coordinates and reproducibility

Specify `source_key="Concord"` after a default `fit_transform`. Each reduction stores new coordinates in `obsm`. Use the original full latent matrix for quantitative analysis.

::: concord.utils.set_seed

::: concord.utils.run_pca

::: concord.utils.run_umap

## Embeddings and file exchange

The HDF5 embedding helpers omit cell names. Verify row order independently. Save an H5AD when you need annotations and cell identifiers. Use [Concord.load](main.md#concord.Concord.load) to restore an encoder from a model directory.

::: concord.utils.save_obsm_to_hdf5

::: concord.utils.load_obsm_from_hdf5

::: concord.utils.subset_adata_to_obsm_indices

::: concord.utils.load_anndata_from_dir

::: concord.utils.export_anndata_to_dir

VisCello export needs rpy2 and R with Biobase. Retain the raw counts layer if you want separate counts and normalized expression.

::: concord.utils.anndata_to_viscello

::: concord.utils.update_clist_with_subsets

## Interpretation

Gradients measure sensitivity of a fitted network at the supplied inputs. Keep genes in fitted order and evaluate the module without dropout. Enrichment with `compute_go` uses the optional gseapy package and sends gene symbols to an external service.

::: concord.utils.compute_feature_importance

::: concord.utils.prepare_ranked_list

::: concord.utils.compute_go
