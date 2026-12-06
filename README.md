# datasets-pancreas-atlases

Two integrated human pancreas single-cell atlases, published as
[Cellucid](https://www.cellucid.com)-ready AnnData Zarr stores. Open them in the
browser with one click, or read them with any AnnData reader.

| Dataset | Cells | Genes | Size | Open |
| --- | --- | --- | --- | --- |
| Human PDAC atlas (`human-pdac-atlas`) | 1,078,316 | 35,277 | 2.9 GB | [![Open in Cellucid](https://www.cellucid.com/assets/img/open-in-cellucid.svg)](https://www.cellucid.com/?data=gh:theislab/datasets-pancreas-atlases/catalog&dataset=human-pdac-atlas) |
| Human pancreas atlas, HPCA (`hpca`) | 942,321 | 23,545 | 2.7 GB | [![Open in Cellucid](https://www.cellucid.com/assets/img/open-in-cellucid.svg)](https://www.cellucid.com/?data=gh:theislab/datasets-pancreas-atlases/catalog&dataset=hpca) |

In Cellucid you can also paste `theislab/datasets-pancreas-atlases/catalog`
into **Session › Link or server** and choose a dataset from the list.

## Layout

```text
catalog/
├── datasets.json            # the catalog Cellucid reads (default: human-pdac-atlas)
├── human-pdac-atlas.zarr/   # AnnData Zarr store (v2, consolidated metadata)
└── hpca.zarr/
build_datasets.py            # builds both stores from the source atlases
```

## What each store holds

Both stores follow the same recipe, chosen to be as small as possible
without losing information the viewer or downstream analysis needs:

- **`X`: raw integer counts only**, gene-major (CSC, float32), every gene
  detected in at least one cell. No normalized or log-transformed copy is
  stored: Cellucid normalizes to 10,000 counts per cell and takes `log1p` on
  demand (**Session › Data mapping › Expression values**), and for analysis
  you can do the same with Scanpy. `obs['total_counts']` is each cell's total
  over all genes.
- **`obsm`**: `X_umap` (2-D UMAP) and `X_scanvi` (the scANVI latent space the
  atlas was integrated in; also the viewer's latent space for the outlier
  filter).
- **`obsp['connectivities']`**: the atlas's own neighbor graph, pruned to each
  cell's 15 strongest edges and re-symmetrized, so the browser can load it.
- **`obs`**: curated cell metadata and annotations (below), with the atlas's
  own category colors.
- **`var`**: gene symbols (index), `ensembl_id`, and `highly_variable` (the
  integration features), plus a few gene annotations.

Cells are stored in Cellucid's priority order, so a browser can show a
subsample by reading only the first rows. Restore the original order with
`cellucid.restore_original_order(adata)`.

### `obs` columns

**human-pdac-atlas**: `Dataset`, `Sample_ID`, `Technology`, `Tissue`,
`Condition`, `Treatment`, `TreatmentType`, `TreatmentStatus`, `Sex`, `Age`,
`Diabetes`, `Is_Core`, `Level_1`–`Level_4`, `EMT category`, `total_counts`.

**hpca**: `Dataset`, `donor_id`, `sample_id`, `assay`, `suspension_type`,
`disease_ontology_term_id`, `sex`, `age_from_hsapdv`, `age`, `BMI`,
`BMI_category`, `HbA1c`, `Level_1`–`Level_4`, `Level_4_refined_desc`,
`cell_states`, `Cell_Type_Harmonized`, `Author_Annotation`,
`alpha_identity_score`, `beta_identity_score`, `acinar_identity_score`,
`ductal_identity_score`, `acinar_ductal_axis`, `high_ambient_rna`,
`doublets`, `n_genes_by_counts`, `pct_counts_mito`, `total_counts`.

## Use in Python

Clone the repository (about 5.6 GB), then:

```python
import anndata as ad
import cellucid
import scanpy as sc

adata = ad.read_zarr("catalog/human-pdac-atlas.zarr")
adata = cellucid.restore_original_order(adata)   # optional: original cell order

adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
```

To read a single store without cloning everything, use a sparse checkout:

```bash
git clone --filter=blob:none --sparse https://github.com/theislab/datasets-pancreas-atlases
cd datasets-pancreas-atlases
git sparse-checkout set catalog/hpca.zarr
```

## Rebuilding

`build_datasets.py` writes both stores with `cellucid.prepare()` (cellucid
0.9.8, anndata 0.12) from the source atlases, which are not in this
repository:

```bash
python build_datasets.py --source-dir <folder with the two source files>
```

Its docstring lists exactly what is taken from each source and what is
dropped.
