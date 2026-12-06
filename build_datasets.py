"""Build the Cellucid-ready AnnData Zarr stores in ``catalog/`` from the two source atlases.

Usage::

    python build_datasets.py --source-dir <dir with the source files> [--only pdac|hpca]

Sources (as handed over by the atlas authors):

- ``human_pdac_atlas_Harmonised.zarr`` -- human PDAC atlas, 1,078,316 cells x 37,882 genes.
- ``2026_final_object.h5ad``          -- HPCA pancreas atlas, 942,321 cells x 24,600 genes.

What is kept, and why (everything else in the sources is dropped as redundant for the viewer):

- ``X``: the raw integer counts only (PDAC: ``X``, identical to ``layers['raw']``; HPCA:
  ``layers['counts']``), every gene detected in at least one cell. No log/normalized copy:
  the viewer normalizes counts to 10,000 per cell and takes log1p on demand, using
  ``obs['total_counts']`` (each cell's total over all genes, ``total_counts_over='all genes'``).
  Dropped: PDAC ``layers['log_norm']``, ``layers['raw']`` (duplicate of X) and
  ``layers['counts']`` (partial, stale); HPCA ``X`` (log1p CPM) and ``layers['normcounts']``.
- ``obsm``: the 2-D UMAP (``X_umap``) and the scANVI latent space (``X_scanvi``, from
  PDAC ``scanvi_extended_atlas_emb`` / HPCA ``X_emb``), which is the ``latent_key``.
- ``obsp['connectivities']``: the source's own neighbor graph (PDAC k=60, HPCA denser) pruned
  to each cell's 15 strongest edges and re-symmetrized (union, source weights unchanged), so a
  browser can read it whole. ``obsp['distances']`` dropped.
- ``obs``: the curated metadata/annotation columns listed below, with their Scanpy colors.
- ``var``: Ensembl ids, a ``highly_variable`` flag (the integration features) and a few
  annotation columns; per-batch QC statistics dropped.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import anndata as ad
import cellucid
import h5py
import numpy as np
import pandas as pd
import zarr
from scipy import sparse

HERE = Path(__file__).resolve().parent
CATALOG = HERE / "catalog"
K_GRAPH = 15

PDAC_OBS = [
    "Dataset", "Sample_ID", "Technology", "Tissue", "Condition", "Treatment", "TreatmentType",
    "TreatmentStatus", "Sex", "Age", "Diabetes", "Is_Core", "Level_1", "Level_2", "Level_3",
    "Level_4", "EMT category",
]
HPCA_OBS = [
    # samples and donors
    "Dataset", "donor_id", "sample_id", "assay", "suspension_type", "disease_ontology_term_id",
    "sex", "age_from_hsapdv", "age", "BMI", "BMI_category", "HbA1c",
    # annotations
    "Level_1", "Level_2", "Level_3", "Level_4", "Level_4_refined_desc", "cell_states",
    "Cell_Type_Harmonized", "Author_Annotation",
    # scores and flags
    "alpha_identity_score", "beta_identity_score", "acinar_identity_score",
    "ductal_identity_score", "acinar_ductal_axis", "high_ambient_rna", "doublets",
    # QC
    "n_genes_by_counts", "pct_counts_mito",
]


def log(*args):
    print(time.strftime("%H:%M:%S"), *args, flush=True)


def prune_graph(c: sparse.csr_matrix, k: int) -> sparse.csr_matrix:
    """Keep each cell's ``k`` strongest edges of a symmetric graph, then symmetrize by union."""
    c = sparse.csr_matrix(c, dtype=np.float32)
    c.setdiag(0)
    c.eliminate_zeros()
    rows = np.repeat(np.arange(c.shape[0]), np.diff(c.indptr))
    order = np.lexsort((-c.data, rows))  # by row, strongest first
    rank = np.empty_like(order)
    rank[order] = np.arange(order.size) - np.repeat(c.indptr[:-1], np.diff(c.indptr))
    keep = rank < k
    m = sparse.csr_matrix((c.data[keep], (rows[keep], c.indices[keep])), shape=c.shape)
    g = m.maximum(m.T).tocsr()
    assert (abs(g - g.T) > 0).nnz == 0
    return g


def colors_for(obs: pd.DataFrame, uns_colors: dict[str, list[str]]) -> dict[str, list[str]]:
    """Scanpy colors of the kept categoricals, re-aligned after unused categories are dropped."""
    out = {}
    for col in obs.columns:
        s = obs[col]
        if not isinstance(s.dtype, pd.CategoricalDtype):
            continue
        before = list(s.cat.categories)
        obs[col] = s = s.cat.remove_unused_categories()
        colors = uns_colors.get(col)
        if colors is not None and len(colors) == len(before):
            lookup = dict(zip(before, colors))
            out[col] = [str(lookup[c]) for c in s.cat.categories]
    return out


def write(dataset_id, name, description, counts, obs, var, embeddings, graph, obs_colors):
    gene_nnz = np.bincount(counts.indices, minlength=counts.shape[1])
    keep_genes = var.index[gene_nnz > 0]
    obs["total_counts"] = np.asarray(counts.sum(axis=1), dtype=np.float64).ravel()
    log(dataset_id, f"{counts.shape[0]:,} cells, {len(keep_genes):,}/{counts.shape[1]:,} detected genes")
    out = cellucid.prepare(
        CATALOG / f"{dataset_id}.zarr",
        format="zarr",
        dataset_id=dataset_id,
        dataset_name=name,
        dataset_description=description,
        obs=obs,
        obs_colors=obs_colors,
        var=var,
        gene_expression=counts,
        gene_identifiers=list(keep_genes),
        total_counts="total_counts",
        total_counts_over="all genes",
        embeddings=embeddings,
        embedding_defaults={"2d": "X_umap"},
        latent_key="X_scanvi",
        connectivities=graph,
        force=True,
    )
    log(dataset_id, "written", out)


def build_pdac(source_dir: Path):
    z = zarr.open_group(source_dir / "human_pdac_atlas_Harmonised.zarr", mode="r")
    log("pdac: reading")
    counts = ad.io.read_elem(z["X"])
    counts = sparse.csr_matrix(counts, dtype=np.float32)
    obs = ad.io.read_elem(z["obs"])[PDAC_OBS].copy()
    var_src = ad.io.read_elem(z["var"])
    var = pd.DataFrame(
        {
            "ensembl_id": var_src["ensembl_id"].astype(str),
            "chromosome": var_src["chromosome"],
            "highly_variable": var_src["highly_variable_adata_sc"].astype(bool),
            "Manual_Genes": var_src["Manual_Genes"].astype(bool),
        },
        index=var_src.index,
    )
    embeddings = {
        "X_umap": np.asarray(z["obsm/X_umap"][:], dtype=np.float32),
        "X_scanvi": np.asarray(z["obsm/scanvi_extended_atlas_emb"][:], dtype=np.float32),
    }
    graph = prune_graph(ad.io.read_elem(z["obsp/connectivities"]), K_GRAPH)
    uns_colors = {k[: -len("_colors")]: [str(c) for c in ad.io.read_elem(z["uns"][k])]
                  for k in z["uns"].keys() if k.endswith("_colors")}
    write(
        "human-pdac-atlas",
        "Human PDAC atlas",
        "Integrated human pancreatic ductal adenocarcinoma (PDAC) single-cell atlas: "
        "scRNA-seq and snRNA-seq from 16 studies, harmonised with scANVI. "
        "X holds raw counts of every detected gene.",
        counts, obs, var, embeddings, graph, colors_for(obs, uns_colors),
    )


def build_hpca(source_dir: Path):
    f = h5py.File(source_dir / "2026_final_object.h5ad", "r")
    log("hpca: reading")
    counts = sparse.csr_matrix(ad.io.read_elem(f["layers/counts"]), dtype=np.float32)
    src = ad.io.read_elem(f["obs"])
    # sex from the complete ontology column (the free-text `sex` columns are mostly empty)
    src["sex"] = pd.Categorical(
        src["sex_ontology_term_id"].map({"PATO:0000383": "female", "PATO:0000384": "male"})
    )
    # one spelling of PATO:0000461 ("normal"); the source mixes "PATO_0000461" and "PATO:0000461"
    src["disease_ontology_term_id"] = pd.Categorical(
        src["disease_ontology_term_id"].astype("string").str.replace("PATO_", "PATO:", regex=False)
    )
    obs = src[HPCA_OBS].copy()
    for col in obs.columns:
        if obs[col].dtype == np.float64:
            obs[col] = obs[col].astype(np.float32)
    var_src = ad.io.read_elem(f["var"])
    var = pd.DataFrame(
        {
            "ensembl_id": var_src["ensembl_id"].astype(str),
            "highly_variable": var_src["integration_features"].astype(bool),
            "Cell_Markers": var_src["Cell_Markers"].astype(bool),
            "Cell_Markers_Detail": var_src["Cell_Markers_Detail"],
        },
        index=var_src.index,
    )
    embeddings = {
        "X_umap": np.asarray(f["obsm/X_umap"][:], dtype=np.float32),
        "X_scanvi": np.asarray(f["obsm/X_emb"][:], dtype=np.float32),
    }
    graph = prune_graph(ad.io.read_elem(f["obsp/connectivities"]), K_GRAPH)
    uns_colors = {k[: -len("_colors")]: [str(c) for c in ad.io.read_elem(f["uns"][k])]
                  for k in f["uns"].keys() if k.endswith("_colors")}
    write(
        "hpca",
        "Human pancreas atlas (HPCA)",
        "Integrated human pancreas single-cell atlas: scRNA-seq and snRNA-seq from 14 datasets "
        "integrated with scANVI. "
        "X holds raw counts of every detected gene.",
        counts, obs, var, embeddings, graph, colors_for(obs, uns_colors),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--source-dir", type=Path, required=True)
    p.add_argument("--only", choices=["pdac", "hpca"])
    a = p.parse_args()
    CATALOG.mkdir(exist_ok=True)
    if a.only in (None, "pdac"):
        build_pdac(a.source_dir)
    if a.only in (None, "hpca"):
        build_hpca(a.source_dir)


if __name__ == "__main__":
    main()
