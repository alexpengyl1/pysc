# 27 atlas integration
# [Environment] sc-scvi
# [How to read the results] Do multiple studies recover the same populations? Compare batch composition with biological strata before trusting the joint embedding.

# %%
# Step: Select the atlas inputs
# Input: 26 subsets or same-species 05 files
# Output: model settings
import anndata as ad
import pandas as pd
import scanpy as sc
import scvi
import fair_utils as fair

FILES = ["results/26_ortholog_mapping/objects/26_human.h5ad", "results/26_ortholog_mapping/objects/26_mouse.h5ad"]
LABELS = {"HSC": "HSPC", "HSPC": "HSPC", "Ery": "Erythroid", "Erythroid": "Erythroid"}
BATCH = "tech_batch"
EPOCHS = 100
SEED = 42
dirs = fair.setup_step("27_atlas_integration")
scvi.settings.seed = SEED
# Use native files with identical features for a same-species atlas.

# %%
# Step: Check the feature universe before combining studies
# Input: annotated files
# Output: atlas with globally unique cell IDs
studies = [ad.read_h5ad(path) for path in FILES]
for study in studies:
    if study.raw is not None or not study.var_names.is_unique or not study.obs_names.is_unique:
        raise ValueError("Check the 05 contract and unique identifiers")
    if set(study.var_names) != set(studies[0].var_names):
        raise ValueError("Align features explicitly first")
atlas = ad.concat(studies, index_unique=":", merge="same", uns_merge="same")
atlas.obsm.clear()
# Silent inner joins could discard study-specific features.

# %%
# Step: Preserve original annotations and require complete metadata
# Input: atlas.obs
# Output: harmonized labels and batch identifiers
fields = ["species", "donor", "sample", "stage", "tissue", "study", "platform", "cell_type", BATCH]
if atlas.obs[fields].isna().any().any():
    raise ValueError("Complete the study manifest")
atlas.obs["original"] = atlas.obs.cell_type.astype(str)
atlas.obs["label"] = atlas.obs.original.replace(LABELS)
atlas.obs["batch"] = atlas.obs[BATCH].astype(str)
# Review unmapped labels in the original studies before equating populations.

# %%
# Step: Expose confounding before fitting
# Input: species, stage and labels by batch
# Output: design CSV
design = pd.crosstab([atlas.obs.species, atlas.obs.stage, atlas.obs.label], atlas.obs.batch)
design.to_csv(fair.out(dirs, "tables", "design.csv"))
print(design)
# If each stage occurs on a different platform the model cannot separate them. Revisit the design.

# %%
# Step: Build the uncorrected baseline
# Input: log expression
# Output: X_pca
sc.pp.pca(atlas, n_comps=min(30, min(atlas.shape)-1), use_highly_variable=False, random_state=SEED)
# Compare separation here and after correction in 31.

# %%
# Step: Learn a count model with technical batch
# Input: layers counts
# Output: scVI coordinates
scvi.model.SCVI.setup_anndata(atlas, layer="counts", batch_key="batch")
model = scvi.model.SCVI(atlas, gene_likelihood="nb")
model.train(max_epochs=EPOCHS)
atlas.obsm["X_scVI"] = model.get_latent_representation()
# The latent dimensions summarize variation and cannot substitute for gene expression.

# %%
# Step: Save the joint atlas
# Input: fitted cells
# Output: atlas.h5ad and model directory
model.save(fair.out(dirs, "objects", "model"), overwrite=True)
atlas.write(fair.out(dirs, "objects", "atlas.h5ad"))
# This exploratory fit includes all donors. Step 28 fits its reference independently.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
