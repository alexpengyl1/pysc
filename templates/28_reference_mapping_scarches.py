# 28 reference mapping scarches
# [Environment] sc-scvi
# [How to read the results] Where does a new donor or iPSC culture fall relative to a fixed atlas? Vote fractions measure neighborhood agreement only.

# %%
# Step: Choose an independent split
# Input: 27 atlas and donor IDs
# Output: split and rejection settings
import anndata as ad
import numpy as np
import scvi
import scanpy as sc
from sklearn.neighbors import KNeighborsClassifier
import fair_utils as fair

INPUT = "results/27_atlas_integration/objects/27_atlas.h5ad"
REFERENCE = "human"
HOLDOUT = ["human4"]
K = 15
MIN_VOTE = 0.7
EPOCHS = 100
QUERY_EPOCHS = 50
SEED = 42
dirs = fair.setup_step("28_reference_mapping_scarches")
scvi.settings.seed = SEED
# Donor identifiers must be globally unique. Reserve entire studies by listing all their donors.

# %%
# Step: Exclude query donors before registration
# Input: atlas metadata, counts and log expression
# Output: fresh reference and query
atlas = ad.read_h5ad(INPUT)
cells = ad.AnnData(atlas.X, obs=atlas.obs.drop(columns=["_scvi_batch", "_scvi_labels"], errors="ignore"),
                   var=atlas.var.copy(), layers=atlas.layers)
train = cells.obs.species.eq(REFERENCE) & ~cells.obs.donor.isin(HOLDOUT)
if not train.any() or train.all() or set(cells.obs.donor[train]) & set(cells.obs.donor[~train]):
    raise ValueError("Provide nonempty, donor-disjoint reference and query groups")
ref = cells[train].copy()
query = cells[~train].copy()
print(query.obs.groupby("species", observed=True).donor.unique())
# Discard the exploratory fit and all learned annotations from the input model.

# %%
# Step: Fit only the reference with covariate injection
# Input: reference counts
# Output: saved reference model and fixed coordinates
scvi.model.SCVI.setup_anndata(ref, layer="counts", batch_key="batch")
model = scvi.model.SCVI(ref, encode_covariates=True, use_layer_norm="both", use_batch_norm="none")
model.train(max_epochs=EPOCHS)
model.save(fair.out(dirs, "objects", "reference"), overwrite=True, save_anndata=True)
fixed = model.get_latent_representation()
np.save(fair.out(dirs, "objects", "reference.npy"), fixed)
# Layer normalization avoids mixing query and reference batch statistics.

# %%
# Step: Register new batches and restore feature order
# Input: query and fitted reference
# Output: query-specific model
query.obs["batch"] = "query:" + query.obs.species.astype(str) + ":" + query.obs.batch.astype(str)
scvi.model.SCVI.prepare_query_anndata(query, model)
adapted = scvi.model.SCVI.load_query_data(query, model)
# Use separate batch levels so query adaptation has new parameters to learn.

# %%
# Step: Adapt query parameters
# Input: registered query
# Output: query coordinates and model
adapted.train(max_epochs=QUERY_EPOCHS, plan_kwargs={"weight_decay": 0.0})
mapped = adapted.get_latent_representation()
np.testing.assert_allclose(fixed, model.get_latent_representation(), atol=1e-5)
np.testing.assert_allclose(fixed, adapted.get_latent_representation(ref.copy()), atol=1e-4)
adapted.save(fair.out(dirs, "objects", "adapted"), overwrite=True)
# Zero weight decay protects frozen weights. Check the original model for drift.

# %%
# Step: Transfer only known reference labels
# Input: latent coordinates and reference labels
# Output: query vote and prediction
known = ref.obs.label.ne("Unknown").to_numpy()
knn = KNeighborsClassifier(n_neighbors=K).fit(fixed[known], ref.obs.label[known])
query.obs["confidence"] = knn.predict_proba(mapped).max(axis=1)
query.obs["prediction"] = np.where(query.obs.confidence >= MIN_VOTE, knn.predict(mapped), "Unknown")
query.obs["distance"] = knn.kneighbors(mapped)[0].mean(axis=1)
query.obs.to_csv(fair.out(dirs, "tables", "transfer.csv"))
# A unanimous vote can still be wrong for an unseen state. Inspect markers and distances.

# %%
# Step: Visualize a joint layout
# Input: fixed reference and adapted query coordinates
# Output: mapped.h5ad with X_joint_umap
ref.obsm["X_scArches"] = fixed
query.obsm["X_scArches"] = mapped
joint = ad.concat({"reference": ref, "query": query}, label="role", join="outer", merge="same")
sc.pp.neighbors(joint, use_rep="X_scArches", random_state=SEED)
sc.tl.umap(joint, random_state=SEED)
joint.obsm["X_joint_umap"] = joint.obsm.pop("X_umap")
joint.write(fair.out(dirs, "objects", "mapped.h5ad"))
# Only the latent reference is fixed. The joint UMAP layout changes with query composition.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
