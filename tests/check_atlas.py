# Step: verify the ortholog intersection against shuffled native inputs
# Input: 26 fixture and subset objects
# Output: assertions on stable order, counts and log expression
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path("results")
for species, prefix in [("human", "ENSG"), ("mouse", "ENSMUSG")]:
    data = ad.read_h5ad(f"data/{species}.h5ad")
    subset = ad.read_h5ad(ROOT / f"26_ortholog_mapping/objects/26_{species}.h5ad")
    assert data.n_vars == 43 and subset.raw is None
    assert list(subset.var_names) == [f"ENSG{i:011}" for i in range(40)]
    data.var_names = data.var.ensembl_id
    original = data[:, [f"{prefix}{i:011}.1" for i in range(40)]]
    np.testing.assert_array_equal(original.layers["counts"], subset.layers["counts"])
    np.testing.assert_array_equal(original.X, subset.X)

# Step: confirm donor isolation and frozen coordinates
# Input: 27 and 28 objects
# Output: assertions on held-out records, prediction rejection and feature order
atlas = ad.read_h5ad(ROOT / "27_atlas_integration/objects/27_atlas.h5ad")
folder = ROOT / "28_reference_mapping_scarches/objects"
joint = ad.read_h5ad(folder / "28_mapped.h5ad")
ref = joint[joint.obs.role == "reference"]
query = joint[joint.obs.role == "query"]
assert set(ref.obs.donor) == {"human1", "human2", "human3"}
assert set(ref.obs.donor).isdisjoint(query.obs.donor)
assert query.n_obs == 300 and joint.raw is None
assert atlas.var_names.equals(joint.var_names)
np.testing.assert_array_equal(atlas[joint.obs_names].layers["counts"], joint.layers["counts"])
np.testing.assert_allclose(ref.obsm["X_scArches"], np.load(folder / "28_reference.npy"))
votes = query.obs.confidence
assert votes.between(0, 1).all() and (votes < 1).any()
assert (query.obs.prediction == "Unknown").equals(votes < 1)

# Step: verify comparable outputs and the planted late signal
# Input: 31 to 34 tables
# Output: schema and direction checks
scores = pd.read_csv(ROOT / "31_atlas_benchmark/tables/31_scores.csv")
assert scores[["biology", "batch"]].notna().all().all() and len(scores) == 4
matches = pd.read_csv(ROOT / "32_celltype_correspondence/tables/32_matches.csv")
assert "Unmatched" in matches.partner.values
path = pd.read_csv(ROOT / "33_trajectory_alignment/tables/33_alignment.csv")
assert (path.iloc[0] == 0).all() and (path.iloc[-1] == 9).all()
assert path.diff().dropna().isin([0, 1]).all().all()
effects = pd.read_csv(ROOT / "34_conserved_gene_programs/tables/34_effects.csv")
assert effects.program.sum() == 4
assert (effects.loc[effects.program, "pattern"] == "concordant").all()
