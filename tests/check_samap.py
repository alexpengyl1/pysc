# Step: verify the synthetic isoform selection and reciprocal hits
# Input: 29a and 29b audit tables
# Output: checks on the measured gene universe
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path("results")
for code in ["hs", "mm"]:
    ids = pd.read_csv(ROOT / f"29a_samap_prepare/tables/29a_{code}_ids.csv")
    assert len(ids) == 600 and ids.length.eq(90).all()
    assert ids.gene.is_unique and ids.protein.iloc[0] == "protein0"
hits = pd.read_csv(ROOT / "29b_samap_homology/tables/29b_reciprocal.csv")
assert hits.hs.nunique() == hits.mm.nunique() == 600

# Step: verify that graph and display survived serialization
# Input: 29c joint graph
# Output: identity and graph shape checks
joint = ad.read_h5ad(ROOT / "29c_samap_alignment/objects/29c_joint.h5ad")
assert joint.obs_names.is_unique and joint.n_obs == 720
assert joint.obsp["connectivities"].nnz > 0
assert joint.obsm["X_umap"].shape == (720, 2)
assert joint.obs.annotation.notna().all()

# Step: reconstruct the authors' score from both directions
# Input: 29d directional scores, official output and probabilities
# Output: agreement and normalized probability checks
tables = ROOT / "29d_samap_transfer/tables"
forward = pd.read_csv(tables / "29d_query_to_reference.csv", index_col=0)
back = pd.read_csv(tables / "29d_reference_to_query.csv", index_col=0)
scores = pd.read_csv(tables / "29d_scores.csv", index_col=0)
expected = np.maximum(forward.T.sort_index(), back.sort_index())
np.testing.assert_allclose(scores.sort_index(), expected, atol=1e-5)
prob = pd.read_csv(tables / "29d_probabilities.csv", index_col=0)
np.testing.assert_allclose(prob.sum(axis=1), 1)
calls = pd.read_csv(tables / "29d_transfer.csv", index_col=0)
assert len(calls) == 360 and calls.index.equals(prob.index)
assert calls.loc[calls.support < 0.7, "prediction"].eq("Unknown").all()
assert calls.prediction.eq(calls.cell_type).mean() > 0.8

# Step: verify pair orientation and retained expression evidence
# Input: 29e output for the shared synthetic A population
# Output: paired feature checks
genes = pd.read_csv(ROOT / "29e_samap_gene_pairs/tables/29e_partners.csv")
assert not genes.empty and genes.correlation.notna().any()
assert genes.left.str.startswith("hs_").all() and genes.right.str.startswith("mm_").all()

# Step: check optional corroboration without silently merging labels
# Input: exact-name comparison and one-to-one fixture
# Output: assertions on unmatched populations and absent alternative hits
comparison = pd.read_csv(tables / "29d_comparison.csv")
assert comparison.loc[comparison.human == "D", "samap"].isna().all()
assert comparison.loc[comparison.human == "C", "spearman"].isna().all()
assert len(comparison) == 12
assert pd.read_csv(ROOT / "29e_samap_gene_pairs/tables/29e_alternative_partners.csv").empty
