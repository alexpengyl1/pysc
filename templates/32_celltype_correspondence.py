# 32 celltype correspondence
# [Environment] sc-core
# [How to read the results] Which cell types have similar expression across species at a matched window? Compare independent donors before accepting reciprocal matches.

# %%
# Step: Set the biological window and support
# Input: 27 ortholog atlas
# Output: selection and exploratory thresholds
import scanpy as sc
import pandas as pd
import numpy as np
import fair_utils as fair

INPUT = "results/27_atlas_integration/objects/27_atlas.h5ad"
WINDOW = {"human": "early", "mouse": "early"}
MIN_CELLS = 10
MIN_DONORS = 2
MIN_R = 0.5
TOP = 20
dirs = fair.setup_step("32_celltype_correspondence")
# Match stages using external landmarks before setting these labels.

# %%
# Step: Pool raw counts within biological replicates
# Input: species, label, stage and donor
# Output: pseudobulk count profiles
atlas = sc.read_h5ad(INPUT)
keys = ["species", "label", "stage", "donor"]
bulk = sc.get.aggregate(atlas, by=keys, func="sum", layer="counts")
support = atlas.obs.groupby(keys, observed=True).size()
bulk.obs["cells"] = support.reindex(pd.MultiIndex.from_frame(bulk.obs[keys])).to_numpy()
bulk.obs.to_csv(fair.out(dirs, "tables", "support.csv"))
bulk = bulk[bulk.obs.cells >= MIN_CELLS].copy()
counts = bulk.to_df(layer="sum")
counts.index = pd.MultiIndex.from_frame(bulk.obs[keys])
# Each donor contributes one profile per population and window.

# %%
# Step: Normalize pooled libraries before averaging donors
# Input: counts by donor
# Output: log CPM CSV for all stages
profiles = np.log2(1 + counts.div(counts.sum(axis=1), axis=0) * 1e6)
profiles.to_csv(fair.out(dirs, "tables", "profiles.csv"))
meta = profiles.index.to_frame(index=False)
window = profiles.loc[meta.stage.eq(meta.species.astype(str).map(WINDOW)).to_numpy()]
# CPM uses shared genes as denominator. Composition shifts can affect many genes together.

# %%
# Step: Require replicate support
# Input: matched profiles
# Output: equal-weight mean profiles
groups = window.groupby(level=["species", "label"], observed=True)
means = groups.mean().loc[groups.size() >= MIN_DONORS]
human, mouse = means.loc["human"], means.loc["mouse"]
# Review missing groups in support.csv before interpreting unmatched populations.

# %%
# Step: Compare gene ranks across species
# Input: population means
# Output: human by mouse Spearman correlations
corr = means.T.corr(method="spearman")
matrix = corr.xs("human").xs("mouse", axis=1)
matrix.to_csv(fair.out(dirs, "tables", "correspondence.csv"))
print(matrix)
# Housekeeping genes can inflate global similarity. Confirm with enriched markers.

# %%
# Step: Reject weak or asymmetric matches
# Input: correlation matrix
# Output: bidirectional assignments
matches = []
for species, scores in [("human", matrix), ("mouse", matrix.T)]:
    for label, row in scores.iterrows():
        if row.isna().all():
            matches.append([species, label, "Unmatched", np.nan])
            continue
        best = row.idxmax()
        mutual = row.max() >= MIN_R and row.eq(row.max()).sum() == 1
        mutual = mutual and scores[best].ge(row.max()).sum() == 1 and scores[best].max() == row.max()
        matches.append([species, label, best if mutual else "Unmatched", row.max()])
mapping = pd.DataFrame(matches, columns=["species", "label", "partner", "r"])
mapping.to_csv(fair.out(dirs, "tables", "matches.csv"), index=False)
# Ties and one-way neighbors remain unmatched. A missing counterpart may reflect sampling.

# %%
# Step: Intersect positive marker contrasts
# Input: reciprocal matches and species means
# Output: candidate conserved markers
markers = []
for match in mapping.query("species == 'human' and partner != 'Unmatched'").itertuples():
    left = human.loc[match.label] - human.mean()
    right = mouse.loc[match.partner] - mouse.mean()
    common = left[left > 0].nlargest(TOP).index.intersection(right[right > 0].nlargest(TOP).index)
    markers.extend([match.label, match.partner, gene] for gene in common)
pd.DataFrame(markers, columns=["human", "mouse", "gene"]).to_csv(
    fair.out(dirs, "tables", "markers.csv"), index=False)
# Each contrast is relative to the species mean across supported types. Check individual donor profiles.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
