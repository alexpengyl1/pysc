# 29d samap transfer
# [Environment] sc-samap
# [How to read the results] Which populations correspond, and which reference labels have support for each query cell? The graph and classifier reuse the same data.

# %%
# Step: Load a trusted local 29c model
# Input: alignment pickle from this project
# Output: aligned cells and transfer settings
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import normalize
from samap.utils import load_samap
from samap.analysis import get_mapping_scores
import fair_utils as fair
import style_utils as style

ANNOTATIONS = None
MODEL = "results/29c_samap_alignment/objects/29c_alignment.pkl"
REFERENCE = "hs"
QUERY = "mm"
MIN_SUPPORT = 0.7
COMPONENTS = 30
SEED = 42
PSEUDOBULK = None
dirs = fair.setup_step("29d_samap_transfer")
# The first species supplies training labels. Adjust the vote threshold on independent validation data.

# %%
# Step: Read the original graph without refitting
# Input: 29c checkpoint
# Output: reference and query annotations in graph order
sm = load_samap(MODEL)
if ANNOTATIONS:
    updated = pd.read_csv(ANNOTATIONS, index_col="cell").cell_type
    if not updated.index.is_unique or updated.reindex(sm.samap.adata.obs_names).isna().any():
        raise ValueError("Provide one cell_type for each prefixed cell ID")
    for sam in sm.sams.values():
        sam.adata.obs["cell_type"] = updated.reindex(sam.adata.obs_names).astype("category")
joint = sm.samap.adata
graph = joint.obsp["connectivities"]
ref = sm.sams[REFERENCE].adata.obs
query = sm.sams[QUERY].adata.obs
ref_idx = joint.obs_names.get_indexer(ref.index)
query_idx = joint.obs_names.get_indexer(query.index)
if min(ref_idx.min(), query_idx.min()) < 0:
    raise ValueError("Check cell IDs against the 29c checkpoint")
# The classifier never receives query truth. Unknown reference labels will not cast votes.

# %%
# Step: Sum links by partner type in each direction
# Input: cell graph and native labels
# Output: two directional mean scores
cross = graph[query_idx][:, ref_idx]
reverse = graph[ref_idx][:, query_idx]
ref_types = pd.get_dummies(ref.cell_type.astype("string"), dtype=float)
query_types = pd.get_dummies(query.cell_type.astype(str), dtype=float)
votes = pd.DataFrame(cross @ ref_types.values, index=query.index, columns=ref_types.columns)
back = pd.DataFrame(reverse @ query_types.values, index=ref.index, columns=query_types.columns)
forward = votes.groupby(query.cell_type, observed=True).mean() / joint.uns["mapping_K"]
backward = back.groupby(ref.cell_type, observed=True).mean() / joint.uns["mapping_K"]
forward.to_csv(fair.out(dirs, "tables", "query_to_reference.csv"))
backward.to_csv(fair.out(dirs, "tables", "reference_to_query.csv"))
# Small subpopulations can have strong forward support but weak reverse support.

# %%
# Step: Extract the official symmetric scores
# Input: model and cell_type labels
# Output: reference by query table and heatmap
keys = {REFERENCE: "cell_type", QUERY: "cell_type"}
ranked, scores = get_mapping_scores(sm, keys, n_top=0)
matrix = scores.loc[scores.index.str.startswith(REFERENCE + "_"), scores.columns.str.startswith(QUERY + "_")]
matrix.to_csv(fair.out(dirs, "tables", "scores.csv"))
fig, ax = plt.subplots(figsize=(max(6, len(matrix.columns)*0.45), max(5, len(matrix)*0.35)))
sns.heatmap(matrix, ax=ax, cmap="viridis", vmin=0)
style.save_checked(dirs, "correspondence", fig, fair)
# SAMap takes the larger directional score. A large value can be asymmetric.

# %%
# Step: Transfer by weighted neighborhood support
# Input: links to labeled reference cells
# Output: per-cell support and rejected labels
known = ref.cell_type.notna() & ref.cell_type.ne("Unknown")
votes = votes.drop(columns=["Unknown"], errors="ignore")
if votes.shape[1] < 2:
    raise ValueError("Logistic transfer needs two or more known reference classes")
mass = votes.sum(axis=1)
support = votes.div(mass.replace(0, np.nan), axis=0).fillna(0)
support.to_csv(fair.out(dirs, "tables", "support.csv"))
calls = query[["native_id", "cell_type"]].copy()
calls["mass"] = mass
calls["support"] = support.max(axis=1)
calls["prediction"] = support.idxmax(axis=1).astype(str).where((mass > 0) & (calls.support >= MIN_SUPPORT), "Unknown")
# No known neighbors gives Unknown. Check total mass because one weak link can give a unanimous vote.

# %%
# Step: Fit a second classifier on graph coordinates
# Input: normalized connectivity rows and known reference labels
# Output: logistic probabilities per query cell
space = TruncatedSVD(n_components=COMPONENTS, random_state=SEED).fit_transform(normalize(graph))
classifier = LogisticRegression(max_iter=1000, random_state=SEED)
classifier.fit(space[ref_idx[known]], ref.loc[known, "cell_type"])
prob = pd.DataFrame(classifier.predict_proba(space[query_idx]), index=query.index, columns=classifier.classes_)
prob.to_csv(fair.out(dirs, "tables", "probabilities.csv"))
# SVD captures shared neighborhood patterns without using the two-dimensional display as features.

# %%
# Step: Flag disagreement and unsupported predictions
# Input: probability table and weighted votes
# Output: transfer CSV
calls["logistic"] = prob.idxmax(axis=1)
calls["probability"] = prob.max(axis=1)
agree = calls.prediction.eq(calls.logistic) & calls.probability.ge(MIN_SUPPORT)
calls["consensus"] = calls.prediction.where(agree, "Unknown")
calls.to_csv(fair.out(dirs, "tables", "transfer.csv"), index_label="cell")
print(pd.crosstab(calls.prediction, calls.logistic))
# Use agreement to prioritize review. Neither score is calibrated for unseen cell types.

# %%
# Step: Compare exact label pairs with optional 32 correlations
# Input: 32_correspondence.csv for the same populations and stage
# Output: paired scores and unmatched labels
if PSEUDOBULK:
    bulk = pd.read_csv(PSEUDOBULK, index_col=0)
    sam = matrix if REFERENCE == "hs" else matrix.T
    sam = sam.rename(index=lambda x: x[3:], columns=lambda x: x[3:])
    graph_scores = sam.rename_axis("human").rename_axis("mouse", axis=1).stack().rename("samap")
    ranks = bulk.rename_axis("human").rename_axis("mouse", axis=1).stack().rename("spearman")
    evidence = pd.concat([graph_scores, ranks], axis=1)
    evidence.to_csv(fair.out(dirs, "tables", "comparison.csv"))
    print(evidence.notna().sum())
# Missing values identify unmatched labels. Compare rankings within a row, never average the two scales.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
