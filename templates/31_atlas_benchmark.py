# 31 atlas benchmark
# [Environment] sc-scvi
# [How to read the results] Did correction erase populations? Read batch mixing alongside label separation and per-class errors. Species mixing has no reward.

# %%
# Step: Choose comparable representations
# Input: 27 atlas and 28 predictions
# Output: evaluation settings
import anndata as ad
import pandas as pd
import scib_metrics as metrics
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneGroupOut, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score, classification_report, silhouette_samples
import fair_utils as fair

INPUT = "results/27_atlas_integration/objects/27_atlas.h5ad"
TRANSFER = "results/28_reference_mapping_scarches/tables/28_transfer.csv"
SPACES = ["X_pca", "X_scVI"]
SEED = 42
dirs = fair.setup_step("31_atlas_benchmark")
# Label quality limits both evaluation tasks.

# %%
# Step: Compare biological and technical separation within each species
# Input: coordinates and harmonized labels
# Output: scIB scores
atlas = ad.read_h5ad(INPUT)
scores = []
details = []
for species, frame in atlas.obs.groupby("species", observed=True):
    labels = frame.label.to_numpy()
    for space in SPACES:
        x = atlas[frame.index].obsm[space]
        bio = metrics.silhouette_label(x, labels)
        mixing = metrics.silhouette_batch(x, labels, frame.batch.to_numpy())
        scores.append([species, space, bio, mixing])
        details.append(frame.assign(space=space, separation=silhouette_samples(x, labels)))
# Higher values favor label separation or within-label batch mixing. Missing batch support makes mixing undefined.

# %%
# Step: Inspect rare populations separately
# Input: cell silhouettes
# Output: scores and class support CSVs
report = pd.DataFrame(scores, columns=["species", "space", "biology", "batch"])
report.to_csv(fair.out(dirs, "tables", "scores.csv"), index=False)
groups = pd.concat(details).groupby(["species", "space", "label"], observed=True)
groups.separation.agg(["size", "mean"]).to_csv(fair.out(dirs, "tables", "preservation.csv"))
print(report)
# Falling separation in a small or species-restricted class can reveal overcorrection hidden by averages.

# %%
# Step: Measure a donor-blocked ALCS variant
# Input: paired spaces and donor folds
# Output: per-species accuracy loss CSV
classifier = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000, random_state=SEED))
losses = []
for species, frame in atlas.obs.groupby("species", observed=True):
    folds = list(LeaveOneGroupOut().split(frame, groups=frame.donor))
    accuracy = {}
    for space in SPACES:
        x = atlas[frame.index].obsm[space]
        accuracy[space] = cross_val_score(classifier, x, frame.label, cv=folds, error_score="raise").mean()
    losses.append([species, accuracy["X_pca"], accuracy["X_scVI"]])
# Positive loss suggests decreased separability. Both embeddings have seen all cells, so use 28 for independent transfer.

# %%
# Step: Compare paired accuracies
# Input: donor-averaged classification accuracies
# Output: ALCS variant table
loss = pd.DataFrame(losses, columns=["species", "before", "after"])
loss["accuracy_loss"] = loss.before - loss.after
loss.to_csv(fair.out(dirs, "tables", "donor_alcs.csv"), index=False)
print(loss)
# Compare losses within each species. This uses logistic regression in place of SCCAF.

# %%
# Step: Evaluate independent truth by query species
# Input: 28 held-out labels and predictions
# Output: macro-F1, rejection and per-class recall
query = pd.read_csv(TRANSFER, index_col=0)
results = []
for species, group in query.query("label != 'Unknown'").groupby("species"):
    truth, pred = group.label, group.prediction
    score = f1_score(truth, pred, labels=truth.unique(), average="macro", zero_division=0)
    results.append([species, score, pred.eq("Unknown").mean()])
    classes = classification_report(truth, pred, output_dict=True, zero_division=0)
    pd.DataFrame(classes).T.to_csv(fair.out(dirs, "tables", f"recall_{species}.csv"))
pd.DataFrame(results, columns=["species", "macro_f1", "rejection"]).to_csv(
    fair.out(dirs, "tables", "validation.csv"), index=False)
# Unknown predictions count as errors on known truth. Exclude unlabeled cultures from accuracy.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
