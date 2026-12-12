# 33 trajectory alignment
# [Environment] sc-atlas
# [How to read the results] Can two independently rooted lineages follow a similar order? DTW forces an alignment even when endpoints differ.

# %%
# Step: Choose independently validated endpoints
# Input: 27 atlas with globally unique IDs
# Output: lineage and time bins
import scanpy as sc
import palantir
import pandas as pd
from scipy.stats import zscore
from dtaidistance import dtw_ndim
import fair_utils as fair

INPUT = "results/27_atlas_integration/objects/27_atlas.h5ad"
LINEAGE = ["HSPC", "Erythroid"]
ROOT = {"human": "human0:0", "mouse": "mouse0:1"}
END = {"human": "human239:0", "mouse": "mouse179:1"}
BINS = 10
WAYPOINTS = 100
SEED = 42
dirs = fair.setup_step("33_trajectory_alignment")
# Replace the example cell IDs using native markers and sampling windows in 11.

# %%
# Step: Separate species before estimating trajectories
# Input: log expression in the selected lineage
# Output: two independent cell sets
atlas = sc.read_h5ad(INPUT)
lineages = {}
for species in ROOT:
    keep = atlas.obs.species.eq(species) & atlas.obs.label.isin(LINEAGE)
    cells = atlas[keep].copy()
    cells.obsm.clear()
    sc.pp.pca(cells, n_comps=20, use_highly_variable=False, random_state=SEED)
    lineages[species] = cells
# Discard joint embeddings to prevent the alignment from defining the original trajectories.

# %%
# Step: Repeat the diffusion and Palantir steps from 11
# Input: within-species PCA and endpoints
# Output: pseudotime by cell
for species, cells in lineages.items():
    palantir.utils.run_diffusion_maps(cells, n_components=5, seed=SEED)
    palantir.utils.determine_multiscale_space(cells)
    palantir.core.run_palantir(cells, ROOT[species], terminal_states=[END[species]],
                               use_early_cell_as_start=True, num_waypoints=WAYPOINTS, seed=SEED, n_jobs=1)
    cells.obs["bin"] = pd.qcut(cells.obs.palantir_pseudotime, BINS, labels=False)
    cells.obs.to_csv(fair.out(dirs, "tables", species + "_time.csv"))
    print(pd.crosstab(cells.obs.bin, cells.obs.stage))
# Check the stage distribution along each ordering before warping.

# %%
# Step: Compare trend shapes on shared genes
# Input: quantile bins
# Output: standardized mean trajectories
trends = {}
for species, cells in lineages.items():
    pooled = sc.get.aggregate(cells, by="bin", func="mean")
    means = pooled.to_df(layer="mean").set_axis(pooled.obs.bin).sort_index()
    trends[species] = means.apply(zscore).dropna(axis=1)
genes = trends["human"].columns.intersection(trends["mouse"].columns)
# Equal cell numbers per bin do not imply equal duration. Constant genes have no timing information.

# %%
# Step: Find a monotone path through both sequences
# Input: bin by gene matrices
# Output: paired zero-based bins CSV
left = trends["human"][genes].to_numpy(dtype=float)
right = trends["mouse"][genes].to_numpy(dtype=float)
path = dtw_ndim.warping_path(left, right)
pd.DataFrame(path, columns=["human_bin", "mouse_bin"]).to_csv(
    fair.out(dirs, "tables", "alignment.csv"), index=False)
print(path)
# Repeated bins indicate relative stretching. Repeat with other roots and donors to assess stability.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
