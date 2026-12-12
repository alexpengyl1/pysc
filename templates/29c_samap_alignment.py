# 29c samap alignment
# [Environment] sc-samap
# [How to read the results] Do the two native neighborhoods support cross-species links? Inspect the graph before transferring labels.

# %%
# Step: Set the alignment budget
# Input: 29a counts and 29b maps
# Output: SAMap parameters
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from samap import SAMAP
from samap.utils import save_samap
import fair_utils as fair
import style_utils as style

INPUT = Path("results/29a_samap_prepare/objects")
MAPS = "results/29b_samap_homology/objects/maps/"
ROUNDS = 3
K = 20
CPUS = 2
SEED = 42
dirs = fair.setup_step("29c_samap_alignment")
np.random.seed(SEED)
# Three rounds and 20 neighbors follow SAMap 3.0.1. Use at least two rounds for gene refinement.

# %%
# Step: Build independent cell graphs then refine gene links
# Input: native counts and reciprocal hits
# Output: fitted SAMap
paths = {s: str(INPUT / f"29a_{s}_counts.h5ad") for s in ["hs", "mm"]}
sm = SAMAP(sams=paths, f_maps=MAPS, save_processed=False)
sm.run(n_iterations=ROUNDS, cross_species_k=K, ncpus=CPUS, pairwise=True)
# Native annotations are withheld from graph fitting. Inspect alignment scores across rounds.

# %%
# Step: Save the complete model and aligned graph
# Input: fitted SAMap
# Output: trusted local checkpoint and joint h5ad
joint = sm.samap.adata
labels = pd.concat([sam.adata.obs["cell_type"] for sam in sm.sams.values()])
joint.obs["annotation"] = labels.reindex(joint.obs_names)
joint.uns["feature_space"] = "SAMap species blocks for graph analysis only"
save_samap(sm, str(fair.out(dirs, "objects", "alignment.pkl")))
joint.write(fair.out(dirs, "objects", "joint.h5ad"))
# Joint X is block-diagonal SAM expression. Use native 05 for expression comparisons.

# %%
# Step: Inspect the original graph layout by species and annotation
# Input: joint X_umap
# Output: two PDF and PNG pairs
for key in ["species", "annotation"]:
    palette = style.resolve_palette(joint.obs[key].unique().tolist())
    fig, ax = plt.subplots(figsize=(8, 6))
    for label, frame in joint.obs.groupby(key, observed=True):
        xy = joint[frame.index].obsm["X_umap"]
        ax.scatter(*xy.T, s=3, color=palette[label], label=label, rasterized=True)
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1), markerscale=3)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_axis_off()
    style.save_checked(dirs, "umap_" + key, fig, fair)
# Look for isolated regions and mixed states. Recomputing neighbors would replace the SAMap graph.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
