# 29 cross species samap
# [Environment] sc-samap
# [How to read the results] Do reciprocal sequence hits support additional cell correspondences? Scores reflect cross-species neighborhoods and depend on annotation granularity.

# %%
# Step: Select native counts and matched proteomes
# Input: 05 files with gene IDs matching FASTA headers
# Output: SAMap settings
from pathlib import Path
import shutil
import subprocess
import anndata as ad
import numpy as np
import seaborn as sns
import fair_utils as fair
import style_utils as style

SCRIPT = Path("tools/SAMap/map_genes.sh").resolve()
REVISION = "8ffeaec17d738477d4a6302045098943a2726be7"
FILES = {"hs": "data/human.h5ad", "mm": "data/mouse.h5ad"}
PROTEINS = Path("data/proteins")
RELEASE = "Ensembl 112"
SEED = 42
np.random.seed(SEED)
dirs = fair.setup_step("29_cross_species_samap")
# Use one representative protein per gene and record both assembly versions.

# %%
# Step: Stage the proteomes and counts away from native inputs
# Input: FASTA and raw layers
# Output: temporary tool inputs in objects
paths = {}
for code, path in FILES.items():
    shutil.copy(PROTEINS / (code + ".fa"), dirs["objects"])
    data = ad.read_h5ad(path)
    paths[code] = str(fair.out(dirs, "objects", code + "_counts.h5ad"))
    counts = ad.AnnData(data.layers["counts"], obs=data.obs.copy())
    counts.var_names = data.var.ensembl_id.str.replace(r"\.\d+$", "", regex=True)
    if not counts.var_names.is_unique:
        raise ValueError("Resolve duplicate FASTA identifiers")
    counts.write(paths[code])
# The external tool normalizes its own count copies. Never feed these files into expression analysis.

# %%
# Step: Run the authors' reciprocal search
# Input: two proteomes
# Output: maps/hsmm BLAST tables
subprocess.run(["bash", "-e", str(SCRIPT), "--tr1", "hs.fa", "--t1", "prot", "--n1", "hs",
                "--tr2", "mm.fa", "--t2", "prot", "--n2", "mm"], cwd=dirs["objects"], check=True)
# Both directions are required to seed the many-to-many graph.

# %%
# Step: Refine gene links using expression neighborhoods
# Input: count files and maps
# Output: SAMap alignment
from samap import SAMAP
from samap.analysis import get_mapping_scores

alignment = SAMAP(sams=paths.copy(), f_maps=str(dirs["objects"] / "maps") + "/", save_processed=False)
alignment.run(pairwise=True)
# Use unsupervised neighborhoods and reserve existing annotations for scoring.

# %%
# Step: Score all cells of each type
# Input: alignment and original labels
# Output: cross-species score matrix
keys = {"hs": "cell_type", "mm": "cell_type"}
ranked, scores = get_mapping_scores(alignment, keys, n_top=0)
matrix = scores.loc[scores.index.str.startswith("hs_"), scores.columns.str.startswith("mm_")]
matrix.to_csv(fair.out(dirs, "tables", "scores.csv"))
ax = sns.heatmap(matrix, cmap="viridis", vmin=0)
style.save_checked(dirs, "correspondence", ax.figure, fair)
# Diffuse rows indicate competing partners. Check donor representation before naming a counterpart.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
