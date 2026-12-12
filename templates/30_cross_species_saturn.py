# 30 cross species saturn
# [Environment] sc-saturn
# [How to read the results] Can protein similarity recover programs outside the one-to-one subset? Compare embedding coverage first and keep macrogene activities separate from RNA.

# %%
# Step: Choose matched protein models and native files
# Input: 05 files with symbol indices and trusted tensor dictionaries
# Output: training paths
from pathlib import Path
import subprocess
import sys
import anndata as ad
import pandas as pd
import torch
import fair_utils as fair

CLI = Path("tools/SATURN/train-saturn.py").resolve()
REVISION = "6906abf23728aa8ebf400cedf4ce38e4821a0a49"
FILES = {"human": "data/human.h5ad", "mouse": "data/mouse.h5ad"}
EMBEDDINGS = Path("data/embeddings")
SEED = 42
dirs = fair.setup_step("30_cross_species_saturn")
# Use identical model layers and pooling across species. Check the provenance manifest before loading.

# %%
# Step: Audit protein coverage using the loader's case convention
# Input: species-indexed provenance CSV and .pt files
# Output: coverage and provenance CSV
coverage = pd.read_csv(EMBEDDINGS / "provenance.csv", index_col="species")
for species, path in FILES.items():
    genes = ad.read_h5ad(path, backed="r").var_names.str.lower()
    vectors = torch.load(EMBEDDINGS / (species + ".pt"), map_location="cpu", weights_only=True)
    keys = pd.Index(vectors.keys()).str.lower()
    if not genes.is_unique or not keys.is_unique:
        raise ValueError("Resolve case-insensitive duplicates")
    coverage.loc[species, ["native", "covered"]] = [len(genes), genes.isin(keys).sum()]
coverage.to_csv(fair.out(dirs, "tables", "coverage.csv"))
print(coverage)
# Check missing markers and key collisions before selecting variable genes.

# %%
# Step: Export count-only training copies
# Input: raw layers and species labels
# Output: official input manifest
records = []
for species, path in FILES.items():
    native = ad.read_h5ad(path)
    counts = ad.AnnData(native.layers["counts"], obs=native.obs.copy(), var=native.var.copy())
    counts.obs_names = species + ":" + counts.obs_names
    out = fair.out(dirs, "objects", species + "_counts.h5ad").resolve()
    counts.write(out)
    records.append([species, out, (EMBEDDINGS / (species + ".pt")).resolve()])
manifest = fair.out(dirs, "tables", "inputs.csv").resolve()
pd.DataFrame(records, columns=["species", "path", "embedding_path"]).to_csv(manifest, index=False)
# Cell prefixes prevent collisions between species. Labels guide training and cannot independently validate it.

# %%
# Step: Run official pretraining and metric learning
# Input: manifest and CUDA environment
# Output: SATURN output folder
work = fair.out(dirs, "objects", "training").resolve()
work.mkdir()
command = [sys.executable, str(CLI), "--in_data", str(manifest), "--work_dir", str(work) + "/",
           "--in_label_col", "cell_type", "--ref_label_col", "cell_type", "--seed", str(SEED)]
subprocess.run(command, cwd=work, check=True)
# Use an empty training directory to avoid selecting a stale run.

# %%
# Step: Separate latent and macrogene coordinates
# Input: final training output
# Output: macrogene AnnData with X_SATURN
final, = (work / "saturn_results").glob(f"*_seed_{SEED}.h5ad")
result = ad.read_h5ad(final)
macro = ad.AnnData(result.obsm["macrogenes"], obs=result.obs.copy())
macro.obsm["X_SATURN"] = result.X.copy()
macro.uns["feature_space"] = "SATURN macrogene activity"
macro.write(fair.out(dirs, "objects", "macrogenes.h5ad"))
# Rows map back by species-prefixed ID. Neither matrix measures transcript abundance.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
