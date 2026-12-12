# 29b samap homology
# [Environment] sc-samap
# [How to read the results] Which genes have hits in both directions? Keep competing partners for expression-based refinement.

# %%
# Step: Select the official search script
# Input: 29a gene-indexed proteomes
# Output: search settings
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
import pandas as pd
import fair_utils as fair

SCRIPT = Path("tools/SAMap/map_genes.sh").resolve()
REVISION = "8ffeaec17d738477d4a6302045098943a2726be7"
INPUT = Path("results/29a_samap_prepare/objects")
THREADS = 4
dirs = fair.setup_step("29b_samap_homology")
# Pin the upstream revision and adjust threads to the allocation.

# %%
# Step: Run reciprocal BLASTP with fresh indexes
# Input: hs and mm FASTA
# Output: two outfmt 6 tables in maps/hsmm
command = ["bash", "-e", str(SCRIPT), "--tr1", "hs.fa", "--t1", "prot", "--n1", "hs",
           "--tr2", "mm.fa", "--t2", "prot", "--n2", "mm", "--threads", str(THREADS)]
with TemporaryDirectory(dir=dirs["objects"]) as stage:
    for code in ["hs", "mm"]:
        shutil.copy(INPUT / f"29a_{code}.fa", Path(stage) / f"{code}.fa")
    subprocess.run(command, cwd=stage, check=True)
    shutil.copytree(Path(stage) / "maps", dirs["objects"] / "maps", dirs_exist_ok=True)
# Fresh staging prevents reuse of an index from a different release.

# %%
# Step: Inspect reciprocal partners before building the graph
# Input: forward and reverse hit files
# Output: mutual-hit audit CSV
hits = dirs["objects"] / "maps/hsmm"
left = pd.read_csv(hits / "hs_to_mm.txt", sep="\t", header=None, usecols=[0, 1, 11])
right = pd.read_csv(hits / "mm_to_hs.txt", sep="\t", header=None, usecols=[0, 1, 11])
left.columns = ["hs", "mm", "forward_bits"]
right.columns = ["mm", "hs", "reverse_bits"]
edges = left.merge(right, on=["hs", "mm"])
if edges.empty:
    raise ValueError("No reciprocal pairs")
edges.to_csv(fair.out(dirs, "tables", "reciprocal.csv"), index=False)
print(edges.nunique())
# Multiple partners per gene are expected. SAMap applies its own graph filtering.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
