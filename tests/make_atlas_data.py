# Step: set up the small atlas fixture
# Input: empty test project or previous test run
# Output: data folder and seeded generator
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd

DATA = Path("data")
DATA.mkdir(exist_ok=True)
rng = np.random.default_rng(42)

# Step: include identical, conflicting, many-to-many and absent pairs
# Input: synthetic stable IDs
# Output: orthologs.tsv with 40 usable pairs
human = [f"ENSG{i:011}" for i in range(44)]
mouse = [f"ENSMUSG{i:011}" for i in range(44)]
edges = pd.DataFrame({"human": human, "mouse": mouse, "release": 112, "relation": "ortholog_one2one"})
edges.loc[42, "relation"] = "ortholog_many2many"
edges.loc[44] = edges.loc[0]
edges.loc[45] = [human[40], mouse[41], 112, "ortholog_one2one"]
edges.to_csv(DATA / "orthologs.tsv", sep="\t", index=False)

# Step: build independent donors with balanced technical batches
# Input: two species and two artificial developmental groups
# Output: native files with shuffled mouse features and an unseen state
for species, genes in [("human", human), ("mouse", mouse)]:
    obs = pd.DataFrame(index=[species + str(i) for i in range(240)])
    obs["species"] = species
    obs["donor"] = np.repeat([species + str(i) for i in range(1, 5)], 60)
    obs["sample"] = obs.donor
    obs["study"] = np.repeat(["A", "B"], 120)
    obs["stage"] = np.repeat(["early", "late", "early", "late"], 60)
    obs["tech_batch"] = obs.study
    obs["platform"] = "10x"
    obs["tissue"] = "yolk sac"
    obs["cell_type"] = np.tile(np.repeat(["HSC", "Ery"], 30), 4)
    if species == "mouse":
        obs.iloc[-10:, obs.columns.get_loc("cell_type")] = "Other"
    counts = rng.poisson(2, (240, 43)).astype("float32")
    counts[:,:6] += 5 * (obs.cell_type == "Ery").to_numpy()[:, None]
    counts[:,6:10] += 3 * (obs.stage == "late").to_numpy()[:, None]
    data = ad.AnnData(np.log1p(1e4 * counts / counts.sum(1, keepdims=True)), obs=obs)
    data.layers["counts"] = counts
    data.layers["log1p"] = data.X.copy()
    data.var["ensembl_id"] = [gene + ".1" for gene in genes[:-1]]
    data[:, rng.permutation(43)].copy().write(DATA / (species + ".h5ad"))
