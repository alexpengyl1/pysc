# Step: create unrelated artificial protein strings for the file-format test
# Input: deterministic seed, no biological sequences
# Output: shared mock peptide records and output directory
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

DATA = Path("data/samap_test")
DATA.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(42)
letters = list("ACDEFGHIKLMNPQRSTVWY")
strings = ["".join(row) for row in rng.choice(letters, (600, 90))]

# Step: simulate three annotated populations with shared marker blocks
# Input: common synthetic features and intentionally reused cell names
# Output: two native objects, Ensembl-style headers and one duplicate isoform
for code, prefix in [("hs", "ENSG"), ("mm", "ENSMUSG")]:
    genes = [f"{prefix}{i:011}" for i in range(600)]
    group = np.repeat(np.arange(3), 120)
    obs = pd.DataFrame(index=[f"cell{i}" for i in range(len(group))])
    obs["cell_type"] = np.array(["A", "B", "C"])[group]
    obs["donor"] = np.tile(["d1", "d2", "d3"], 120)
    marker = group[:, None] == np.arange(len(genes)) // 80
    counts = rng.poisson(0.25 + 2 * marker).astype("float32")
    data = ad.AnnData(sparse.csr_matrix(np.log1p(counts * 1e4 / counts.sum(1, keepdims=True))), obs=obs)
    data.layers["counts"] = sparse.csr_matrix(counts)
    data.layers["log1p"] = data.X.copy()
    data.var["ensembl_id"] = [g + ".1" for g in genes]
    data.write(DATA / f"{code}.h5ad")
    with (DATA / f"{code}.fa").open("w") as fasta:
        fasta.write(f">short gene:{genes[0]}.1\n{strings[0][:20]}\n")
        for i, gene in enumerate(genes):
            fasta.write(f">protein{i} gene:{gene}.1\n{strings[i]}\n")

# Step: mimic the file contracts from 26 and 32
# Input: synthetic identifiers and three known labels
# Output: optional join fixtures with one intentionally unmatched label
pairs = pd.DataFrame({"human": [f"ENSG{i:011}" for i in range(600)], "mouse": genes})
pairs.to_csv(DATA / "pairs.csv", index=False)
profiles = pd.DataFrame(np.eye(3), index=["A", "B", "D"], columns=["A", "B", "C"])
profiles.to_csv(DATA / "correspondence.csv")
