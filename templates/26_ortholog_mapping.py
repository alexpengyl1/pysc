# 26 ortholog mapping
# [Environment] sc-core
# [How to read the results] How much expression is comparable? Audit losses before interpreting a missing marker. Keep both native files.

# %%
# Step: Choose one Ensembl release
# Input: two independently annotated 05 files and a TSV
# Output: paths and release
import anndata as ad
import pandas as pd
import fair_utils as fair

FILES = {"human": "data/human.h5ad", "mouse": "data/mouse.h5ad"}
TABLE = "data/orthologs.tsv"
RELEASE = 112
dirs = fair.setup_step("26_ortholog_mapping")
# Use a single archive and assembly pair to avoid joining obsolete gene IDs.

# %%
# Step: Resolve native stable IDs
# Input: var.ensembl_id with optional version suffix
# Output: native objects in memory
native = {}
for species, path in FILES.items():
    data = ad.read_h5ad(path)
    data.var["native_name"] = data.var_names
    data.var_names = data.var["ensembl_id"].str.replace(r"\.\d+$", "", regex=True)
    prefix = {"human": "ENSG", "mouse": "ENSMUSG"}[species]
    if not data.var_names.is_unique or not data.var_names.str.fullmatch(prefix + "[0-9]+", na=False).all():
        raise ValueError(f"Resolve missing or duplicate IDs in {species}")
    native[species] = data
# A duplicated stable ID needs upstream count reconciliation before slicing.

# %%
# Step: Collapse identical edges before checking degree
# Input: orthologs.tsv
# Output: unique candidate edges
edges = pd.read_csv(TABLE, sep="\t")
if not edges.release.eq(RELEASE).all():
    raise ValueError("Check Ensembl release")
for species in FILES:
    edges[species] = edges[species].str.replace(r"\.\d+$", "", regex=True)
edges = edges.dropna(subset=list(FILES)).drop_duplicates(["human", "mouse", "relation"])
# Check ambiguity across all relations before filtering to the expressed genes.

# %%
# Step: Require reciprocal uniqueness and measured genes
# Input: candidate edges and native indices
# Output: ordered pairs CSV
keep = edges.relation.eq("ortholog_one2one")
for species in FILES:
    keep &= ~edges[species].duplicated(keep=False)
    keep &= edges[species].isin(native[species].var_names)
pairs = edges.loc[keep].sort_values("human")
if pairs.empty:
    raise ValueError("No shared one-to-one genes")
pairs.to_csv(fair.out(dirs, "tables", "pairs.csv"), index=False)
# The human stable ID becomes the shared key. Missing partners are never imputed.

# %%
# Step: Slice counts and log expression together
# Input: native objects and ordered pairs
# Output: two ortholog-only h5ad files
for species, data in native.items():
    shared = data[:, pairs[species].tolist()].copy()
    shared.var_names = pairs.human.to_numpy()
    shared.uns["feature_space"] = f"Ensembl {RELEASE} one-to-one subset"
    shared.write(fair.out(dirs, "objects", species + ".h5ad"))
# X retains native library normalization. The subset does not sum to a full library.

# %%
# Step: Quantify coverage separately
# Input: native gene totals and pair count
# Output: retention CSV
report = pd.DataFrame({"native": {s: x.n_vars for s, x in native.items()}})
report["retained"] = len(pairs)
report["fraction"] = report.retained / report.native
report.to_csv(fair.out(dirs, "tables", "retention.csv"), index_label="species")
print(report)
# Asymmetric losses can hide species-restricted biology.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
