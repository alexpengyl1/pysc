# 34 conserved gene programs
# [Environment] sc-core
# [How to read the results] Do orthologs change in the same direction within a lineage? Effect thresholds are descriptive. A weak effect cannot establish species specificity.

# %%
# Step: Specify a preselected program and matched windows
# Input: 32 donor profiles
# Output: contrast settings
import pandas as pd
import fair_utils as fair

INPUT = "results/32_celltype_correspondence/tables/32_profiles.csv"
LABEL = "Erythroid"
WINDOWS = {"human": ["early", "late"], "mouse": ["early", "late"]}
PROGRAM = ["ENSG00000102145", "ENSG00000105610"]
MIN_EFFECT = 0.5
MIN_DONORS = 2
dirs = fair.setup_step("34_conserved_gene_programs")
# Use independent stage landmarks. Replace the illustrative program with curated human stable IDs.

# %%
# Step: Inspect independent replication
# Input: donor log CPM
# Output: stage support and donor program means
profiles = pd.read_csv(INPUT, index_col=[0, 1, 2, 3]).xs(LABEL, level="label")
program = profiles[PROGRAM].mean(axis=1)
program.to_csv(fair.out(dirs, "tables", "program.csv"), header=["mean_log_cpm"])
print(program.groupby(level=["species", "stage"]).agg(["size", "mean", "std"]))
# Separate donors carry equal weight. Repeated donors need a paired model for inference.

# %%
# Step: Contrast late and early donors within species
# Input: donor profiles
# Output: ortholog effects on the log2 scale
effects = pd.DataFrame()
for species, (early, late) in WINDOWS.items():
    stages = profiles.loc[species].groupby(level="stage")
    if stages.size().loc[[early, late]].min() < MIN_DONORS:
        raise ValueError("Insufficient independent donors")
    means = stages.mean()
    effects[species] = means.loc[late] - means.loc[early]
# This subtracts each species baseline before comparing signs.

# %%
# Step: Flag shared and divergent candidates
# Input: human and mouse effects
# Output: gene-level contrasts and program membership
strong = effects.abs() >= MIN_EFFECT
effects["pattern"] = "weak"
effects.loc[strong.human & ~strong.mouse, "pattern"] = "human candidate"
effects.loc[strong.mouse & ~strong.human, "pattern"] = "mouse candidate"
both = strong.all(axis=1)
effects.loc[both, "pattern"] = "opposite"
effects.loc[both & (effects.human * effects.mouse > 0), "pattern"] = "concordant"
effects["program"] = effects.index.isin(PROGRAM)
effects.to_csv(fair.out(dirs, "tables", "effects.csv"), index_label="gene")
print(effects.loc[PROGRAM])
# Confirm candidates using raw-count donor models with a species by stage interaction.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
