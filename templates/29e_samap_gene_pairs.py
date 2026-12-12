# 29e samap gene pairs
# [Environment] sc-samap
# [How to read the results] Which homologs support a chosen cell-type match? Compare sequence and expression rankings before proposing functional substitution.

# %%
# Step: Choose an annotated pair after reviewing 29d
# Input: trusted 29c checkpoint and two labels
# Output: marker filters and species-prefixed labels
import pandas as pd
from samap.utils import load_samap
from samap.analysis import GenePairFinder
import fair_utils as fair

ANNOTATIONS = None
MODEL = "results/29c_samap_alignment/objects/29c_alignment.pkl"
LEFT = "hs_HSPC"
RIGHT = "mm_HSPC"
MIN_WEIGHT = 0.2
TOP = 1000
P_LIMIT = 0.01
ORTHOLOGS = None
MIN_GAIN = 0.3
dirs = fair.setup_step("29e_samap_gene_pairs")
# Use native labels from the score table. Skip this step if query identities are unavailable.

# %%
# Step: Find marker-supported pairs
# Input: annotated native populations and joint graph
# Output: linked genes with nominal marker p-values
sm = load_samap(MODEL)
if ANNOTATIONS:
    updated = pd.read_csv(ANNOTATIONS, index_col="cell").cell_type
    if not updated.index.is_unique or updated.reindex(sm.samap.adata.obs_names).isna().any():
        raise ValueError("Provide one cell_type for each prefixed cell ID")
    for sam in sm.sams.values():
        sam.adata.obs["cell_type"] = updated.reindex(sam.adata.obs_names).astype("category")
finder = GenePairFinder(sm, keys={"hs": "cell_type", "mm": "cell_type"})
pairs, _, _, p_left, p_right = finder.find_genes(
    LEFT, RIGHT, w1t=MIN_WEIGHT, w2t=MIN_WEIGHT, n_genes=TOP, thr=P_LIMIT
)
markers = pd.DataFrame([pair.split(";") for pair in pairs], columns=["left", "right"])
markers["p_left"] = p_left
markers["p_right"] = p_right
markers.to_csv(fair.out(dirs, "tables", "markers.csv"), index=False)
print(markers.head())
# These cell-level screens do not provide replicated differential expression tests.

# %%
# Step: Inspect every partner of the selected left genes
# Input: initial and refined SAMap gene graphs
# Output: sequence and expression edge weights
partners = []
for gene in markers.left.unique():
    weights = sm.query_gene_pairs(gene)
    table = pd.DataFrame(weights).rename_axis("right").reset_index()
    table["left"] = gene
    partners.append(table)
columns = ["left", "right", "blast", "correlation"]
links = pd.concat(partners, ignore_index=True) if partners else pd.DataFrame(columns=columns)
# A partner absent after refinement has no retained expression edge.

# %%
# Step: Flag changes in the best-supported partner
# Input: all partners plus selected markers
# Output: partner ranks and candidate switches
groups = links.groupby("left")
links["sequence_rank"] = groups.blast.rank(ascending=False, method="average")
links["expression_rank"] = groups.correlation.rank(ascending=False, method="average")
links = links.merge(markers, how="left", on=["left", "right"])
links.to_csv(fair.out(dirs, "tables", "partners.csv"), index=False)
switches = links.query("expression_rank == 1 and sequence_rank > 1").dropna(subset=["p_left"])
switches.to_csv(fair.out(dirs, "tables", "candidate_switches.csv"), index=False)
print(switches.head())
# A changed leader warrants checking orthology and native expression. This alone cannot establish functional replacement.

# %%
# Step: Anchor alternative partners to curated one-to-one pairs
# Input: optional 26_pairs.csv with human and mouse stable IDs
# Output: expression weight difference from the expected ortholog
if ORTHOLOGS:
    if not LEFT.startswith("hs_") or not RIGHT.startswith("mm_"):
        raise ValueError("Use human on the left and mouse on the right with 26 pairs")
    orth = pd.read_csv(ORTHOLOGS)
    orth["left"] = "hs_" + orth.human
    orth["right"] = "mm_" + orth.mouse
    base = links.merge(orth[["left", "right"]], on=["left", "right"], validate="one_to_one")
    baseline = base.set_index("left").correlation
    links["gain"] = links.correlation - links.left.map(baseline)
    candidates = links.loc[links.gain.gt(MIN_GAIN) & links.p_left.notna()]
    candidates.to_csv(fair.out(dirs, "tables", "alternative_partners.csv"), index=False)
# Require both measured edges. Confirm paralogy in a gene tree before interpreting a change of partner.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
