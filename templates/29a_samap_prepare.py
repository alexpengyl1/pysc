# 29a samap prepare
# [Environment] sc-samap
# [How to read the results] Which measured genes have a usable protein? Keep native expression intact and inspect the ID audit before alignment.

# %%
# Step: Select native 05 inputs
# Input: human and mouse h5ad files
# Output: paths and archive release
from pathlib import Path
import gzip
import re
import hashlib
from urllib.request import urlretrieve
import anndata as ad
import pandas as pd
from Bio import SeqIO
from scipy import sparse
import fair_utils as fair

FILES = {"hs": "data/human.h5ad", "mm": "data/mouse.h5ad"}
RELEASE = 112
BASE = f"https://ftp.ensembl.org/pub/release-{RELEASE}/fasta"
SOURCES = {
    "hs": BASE + "/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz",
    "mm": BASE + "/mus_musculus/pep/Mus_musculus.GRCm39.pep.all.fa.gz"
}
dirs = fair.setup_step("29a_samap_prepare")
# Use the same gene annotation release as the original count matrices.

# %%
# Step: Stage the Ensembl archives or use local FASTA files
# Input: SOURCES keyed by species code
# Output: local input paths
archives = {}
for code, source in SOURCES.items():
    path = Path(source)
    if source.startswith("https://"):
        path = fair.out(dirs, "objects", code + ".fa.gz")
        urlretrieve(source, path)
    archives[code] = path
# For offline runs replace both URLs with local .fa or .fa.gz paths.

# %%
# Step: Preserve cell identity and isolate tool-specific counts
# Input: native 05 objects
# Output: species-prefixed count files
indices = {}
for code, path in FILES.items():
    native = ad.read_h5ad(path)
    counts = ad.AnnData(sparse.csr_matrix(native.layers["counts"]), obs=native.obs.copy())
    counts.obs["native_id"] = native.obs_names
    counts.obs_names = code + ":" + native.obs_names
    counts.var_names = native.var.ensembl_id.str.replace(r"\.\d+$", "", regex=True)
    if counts.var_names.hasnans or not counts.var_names.is_unique or not counts.obs_names.is_unique:
        raise ValueError("Resolve missing IDs or duplicate cells and genes in 05")
    indices[code] = counts.var_names
    counts.write(fair.out(dirs, "objects", code + "_counts.h5ad"))
# Cell IDs may recur across studies. Retain original barcodes for joining native annotations.

# %%
# Step: Resolve protein isoforms by stable gene ID
# Input: Ensembl gene tags or gene-indexed FASTA
# Output: one longest measured peptide per gene
proteomes = {}
for code, path in archives.items():
    proteins = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            tag = re.search(r"\bgene:(\S+)", record.description)
            gene = (tag[1] if tag else record.id).split(".")[0]
            if gene in indices[code] and (gene not in proteins or len(record) > len(proteins[gene])):
                proteins[gene] = record
    proteomes[code] = proteins
# The first record breaks length ties. This choice cannot resolve tissue-specific isoforms.

# %%
# Step: Audit coverage including unmatched genes
# Input: selected peptides and measured gene IDs
# Output: ID tables and input fingerprints
SHA256 = {}
for code, proteins in proteomes.items():
    audit = pd.DataFrame(index=indices[code])
    audit["protein"] = pd.Series({g: r.id for g, r in proteins.items()})
    audit["length"] = pd.Series({g: len(r) for g, r in proteins.items()})
    audit.to_csv(fair.out(dirs, "tables", code + "_ids.csv"), index_label="gene")
    SHA256[code] = hashlib.sha256(archives[code].read_bytes()).hexdigest()
    print(code, len(proteins), len(audit), SHA256[code])
    if not proteins:
        raise ValueError("No matching gene IDs. Check the FASTA header and annotation release.")
# Examine losses before treating missing marker links as biological evidence.

# %%
# Step: Write gene-indexed proteomes
# Input: representative records
# Output: hs and mm FASTA copies
for code, proteins in proteomes.items():
    for gene, record in proteins.items():
        record.id = gene
        record.description = ""
    SeqIO.write(proteins.values(), fair.out(dirs, "objects", code + ".fa"), "fasta")
# The first token now matches the count index exactly.

# %%
# Step: Record the analysis settings
# Input: upper-case parameters
# Output: README and logs
fair.write_run_info(dirs, params={k: v for k, v in globals().items() if k.isupper()})
# Keep the run record with the tables to identify the inputs and package versions.
