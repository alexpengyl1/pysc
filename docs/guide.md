# pysc user guide

[Home](../README.en.md#english) · [Quick start](#quick-start) · [All steps](#steps) · [Data contract](#data-contract) · [Install the skill](#skill-en) · [中文](guide.zh-CN.md)

## Full workflow and input files

**Start at 01 for raw RNA data. For existing results, [check the file](#inspect) before choosing a row.** Before using 03 or 04, check that batch can be distinguished from disease, tissue and stage. Keep separate project directories for different studies and atlas runs.

![Sample processing and routes from annotated cells to specific research outputs](workflow_en.svg)

Process each study through 01–05. Go directly to [standard downstream analyses](../README.en.md#native-en) or continue in order through [A for a single-species atlas](../README.en.md#route-a-en), or select a branch in [B for a public reference](../README.en.md#resume-en) or [C for cross-species integration](../README.en.md#route-c-en). [Evaluate the results](../README.en.md#evaluate-en).

<a id="inspect"></a>

## Inspect an existing H5AD

Set `INPUT` to the saved file, including an external atlas. Field names indicate availability only. Verify gene IDs, normalization, species, donor identity and training history against the source. [05 input fields](atlas.md) · [All steps](#steps)

```python
# Step: inspect the stored data before choosing a notebook
# Input: an existing H5AD file
# Output: available annotations, layers, embeddings and graphs
import anndata as ad

INPUT = "results/27_atlas_integration/objects/27_atlas.h5ad"
a = ad.read_h5ad(INPUT, backed="r")
try:
    print("cells, features:", a.shape)
    print("feature space:", a.uns.get("feature_space", "check source"))
    print("obs:", list(a.obs.columns))
    print("layers:", list(a.layers))
    print("obsm:", list(a.obsm))
    print("obsp:", list(a.obsp))
    for key in ["species", "study", "donor", "stage", "cell_type", "label", "role"]:
        if key in a.obs:
            print(key, a.obs[key].nunique(), "missing:", a.obs[key].isna().sum())
finally:
    a.file.close()
```

| What survived | Continue with | Check first |
|---|---|---|
| UMAP coordinates only | Display existing labels | Two dimensions cannot recover counts, the original graph or a trained model |
| Expression and labels | Plot markers on known normalized values. Composition needs sample and condition metadata | Recover counts for 27, 29a or 30. HVG subsets cannot restore missing genes |
| 03 or 04 with clusters, UMAP and native expression | Set `IN_FILE` in 05. Use 02 directly without correction | Keep reliable external labels in their original column and copy to `cell_type` to skip annotation |
| 05 or equivalent | 06 for composition, 07 for exploratory DE, 09/10 for signaling, 11 for one lineage | Check donor replication. Cell-level tests in 07 cannot establish donor-level effects |
| 27 with `X_pca` and `X_scVI` | Check integration or build neighbors and UMAP on `X_scVI` | 31 needs `species`, `label`, `batch`, `donor`, multiple donors and classes with support. The same embedding name in 04 cannot guarantee these requirements |
| 28 projection | Check `role` in `28_mapped.h5ad`. Display `X_joint_umap` and inspect neighbors in `X_scArches` | Without independent truth, report support, distance and Unknown frequency. Accuracy is unavailable |
| 29c joint H5AD | View `X_umap` and preserve `obsp["connectivities"]` | 29d/e require a trusted `29c_alignment.pkl`. Recover the checkpoint or rerun 29c using matching 29a/b outputs |
| 30 SATURN object | Use `X_SATURN` for neighbors and clustering. Here `X` stores macrogene activities | Join by species and native cell ID to inspect 05 expression. Do not feed 30 directly to 32/33 |

**Other inputs.** Step 13 needs splicing counts, 14 reads 11 or 13, 18 needs VDJ, and 21 and 24 require their export steps. Steps 22 and 25 use multiome and methylation assays respectively.

<a id="new-query"></a>

## Add donors to the atlas or map them onto a reference?

Suppose eight donors are already integrated and two more arrive. Check whether 27 already contains those donors. Resolve donor identities across studies before splitting.

1. **Discover populations together.** Let all ten donors define the space. In a separate project, set `FILES` in [27](../notebooks/27_atlas_integration.ipynb) to native 05 files with matching genes. Include each cell once. A single full-gene 05 file can represent the first eight donors. Step 27 discards old embeddings and fits counts.
2. **Predict labels for two donors with a refitted reference.** Go directly to [28](../notebooks/28_reference_mapping_scarches.ipynb) if all ten donors are in 27. Otherwise prepare the combined input as above. Set `REFERENCE` and list every same-species query donor in `HOLDOUT`. All other species also become queries. Only remaining reference counts train the reference. Mark unlabeled cells `Unknown` and retain independent truth where available.
3. **Keep the original reference coordinates fixed.** Use the [saved reference example](atlas.md#saved-reference) to replace the split and training cells in 28. Check the trusted model, labeled cells, gene order and saved coordinates. Adapt the query and verify no reference drift. Neither `X_scVI` alone nor `27_model/` replaces this bundle. Follow the provider’s instructions for other models.

**Evaluation.** The full [31 notebook](../notebooks/31_atlas_benchmark.ipynb) reads 27 and 28. With 27 alone, skip “Evaluate independent truth by query species” and run the logging block. With only `28_transfer.csv`, run imports and settings, that evaluation block and logging. Only independently known query labels support an accuracy estimate.

## Two species integrated separately

Suppose human and mouse each completed 04 → 05. Keep both native files. If given a combined object, verify that each species retains its native counts, expression and gene IDs. Splitting 27 cannot restore genes discarded by 26.

- **Expression comparisons.** With an ortholog table use [26](figure_gallery.md#step-26) → [27](figure_gallery.md#step-27). An existing joint file on equivalent shared features can go directly into `INPUT` in 32 or 33. Step 32 aggregates `layers["counts"]` by `species/label/stage/donor`. Step 33 uses `species/label/stage`, matched log expression and species-specific roots and endpoints. Both operate independently of the joint scVI embedding.
- **Development.** A single matched window supports [32](figure_gallery.md#step-32). With multiple matched windows, pass `32_profiles.csv` to [34](figure_gallery.md#step-34) and specify `WINDOWS`. For a continuous lineage, run [33](figure_gallery.md#step-33) separately. Step 34 does not load the DTW path. Pseudotime does not establish chronological age.
- **Labels and gene partners.** Run [29a–c](samap.md) on native counts and protein sequences. For updated labels on the same cells, set `ANNOTATIONS` and rerun 29d or 29e. Step 29e needs annotated populations on both sides. Realign when cells change. With protein vectors and CUDA, [30](figure_gallery.md#step-30) is a separate option.

[Hematopoiesis example](atlas.md) · [Data contract](#data-contract) · [SAMap walkthrough](samap.md)

| SAMap | Input | Main output |
|---|---|---|
| [29a Prepare](../notebooks/29a_samap_prepare.ipynb) | Native counts and Ensembl FASTA | Protein ID audit and coverage · [Figures](figure_gallery.md#step-29a) |
| [29b Reciprocal search](../notebooks/29b_samap_homology.ipynb) | Two 29a proteomes | BLAST tables and reciprocal pairs · [Figures](figure_gallery.md#step-29b) |
| [29c Align](../notebooks/29c_samap_alignment.ipynb) | 29a counts and 29b hits | Checkpoint, joint graph and two UMAPs · [Figures](figure_gallery.md#step-29c) |
| [29d Transfer](../notebooks/29d_samap_transfer.ipynb) | 29c and optional 32 correlations | Directional scores, labels, probabilities and rejection · [Figures](figure_gallery.md#step-29d) |
| [29e Gene pairs](../notebooks/29e_samap_gene_pairs.ipynb) | 29c, cell types and optional 26 pairs | Marker pairs and alternative partners · [Figures](figure_gallery.md#step-29e) |

## Steps

| Step | Template | Conda env | What it does |
|---|---|---|---|
| 01 | [`01_read_data`](../notebooks/01_read_data.ipynb) | sc-core | Read 10x data, merge samples, attach sample metadata |
| 02 | [`02_qc_cluster`](../notebooks/02_qc_cluster.ipynb) | sc-core | QC, doublet removal, normalisation, HVGs, PCA, Leiden, UMAP, markers |
| 03 | [`03_integrate_harmony_bbknn`](../notebooks/03_integrate_harmony_bbknn.ipynb) | sc-core | Integration: Harmony / BBKNN / ingest |
| 04 | [`04_integrate_scvi`](../notebooks/04_integrate_scvi.ipynb) | sc-scvi | scVI / scANVI integration + scib-metrics benchmark |
| 05 | [`05_annotate`](../notebooks/05_annotate.ipynb) | sc-core | Manual marker annotation + CellTypist |
| 06 | [`06_composition_sccoda`](../notebooks/06_composition_sccoda.ipynb) | sc-sccoda | Cell-type composition changes (scCODA) |
| 07 | [`07_de_gsea_gseapy`](../notebooks/07_de_gsea_gseapy.ipynb) | gseapy | Differential expression + GSEA prerank + Enrichr |
| 08 | [`08a`](../notebooks/08a_export_for_scenic.ipynb) → [`08b_pyscenic`](../notebooks/08b_pyscenic.ipynb) → [`08c`](../notebooks/08c_scenic_plot.ipynb) | sc-core → pyscenic → sc-core | TF regulons (pySCENIC) |
| 09 | [`09_ccc_cellphonedb`](../notebooks/09_ccc_cellphonedb.ipynb) | cpdb | Cell-cell communication (CellPhoneDB v5) |
| 10 | [`10_ccc_liana`](../notebooks/10_ccc_liana.ipynb) | liana | Consensus cell-cell communication (LIANA+) |
| 11 | [`11_trajectory_palantir`](../notebooks/11_trajectory_palantir.ipynb) | sc-palantir | Pseudotime, differentiation potential, fate probabilities |
| 12 | [`12_embedding_phate`](../notebooks/12_embedding_phate.ipynb) | sc-core | PHATE embedding |
| 13 | [`13_velocity_scvelo`](../notebooks/13_velocity_scvelo.ipynb) | sc-velo | RNA velocity (scVelo) |
| 14 | [`14_fate_cellrank`](../notebooks/14_fate_cellrank.ipynb) | sc-palantir / sc-velo | Terminal states, fate probabilities, lineage drivers (CellRank) |
| 15 | [`15_cnv_infercnvpy`](../notebooks/15_cnv_infercnvpy.ipynb) | sc-core | Copy-number inference, malignant vs normal cells |
| 16 | [`16_impute_magic`](../notebooks/16_impute_magic.ipynb) | sc-core | MAGIC imputation |
| 17 | [`17_drug2cell`](../notebooks/17_drug2cell.ipynb) | sc-core | Cell-type-specific drug target signals |
| 18 | [`18_tcr_bcr_scirpy`](../notebooks/18_tcr_bcr_scirpy.ipynb) | sc-multi | TCR / BCR repertoire (Scirpy) |
| 19 | [`19_modules_hotspot`](../notebooks/19_modules_hotspot.ipynb) | sc-core | Gene modules within a cell type (Hotspot) |
| 20 | [`20_disease_scdrs`](../notebooks/20_disease_scdrs.ipynb) | sc-core | GWAS disease-relevant cells (scDRS) |
| 21 | [`21a`](../notebooks/21a_export_for_scfea.ipynb) → `21_metabolism_scfea.sh` | sc-core → scFEA | Metabolic flux (scFEA) |
| 22 | [`22_multiome_muon`](../notebooks/22_multiome_muon.ipynb) | sc-multi | 10x Multiome RNA + ATAC (muon, MOFA+, WNN) |
| 23 | [`23_metacells`](../notebooks/23_metacells.ipynb) | sc-metacell | Metacells |
| 24 | [`24_grn_celloracle`](../notebooks/24_grn_celloracle.ipynb) | Docker | Cluster-specific GRNs (CellOracle) |
| 25 | [`25_methylation_scage`](../notebooks/25_methylation_scage.ipynb) | sc-core | Epigenetic age from single-cell methylation (scAge; not RNA-seq) |
| 26 | [`26_ortholog_mapping`](../notebooks/26_ortholog_mapping.ipynb) | sc-core | One-to-one ortholog audit · [Figures](figure_gallery.md#step-26) |
| 27 | [`27_atlas_integration`](../notebooks/27_atlas_integration.ipynb) | sc-scvi | Multi-study or joint atlas · [Figures](figure_gallery.md#step-27) |
| 28 | [`28_reference_mapping_scarches`](../notebooks/28_reference_mapping_scarches.ipynb) | sc-scvi | Fixed-reference mapping · [Figures](figure_gallery.md#step-28) |
| 29 | [`29_cross_species_samap`](../notebooks/29_cross_species_samap.ipynb) | sc-samap | Legacy single-step scores and heatmap. [Modular 29a–e](samap.md) · [Score example](figure_gallery.md#step-29d) |
| 30 | [`30_cross_species_saturn`](../notebooks/30_cross_species_saturn.ipynb) | sc-saturn | SATURN protein embeddings and macrogenes · [Paper figures](figure_gallery.md#step-30) |
| 31 | [`31_atlas_benchmark`](../notebooks/31_atlas_benchmark.ipynb) | sc-scvi | Integration and holdout diagnostics · [Figures](figure_gallery.md#step-31) |
| 32 | [`32_celltype_correspondence`](../notebooks/32_celltype_correspondence.ipynb) | sc-core | Donor pseudobulk correspondence · [Figures](figure_gallery.md#step-32) |
| 33 | [`33_trajectory_alignment`](../notebooks/33_trajectory_alignment.ipynb) | sc-atlas | Independent trajectories and DTW · [Figures](figure_gallery.md#step-33) |
| 34 | [`34_conserved_gene_programs`](../notebooks/34_conserved_gene_programs.ipynb) | sc-core | Conserved and divergent gene programs · [Figures](figure_gallery.md#step-34) |


Each template opens with a detailed header (what it does, inputs, outputs, how to read the results). See [Chinese notes for 01–25](guide.zh-CN.md#每一步详解) and the [gallery for 26–34](figure_gallery.md).



## Repository layout

```
pysc/
├── README.md          Project overview
├── SKILL.md           Claude skill instructions (environments, steps, data contract, pitfalls)
├── envs/              15 conda environment files (*.yml)
├── templates/         00_check_env.py, fair_utils.py (output helpers), step templates 01–34 (.py)
├── notebooks/         Jupyter versions of steps 01–34 (.ipynb, kernel preset to the env name)
└── tests/             make_test_data.py, run_all_tests.py, run_tests.command (macOS double-click runner)
```



## Quick start

**1. Clone**
```bash
git clone https://github.com/alexpengyl1/pysc.git
cd pysc
```

**2. Create environments.** Start with the main environment, sc-core, and add the others as you need them.
```bash
conda env create -f envs/sc-core.yml
conda activate sc-core
python templates/00_check_env.py sc-core      # look for MISSING
```

**3. Register each environment as a Jupyter kernel.** Use the same name as the environment so the notebooks pick it up automatically.
```bash
python -m ipykernel install --user --name sc-core --display-name sc-core
```
Jupyter itself only needs to be installed once (for example in base); switch kernels from the top right of the notebook.

**4. Set up a project folder**
```
my_project/
├── data/
│   ├── S1/  S2/ …            10x files for each sample
│   └── sample_info.csv       one row per sample: sample,condition (extra columns such as batch are fine)
├── fair_utils.py             copied from templates/
└── 01_read_data.ipynb …      copied from notebooks/
```

**5. Run.** Open the notebook from the project folder, edit only the parameter block at the top (paths, species, thresholds, cell type names), and run the cells top to bottom.

## Conda environments

Why so many environments: pySCENIC needs Python 3.7, scVI needs PyTorch and scCODA needs TensorFlow, while scVelo, LIANA and scFEA need older pinned versions. Installing everything in one environment makes packages downgrade each other.

| Env | Steps | Key packages |
|---|---|---|
| sc-core | 01–03, 05, 08a/08c, 12, 15–17, 19–21a, 25, 26, 32, 34 | scanpy 1.10.2, harmonypy 0.0.10, bbknn 1.6.0, celltypist, infercnvpy, drug2cell, hotspotsc, scdrs |
| [sc-samap](../envs/sc-samap.yml) | 29, 29a–e | SAMap 3.0.1, BLAST+, Biopython |
| [sc-saturn](../envs/sc-saturn.yml) | 30 | SATURN, PyTorch, CUDA |
| [sc-atlas](../envs/sc-atlas.yml) | 33 | Palantir, dtaidistance |
| sc-scvi | 04, 27, 28, 31 | scvi-tools, scib-metrics |
| sc-sccoda | 06 | sccoda, tf-keras, pertpy |
| gseapy | 07 | gseapy |
| pyscenic | 08b | Python 3.7, pyscenic |
| cpdb | 09 | cellphonedb, ktplotspy |
| liana | 10 | liana, adjustText 0.8 |
| sc-palantir | 11, 14 | palantir, cellrank |
| sc-velo | 13, 14 | scvelo, cellrank, numpy < 2 |
| sc-multi | 18, 22 | muon, mofapy2, scirpy |
| sc-metacell | 23 | metacells |
| scFEA | 21 | pytorch, pandas 1.5.3 (plus a clone of the scFEA source) |
| Docker | 24 | `kenjikamimoto126/celloracle_ubuntu:0.18.0` |

On Apple Silicon Macs, the pyscenic environment may need `CONDA_SUBDIR=osx-64`, and the CellOracle container may need `--platform linux/amd64`. See `SKILL.md` for details.



<a id="output-convention-fair"></a>

## Output convention (FAIR)

Every step produces:
```
results/02_qc_cluster/
├── README.md       auto-generated: run time, conda env, all parameters, list of outputs
├── figures/        02_qc_violin_by_sample.pdf + .png (vector PDF for papers, 300 dpi PNG for preview)
├── tables/         02_markers_leiden.csv
├── objects/        02_processed.h5ad
└── logs/           run_info.json (time, env, platform, parameters), pip_freeze.txt (all package versions)
```
- File names follow `<step>_<content>_<group>.<ext>` and use only lowercase letters, digits and underscores, so a file copied elsewhere still shows which step it came from.
- Tables are CSV and single-cell objects are h5ad / h5mu (open formats readable from both R and Python). Random steps use a fixed SEED.



## Data contract

![AnnData changes](anndata_en.svg)

**Each tool expects the matrix in a specific state, and getting this wrong is the most common source of errors.** `05_annotated.h5ad` is the starting point for most downstream RNA analyses and has a fixed structure:
- `X` = log1p-normalised (total counts scaled to 1e4 per cell, then log), all genes, not scaled
- `layers["counts"]` = raw counts; `layers["log1p"]` = same as X
- `obs`: `sample`, sample metadata such as `condition` (merged from `data/sample_info.csv` in step 01), QC metrics, `leiden`, `cell_type`
- `obsm`: `X_pca`, `X_umap` (plus `X_pca_harmony` or `X_scVI` after integration)

![Matrix used by each tool](matrix_en.svg)



## Species

- Mitochondrial genes start with `mt-` in mouse and `MT-` in human.
- **Human gene symbols only**: CellPhoneDB, drug2cell and the default scFEA files. Convert mouse data with an ortholog table from Ensembl BioMart first; step 09 has a conversion block. Do not just uppercase the symbols.
- Mouse options exist for LIANA (`mouseconsensus`), GSEApy (`organism="Mouse"`), pySCENIC (mm10 databases), CellOracle and scDRS.



<a id="skill-en"></a>

<a id="install-as-a-skill-claude--codex"></a>

## Install as a skill (Claude / Codex)

The skill is this folder itself (`SKILL.md` sits at the root). Clone it into the matching skills folder and keep the folder name `pysc`.

**Claude Code**
```bash
git clone https://github.com/alexpengyl1/pysc.git ~/.claude/skills/pysc
```
For a single project, clone into that project's `.claude/skills/pysc` instead.

**Codex (OpenAI)**
```bash
git clone https://github.com/alexpengyl1/pysc.git ~/.agents/skills/pysc
```
For a single project, clone into that project's `.agents/skills/pysc` instead.

**Claude on the web / desktop app**: zip the folder and upload it on the Skills page in Claude's settings.
```bash
git clone https://github.com/alexpengyl1/pysc.git
zip -r pysc.zip pysc -x "pysc/.git/*"
```

**Update**: run `git pull` inside the installed folder (for the web app, zip and upload again).

Restart Claude Code / Codex after installing, then just ask, for example, "use pysc to run QC" or "run CellPhoneDB".



## What the skill does

Once installed as above, when you ask it to "run QC" or "run CellPhoneDB", it will:
1. tell you which environment the step needs and how to create it;
2. check that the previous step's output exists and that the matrix is in the right state;
3. copy the template, change only the top parameters, and explain why it chose them;
4. save any new figures and tables following the FAIR convention.

![How the skill works](skill_en.svg)



## Testing

[29a–e synthetic validation](samap.md#tests) requires the pinned search script.

`tests/run_all_tests.py` builds a 4-sample test dataset from the public PBMC 3k data (2 ctrl and 2 stim, with a set of interferon genes artificially up-regulated in stim). It runs each notebook with its own kernel and writes the results to `tests/test_report.md`.
```bash
conda activate base
pip install nbclient nbformat
cd tests
python run_all_tests.py           # all steps
python run_all_tests.py 05 07     # selected steps
```
On macOS you can also double-click `tests/run_tests.command`. Steps that need large external data (cisTarget databases, loom, VDJ, Multiome, GTF, scAge data) are skipped when those files are missing. CellOracle has to be tested by hand inside Docker.



### Known issues

- scanpy 1.10.2 with harmonypy ≥ 0.1 breaks `harmony_integrate`; pin `harmonypy==0.0.10`.
- `sc.pp.scrublet` needs scikit-image.
- Per-cell tests between conditions treat cells as replicates, so p-values come out too small. With several samples per group, use pseudobulk.
- Demo subsampling from the course (for example pySCENIC on 100 cells) is not suitable for real conclusions.

### Acknowledgements

**pysc** · Yueling Peng

I compiled these templates from the code provided in a Python single-cell course I took. All methods belong to their original authors. When you publish, cite the original paper for each tool you used (scanpy, Harmony, scVI, CellTypist, scCODA, GSEApy, pySCENIC, CellPhoneDB, LIANA, Palantir, scVelo, CellRank, inferCNVpy, MAGIC, drug2cell, Scirpy, Hotspot, scDRS, scFEA, muon, metacells, CellOracle, scAge, etc.).
