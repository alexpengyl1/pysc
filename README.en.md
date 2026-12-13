<div align="center">

<a href="docs/guide.md"><img src="docs/cover.svg" width="100%" alt="pysc · Python workflows for cell atlases · scArches UMAP of 480 simulated cells"></a>

<a href="README.md">简体中文</a>　·　<b>English</b>

<a href="notebooks"><img src="https://img.shields.io/badge/notebooks-41-954529?style=flat-square" alt="41 notebooks"></a> <a href="templates"><img src="https://img.shields.io/badge/python-templates-3d3d3d?style=flat-square" alt="Python templates"></a> <a href="envs"><img src="https://img.shields.io/badge/conda-15_envs-3d3d3d?style=flat-square" alt="15 conda environments"></a> <a href="SKILL.md"><img src="https://img.shields.io/badge/Claude-skill-954529?style=flat-square" alt="Claude skill"></a>

[Quick start](docs/guide.md#quick-start)　·　[All steps](docs/guide.md#steps)　·　[Figure gallery](docs/figure_gallery.md)　·　[Install the skill](docs/guide.md#skill-en)

</div>

<a id="english"></a>

## Workflow

**Start with 10x counts and a sample sheet.** After annotation in 05, compare composition, expression or development directly. With human hematopoietic samples from two groups, you can also build a joint atlas and check that cell populations survive integration. When new samples arrive, rebuild the atlas or map them onto a reference. To add mouse data, start from each species' 05 files.

<table>
<tr>
<td width="25%" valign="top">
<b>① Prepare samples</b><br>
<sub>10x matrices + sample sheet</sub><br><br>
01 Import → 02 QC → optional correction → 05 Annotate<br><br>
<a href="#start-en">Start from samples →</a>
</td>
<td width="25%" valign="top">
<b>② Downstream analyses</b><br>
<sub>An annotated 05 file</sub><br><br>
Composition, DE, regulons, communication, trajectories, modules<br><br>
<a href="#native-en">Pick a question →</a>
</td>
<td width="25%" valign="top">
<b>③ Build an atlas</b><br>
<sub>Several studies or species</sub><br><br>
<a href="#route-a-en">A Within a species</a> · <a href="#resume-en">B Public atlas</a> · <a href="#route-c-en">C Across species</a><br><br>
<a href="#route-a-en">Choose a route →</a>
</td>
<td width="25%" valign="top">
<b>④ Evaluate</b><br>
<sub>After integration or mapping</sub><br><br>
Mixing, rare populations, prediction confidence, species matches<br><br>
<a href="#evaluate-en">Check reliability →</a>
</td>
</tr>
</table>

[![From 10x counts through QC and annotation to standard downstream analyses or single-species construction, public reference mapping or cross-species integration, followed by validation.](docs/workflow_en.svg)](docs/workflow_en.svg)

> [!TIP]
> **Read from top to bottom.** After 05, choose a biological question on the left or an atlas workflow on the right. Follow A1 → A2 → A3 in order. Choose one of B1–B3 by goal or one of C1–C3 by available resources. Numbers 01–34 identify notebooks. To resume, [inspect your H5AD](docs/guide.md#inspect). [Open the mind map](docs/workflow_en.svg)

<br>

<a id="start-en"></a>

## ① From samples to one annotated file per study

Keep studies and species in separate project folders. Process samples from the same study together. New query samples also start here.

| Step and action | Output and check |
|:---|:---|
| **[01 Import](notebooks/01_read_data.ipynb)**<br>Put 10x matrices in `data/raw/`. Record donor, tissue, stage, study, platform, species and technical batch by sample in `data/sample_info.csv` | `01_merged_raw.h5ad`. Check cell counts and metadata per sample |
| **[02 QC and clustering](notebooks/02_qc_cluster.ipynb)**<br>Review gene counts, mitochondrial fraction and doublets per sample. Filter, normalize, cluster and identify markers | `02_processed.h5ad`. Retain all measured genes after filtering and `layers["counts"]`. Investigate disproportionate losses |
| **03 / 04 Assess batch effects**<br>Check technical separation within a cell type. Keep 02 or choose [03 Harmony / BBKNN](notebooks/03_integrate_harmony_bbknn.ipynb) or [04 scVI](notebooks/04_integrate_scvi.ipynb) | Choose `02_processed.h5ad`, `03_integrated.h5ad` or `04_scvi.h5ad`. Revisit the design if condition and batch coincide |
| **[05 Annotate](notebooks/05_annotate.ipynb)**<br>Set `IN_FILE` to that file. Adapt markers, annotation model and cluster labels to the species and tissue | `05_annotated.h5ad`. Check `cell_type` by donor. Set unlabeled queries to `Unknown` and preserve independent truth |

> [!NOTE]
> **You can now inspect a labeled map for each study.** The 05 file retains expression, annotations and upstream UMAP coordinates. [Check fields and gene identifiers](docs/atlas.md#prepare-05) before combining studies. The merge in 01 can drop gene metadata. Restore `var["ensembl_id"]` from the original features for 26 and 29a.

<br>

<a id="native-en"></a>

## ② Standard single-cell analyses

**Choose a question as soon as 05 is ready.** For cases and controls integrated with 03 or 04 and annotated with 05, use 06 to compare cell proportions or 07 to compare expression within a type. Each can run independently without building an atlas.

| Biological question | Input from 05 and additional resources | Notebooks and results |
|:---|:---|:---|
| **Which cell populations change in proportion?** | Cell types, sample IDs and a sample sheet with conditions | [06 scCODA](notebooks/06_composition_sccoda.ipynb) → cell counts by sample and relative composition |
| **What changes within one cell type?** | Cell type, conditions and log1p expression | [07 Differential expression and enrichment](notebooks/07_de_gsea_gseapy.ipynb) → genes and pathways |
| **Which transcription factors might regulate these cells?** | Counts, cell labels and regulatory databases | [08a Export](notebooks/08a_export_for_scenic.ipynb) → [08b Infer regulons](notebooks/08b_pyscenic.ipynb) → [08c Plot activity](notebooks/08c_scenic_plot.ipynb) |
| **Which populations might signal to each other?** | Cell types, log1p expression and a compatible species database | [09 CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) or [10 LIANA](notebooks/10_ccc_liana.ipynb) → candidate ligand–receptor pairs |
| **How do cells progress along a lineage?** | A lineage with endpoints. Velocity also requires spliced and unspliced counts | [11 Palantir](notebooks/11_trajectory_palantir.ipynb) for pseudotime or [13 scVelo](notebooks/13_velocity_scvelo.ipynb) for RNA velocity → optional [14 CellRank](notebooks/14_fate_cellrank.ipynb) for fate probabilities |
| **Which genes vary together?** | Counts and library sizes within one cell type | [19 Hotspot](notebooks/19_modules_hotspot.ipynb) → coexpression modules and cell scores |

> [!IMPORTANT]
> **Already built an atlas or mapped a query?** Match reviewed labels back to the native 05 files by study and cell ID. Use counts or log expression for gene analyses. Embeddings cannot replace expression. Treat per-cell tests in 07 as exploratory and use independent donors for inference. For conserved and divergent human–mouse genes, follow [C1 from 32 to 34](#route-c-en).

<br>

## ③ Build an atlas

The three routes are independent. Pick one based on the data you have.

<a id="route-a-en"></a>

### A · Build a single-species atlas from scratch

**Two teams want to define human cell populations together.** For a single study, you can already [analyze 05](#native-en). To build across studies, follow these steps.

1. **A1　Prepare inputs.** Gather one 05 per study. Check measured genes and IDs, retain original labels and reconcile synonyms. Give the same donor a consistent ID. If gene sets differ, explicitly define the jointly measured panel and record losses. Skip 26.
2. **A2　[Fit the atlas in 27](notebooks/27_atlas_integration.ipynb).** Replace the default human–mouse `FILES` with the two human 05 paths. Set `LABELS` and technical `BATCH`. Check `27_design.csv`, compute PCA on log expression and train scVI jointly on counts. Save `27_atlas.h5ad` and `27_model/`. [Build neighbors and a UMAP](docs/figure_gallery.md#step-27) from `X_scVI`. Color by study, donor and label.
3. **A3　[Evaluate integration in 31](notebooks/31_atlas_benchmark.ipynb).** Compare PCA with scVI, then inspect rare populations, native markers and classification across held-out donors. Skip the query validation block if you only ran 27. If a population disappears after correction, revisit labels and batches before choosing a representation. [Interpret an example with simulated data](docs/atlas.md#read-31)

<a id="resume-en"></a>

### B · Add new samples to a public atlas

**A public atlas contains eight donors. You have two new ones.** Process your samples through 05. Verify species, genes and donor overlap. If the release offers only a UMAP or coordinates, obtain annotated counts or a compatible model first.

| Goal | Required public files | Path to results |
|:---|:---|:---|
| **B1**　Let all cells define the atlas | Counts, annotations and sample metadata | Prepare the public data in 05 format → combine with the new 05 in [A2 → A3](#route-a-en) → a ten-donor atlas with new coordinates |
| **B2**　Predict labels with a refitted reference | Reference labels and counts on the same genes as the query | [27](notebooks/27_atlas_integration.ipynb) assembles all ten donors → [28](notebooks/28_reference_mapping_scarches.ipynb) excludes both new donors via `HOLDOUT` → discard joint coordinates, refit on the eight reference donors and map the query with scArches |
| **B3**　Keep published reference coordinates | Trusted 28-compatible model, labeled reference cells, ordered genes and original latent coordinates | [Load the saved reference](docs/atlas.md#saved-reference) → skip 27 and reference fitting in 28 → order query genes, adapt only the query and verify no latent drift. Follow the provider's instructions for other models |

**B2 and B3 both produce** `28_mapped.h5ad` and `28_transfer.csv`. Use `role` to distinguish query from reference, `X_scArches` for neighbors and `X_joint_umap` for display. The joint layout can move. Check vote support, distance and `Unknown` calls together. [Eight-plus-two example](docs/guide.md#new-query)

<a id="route-c-en"></a>

### C · Build a cross-species atlas from samples

**Start with human and mouse hematopoietic samples.** Run 01 → 02 → optional correction → 05 separately. For multiple studies, [combine checked files within each species](docs/atlas.md#prepare-05). Keep native expression and counts. All three methods can start here without A or B.

| Method and resources | Build in order | Output and next analysis |
|:---|:---|:---|
| **C1 · scVI**<br><sub>For expression or development, with an ortholog table</sub> | [26 Select one-to-one genes](notebooks/26_ortholog_mapping.ipynb) → check retention and missing markers → [27 Fit jointly](notebooks/27_atlas_integration.ipynb) | `27_atlas.h5ad`. [32 Compare donor profiles](notebooks/32_celltype_correspondence.ipynb) on shared counts → [34 Compare conserved and divergent gene programs](notebooks/34_conserved_gene_programs.ipynb) if stages match. Independently, [33 Align trajectories with DTW](notebooks/33_trajectory_alignment.ipynb) using shared expression |
| **C2 · SAMap**<br><sub>For many-to-many links, with Ensembl IDs and protein sequences</sub> | [29a Prepare counts and sequences](notebooks/29a_samap_prepare.ipynb) → [29b Reciprocal search](notebooks/29b_samap_homology.ipynb) → [29c Align cells](notebooks/29c_samap_alignment.ipynb) | View the graph in `29c_joint.h5ad`. Reuse a trusted `29c_alignment.pkl` for [29d Correspondence and label transfer](notebooks/29d_samap_transfer.ipynb), [29e Gene pairs](notebooks/29e_samap_gene_pairs.ipynb) or both |
| **C3 · SATURN**<br><sub>For macrogenes, with precomputed protein vectors, labels and CUDA</sub> | [30 Check vector coverage → train → export](notebooks/30_cross_species_saturn.ipynb) | `30_macrogenes.h5ad`. Use `X_SATURN` for neighbors, `X` for macrogene activities and 05 for RNA expression |

> [!WARNING]
> Steps 32 and 33 need human–mouse gene expression on matched features. Coordinates, graph edges and macrogenes cannot replace it. Step 34 reads `32_profiles.csv` and runs independently of 33.

<br>

<a id="evaluate-en"></a>

## ④ How reliable is the atlas?

[Notebook 31](notebooks/31_atlas_benchmark.ipynb) separates integration metrics from query validation. Other methods require checks specific to their outputs.

| Result | Evidence | When to investigate |
|:---|:---|:---|
| **A, B1, C1 joint space** | Within each species compare mixing and label separation in `31_scores.csv`, rare types in `31_preservation.csv` and held-out donor classification loss in `31_donor_alcs.csv` | Better mixing with collapsing classes suggests overcorrection. Mixing requires overlapping batches. Species mixing cannot establish correspondence |
| **B2, B3 predictions** | With independent truth use 31 for macro-F1, per-type recall and rejection. Otherwise inspect support, distance and rejection in `28_transfer.csv` alongside native markers | Distant cells can receive unanimous votes. Do not claim accuracy without truth |
| **C1 matches** | Check donor support, reciprocal matches and markers in 32, landmarks in 33 and donor trends in 34 | Retain weak matches as `Unmatched`. DTW can force a path despite conflicting landmarks |
| **C2 SAMap matches** | Compare both directions, total edge weight and rejections in 29d. Cross-check with 32 when possible and repeat across donors | One weak neighbor can dominate a vote. Two classifiers on one graph share evidence |
| **C3 SATURN matches** | Inspect `30_coverage.csv`, then review independent annotations, native markers and external data | Keep matches provisional when key proteins are missing or only training labels support them |

<sub>Find objects under `results/<step>/objects/`, tables under `tables/` and figures under `figures/`. Use separate project folders to prevent runs from overwriting one another.</sub>

<br>

## Results

### Cross-species comparisons

**Which cell populations correspond when the two atlases use different names?** In these embryonic atlases, SAMap linked the zebrafish dorsal organizer to the frog Spemann organizer. Follow the two lines from the zebrafish eye primordium to see how one population can have several candidate matches.

[![Selected zebrafish and frog matches. Zebrafish eye primordium links to both eye primordium and optic populations in the frog.](docs/gallery/samap_pairs_en.svg)](docs/figure_gallery.md#step-29d)

<sub>Each line marks a reported match. Color indicates whether the labels agree. All lines have the same width, regardless of score. Select the diagram for the pysc heatmap and published figures. Redrawn from [Tarashansky et al., eLife 2021](https://doi.org/10.7554/eLife.66747), [Supplementary file 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx), original mappings for [six zebrafish populations](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

### Results by route

| Route | Figures |
|:---|:---|
| **A2 → A3 · B1** | [Joint atlas](docs/figure_gallery.md#step-27) → [Integration checks](docs/figure_gallery.md#step-31) |
| **B2 · B3** | [Query mapping example](docs/figure_gallery.md#step-28) → [Validate with known truth](docs/figure_gallery.md#step-31) |
| **C1** | [Orthologs](docs/figure_gallery.md#step-26) → [Joint scVI](docs/figure_gallery.md#step-27) |
| **C1 · 32 → 34** | [Donor profiles](docs/figure_gallery.md#step-32) → [Optional stage contrasts](docs/figure_gallery.md#step-34) |
| **C1 · 33** | [Trajectory alignment](docs/figure_gallery.md#step-33) |
| **C2** | [Proteins](docs/figure_gallery.md#step-29a) → [Reciprocal hits](docs/figure_gallery.md#step-29b) → [Joint atlas](docs/figure_gallery.md#step-29c) → [Label transfer](docs/figure_gallery.md#step-29d) or [Gene pairs](docs/figure_gallery.md#step-29e) |
| **C3** | [SATURN figures](docs/figure_gallery.md#step-30) |

<br>

<div align="center">

[Figure gallery](docs/figure_gallery.md)　·　[Hematopoiesis example](docs/atlas.md)　·　[SAMap walkthrough](docs/samap.md)　·　[User guide](docs/guide.md)

<sub>Curated by Yueling Peng　·　<a href="docs/atlas_sources.md">Sources</a>　·　<a href="docs/gallery/SOURCES.tsv">Figure credits</a>　·　<a href="README.md">简体中文</a></sub>

</div>
