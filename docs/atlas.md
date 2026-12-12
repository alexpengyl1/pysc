# 从胚胎造血图谱到查询映射 / Embryonic hematopoiesis atlas

[图谱分析结果图集](figure_gallery.zh-CN.md) · [Figure gallery](figure_gallery.md)

**已有数据先选起点。** [核对已有对象](guide.zh-CN.md#inspect)。用 27 建联合图谱，用 28 留出查询供体后重训参考。已有 27 的人鼠共享基因对象时，按问题直接选 32 或 33。若要研究多对多同源关系，从原物种 05 开始 29a。30 使用蛋白向量。26 只用于一对一分支，也可作为其他路线的可选对照。[论文和代码核对记录](atlas_sources.md)

**Start from saved data.** [Check the available fields](guide.md#inspect). Fit a joint atlas with 27 or hold out queries and refit the reference with 28. With a shared human–mouse 27 object, choose 32 or 33 directly. For many-to-many links or protein embeddings, start 29a or 30 from native 05 files. Step 26 is optional for these two routes. Examples use synthetic test data.

## 1 · 独立准备数据 / Prepare each study independently

For new studies run 01 → 02 → optional 03/04 → 05 in separate project folders for each study. Check doublets, mitochondrial conventions, tissue and stage coverage, maternal contamination where relevant, and markers in each donor. Keep original files. Use the same tissue and comparable lineage for 32–34. Merge technical lanes for the same donor before counting replicates. Save a manifest with source accession, assembly, processing version, donor, sample and assay. Use these fields in each 05 file.

|位置 / Field|约定 / Contract|
|---|---|
|X, layers|Native full-gene log1p after 10k normalization, matching log1p layer and untransformed nonnegative integer counts in counts. No raw or scaled X.|
|var|Unique gene symbols as index, ensembl_id from the original feature annotation. Resolve duplicate IDs upstream using raw features.|
|obs|Unique cell IDs within file. Use species (human, mouse), donor, sample, study, tissue, stage, platform, tech_batch and cell_type. Prefix donor IDs across unrelated studies. Reuse an ID for the same biological donor. Use Unknown for unlabeled queries.|
|data/orthologs.tsv|Tab-separated human, mouse, relation, release. Export Ensembl Compara human and mouse stable gene IDs and orthology type from the same archive, e.g. release 112, GRCh38 and GRCm39. Keep competing edges. Save archive URL, export date and exact filters with the table.|

每个研究单独质控和注释。保留物种原始阶段名称、组织、技术批次和供体身份。把研究原标签放入 cell_type，修改 27 的 LABELS 字典统一同义词。不同研究同名异义时先给标签加研究前缀。不要合并有生物意义的早期与晚期状态。各物种内多份 05 文件若特征完全一致，可用下例按物种合并。缺失的测量不能用零替代。

```python
# Step: combine studies assayed on identical native features
# Input: two independently annotated human files with matching gene IDs
# Output: data/human.h5ad, retaining both study labels
import anndata as ad
studies = [ad.read_h5ad(path) for path in ["data/ys_a.h5ad", "data/ys_b.h5ad"]]
assert studies[0].var.ensembl_id.equals(studies[1].var.ensembl_id)
human = ad.concat(studies, merge="same", index_unique=":")
human.write("data/human.h5ad")
```

Repeat for mouse. Store the originals separately. Use separate working directories for each experiment because rerunning steps can replace results. Copy both helpers and the selected notebooks to the working directory. Scripts can also run from the project root using the repository's templates path.

## 2 · 实例 / Worked decisions

1. **26** — 人鼠各自的 05 文件 → 共享基因子集。Check pairs and retention CSVs. Identical edges collapse, conflicting partners are excluded on both sides. A marker absent after filtering may be present in native expression. If erythroid markers disappear, inspect the native matrices and test 29 or 30 before concluding divergence.
2. **27** — 同物种直接把 FILES 换成两份或多份同特征的 05 文件。跨物种用 26 的两个输出。Review design.csv before training. If all early cells used one chemistry and late cells another, no correction can distinguish age from chemistry. Obtain overlapping strata or analyze separately. Compare the uncorrected 30-PC baseline with count-based scVI. Keep species and stage out of BATCH. Check the original markers when a rare population collapses. For a Harmony sensitivity analysis use 03 on the same features and technical grouping.
3. **28** — 人类卵黄囊参考与 iPSC 查询。For a human-only run set 27 FILES to the two human studies plus a human iPSC 05 file on the same features. Use, for example, HOLDOUT = ["YS_D04", "iPSC_line1", "iPSC_line2"] with all culture donors included. Keep known donor truth for validation, set culture cell_type to Unknown. 28 discards the exploratory representation and trains on remaining human donors. To map mouse, rerun with 26 subsets and hold out the human validation donor. All mouse cells become query. Keep cultures in a separate experiment for final evaluation. Reference genes must already be measured in the query. No marker-based selection using query truth.
4. **解读映射 / Read the transfer** — Set reference labels to independently curated early and definitive-like HSPC states if supported. Check the 28 transfer CSV by culture day and line. High agreement but unusually long distance suggests extrapolation. Examine native marker combinations, alternative neighbors and the Unknown fraction. A joint UMAP can move reference points in two dimensions. Compare fixed latent coordinates instead. 原始型或定型造血的转录相似性不能证明谱系来源。培养天数、人胚周龄和小鼠胚龄没有直接换算关系。
5. **31** — 对照每个物种内部的技术混合和标签分离。If batch silhouette improves while rare-class separation falls and donor ALCS increases, inspect the class in raw data before retaining the correction. Require at least two donors and multiple classes in each training fold, with technical overlap within labels. Macro-F1 weights observed true classes equally. Read class support, recall and rejection alongside it. Do not tune on the final holdout. The PCA/scVI comparison is transductive. Only 28 excludes query donors during reference training.
6. **32** — 筛选组织后按独立发育标志设定 WINDOW。For example, define an early window in both species using the emergence of the same erythroid state and morphology. Retain the original metadata and document the choice. Counts are summed by donor within label and stage, converted to log2(CPM + 1), then averaged across donors. Compare Spearman ranks and positive marker contrasts. Require two supported types per species for interpretable marker contrasts. Unmatched covers weak, tied and asymmetric matches. It does not imply absence.
7. **33** — 从 27 选取对应谱系，按物种分别选根和终点。Use marker evidence from 11 and optionally fate checks from 14. Replace ROOT and END with actual indexed cell IDs including file suffixes. Inspect stage by bin and repeat with different donors, roots and bin counts. A path from (2, 3) to (2, 4) spans two mouse bins for one human bin. This does not estimate relative clock speed. Reject the alignment if landmarks disagree or the lineage branches.
8. **34** — 用 32 的供体表达比较各物种内晚期减早期的变化。Choose PROGRAM before examining outcomes and confirm IDs survived 26. Inspect program.csv across donors and effects.csv across genes. Same-sign changes above the threshold suggest a shared response. A candidate in one species may reflect power or composition. For inference use replicated counts, library offsets, covariates and a species × stage interaction with multiplicity control. Never infer conservation from UMAP overlap.

**教学参数 / Starting values.** Edit the uppercase block. Seed 42 fixes stochastic choices where supported. The 100/50 epoch budgets allow more training for the core than adaptation. Check convergence before extending them. K=15 smooths individual neighbors, MIN_VOTE=0.7 requires 11 agreeing votes. Calibrate on a separate validation donor, including a withheld class. MIN_CELLS=10 follows pysc, MIN_DONORS=2 is a minimal descriptive screen. MIN_R=0.5 and TOP=20 limit weak matches and marker list length. Ten quantile bins and 100 waypoints suit the small demo. MIN_EFFECT=0.5 is a log-scale screen. None is a validated biological cutoff.

## 3 · 环境与运行 / Commands

From the repository root, use a fresh project for real data. The commands below assume the data folder is here and no previous results need preserving. Install Jupyter, nbclient and nbformat in the runner environment. Use the existing sc-core and sc-scvi YAMLs plus sc-atlas for 33. Python 3.10, Scanpy 1.11.5, AnnData 0.11.4, scvi-tools 1.3.3 and scib-metrics 0.5.6 were used in local smoke tests. The original course YAMLs have different pins.

```bash
# Step: create and register the environments
# Input: envs/*.yml for environments not already installed
# Output: matching Jupyter kernels
for env in sc-core sc-scvi sc-atlas; do
    conda env create -f "envs/$env.yml"
    conda run -n "$env" python -m ipykernel install --user --name "$env"
    conda run -n "$env" python templates/00_check_env.py "$env"
done

# Step: run the synthetic workflow in fresh kernels
# Input: tests/make_atlas_data.py, no downloaded study data
# Output: tests/test_report.md and tests/test_project/
python tests/run_all_tests.py 26 27 28 29 30 31 32 33 34

# Step: run a human and mouse analysis after editing the parameter blocks
# Input: prepared files under data/
# Output: results/<step>/{figures,tables,objects,logs} and README.md
conda run -n sc-core python templates/26_ortholog_mapping.py
conda run -n sc-scvi python templates/27_atlas_integration.py
conda run -n sc-scvi python templates/28_reference_mapping_scarches.py
conda run -n sc-scvi python templates/31_atlas_benchmark.py
conda run -n sc-core python templates/32_celltype_correspondence.py
conda run -n sc-atlas python templates/33_trajectory_alignment.py
conda run -n sc-core python templates/34_conserved_gene_programs.py
```

The test project is disposable. The fixture rewrites its data/human.h5ad, mouse.h5ad and orthologs.tsv. The seeded fixture has 240 cells per species, 43 native genes, 40 shared pairs and an unseen mouse state. Tests use two epochs and unanimity to exercise rejection. Run 26–34 together for the final contract check. Compare 28_reference.npy across two runs on the same hardware for numerical reproducibility. This checks execution and data integrity only.

## 4 · 可选路线 / External inputs

**29a–e** — Follow the [SAMap guide](samap.md) for automatic Ensembl retrieval, identifier checks, checkpoint reuse, label transfer and candidate gene pairs.

**Legacy 29** — Use matched release FASTA files data/proteins/hs.fa and mm.fa, one sequence per gene with unversioned Ensembl ID as the first token. Run in a new directory so BLAST cannot reuse older indexes. The upstream script uses eight threads by default. Check both hit tables and ID overlap. Linux with BLAST+ and a C++ compiler is the preferred target. On macOS check BLAST availability for the architecture first.

**30** — Use a Linux NVIDIA node with working CUDA. Provide trusted data/embeddings/human.pt and mouse.pt dictionaries from symbols to equal-width tensors. Supply provenance.csv with species, model, layer, pooling, proteome_release, source_url and sha256. Verify checksums and review coverage before training. Use the same encoder throughout. Avoid case collisions and confirm sufficient genes for the upstream 2,000 macrogenes. The external program writes its own intermediate files inside 30_training. Start a fresh run directory each time. Never feed its outputs to RNA differential expression.

```bash
# Step: install SAMap and stage its matching search script
# Input: native files plus two proteomes
# Output: SAMap correspondence matrix and heatmap
conda env create -f envs/sc-samap.yml
git clone https://github.com/atarashansky/SAMap.git tools/SAMap
git -C tools/SAMap checkout 8ffeaec17d738477d4a6302045098943a2726be7
conda run -n sc-samap python templates/29_cross_species_samap.py

# Step: run SATURN on a GPU node
# Input: native files plus protein vectors and provenance
# Output: distinct macrogene object and latent coordinates
conda env create -f envs/sc-saturn.yml
git clone https://github.com/snap-stanford/SATURN.git tools/SATURN
git -C tools/SATURN checkout 6906abf23728aa8ebf400cedf4ce38e4821a0a49
conda run -n sc-saturn python templates/30_cross_species_saturn.py
```

For clean-kernel external tests use a separate project with the above data, tools, helpers and matching kernels. Run each notebook with Jupyter from that project. For the optional runner entries 29 and 30, put native inputs under tests/test_project/data/external/ and stage the corresponding tools and assets relative to tests/test_project/. Register the two kernels first. The modular SAMap workflow has a synthetic test with real BLAST searches. Human–mouse biological validation and SATURN training remain outstanding.
