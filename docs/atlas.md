# 从胚胎造血图谱到查询映射 / Embryonic hematopoiesis atlas

[图谱分析结果图集](figure_gallery.zh-CN.md) · [Figure gallery](figure_gallery.md)

从 10x 和样本表开始，按研究分别做 01 → 02 → 可选 03 或 04 → 05。然后选择 [A 同物种建图](../README.md#route-a-zh)、[B 接入公共图谱](../README.md#resume-zh) 或 [C 跨物种建图](../README.md#route-c-zh)。[评估结果](../README.md#evaluate-zh) · [核对已有对象](guide.zh-CN.md#inspect) · [论文和代码核对记录](atlas_sources.md)

Start from counts and metadata, then choose [A for one species](../README.en.md#route-a-en), [B for a public reference](../README.en.md#resume-en) or [C for multiple species](../README.en.md#route-c-en). [Check results](../README.en.md#evaluate-en) or [inspect a saved object](guide.md#inspect). Examples use synthetic test data.

<a id="prepare-05"></a>

## 1 · 独立准备数据 / Prepare each study independently

For new studies run 01 → 02 → optional 03/04 → 05 in separate project folders for each study. Check doublets, mitochondrial conventions, tissue and stage coverage, maternal contamination where relevant, and markers in each donor. Keep original files. Use the same tissue and comparable lineage for 32–34. Merge technical lanes for the same donor before counting replicates. Save a manifest with source accession, assembly, processing version, donor, sample and assay. Use these fields in each 05 file.

|位置 / Field|约定 / Contract|
|---|---|
|X, layers|Native full-gene log1p after 10k normalization, matching log1p layer and untransformed nonnegative integer counts in counts. No raw or scaled X.|
|var|Unique gene symbols as index, ensembl_id from the original feature annotation. Resolve duplicate IDs upstream using raw features.|
|obs|Unique cell IDs within file. Use species (human, mouse), donor, sample, study, tissue, stage, platform, tech_batch and cell_type. Prefix donor IDs across unrelated studies. Reuse an ID for the same biological donor. Use Unknown for unlabeled queries.|
|data/orthologs.tsv|Tab-separated human, mouse, relation, release. Export Ensembl Compara human and mouse stable gene IDs and orthology type from the same archive, e.g. release 112, GRCh38 and GRCm39. Keep competing edges. Save archive URL, export date and exact filters with the table.|

### 05 → A1 / C · 恢复基因注释 / Restore feature IDs

在 01 前核对每个 10x 目录的特征定义。01 按基因名合并，可能只保留共同基因并丢弃特征列。下例使用同一研究的原始特征表，前两列是 Ensembl ID 和唯一基因名。只适用于已确认各样本的符号与 ID 一一对应的情况。若存在重复符号、自动添加的后缀或不同版本的映射冲突，先用原始基因 ID 核对计数。不能猜测 ID 或把未测基因补零。
Before 01, check each 10x feature table. The merge can drop feature columns and nonshared genes. Use the example only when all samples share an unambiguous ID-to-symbol mapping. Resolve duplicate symbols, automatic suffixes and version conflicts against the original counts first.

```python
# Step: Verify study metadata and count availability
# Input: one study's step 05 object
# Output: native data ready for gene annotation
import anndata as ad
import pandas as pd

native = ad.read_h5ad("results/05_annotate/objects/05_annotated.h5ad")
fields = ["species", "donor", "sample", "stage", "tissue", "study", "platform", "tech_batch", "cell_type"]
if native.obs[fields].isna().any().any() or "counts" not in native.layers:
    raise ValueError("Check sample metadata, annotation and raw counts")
```

新样本没有标签时，将其明确记为 `Unknown`。Use `Unknown` explicitly for unlabeled queries.

```python
# Step: Recover stable gene IDs by exact symbol and save a separate study file
# Input: matched 10x features.tsv.gz with ID and symbol in columns 1 and 2
# Output: data/ys_a.h5ad with ensembl_id, preserving the original 05
features = pd.read_csv("data/raw/S1/features.tsv.gz", sep="\t", header=None, usecols=[0, 1], dtype=str, keep_default_na=False)
ids = features.set_index(1, verify_integrity=True)[0].reindex(native.var_names)
if ids.isna().any() or not ids.is_unique:
    raise ValueError("Check gene identifiers against the count matrix")
native.var["ensembl_id"] = ids
native.write("data/ys_a.h5ad")
```

换成第二项研究的特征表和输出名 `data/ys_b.h5ad` 再做一次。若 05 已有核实过的 ID，直接沿用。
Repeat for the second study using its own feature table and a distinct output name. Skip restoration if the IDs are already verified.

### A2 · 从两份 05 开始 / Start 27 with two studies

在 27 的参数块替换以下三项，按实际术语和批次更新。27 默认输入指向 26，单物种需切换为原物种数据。
Replace these settings in 27, adapting aliases and batches. The defaults point to the output of 26.

```python
# Step: Configure a human-only atlas in the setup cell of 27
# Input: two annotated studies on identical genes and reviewed synonyms
# Output: paths, label mapping and technical batch key for 27
FILES = ["data/ys_a.h5ad", "data/ys_b.h5ad"]
LABELS = {"Ery": "Erythroid"}
BATCH = "tech_batch"
```

运行 27 得到联合图谱，接 [31 的整合部分](../notebooks/31_atlas_benchmark.ipynb)。保存的 `27_model/` 使用全体供体。如果目标是独立标签预测，请另走 B2 或 B3。
Run 27, then the integration section of 31. The 27 model sees all donors. For independent prediction, use B2 or B3.

<a id="read-31"></a>

### A3 · 读懂 31 的分数 / Read the scores from 31

下面是一次教学测试。用 [模拟数据](../tests/make_atlas_data.py) 中 human1、human2 和 human3 的 180 个细胞，按研究分为两份 05 格式文件。27 使用上面的参数、种子 42 和 2 个训练轮次。31 只运行整合评估部分。这里的轮次用于检查流程，实际训练需检查收敛。
This smoke test split 180 simulated cells from human1–human3 by study, used the settings above with seed 42 and two epochs in 27, then ran only the integration blocks of 31. These values illustrate interpretation. Check convergence in an actual study.

| 指标 / Metric | PCA | scVI | 这一次怎么看 / Interpretation |
|---|---:|---:|---|
| 标签分离 / Label separation | 0.520 | 0.570 | 已标注的两类细胞更容易分开。The two labels separate better. |
| 同类细胞内批次混合 / Within-label mixing | 0.979 | 0.964 | 混合略降，不能宣称批次影响更小。Mixing fell slightly. |
| 按供体留出分类 / Donor-fold accuracy | 0.911 | 0.928 | 分类略有改善。The classifier improved slightly. |

本例两类各有 90 个细胞，没有测试稀有群。`27_design.csv` 显示晚期细胞只来自批次 A，无法据此判断晚期细胞的跨批次混合。两套表示都见过全部细胞，分类器才按供体留出。因此这些分数不足以证明新供体映射准确。真实数据先核对 `31_preservation.csv` 中各类的数量和分离度，再结合标志基因决定是否保留校正。
Each class had 90 cells, so this test says little about rare populations. Late cells occurred only in batch A, so the design cannot assess mixing at that stage. Both representations saw all cells. Only the classifier held out donors. To evaluate transfer, exclude new donors from reference training and use independent labels. Check per-class support and separation in `31_preservation.csv` alongside native markers.

### C · 每物种一份输入 / Prepare one native file per species

同一物种只有一份研究时，将其 05 复制为相应的 `data/human.h5ad` 或 `data/mouse.h5ad`。每个研究单独质控和注释。保留物种原始阶段名称、组织、技术批次和供体身份。把研究原标签放入 cell_type，修改 27 的 LABELS 字典统一同义词。不同研究同名异义时先给标签加研究前缀。不要合并有生物意义的早期与晚期状态。各物种内多份 05 文件若特征完全一致，可用下例按物种合并。缺失的测量不能用零替代。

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

For a single study per species, copy its 05 file to `data/human.h5ad` or `data/mouse.h5ad` directly. For multiple studies, repeat the merge for mouse. Store the originals separately. Use separate working directories for each experiment because rerunning steps can replace results. Copy both helpers and the selected notebooks to the working directory. Scripts can also run from the project root using the repository's templates path.

<a id="saved-reference"></a>

### B3 · 直接映射到已发布的参考 / Map onto a released reference

假设另一团队已经用 28 建好人类参考，你只想投影一批新供体。向对方获取可信的 `28_reference/`（含模型和参考 AnnData）、同一细胞顺序的 `28_reference.npy`、标签和训练环境。核对物种、基因定义、细胞 ID 和批次含义。此例只适用与 28 一致的 scVI 模型和数据约定。其他公共模型应使用发布者的查询流程。只有 counts 与注释走 B1 或 B2。只有 UMAP 或坐标无法执行这三种操作。

**Example.** A collaborator releases a human reference trained with 28. Obtain the trusted model with its saved AnnData, ordered latent coordinates, labels and matching software environment. Verify species, gene IDs, cell order and batch conventions. Use the provider's loader for other architectures. With annotated counts alone use B1 or B2. A plot or coordinates alone cannot support these routes.

在独立新项目的 `sc-scvi` 环境复制 [28](../notebooks/28_reference_mapping_scarches.ipynb)。保留导入和参数块，删去未用的 `INPUT`、`REFERENCE`、`HOLDOUT` 和 `EPOCHS`，保留 `QUERY_EPOCHS`。用以下三块替换 “Exclude query donors before registration” 和 “Fit only the reference with covariate injection”。不要覆盖原模型。
In a fresh project, copy notebook 28 and keep its setup cell, removing the unused `INPUT`, `REFERENCE`, `HOLDOUT` and `EPOCHS` settings. Keep `QUERY_EPOCHS`. Replace the split and reference fitting cells with these three blocks.

```python
# Step: Load the frozen reference in its original cell order
# Input: trusted step 28 model with AnnData and saved coordinates
# Output: model, ref and verified reference coordinates
MODEL = "data/28_reference"
COORDS = "data/28_reference.npy"
QUERY = "data/query.h5ad"
model = scvi.model.SCVI.load(MODEL)
ref = model.adata
fixed = np.load(COORDS)
np.testing.assert_allclose(fixed, model.get_latent_representation(), atol=1e-5)
```

初始坐标不一致时先核对版本和参考文件。Resolve any discrepancy before adapting the query.

```python
# Step: Check independent donors and a fully measured reference panel
# Input: native query with the 05 fields, ref with the 28 fields
# Output: query in reference gene order
query = ad.read_h5ad(QUERY)
if set(query.obs.donor) & set(ref.obs.donor) or set(query.obs.species) != set(ref.obs.species):
    raise ValueError("Check donor overlap and species")
if not query.var_names.is_unique or not ref.var_names.isin(query.var_names).all():
    raise ValueError("Resolve duplicate or unmeasured reference genes")
query = query[:, ref.var_names].copy()
```

保留原始全基因文件检查 marker。Keep the native file for marker review.

```python
# Step: Prepare query metadata without using query labels for training
# Input: query counts, technical batches and independent labels or Unknown
# Output: distinct query IDs, batch and label for the rest of 28
query.obs_names = "new:" + query.obs_names
if not query.obs_names.is_unique or len(query.obs_names.intersection(ref.obs_names)):
    raise ValueError("Resolve cell ID collisions")
query.obs["batch"] = query.obs.tech_batch.astype(str)
query.obs["label"] = query.obs.cell_type.astype(str)
```

接着从 **Register new batches and restore feature order** 运行到末尾。28 只适配查询，再次检查参考潜在坐标，输出 `28_mapped.h5ad`、`28_transfer.csv` 和独立的 `28_adapted/`。若参考漂移，停止解读。按 `role` 区分细胞，联合 UMAP 会重排。新样本无标签时用 `Unknown`，有独立真值时先统一标签词表，再用 31 的验证块。
Resume at **Register new batches and restore feature order**. The remaining cells adapt the query, check latent drift and save the joint object, predictions and adapted model separately. Stop if reference coordinates drift. The joint UMAP can move. Use `Unknown` for unlabeled cells and harmonize independent truth before the validation block in 31.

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
