<p align="center">
  <a href="#分析流程"><strong>中文</strong></a>　 · 　<a href="#workflow"><strong>English</strong></a>　 · 　<a href="notebooks">Notebooks</a>　 · 　<a href="templates">Python</a>　 · 　<a href="SKILL.md">Skill</a>
</p>

<a href="docs/guide.zh-CN.md"><img src="docs/cover.svg" width="100%" alt="pysc · Python workflows for cell atlases · scArches UMAP of 480 simulated cells"></a>

<a id="中文"></a>

## 分析流程

**从单个样本到跨物种图谱。** pysc 将单细胞分析拆成独立的 Notebook 和 Python 脚本。每一步都写明读入什么、生成什么，以及怎样判断结果是否可信。

[快速开始](docs/guide.zh-CN.md#快速开始)　 · 　[全部步骤](docs/guide.zh-CN.md#步骤总表)　 · 　[思维导图](docs/workflow_zh.svg)　 · 　[安装 Skill](docs/guide.zh-CN.md#skill-zh)

### 我该走哪条路线？

**先看手里的数据，再看你要回答的问题。** A、B、C 是三个入口，选一个就能开始。只有 10x 计数时，先完成[基础处理](#start-zh)。

| 假设你有 | 你想知道 | 从这里开始 |
|---|---|---|
| 已整合、已注释的病例和对照样本 | 哪些细胞变多了？同类细胞里哪些基因变了？ | [A · 单物种分析](#route-a-zh) → A2 或 A3 |
| 多个研究各自注释好的人类数据 | 能否放进同一张图谱，再检查稀有群有没有保留？ | [A8 联合建图](#route-a-zh) → [B1 评估](#resume-zh) |
| 同一对象中有人类参考与待注释的 iPSC 计数，可重训参考 | iPSC 最像参考中的哪类细胞？ | [B · 参考映射](#resume-zh) → B2 |
| 已经对齐到同源基因的人鼠联合图谱 | 哪些细胞表达相似？发育顺序是否一致？ | [B · 图谱比较](#resume-zh) → B3 或 B4 |
| 人和小鼠各有一份独立图谱 | 怎样建立跨物种对应关系？ | [C · 跨物种整合](#route-c-zh) → 选 C1、C2 或 C3 |

**从左向右读图。** 曲线分叉表示按需选择，同级编号不用依次跑。箭头表示先后顺序。例如选 SAMap 后，先做 C2.1 → C2.2 → C2.3。已有 C2.3 模型，直接选 C2.4a、C2.4b 或两者。[检查自己的 H5AD](docs/guide.zh-CN.md#inspect)

[![单细胞分析思维导图。A 按研究问题选单物种分析，B 复用已有图谱，C 按同源表、蛋白序列或向量选跨物种方法](docs/workflow_zh.svg)](docs/workflow_zh.svg)

[基础处理](#start-zh)　 · 　[A　单物种分析](#route-a-zh)　 · 　[B　复用图谱](#resume-zh)　 · 　[C　跨物种建图](#route-c-zh)

<a id="start-zh"></a>

### 第一次分析

1. [读取样本](notebooks/01_read_data.ipynb) → 合并 10x 计数和样本信息。
2. [质控与聚类](notebooks/02_qc_cluster.ipynb) → 检查每个样本的质量、双细胞和细胞簇。
3. **判断是否校正批次** → 保留原结果，或选 [Harmony / BBKNN](notebooks/03_integrate_harmony_bbknn.ipynb) 或 [scVI](notebooks/04_integrate_scvi.ipynb)。
4. [注释细胞类型](notebooks/05_annotate.ipynb) → 用标志基因核对标签，保存 `05_annotated.h5ad`。

第 4 步的 `IN_FILE` 指向实际采用的文件。未校正用 `02_processed.h5ad`，Harmony 或 BBKNN 用 `03_integrated.h5ad`，scVI 用 `04_scvi.h5ad`。

<a id="route-a-zh"></a>

### A · 在同一物种内分析

**已有多个样本，也可以只走 A。** 例如 8 名供体已在同一份 H5AD 中完成注释，只比较病例和对照，直接选 A2 或 A3。仅有聚类时先做 A1。只有希望不同研究共同定义细胞群时才选 A8。

| 路线 | 适用条件与目标 | 按箭头操作 |
|---|---|---|
| **A1** | 只有细胞簇，想确定细胞身份 | 核对标志基因 → [注释细胞](notebooks/05_annotate.ipynb) |
| **A2** | 有样本分组，想比较组成 | [按样本计数](notebooks/06_composition_sccoda.ipynb) → 比较各类细胞比例 |
| **A3** | 有条件标签，想比较同类细胞的表达 | 选定细胞类型 → [探索差异基因和通路](notebooks/07_de_gsea_gseapy.ipynb) |
| **A4** | 有原始计数、注释和调控数据库，想找调控因子 | [A4.1 导出](notebooks/08a_export_for_scenic.ipynb) → [A4.2 推断调控关系](notebooks/08b_pyscenic.ipynb) → [A4.3 画活性图](notebooks/08c_scenic_plot.ipynb) |
| **A5** | 有表达和标签，想找细胞通讯候选 | [A5a CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) 或 [A5b LIANA](notebooks/10_ccc_liana.ipynb) → 筛选配体与受体 |
| **A6** | 已选谱系和起点，想推断分化顺序 | [A6.1 计算拟时序](notebooks/11_trajectory_palantir.ipynb) → [A6.2 可选命运分析](notebooks/14_fate_cellrank.ipynb) |
| **A7** | 另有剪接和未剪接计数，想估计变化方向 | [A7.1 估计 RNA 速度](notebooks/13_velocity_scvelo.ipynb) → [A7.2 可选速度核命运分析](notebooks/14_fate_cellrank.ipynb) |
| **A8** | 多个研究基因集一致，有原始计数，想联合建图 | A8.1 核对基因和批次 → [A8.2 联合训练 scVI](notebooks/27_atlas_integration.ipynb) → 可接 B1 |
| **A9** | 有原始计数，想找共表达模块 | 选定一种细胞 → [Hotspot 共表达分析](notebooks/19_modules_hotspot.ipynb) |

A3 的逐细胞检验用于探索。正式比较条件时，以独立供体为重复。

<a id="resume-zh"></a>

### B · 复用已有图谱

**先确定要复用的是坐标、模型，还是表达矩阵。** B1 检查整合，B2 用参考预测标签。B3 和 B4 只适用于已对齐同源基因的人鼠表达数据，两者可独立运行。

| 路线 | 适用条件与目标 | 按箭头操作 |
|---|---|---|
| **B1** | 有 PCA、scVI 坐标和供体标签，想检查整合质量 | [对比校正前后](notebooks/31_atlas_benchmark.ipynb) → 检查批次混合与稀有群保留 |
| **B2** | 图谱已包含待查询供体，想给它们注释 | [B2.1 留出供体，重训参考并映射](notebooks/28_reference_mapping_scarches.ipynb) → [B2.2 有独立真值才验证](notebooks/31_atlas_benchmark.ipynb) |
| **B3** | 有供体、阶段和共享基因计数，想比较表达 | [B3.1 按供体汇总，比较细胞群](notebooks/32_celltype_correspondence.ipynb) → [B3.2 有早晚阶段再比较变化](notebooks/34_conserved_gene_programs.ipynb) |
| **B4** | 有同一谱系的表达与起止细胞，想比较顺序 | [B4.1 分物种计算拟时序](notebooks/33_trajectory_alignment.ipynb) → B4.2 用 DTW 对齐轨迹 |

**从中途接着做。** 有 `28_transfer.csv` 和独立标签，直接做 B2.2。有 `32_profiles.csv` 和可比的早晚阶段，直接做 B3.2。B1 与 B2.2 用同一本评估 Notebook 的不同小节。只有 UMAP 图片时，先找回原始表达或模型。

**如果新供体还没进入图谱**，先决定能否重训参考。允许重训时，准备包含参考和查询的联合对象再走 B2。若必须保持旧模型不动，当前 B2 模板无法直接追加样本。[查看 8 名老供体与 2 名新供体的例子](docs/guide.zh-CN.md#new-query)

<a id="route-c-zh"></a>

### C · 在两个物种间建立对应关系

**人和小鼠各有一份已注释的图谱。** 保留各自的全基因表达和原始计数。分别训练的 scVI 坐标不能直接拼接。根据可用的基因或蛋白信息选一条路线。

| 路线 | 适用条件与目标 | 按箭头操作 |
|---|---|---|
| **C1 · scVI** | 有一对一同源表，想比较表达或发育 | [C1.1 筛一对一同源基因](notebooks/26_ortholog_mapping.ipynb) → [C1.2 联合建图](notebooks/27_atlas_integration.ipynb) → B3 比表达或 B4 比轨迹 |
| **C2 · SAMap** | 有 Ensembl ID 和蛋白序列，想保留多对多关系 | [C2.1 准备序列和计数](notebooks/29a_samap_prepare.ipynb) → [C2.2 双向比对](notebooks/29b_samap_homology.ipynb) → [C2.3 对齐细胞](notebooks/29c_samap_alignment.ipynb) |
| **C3 · SATURN** | 有预计算蛋白向量、细胞标签和 CUDA，想比较宏基因 | C3.1 核对向量覆盖率 → [C3.2 训练 SATURN](notebooks/30_cross_species_saturn.ipynb) → C3.3 读取宏基因活性和坐标 |

**已有 SAMap 模型？** 直接复用可信来源的 `29c_alignment.pkl`，可任选一项或两项。

- [C2.4a 标签转移](notebooks/29d_samap_transfer.ipynb)　有可信参考标签 → 汇总邻居权重 → 查看对应分数与预测。
- [C2.4b 基因对分析](notebooks/29e_samap_gene_pairs.ipynb)　两侧都有注释 → 选一对细胞群 → 比较序列和表达排名。

只看 SAMap 联合图可打开 `29c_joint.h5ad`。C3.1–C3.3 在同一本 Notebook 中，需自备蛋白向量。用 `X_SATURN` 看细胞分布，`X` 查看宏基因活性。若想做 B3 或 B4，需另备共享基因表达矩阵。

### 跨物种比较

**两个物种用不同的名字标注细胞，怎么找出对应关系？**

在斑马鱼和热带爪蟾的胚胎图谱中，SAMap 将斑马鱼的背侧组织者与爪蟾的斯佩曼组织者联系起来。再看眼原基，它在另一物种中有两个候选伙伴。

[![斑马鱼与热带爪蟾的细胞群对应关系。眼原基同时连到眼原基和 Optic。](docs/gallery/samap_pairs_zh.svg)](docs/figure_gallery.zh-CN.md#step-29d)

每条线表示论文报告的一对候选匹配。颜色只区分名称是否相同，线宽不表示匹配强度。点图查看 pysc 的分数热图和论文原图。

<sub>据 [Tarashansky 等，eLife 2021](https://doi.org/10.7554/eLife.66747) [补充表 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx) 的原始映射重绘，选取 [6 个斑马鱼细胞群](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

#### 按路线看结果图

- **B1**　[整合评估](docs/figure_gallery.zh-CN.md#step-31)
- **B2**　[留出映射](docs/figure_gallery.zh-CN.md#step-28) → [有真值时验证](docs/figure_gallery.zh-CN.md#step-31)
- **B3**　[供体表达](docs/figure_gallery.zh-CN.md#step-32) → [可选阶段变化](docs/figure_gallery.zh-CN.md#step-34)
- **B4**　[发育轨迹对齐](docs/figure_gallery.zh-CN.md#step-33)
- **C1**　[同源基因](docs/figure_gallery.zh-CN.md#step-26) → [scVI 整合](docs/figure_gallery.zh-CN.md#step-27)
- **C2**　[蛋白序列](docs/figure_gallery.zh-CN.md#step-29a) → [双向比对](docs/figure_gallery.zh-CN.md#step-29b) → [联合图谱](docs/figure_gallery.zh-CN.md#step-29c) → [标签转移](docs/figure_gallery.zh-CN.md#step-29d) 或 [基因对](docs/figure_gallery.zh-CN.md#step-29e)
- **C3**　[SATURN 论文图](docs/figure_gallery.zh-CN.md#step-30)

[完整图集](docs/figure_gallery.zh-CN.md)　 · 　[人鼠造血实例](docs/atlas.md)　 · 　[SAMap 指南](docs/samap.md)　 · 　[使用手册](docs/guide.zh-CN.md)

---

<a id="english"></a>

## Workflow

**From one sample to a cross-species atlas.** Each pysc notebook and Python script describes its inputs, the files it produces and what to check before using the results.

[Quick start](docs/guide.md#quick-start) · [All steps](docs/guide.md#steps) · [Mind map](docs/workflow_en.svg) · [Install the skill](docs/guide.md#skill-en)

### Where should I start?

**Match your data to your question.** A, B and C are alternative entry points. If you have raw 10x counts, start with [preprocessing](#start-en).

| Suppose you have | What do you want to know? | Start here |
|---|---|---|
| Annotated cases and controls integrated together | Which populations expanded? What changed within a type? | [A · One species](#route-a-en) → A2 or A3 |
| Separate annotated human studies | Can I build a shared atlas and check rare populations? | [A8 Joint fit](#route-a-en) → [B1 Evaluation](#resume-en) |
| Human reference and iPSC counts in one object, with refitting allowed | Which reference types resemble the iPSCs? | [B · Reference mapping](#resume-en) → B2 |
| A joint human–mouse atlas on matching orthologs | Which populations or developmental trajectories correspond? | [B · Atlas comparisons](#resume-en) → B3 or B4 |
| Separate human and mouse atlases | How do I establish cross-species matches? | [C · Cross-species alignment](#route-c-en) → Choose C1, C2 or C3 |

**Read from left to right.** Curves show choices. Numbers on sibling branches identify alternatives. Follow arrows in order. For SAMap, run C2.1 → C2.2 → C2.3. With the saved C2.3 model, jump to C2.4a, C2.4b or both. [Inspect an H5AD](docs/guide.md#inspect)

[![Mind map of A, analysis within one species, B, reuse of an atlas, and C, alignment across species](docs/workflow_en.svg)](docs/workflow_en.svg)

[Preprocessing](#start-en) · [A　One species](#route-a-en) · [B　Reuse an atlas](#resume-en) · [C　Align species](#route-c-en)

<a id="start-en"></a>

### Your first dataset

1. [Import samples](notebooks/01_read_data.ipynb) → Combine 10x counts with sample metadata.
2. [Run QC and clustering](notebooks/02_qc_cluster.ipynb) → Inspect sample quality, doublets and clusters.
3. **Assess batch effects** → Keep the current result or choose [Harmony / BBKNN](notebooks/03_integrate_harmony_bbknn.ipynb) or [scVI](notebooks/04_integrate_scvi.ipynb).
4. [Annotate cell types](notebooks/05_annotate.ipynb) → Review markers and save `05_annotated.h5ad`.

In step 4, set `IN_FILE` to the chosen file. Without correction use `02_processed.h5ad`, with Harmony or BBKNN use `03_integrated.h5ad`, and with scVI use `04_scvi.h5ad`.

<a id="route-a-en"></a>

### A · Within one species

**Multiple samples can stay in A.** For eight donors already annotated in one H5AD, go straight to A2 or A3 for case–control comparisons. If you only have clusters, start at A1. Choose A8 if separate studies should define populations together.

| Route | Input and goal | Follow the arrows |
|---|---|---|
| **A1** | Clusters without cell labels | Review markers → [Assign labels](notebooks/05_annotate.ipynb) |
| **A2** | Sample groups and labels | [Count cells per sample](notebooks/06_composition_sccoda.ipynb) → Compare proportions |
| **A3** | Conditions within one cell type | Select the population → [Explore DE and enrichment](notebooks/07_de_gsea_gseapy.ipynb) |
| **A4** | Counts, labels and regulatory databases | [A4.1 Export](notebooks/08a_export_for_scenic.ipynb) → [A4.2 Infer regulons](notebooks/08b_pyscenic.ipynb) → [A4.3 Plot activity](notebooks/08c_scenic_plot.ipynb) |
| **A5** | Expression and labels for signaling | [A5a CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) or [A5b LIANA](notebooks/10_ccc_liana.ipynb) → Inspect ligand–receptor pairs |
| **A6** | Lineage and root for pseudotime | [A6.1 Order cells](notebooks/11_trajectory_palantir.ipynb) → [A6.2 Optional fate analysis](notebooks/14_fate_cellrank.ipynb) |
| **A7** | Spliced and unspliced counts | [A7.1 Fit RNA velocity](notebooks/13_velocity_scvelo.ipynb) → [A7.2 Optional velocity-based fates](notebooks/14_fate_cellrank.ipynb) |
| **A8** | Multiple studies with counts on matching genes | A8.1 Check genes and batches → [A8.2 Fit joint scVI](notebooks/27_atlas_integration.ipynb) → Optional B1 |
| **A9** | Counts for gene modules | Select one cell type → [Find modules with Hotspot](notebooks/19_modules_hotspot.ipynb) |

Use A3 for exploration. For inference across conditions, use independent donors as replicates.

<a id="resume-en"></a>

### B · Reuse an atlas

**Check whether you have coordinates, a model or expression.** B1 checks integration and B2 predicts labels. B3 and B4 run independently on human and mouse expression with matched orthologs.

| Route | Input and goal | Follow the arrows |
|---|---|---|
| **B1** | PCA, scVI, donor and cell labels | [Compare embeddings](notebooks/31_atlas_benchmark.ipynb) → Inspect mixing and rare types |
| **B2** | Reference and query counts together | [B2.1 Hold out, refit and map](notebooks/28_reference_mapping_scarches.ipynb) → [B2.2 Validate only with known truth](notebooks/31_atlas_benchmark.ipynb) |
| **B3** | Counts, donors and matched stages | [B3.1 Pool by donor and compare types](notebooks/32_celltype_correspondence.ipynb) → [B3.2 Compare changes if two stages exist](notebooks/34_conserved_gene_programs.ipynb) |
| **B4** | Matched lineage, log expression and endpoints | [B4.1 Infer pseudotime separately](notebooks/33_trajectory_alignment.ipynb) → B4.2 Align trajectories with DTW |

**Resume from saved results.** With `28_transfer.csv` and independent labels, start at B2.2. With `32_profiles.csv` and matched early and late stages, start at B3.2. B1 and B2.2 use different blocks of the same evaluation notebook. A UMAP image alone cannot recover expression or model weights.

**If new donors arrived later**, decide whether the reference can be refitted. If so, prepare a joint object containing reference and query cells before B2. If the original model must stay fixed, B2 cannot append samples directly. [See the eight-plus-two donor example](docs/guide.md#new-query)

<a id="route-c-en"></a>

### C · Establish matches across species

**Start with a human atlas and a mouse atlas annotated separately.** Keep native expression and raw counts. Separately trained scVI spaces do not share axes. Choose one route based on the features you have.

| Route | Input and goal | Follow the arrows |
|---|---|---|
| **C1 · scVI** | Ortholog table for expression or development | [C1.1 Match orthologs](notebooks/26_ortholog_mapping.ipynb) → [C1.2 Fit atlas](notebooks/27_atlas_integration.ipynb) → B3 expression or B4 trajectories |
| **C2 · SAMap** | Ensembl IDs and sequences for many-to-many links | [C2.1 Prepare sequences and counts](notebooks/29a_samap_prepare.ipynb) → [C2.2 Reciprocal search](notebooks/29b_samap_homology.ipynb) → [C2.3 Align cells](notebooks/29c_samap_alignment.ipynb) |
| **C3 · SATURN** | Protein vectors, labels and CUDA for macrogene analysis | C3.1 Check vector coverage → [C3.2 Train SATURN](notebooks/30_cross_species_saturn.ipynb) → C3.3 Read activities and coordinates |

**Already have the SAMap model?** Reuse a trusted `29c_alignment.pkl` for either or both branches.

- [C2.4a Transfer labels](notebooks/29d_samap_transfer.ipynb)　Known reference labels → aggregate neighbor weights → inspect scores and predictions.
- [C2.4b Analyze gene pairs](notebooks/29e_samap_gene_pairs.ipynb)　Labels on both sides → select a pair of populations → compare sequence and expression ranks.

View the SAMap graph in `29c_joint.h5ad`. C3.1–C3.3 share one notebook and require precomputed protein vectors. Use `X_SATURN` for cell positions and `X` for macrogene activities. B3 and B4 require a separate shared gene expression matrix.

### Cross-species comparisons

**Which cell populations correspond when the two atlases use different names?**

In these embryonic atlases, SAMap linked the zebrafish dorsal organizer to the frog Spemann organizer. Follow the two lines from the zebrafish eye primordium to see how one population can have several candidate matches.

[![Selected zebrafish and frog matches. Zebrafish eye primordium links to both eye primordium and optic populations in the frog.](docs/gallery/samap_pairs_en.svg)](docs/figure_gallery.md#step-29d)

Each line marks a reported match. Color indicates whether the labels agree. All lines have the same width, regardless of score. Select the diagram for the pysc heatmap and published figures.

<sub>Redrawn from [Tarashansky et al., eLife 2021](https://doi.org/10.7554/eLife.66747), [Supplementary file 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx), original mappings for [six zebrafish populations](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

#### Results by route

- **B1**　[Integration checks](docs/figure_gallery.md#step-31)
- **B2**　[Holdout mapping](docs/figure_gallery.md#step-28) → [Validate with known truth](docs/figure_gallery.md#step-31)
- **B3**　[Donor profiles](docs/figure_gallery.md#step-32) → [Optional stage contrasts](docs/figure_gallery.md#step-34)
- **B4**　[Trajectory alignment](docs/figure_gallery.md#step-33)
- **C1**　[Orthologs](docs/figure_gallery.md#step-26) → [Joint scVI](docs/figure_gallery.md#step-27)
- **C2**　[Proteins](docs/figure_gallery.md#step-29a) → [Reciprocal hits](docs/figure_gallery.md#step-29b) → [Joint atlas](docs/figure_gallery.md#step-29c) → [Label transfer](docs/figure_gallery.md#step-29d) or [Gene pairs](docs/figure_gallery.md#step-29e)
- **C3**　[SATURN figures](docs/figure_gallery.md#step-30)

[Figure gallery](docs/figure_gallery.md) · [Hematopoiesis example](docs/atlas.md) · [SAMap walkthrough](docs/samap.md) · [User guide](docs/guide.md)

---

Curated by Yueling Peng　 · 　[Sources](docs/atlas_sources.md)　 · 　[Figure credits](docs/gallery/SOURCES.tsv)
