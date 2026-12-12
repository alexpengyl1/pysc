<p align="center">
  <a href="#分析流程"><strong>中文</strong></a>　 · 　<a href="#workflow"><strong>English</strong></a>　 · 　<a href="notebooks">Notebooks</a>　 · 　<a href="templates">Python</a>　 · 　<a href="SKILL.md">Skill</a>
</p>

<a href="docs/guide.zh-CN.md"><img src="docs/cover.svg" width="100%" alt="pysc · Python workflows for cell atlases · scArches UMAP of 480 simulated cells"></a>

<a id="中文"></a>

## 分析流程

**从单个样本到跨物种图谱。** pysc 将单细胞分析拆成独立的 Notebook 和 Python 脚本。每一步都写明读入什么、生成什么，以及怎样判断结果是否可信。

[快速开始](docs/guide.zh-CN.md#快速开始)　 · 　[全部步骤](docs/guide.zh-CN.md#步骤总表)　 · 　[流程图](docs/workflow_zh.svg)　 · 　[安装 Skill](docs/guide.zh-CN.md#skill-zh)

**从你已有的文件开始。** 原始 10x 数据看图顶端。单物种数据看 A，已有联合图谱看 B，手里是两个物种各自的表达矩阵看 C。横向跟随箭头阅读，每行是一条可选路线。

[已有整合数据，下一步做什么？](#resume-zh)　 · 　[检查自己的 H5AD](docs/guide.zh-CN.md#inspect)

[![单细胞分析流程，从样本读取、质控和注释，到下游分析与跨物种图谱](docs/workflow_zh.svg)](docs/workflow_zh.svg)

### 第一次分析

1. [读取样本](notebooks/01_read_data.ipynb) → 合并 10x 计数和样本信息。
2. [质控与聚类](notebooks/02_qc_cluster.ipynb) → 检查每个样本的质量、双细胞和细胞簇。
3. **判断是否校正批次** → 保留原结果，或选 [Harmony / BBKNN](notebooks/03_integrate_harmony_bbknn.ipynb) 或 [scVI](notebooks/04_integrate_scvi.ipynb)。
4. [注释细胞类型](notebooks/05_annotate.ipynb) → 用标志基因核对标签，保存 `05_annotated.h5ad`。

第 4 步的 `IN_FILE` 指向实际采用的文件。未校正用 `02_processed.h5ad`，Harmony 或 BBKNN 用 `03_integrated.h5ad`，scVI 用 `04_scvi.h5ad`。

### A · 单物种数据

下表与图中路线逐行对应。已有注释时，直接选你想回答的问题。

| 路线 | 已有数据 | 操作与结果 |
|---|---|---|
| **A1** | 只有聚类 | 检查标志基因 → [注释细胞](notebooks/05_annotate.ipynb) |
| **A2** | 注释 + 样本分组 | [按样本计数](notebooks/06_composition_sccoda.ipynb) → 比较细胞比例 |
| **A3** | 注释 + 条件分组 | 选定细胞类型 → [差异表达与通路富集](notebooks/07_de_gsea_gseapy.ipynb) |
| **A4** | 单物种表达矩阵 | [导出表达](notebooks/08a_export_for_scenic.ipynb) → [推断调控关系](notebooks/08b_pyscenic.ipynb) → [画调控活性图](notebooks/08c_scenic_plot.ipynb) |
| **A5** | 表达矩阵 + 注释 | [CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) 或 [LIANA](notebooks/10_ccc_liana.ipynb) → 筛选候选配体与受体 |
| **A6** | 一条发育谱系 | [计算拟时序](notebooks/11_trajectory_palantir.ipynb) → [估计命运概率](notebooks/14_fate_cellrank.ipynb) |
| **A7** | 剪接与未剪接计数 | [估计 RNA 速度](notebooks/13_velocity_scvelo.ipynb) → [估计命运概率](notebooks/14_fate_cellrank.ipynb) |
| **A8** | 多份同物种注释数据 | 对齐基因 → [联合训练 scVI](notebooks/27_atlas_integration.ipynb) → 联合图谱，接 B |

想看一类细胞中哪些基因一起变化？选定细胞类型 → [Hotspot 共表达模块](notebooks/19_modules_hotspot.ipynb)。

<a id="resume-zh"></a>

### B · 已有图谱或预测结果

若已经整合并注释了 8 名供体，只想比较病例和对照，直接选 A2 或 A3。已有联合图谱时，可以从下面任意一行接着做。

| 路线 | 已有数据 | 操作与结果 |
|---|---|---|
| **B1** | `27_atlas.h5ad` | [对比 PCA 和 scVI](notebooks/31_atlas_benchmark.ipynb) → 检查批次混合与稀有群保留 |
| **B2** | 图谱已含查询供体 | [留出供体](notebooks/28_reference_mapping_scarches.ipynb) → 重训参考 → 映射查询，查看预测和距离 |
| **B3** | `28_transfer.csv` + 独立真值 | [对照独立标签](notebooks/31_atlas_benchmark.ipynb) → 逐类召回率与拒识比例 |
| **B4** | 人鼠共享基因 + 供体信息 | [按供体汇总计数](notebooks/32_celltype_correspondence.ipynb) → 比较表达 → `32_profiles.csv` |
| **B5** | 供体表达谱 + 早晚阶段 | [计算各物种内阶段差值](notebooks/34_conserved_gene_programs.ipynb) → 比较变化方向 |
| **B6** | 人鼠共享基因 + 匹配谱系 | [分别计算拟时序](notebooks/33_trajectory_alignment.ipynb) → 对齐发育轨迹 |

B4 → B5 使用同一份供体表达表。B6 可以独立运行。B1 与 B3 分别用同一本评估 Notebook 的整合和预测验证部分。

**新供体后来才加入？** 当前映射模板会重训参考，不能直接追加到旧模型。[比较三种处理方式](docs/guide.zh-CN.md#new-query)

### C · 两个物种分别整合过

从各物种的全基因表达和原始计数出发。独立训练的 scVI 坐标不能直接拼接。C1、C2 和 C6 是三种入口。

| 路线 | 已有数据 | 操作与结果 |
|---|---|---|
| **C1** | 原物种数据 + 同源表 | [筛一对一同源基因](notebooks/26_ortholog_mapping.ipynb) → [联合建图](notebooks/27_atlas_integration.ipynb) → 按目的选 B4 或 B6 |
| **C2** | Ensembl ID + 蛋白序列 | [准备序列和计数](notebooks/29a_samap_prepare.ipynb) → [双向比对](notebooks/29b_samap_homology.ipynb) |
| **C3** | 计数 + 双向命中 | [用 SAMap 对齐细胞](notebooks/29c_samap_alignment.ipynb) → 保存联合图和模型 |
| **C4** | SAMap 模型 + 参考标签 | [汇总邻居权重并投票](notebooks/29d_samap_transfer.ipynb) → 查看对应分数与预测 |
| **C5** | SAMap 模型 + 两侧标签 | [比较基因伙伴排名](notebooks/29e_samap_gene_pairs.ipynb) → 筛选同源基因对 |
| **C6** | 蛋白向量 + 标签 + CUDA | [训练 SATURN](notebooks/30_cross_species_saturn.ipynb) → 查看宏基因活性和细胞坐标 |

C2 → C3 后，C4 和 C5 可分别复用 `29c_alignment.pkl`。只看联合图可打开 `29c_joint.h5ad`。SATURN 的 `X_SATURN` 用于构建邻居图，`X` 表示宏基因活性，单基因表达仍从原物种读取。

### 跨物种比较

**两个物种用不同的名字标注细胞，怎么找出对应关系？**

在斑马鱼和热带爪蟾的胚胎图谱中，SAMap 将斑马鱼的背侧组织者与爪蟾的斯佩曼组织者联系起来。再看眼原基，它在另一物种中有两个候选伙伴。

[![斑马鱼与热带爪蟾的细胞群对应关系。眼原基同时连到眼原基和 Optic。](docs/gallery/samap_pairs_zh.svg)](docs/figure_gallery.zh-CN.md#step-29d)

每条线表示论文报告的一对候选匹配。颜色只区分名称是否相同，线宽不表示匹配强度。点图查看 pysc 的分数热图和论文原图。

<sub>据 [Tarashansky 等，eLife 2021](https://doi.org/10.7554/eLife.66747) [补充表 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx) 的原始映射重绘，选取 [6 个斑马鱼细胞群](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

#### 沿分析顺序看结果图

**建图与映射**　[人鼠同源基因](docs/figure_gallery.zh-CN.md#step-26) → [scVI 整合](docs/figure_gallery.zh-CN.md#step-27) → [留出映射](docs/figure_gallery.zh-CN.md#step-28) → [验证预测](docs/figure_gallery.zh-CN.md#step-31)

**SAMap 对齐**　[准备蛋白](docs/figure_gallery.zh-CN.md#step-29a) → [双向比对](docs/figure_gallery.zh-CN.md#step-29b) → [联合图谱](docs/figure_gallery.zh-CN.md#step-29c) → [标签转移](docs/figure_gallery.zh-CN.md#step-29d) 或 [基因对](docs/figure_gallery.zh-CN.md#step-29e)

**比较阶段变化**　共享基因图谱 → [供体表达](docs/figure_gallery.zh-CN.md#step-32) → [基因变化](docs/figure_gallery.zh-CN.md#step-34)

**对齐发育轨迹**　共享基因图谱 → [独立拟时序与对齐](docs/figure_gallery.zh-CN.md#step-33)

**比较蛋白特征**　原物种数据 → [SATURN 论文图](docs/figure_gallery.zh-CN.md#step-30)

[完整图集](docs/figure_gallery.zh-CN.md)　 · 　[人鼠造血实例](docs/atlas.md)　 · 　[SAMap 指南](docs/samap.md)　 · 　[使用手册](docs/guide.zh-CN.md)

---

<a id="english"></a>

## Workflow

**From one sample to a cross-species atlas.** Each pysc notebook and Python script describes its inputs, the files it produces and what to check before using the results.

[Quick start](docs/guide.md#quick-start) · [All steps](docs/guide.md#steps) · [Workflow diagram](docs/workflow_en.svg) · [Install the skill](docs/guide.md#skill-en)

**Start with the file you have.** For raw counts, start at the top. Use A for single-species datasets, B for an existing atlas and C for separate species matrices. Follow the arrows across a row. Each row is a separate route.

[Resume an integrated dataset](#resume-en) · [Inspect your H5AD](docs/guide.md#inspect)

[![Single-cell workflow from sample import and QC to annotation, downstream analysis and cross-species atlases](docs/workflow_en.svg)](docs/workflow_en.svg)

### Your first dataset

1. [Import samples](notebooks/01_read_data.ipynb) → Combine 10x counts with sample metadata.
2. [Run QC and clustering](notebooks/02_qc_cluster.ipynb) → Inspect sample quality, doublets and clusters.
3. **Assess batch effects** → Keep the current result or choose [Harmony / BBKNN](notebooks/03_integrate_harmony_bbknn.ipynb) or [scVI](notebooks/04_integrate_scvi.ipynb).
4. [Annotate cell types](notebooks/05_annotate.ipynb) → Review markers and save `05_annotated.h5ad`.

In step 4, set `IN_FILE` to the chosen file. Without correction use `02_processed.h5ad`, with Harmony or BBKNN use `03_integrated.h5ad`, and with scVI use `04_scvi.h5ad`.

### A · Within a species

The route IDs match the diagram. With annotated cells, choose a question directly.

| Route | Available data | Actions and results |
|---|---|---|
| **A1** | Clusters only | Review markers → [Assign labels](notebooks/05_annotate.ipynb) |
| **A2** | Labels + groups | [Count cells by sample](notebooks/06_composition_sccoda.ipynb) → Compare proportions |
| **A3** | Labels + conditions | Select one cell type → [Test expression and enrichment](notebooks/07_de_gsea_gseapy.ipynb) |
| **A4** | RNA expression | [Export](notebooks/08a_export_for_scenic.ipynb) → [Infer regulons](notebooks/08b_pyscenic.ipynb) → [Plot activity](notebooks/08c_scenic_plot.ipynb) |
| **A5** | Expression + labels | [CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) or [LIANA](notebooks/10_ccc_liana.ipynb) → Inspect ligand–receptor pairs |
| **A6** | One lineage | [Infer pseudotime](notebooks/11_trajectory_palantir.ipynb) → [Estimate fate probabilities](notebooks/14_fate_cellrank.ipynb) |
| **A7** | Splicing counts | [Fit RNA velocity](notebooks/13_velocity_scvelo.ipynb) → [Estimate fate probabilities](notebooks/14_fate_cellrank.ipynb) |
| **A8** | Several annotated studies | Match genes → [Fit a joint scVI model](notebooks/27_atlas_integration.ipynb) → Joint atlas, see B |

Which genes vary together? Select one cell type → [Hotspot gene modules](notebooks/19_modules_hotspot.ipynb).

<a id="resume-en"></a>

### B · Existing atlas or predictions

For a case–control comparison of eight donors already annotated together, use A2 or A3. For an existing joint atlas, pick the relevant row below.

| Route | Available data | Actions and results |
|---|---|---|
| **B1** | `27_atlas.h5ad` | [Compare PCA and scVI](notebooks/31_atlas_benchmark.ipynb) → Check batch mixing and rare types |
| **B2** | Atlas includes queries | [Hold out donors](notebooks/28_reference_mapping_scarches.ipynb) → Refit reference → Map queries and check distances |
| **B3** | `28_transfer.csv` + true labels | [Check known labels](notebooks/31_atlas_benchmark.ipynb) → Recall and rejection |
| **B4** | Orthologs + donors | [Pool counts by donor](notebooks/32_celltype_correspondence.ipynb) → Compare expression → `32_profiles.csv` |
| **B5** | Profiles at two stages | [Contrast stages per species](notebooks/34_conserved_gene_programs.ipynb) → Compare directions |
| **B6** | Orthologs + lineages | [Order cells per species](notebooks/33_trajectory_alignment.ipynb) → Align trajectories |

B4 → B5 uses the saved donor profiles. B6 runs independently. B1 and B3 use separate sections of the same evaluation notebook.

**New donors arrived later?** The mapping template refits the reference. [Compare options for an existing model](docs/guide.md#new-query)

### C · Separately integrated species

Start with native expression and counts. Independently trained scVI spaces do not share axes. Choose C1, C2 or C6 to start.

| Route | Available data | Actions and results |
|---|---|---|
| **C1** | Native data + orthologs | [Select 1:1 pairs](notebooks/26_ortholog_mapping.ipynb) → [Fit atlas](notebooks/27_atlas_integration.ipynb) → Choose B4 or B6 |
| **C2** | Ensembl IDs + proteins | [Prepare proteins and counts](notebooks/29a_samap_prepare.ipynb) → [Search both ways](notebooks/29b_samap_homology.ipynb) |
| **C3** | Counts + reciprocal hits | [Align cells with SAMap](notebooks/29c_samap_alignment.ipynb) → Save graph and model |
| **C4** | SAMap + reference labels | [Aggregate weights and vote](notebooks/29d_samap_transfer.ipynb) → Check matches and predictions |
| **C5** | SAMap + both label sets | [Compare partner ranks](notebooks/29e_samap_gene_pairs.ipynb) → Inspect gene pairs |
| **C6** | Protein vectors + labels + CUDA | [Train SATURN](notebooks/30_cross_species_saturn.ipynb) → Explore macrogenes and cell positions |

After C2 → C3, C4 and C5 independently reuse `29c_alignment.pkl`. Open `29c_joint.h5ad` to view the graph. Use SATURN’s `X_SATURN` for neighbors and `X` for macrogene activity. Inspect RNA in the native files.

### Cross-species comparisons

**Which cell populations correspond when the two atlases use different names?**

In these embryonic atlases, SAMap linked the zebrafish dorsal organizer to the frog Spemann organizer. Follow the two lines from the zebrafish eye primordium to see how one population can have several candidate matches.

[![Selected zebrafish and frog matches. Zebrafish eye primordium links to both eye primordium and optic populations in the frog.](docs/gallery/samap_pairs_en.svg)](docs/figure_gallery.md#step-29d)

Each line marks a reported match. Color indicates whether the labels agree. All lines have the same width, regardless of score. Select the diagram for the pysc heatmap and published figures.

<sub>Redrawn from [Tarashansky et al., eLife 2021](https://doi.org/10.7554/eLife.66747), [Supplementary file 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx), original mappings for [six zebrafish populations](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

#### Follow the results by step

**Build and map**　[Human–mouse orthologs](docs/figure_gallery.md#step-26) → [Joint scVI](docs/figure_gallery.md#step-27) → [Holdout mapping](docs/figure_gallery.md#step-28) → [Validation](docs/figure_gallery.md#step-31)

**SAMap alignment**　[Proteins](docs/figure_gallery.md#step-29a) → [Reciprocal hits](docs/figure_gallery.md#step-29b) → [Joint atlas](docs/figure_gallery.md#step-29c) → [Label transfer](docs/figure_gallery.md#step-29d) or [Gene pairs](docs/figure_gallery.md#step-29e)

**Stage contrasts**　Ortholog atlas → [Donor profiles](docs/figure_gallery.md#step-32) → [Gene changes](docs/figure_gallery.md#step-34)

**Trajectory alignment**　Ortholog atlas → [Align pseudotime](docs/figure_gallery.md#step-33)

**Protein features**　Native data → [SATURN figures](docs/figure_gallery.md#step-30)

[Figure gallery](docs/figure_gallery.md) · [Hematopoiesis example](docs/atlas.md) · [SAMap walkthrough](docs/samap.md) · [User guide](docs/guide.md)

---

Curated by Yueling Peng　 · 　[Sources](docs/atlas_sources.md)　 · 　[Figure credits](docs/gallery/SOURCES.tsv)
