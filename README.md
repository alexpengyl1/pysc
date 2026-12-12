<p align="center">
  <a href="#分析流程"><strong>中文</strong></a>　 · 　<a href="#workflow"><strong>English</strong></a>　 · 　<a href="notebooks">Notebooks</a>　 · 　<a href="templates">Python</a>　 · 　<a href="SKILL.md">Skill</a>
</p>

<a href="docs/guide.zh-CN.md"><img src="docs/cover.svg" width="100%" alt="pysc · Python workflows for cell atlases · scArches UMAP of 480 simulated cells"></a>

<a id="中文"></a>

## 分析流程

**从单个样本到跨物种图谱。** pysc 将单细胞分析拆成独立的 Notebook 和 Python 脚本。每一步都写明读入什么、生成什么，以及怎样判断结果是否可信。

[快速开始](docs/guide.zh-CN.md#快速开始)　 · 　[全部步骤](docs/guide.zh-CN.md#步骤总表)　 · 　[流程图](docs/workflow_zh.svg)　 · 　[安装 Skill](docs/guide.zh-CN.md#skill-zh)

**从你已有的文件开始。** 原始 10x 数据看图顶端。单物种数据看 A，已有联合图谱看 B，手里是两个物种各自的表达矩阵看 C。每行是一种选择。

[已有整合数据，下一步做什么？](#resume-zh)　 · 　[检查自己的 H5AD](docs/guide.zh-CN.md#inspect)

[![单细胞分析流程，从样本读取、质控和注释，到下游分析与跨物种图谱](docs/workflow_zh.svg)](docs/workflow_zh.svg)

### 第一次分析

从 [01 读取样本](notebooks/01_read_data.ipynb) 开始，在 [02 质控与聚类](notebooks/02_qc_cluster.ipynb) 检查每个样本的质量。若需要校正批次，先选 [03 Harmony](notebooks/03_integrate_harmony_bbknn.ipynb) 或 [04 scVI](notebooks/04_integrate_scvi.ipynb)，再到 [05 细胞注释](notebooks/05_annotate.ipynb) 核对标志基因。

在 05 的 `IN_FILE` 填入上一步的输出。跳过批次校正时用 `02_processed.h5ad`，使用 Harmony 或 BBKNN 时用 `03_integrated.h5ad`，使用 scVI 时用 `04_scvi.h5ad`。

### 已有注释，接下来做什么？

多数下游分析从 `05_annotated.h5ad` 开始。保留每个细胞的样本和供体信息，便于区分样本间差异和细胞间差异。

- **哪些细胞的占比上升了？** 按样本比较[细胞组成](notebooks/06_composition_sccoda.ipynb)。
- **同一类细胞发生了什么变化？** 查看[差异表达与通路富集](notebooks/07_de_gsea_gseapy.ipynb)。
- **细胞会走向哪种状态？** 先看[拟时序](notebooks/11_trajectory_palantir.ipynb)，再估计[命运概率](notebooks/14_fate_cellrank.ipynb)。
- **哪些细胞可能互相传递信号？** 用 [CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) 或 [LIANA](notebooks/10_ccc_liana.ipynb) 筛选候选配体与受体。
- **哪些基因在同一类细胞里一起变化？** 用 [Hotspot](notebooks/19_modules_hotspot.ipynb) 寻找共表达模块。

<a id="resume-zh"></a>

### 已经整合过了，下一步做什么？

**先看已有细胞能否回答问题。** 例如你已经把 8 个供体整合到一份 05 里，只想比较病例和对照，直接用上面的 06 或 07。如果另一项研究也要参与定义细胞群，再考虑联合建图。

| 手里的结果 | 想回答的问题 | 下一步 |
|---|---|---|
| 03 Harmony / BBKNN 或 04 scVI | 这些簇是什么细胞？ | 缺注释就做 [05](notebooks/05_annotate.ipynb)。已有可信标签和完整表达时，核对字段后接下游 |
| 多份同物种 05 | 想让不同研究的细胞共同聚类 | 先对齐基因，再用 [27](notebooks/27_atlas_integration.ipynb) 从 counts 联合训练。各自的 UMAP 保留作对照 |
| `27_atlas.h5ad` | 批次校正后，稀有群还分得开吗？ | 做 [31 的整合评估](notebooks/31_atlas_benchmark.ipynb)，对比 PCA 和 scVI。无需先跑 28 |
| 27 已包含待查询供体 | 这些细胞最接近参考中的哪个类型？ | [28](notebooks/28_reference_mapping_scarches.ipynb) 留出查询供体，重训参考后映射。若已有 `28_transfer.csv`，直接看预测和距离 |
| 27 是人鼠共享基因图谱 | 比较细胞类型、轨迹还是阶段变化？ | 比表达用 [32](notebooks/32_celltype_correspondence.ipynb)，比发育顺序用 [33](notebooks/33_trajectory_alignment.ipynb)。比较早晚变化时，从 32 的供体表接 [34](notebooks/34_conserved_gene_programs.ipynb) |
| 29c 已完成 | 只想换注释或研究另一对细胞群 | `29c_joint.h5ad` 用于看图。用原模型 `29c_alignment.pkl` 分别跑 [29d](notebooks/29d_samap_transfer.ipynb) 或 [29e](notebooks/29e_samap_gene_pairs.ipynb) |
| `30_macrogenes.h5ad` | 看细胞分布还是基因表达？ | 用 `X_SATURN` 建邻居图。这里的 `X` 是宏基因活性，查单个基因回到各物种的 05 |

**新样本在建图之后才到？** 先决定是否必须保留原参考。当前 28 从包含参考和查询的对象重新划分供体，不能直接把新文件追加到旧模型。[查看新供体的三种处理方式](docs/guide.zh-CN.md#new-query)

### 只有两份独立的物种图谱

都从各自的全基因 05 出发。即便人和小鼠分别做过 scVI，它们的坐标也不能直接拼起来。

- **要比较同源基因表达**　有一对一同源表时，走 [26](notebooks/26_ortholog_mapping.ipynb) → 27，再选 32 或 33。
- **要找细胞群和基因伙伴**　有蛋白序列和 Ensembl ID 时，走 [SAMap 29a–c](docs/samap.md)，再选 29d 或 29e。
- **要比较宏基因活性**　有蛋白向量、细胞标签和 CUDA 时，走 [SATURN 30](notebooks/30_cross_species_saturn.ipynb)。

### 跨物种比较

**两个物种用不同的名字标注细胞，怎么找出对应关系？**

在斑马鱼和热带爪蟾的胚胎图谱中，SAMap 将斑马鱼的背侧组织者与爪蟾的斯佩曼组织者联系起来。再看眼原基，它在另一物种中有两个候选伙伴。

[![斑马鱼与热带爪蟾的细胞群对应关系。眼原基同时连到眼原基和 Optic。](docs/gallery/samap_pairs_zh.svg)](docs/figure_gallery.zh-CN.md#step-29d)

每条线表示论文报告的一对候选匹配。颜色只区分名称是否相同，线宽不表示匹配强度。点图查看 pysc 的分数热图和论文原图。

<sub>据 [Tarashansky 等，eLife 2021](https://doi.org/10.7554/eLife.66747) [补充表 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx) 的原始映射重绘，选取 [6 个斑马鱼细胞群](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

**构建与映射图谱**　[同源基因](docs/figure_gallery.zh-CN.md#step-26) · [scVI 整合](docs/figure_gallery.zh-CN.md#step-27) · [新样本映射](docs/figure_gallery.zh-CN.md#step-28) · [可靠性评估](docs/figure_gallery.zh-CN.md#step-31)

**对齐两个物种**　[蛋白序列](docs/figure_gallery.zh-CN.md#step-29a) · [双向匹配](docs/figure_gallery.zh-CN.md#step-29b) · [联合图谱](docs/figure_gallery.zh-CN.md#step-29c) · [标签转移](docs/figure_gallery.zh-CN.md#step-29d) · [基因对](docs/figure_gallery.zh-CN.md#step-29e)

**比较发育过程**　[细胞对应](docs/figure_gallery.zh-CN.md#step-32) · [时间对齐](docs/figure_gallery.zh-CN.md#step-33) · [基因变化](docs/figure_gallery.zh-CN.md#step-34)

**用蛋白序列比较物种**　[SATURN 论文图](docs/figure_gallery.zh-CN.md#step-30)

[完整图集](docs/figure_gallery.zh-CN.md)　 · 　[人鼠造血实例](docs/atlas.md)　 · 　[SAMap 指南](docs/samap.md)　 · 　[使用手册](docs/guide.zh-CN.md)

---

<a id="english"></a>

## Workflow

**From one sample to a cross-species atlas.** Each pysc notebook and Python script describes its inputs, the files it produces and what to check before using the results.

[Quick start](docs/guide.md#quick-start) · [All steps](docs/guide.md#steps) · [Workflow diagram](docs/workflow_en.svg) · [Install the skill](docs/guide.md#skill-en)

**Start with the file you have.** For raw counts, start at the top. Use A for single-species datasets, B for an existing atlas and C for separate species matrices. Each row is a choice.

[Resume an integrated dataset](#resume-en) · [Inspect your H5AD](docs/guide.md#inspect)

[![Single-cell workflow from sample import and QC to annotation, downstream analysis and cross-species atlases](docs/workflow_en.svg)](docs/workflow_en.svg)

### Your first dataset

[Import the samples](notebooks/01_read_data.ipynb), then [check quality and cluster cells](notebooks/02_qc_cluster.ipynb). If batch effects warrant correction, use [Harmony](notebooks/03_integrate_harmony_bbknn.ipynb) or [scVI](notebooks/04_integrate_scvi.ipynb) before [reviewing markers and assigning labels](notebooks/05_annotate.ipynb).

Set `IN_FILE` in 05 to the output of your last step. Use `02_processed.h5ad` without correction, `03_integrated.h5ad` after Harmony or BBKNN, or `04_scvi.h5ad` after scVI.

### What can you ask after annotation?

Most downstream analyses start from `05_annotated.h5ad`. Keep sample and donor IDs so you can distinguish variation between samples from variation between cells.

- **Which populations increased in proportion?** Compare [cell proportions](notebooks/06_composition_sccoda.ipynb) across samples.
- **What changed within a cell type?** Examine [differential expression and pathway enrichment](notebooks/07_de_gsea_gseapy.ipynb).
- **Where might a cell be headed?** Explore [pseudotime](notebooks/11_trajectory_palantir.ipynb), then estimate [fate probabilities](notebooks/14_fate_cellrank.ipynb).
- **Which cells might exchange signals?** Screen ligand–receptor pairs with [CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) or [LIANA](notebooks/10_ccc_liana.ipynb).
- **Which genes vary together within a cell type?** Find expression modules with [Hotspot](notebooks/19_modules_hotspot.ipynb).

<a id="resume-en"></a>

### Already integrated your data?

**Can the cells you already have answer the question?** If eight donors are annotated together in one 05 file, compare cases and controls with 06 or 07. Consider a new joint fit when another study must contribute to the same space.

| Available result | Question | Next step |
|---|---|---|
| 03 Harmony / BBKNN or 04 scVI | What are these clusters? | Use [05](notebooks/05_annotate.ipynb) if labels are missing. With reliable labels and full expression, check the fields and continue downstream |
| Several 05 files from one species | How can I cluster studies together? | Match features and fit [27](notebooks/27_atlas_integration.ipynb) on counts. Keep individual UMAPs for comparison |
| `27_atlas.h5ad` | Did rare types remain distinct? | Compare PCA and scVI in the integration blocks of [31](notebooks/31_atlas_benchmark.ipynb). Skip 28 |
| 27 already includes the query donors | Which reference types fit the query? | [28](notebooks/28_reference_mapping_scarches.ipynb) holds out donors and refits the reference. If you have `28_transfer.csv`, inspect predictions and distances directly |
| Human and mouse share orthologs in 27 | Which types, trajectories or changes correspond? | Choose [32](notebooks/32_celltype_correspondence.ipynb) for expression or [33](notebooks/33_trajectory_alignment.ipynb) for timing. For stage changes, use the donor profiles from 32 in [34](notebooks/34_conserved_gene_programs.ipynb) |
| Completed 29c | Can I change labels or inspect another pair? | View `29c_joint.h5ad`. Reuse `29c_alignment.pkl` for [29d](notebooks/29d_samap_transfer.ipynb) or [29e](notebooks/29e_samap_gene_pairs.ipynb) |
| `30_macrogenes.h5ad` | Where are the cells and what do they express? | Build neighbors on `X_SATURN`. Here `X` stores macrogene activities. Read individual genes in native 05 files |

**Did the new sample arrive later?** Decide whether the original reference must stay fixed. Step 28 splits a combined input and refits the reference. It cannot append a new file to a saved model directly. [Compare three options](docs/guide.md#new-query)

### Two independently integrated species

Start from each species’ full-gene 05 file. Separately trained scVI coordinates do not share axes.

- **Compare ortholog expression.** With a one-to-one gene table, run [26](notebooks/26_ortholog_mapping.ipynb) → 27, then choose 32 or 33.
- **Find cell and gene partners.** With protein sequences and Ensembl IDs, run [SAMap 29a–c](docs/samap.md), then choose 29d or 29e.
- **Compare macrogene activity.** With protein embeddings, cell labels and CUDA, use [SATURN 30](notebooks/30_cross_species_saturn.ipynb).

### Cross-species comparisons

**Which cell populations correspond when the two atlases use different names?**

In these embryonic atlases, SAMap linked the zebrafish dorsal organizer to the frog Spemann organizer. Follow the two lines from the zebrafish eye primordium to see how one population can have several candidate matches.

[![Selected zebrafish and frog matches. Zebrafish eye primordium links to both eye primordium and optic populations in the frog.](docs/gallery/samap_pairs_en.svg)](docs/figure_gallery.md#step-29d)

Each line marks a reported match. Color indicates whether the labels agree. All lines have the same width, regardless of score. Select the diagram for the pysc heatmap and published figures.

<sub>Redrawn from [Tarashansky et al., eLife 2021](https://doi.org/10.7554/eLife.66747), [Supplementary file 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx), original mappings for [six zebrafish populations](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

**Build and map atlases**　[Orthologs](docs/figure_gallery.md#step-26) · [Integration](docs/figure_gallery.md#step-27) · [Query mapping](docs/figure_gallery.md#step-28) · [Validation](docs/figure_gallery.md#step-31)

**Align two species**　[Proteins](docs/figure_gallery.md#step-29a) · [Reciprocal hits](docs/figure_gallery.md#step-29b) · [Joint atlas](docs/figure_gallery.md#step-29c) · [Label transfer](docs/figure_gallery.md#step-29d) · [Gene pairs](docs/figure_gallery.md#step-29e)

**Compare development**　[Cell types](docs/figure_gallery.md#step-32) · [Pseudotime](docs/figure_gallery.md#step-33) · [Gene programs](docs/figure_gallery.md#step-34)

**Compare protein embeddings**　[SATURN figures](docs/figure_gallery.md#step-30)

[Figure gallery](docs/figure_gallery.md) · [Hematopoiesis example](docs/atlas.md) · [SAMap walkthrough](docs/samap.md) · [User guide](docs/guide.md)

---

Curated by Yueling Peng　 · 　[Sources](docs/atlas_sources.md)　 · 　[Figure credits](docs/gallery/SOURCES.tsv)
