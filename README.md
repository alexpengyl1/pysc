<p align="center">
  <a href="#分析流程"><strong>中文</strong></a>　 · 　<a href="#workflow"><strong>English</strong></a>　 · 　<a href="notebooks">Notebooks</a>　 · 　<a href="templates">Python</a>　 · 　<a href="SKILL.md">Skill</a>
</p>

<a href="docs/guide.zh-CN.md"><img src="docs/cover.svg" width="100%" alt="pysc · Python workflows for cell atlases · scArches UMAP of 480 simulated cells"></a>

<a id="中文"></a>

## 分析流程

**从单个样本到跨物种图谱。** pysc 将单细胞分析拆成独立的 Notebook 和 Python 脚本。每一步都写明读入什么、生成什么，以及怎样判断结果是否可信。

[快速开始](docs/guide.zh-CN.md#快速开始)　 · 　[全部步骤](docs/guide.zh-CN.md#步骤总表)　 · 　[流程图](docs/workflow_zh.svg)　 · 　[安装 Skill](docs/guide.zh-CN.md#skill-zh)

**读图时先看上半部分。** 从 10x 数据开始，依次完成 01、02 和 05。03 与 04 是可选的批次校正方法，选一种即可。完成注释后，从下半部分挑一条符合研究问题的路线。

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

### 从多份样本到图谱

每个研究或物种先各自完成注释。保留全基因表达和原始 counts，再根据目标选择路线。点击方法名可打开 Notebook 或分步指南。

| 研究目标 | 从哪里开始 | 先看什么结果 |
| --- | --- | --- |
| 合并同一物种的研究 | 多份 05 → [27 scVI](notebooks/27_atlas_integration.ipynb) | 在 `X_scVI` 中检查同类细胞能否跨研究聚在一起 |
| 给新供体标注细胞类型 | 27 → [28 scArches](notebooks/28_reference_mapping_scarches.ipynb) → [31 评估](notebooks/31_atlas_benchmark.ipynb) | 在 28 留出查询供体，查看预测标签、支持度与未匹配细胞 |
| 比较人鼠表达 | [26 同源基因](notebooks/26_ortholog_mapping.ipynb) → 27 → [32 表达相关性](notebooks/32_celltype_correspondence.ipynb) | 在相同发育窗口，比较按供体汇总的表达谱 |
| 寻找跨物种细胞对应 | 两份原物种 05 → [29a–c SAMap](docs/samap.md) | 29d 看细胞群对应分数，29e 看候选基因对，两步可独立运行 |
| 用蛋白特征整合物种 | 原物种 05 和蛋白向量 → [30 SATURN](notebooks/30_cross_species_saturn.ipynb) | 用 `X_SATURN` 看细胞分布，用 `X` 查看 Macrogene 活性 |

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

**Start at the top of the diagram.** For 10x counts, follow 01 → 02 → 05. If you need batch correction, insert either 03 or 04 before annotation. Then choose one route from the lower half.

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

### From samples to an atlas

Annotate each study or species separately. Keep full expression profiles and raw counts. Choose a route below and follow the method links to the notebooks or walkthrough.

| Goal | Route | What to inspect |
| --- | --- | --- |
| Combine studies within a species | Multiple 05 files → [27 scVI](notebooks/27_atlas_integration.ipynb) | Check whether cells of the same type group across studies in `X_scVI` |
| Label a new donor | 27 → [28 scArches](notebooks/28_reference_mapping_scarches.ipynb) → [31 Evaluation](notebooks/31_atlas_benchmark.ipynb) | Hold out query donors in 28. Review predictions, support and rejected labels |
| Compare human and mouse expression | [26 Orthologs](notebooks/26_ortholog_mapping.ipynb) → 27 → [32 Correlation](notebooks/32_celltype_correspondence.ipynb) | Compare donor-level profiles in matched developmental windows |
| Match populations across species | Two native 05 files → [29a–c SAMap](docs/samap.md) | Run 29d for population scores or 29e for gene pairs independently |
| Integrate protein features | Native 05 files and protein embeddings → [30 SATURN](notebooks/30_cross_species_saturn.ipynb) | Explore cell positions in `X_SATURN` and macrogene activity in `X` |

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
