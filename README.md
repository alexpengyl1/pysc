<p align="center">
  <a href="#分析流程"><strong>中文</strong></a>　 · 　<a href="#workflow"><strong>English</strong></a>　 · 　<a href="notebooks">Notebooks</a>　 · 　<a href="templates">Python</a>　 · 　<a href="SKILL.md">Skill</a>
</p>

<a href="docs/guide.zh-CN.md"><img src="docs/cover.svg" width="100%" alt="pysc · Python workflows for cell atlases · scArches UMAP of 480 simulated cells"></a>

<a id="中文"></a>

## 分析流程

**从单个样本到跨物种图谱。** pysc 将单细胞分析拆成独立的 Notebook 和 Python 脚本。每一步都写明读入什么、生成什么，以及怎样判断结果是否可信。

[快速开始](docs/guide.zh-CN.md#快速开始)　 · 　[全部步骤](docs/guide.zh-CN.md#步骤总表)　 · 　[流程图](docs/workflow_zh.svg)　 · 　[安装 Skill](docs/guide.zh-CN.md#skill-zh)

### 第一次分析

从 [01 读取样本](notebooks/01_read_data.ipynb) 开始，在 [02 质控与聚类](notebooks/02_qc_cluster.ipynb) 检查每个样本的质量。若需要校正批次，先选 [03 Harmony](notebooks/03_integrate_harmony_bbknn.ipynb) 或 [04 scVI](notebooks/04_integrate_scvi.ipynb)，再到 [05 细胞注释](notebooks/05_annotate.ipynb) 核对标志基因。

已有 `05_annotated.h5ad`？从你的问题开始。

- **哪些细胞的占比上升了？** 按样本比较[细胞组成](notebooks/06_composition_sccoda.ipynb)。
- **同一类细胞发生了什么变化？** 查看[差异表达与通路富集](notebooks/07_de_gsea_gseapy.ipynb)。
- **细胞会走向哪种状态？** 先看[拟时序](notebooks/11_trajectory_palantir.ipynb)，再估计[命运概率](notebooks/14_fate_cellrank.ipynb)。

### 跨物种比较

**两个物种中，哪些细胞彼此对应？** 按问题选一项即可。

左图中，每个点代表一个细胞。右图把跨物种的连接按细胞类型汇总。点击任一模拟图，查看绘图代码、论文原图和解读。

[<img src="docs/gallery/demo/29c_umap_species.png" width="46%" alt="按物种着色的联合图谱">](docs/figure_gallery.zh-CN.md#step-29c) [<img src="docs/gallery/demo/29d_correspondence.png" width="46%" alt="细胞类型对应分数">](docs/figure_gallery.zh-CN.md#step-29d)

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

### Your first dataset

[Import the samples](notebooks/01_read_data.ipynb), then [check quality and cluster cells](notebooks/02_qc_cluster.ipynb). If batch effects warrant correction, use [Harmony](notebooks/03_integrate_harmony_bbknn.ipynb) or [scVI](notebooks/04_integrate_scvi.ipynb) before [reviewing markers and assigning labels](notebooks/05_annotate.ipynb).

Already have `05_annotated.h5ad`? Start with a question.

- **Which populations increased in proportion?** Compare [cell proportions](notebooks/06_composition_sccoda.ipynb) across samples.
- **What changed within a cell type?** Examine [differential expression and pathway enrichment](notebooks/07_de_gsea_gseapy.ipynb).
- **Where might a cell be headed?** Explore [pseudotime](notebooks/11_trajectory_palantir.ipynb), then estimate [fate probabilities](notebooks/14_fate_cellrank.ipynb).

### Cross-species comparisons

**Which cells correspond across species?** Choose a view below to explore this question.

Each dot on the left represents a cell. The heatmap groups cross-species connections by cell type. Select either simulation for plotting code, published figures and interpretation.

[<img src="docs/gallery/demo/29c_umap_species.png" width="46%" alt="Joint UMAP by species">](docs/figure_gallery.md#step-29c) [<img src="docs/gallery/demo/29d_correspondence.png" width="46%" alt="Cell type mapping scores">](docs/figure_gallery.md#step-29d)

**Build and map atlases**　[Orthologs](docs/figure_gallery.md#step-26) · [Integration](docs/figure_gallery.md#step-27) · [Query mapping](docs/figure_gallery.md#step-28) · [Validation](docs/figure_gallery.md#step-31)

**Align two species**　[Proteins](docs/figure_gallery.md#step-29a) · [Reciprocal hits](docs/figure_gallery.md#step-29b) · [Joint atlas](docs/figure_gallery.md#step-29c) · [Label transfer](docs/figure_gallery.md#step-29d) · [Gene pairs](docs/figure_gallery.md#step-29e)

**Compare development**　[Cell types](docs/figure_gallery.md#step-32) · [Pseudotime](docs/figure_gallery.md#step-33) · [Gene programs](docs/figure_gallery.md#step-34)

**Compare protein embeddings**　[SATURN figures](docs/figure_gallery.md#step-30)

[Figure gallery](docs/figure_gallery.md) · [Hematopoiesis example](docs/atlas.md) · [SAMap walkthrough](docs/samap.md) · [User guide](docs/guide.md)

---

Curated by Yueling Peng　 · 　[Sources](docs/atlas_sources.md)　 · 　[Figure credits](docs/gallery/SOURCES.tsv)
