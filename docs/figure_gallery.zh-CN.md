<a id="top"></a>

# 跨物种图谱结果图集

[README](../README.md) · [中文](figure_gallery.zh-CN.md) · [English](figure_gallery.md) · [SOURCES.tsv](gallery/SOURCES.tsv)

按问题选一行。29 单步版的分数可参照 29d。模拟图来自两套不同的测试数据，不能横向比较算法优劣。29c、29d 直接保存图，其余示例由结果表或对象另画。论文缩略图可点击查看原图，均按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

| 问题 | 打开 Notebook | 结果 |
|---|---|---|
| [保留了多少同源基因？](#step-26) | [26](../notebooks/26_ortholog_mapping.ipynb) | `26_retention.csv` |
| [整合后细胞类型还分得开吗？](#step-27) | [27](../notebooks/27_atlas_integration.ipynb) | `27_atlas.h5ad` |
| [哪些查询细胞难以注释？](#step-28) | [28](../notebooks/28_reference_mapping_scarches.ipynb) | `28_transfer.csv` |
| [蛋白序列准备好了吗？](#step-29a) | [29a](../notebooks/29a_samap_prepare.ipynb) | `29a_hs_ids.csv` |
| [双向命中的分数是否一致？](#step-29b) | [29b](../notebooks/29b_samap_homology.ipynb) | `29b_reciprocal.csv` |
| [两物种哪些细胞靠得近？](#step-29c) | [29c](../notebooks/29c_samap_alignment.ipynb) | `29c_joint.h5ad` |
| [名字不同的亚群如何对应？](#step-29d) | [29d](../notebooks/29d_samap_transfer.ipynb) | `29d_scores.csv` |
| [序列和表达支持同一个伙伴吗？](#step-29e) | [29e](../notebooks/29e_samap_gene_pairs.ipynb) | `29e_partners.csv` |
| [哪些细胞共享 Macrogene 特征？](#step-30) | [30](../notebooks/30_cross_species_saturn.ipynb) | `30_macrogenes.h5ad` |
| [整合损失了多少细胞信息？](#step-31) | [31](../notebooks/31_atlas_benchmark.ipynb) | `31_donor_alcs.csv` |
| [表达最像的细胞群是否互相匹配？](#step-32) | [32](../notebooks/32_celltype_correspondence.ipynb) | `32_correspondence.csv` |
| [发育顺序在哪一段错开？](#step-33) | [33](../notebooks/33_trajectory_alignment.ipynb) | `33_alignment.csv` |
| [同源基因变化方向一致吗？](#step-34) | [34](../notebooks/34_conserved_gene_programs.ipynb) | `34_effects.csv` |

<a id="step-26"></a>

## 26 · 保留了多少同源基因？

[Notebook](../notebooks/26_ortholog_mapping.ipynb) · [Python](../templates/26_ortholog_mapping.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/26_ortholog_mapping/tables/26_retention.csv")
d.plot.bar(x='species', y='fraction', ylim=(0,1), rot=0)
```

**pysc 模拟数据**

<img src="gallery/demo/26.png" width="590" alt="保留了多少同源基因？ 26">

两侧分母是各自检测到的基因。即使保留比例接近，也要查关键 marker 是否丢失。

**论文对照**　看 b，作者用一对一同源基因拼接后仍按物种分开。这里先检查可比较的基因范围。

| [<img src="gallery/published/Song2023_Fig4.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 4">](gallery/published/Song2023_Fig4.png)<br>[Song et al. · Nature Communications 2023 · Fig. 4](https://doi.org/10.1038/s41467-023-41855-w) |
|---|

<a id="step-27"></a>

## 27 · 整合后细胞类型还分得开吗？

[Notebook](../notebooks/27_atlas_integration.ipynb) · [Python](../templates/27_atlas_integration.py) · [↑](#top)


```python
import scanpy as sc
a = sc.read_h5ad("results/27_atlas_integration/objects/27_atlas.h5ad")
sc.pp.neighbors(a, use_rep='X_scVI')
sc.tl.umap(a)
sc.pl.umap(a, color=['species','label'])
```

**pysc 模拟数据**

<img src="gallery/demo/27.png" width="590" alt="整合后细胞类型还分得开吗？ 27">

在同一坐标上切换物种和注释。若两类细胞也混成一团，去 31 检查分类准确率。

**论文对照**　看人鼠胰腺图 b–c 和胚胎图 b。作者并排比较多种算法，这里只训练一个 scVI。

| [<img src="gallery/published/Song2023_Fig4.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 4">](gallery/published/Song2023_Fig4.png)<br>[Song et al. · Nature Communications 2023 · Fig. 4](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Song2023_Fig5.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 5">](gallery/published/Song2023_Fig5.png)<br>[Song et al. · Nature Communications 2023 · Fig. 5](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|

<a id="step-28"></a>

## 28 · 哪些查询细胞难以注释？

[Notebook](../notebooks/28_reference_mapping_scarches.ipynb) · [Python](../templates/28_reference_mapping_scarches.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/28_reference_mapping_scarches/tables/28_transfer.csv")
d.boxplot(column='confidence', by='prediction')
```

**pysc 模拟数据**

<img src="gallery/demo/28.png" width="590" alt="哪些查询细胞难以注释？ 28">

横轴是预测标签。Unknown 表示支持不足。用已知留出标签检查错误率，高票也可能预测错。

**论文对照**　两篇分别展示注释一致性和跨物种分类评估。此处展示 scArches 邻居投票分布，不能直接与 ARI 比大小。

| [<img src="gallery/published/Song2023_Fig7.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 7">](gallery/published/Song2023_Fig7.png)<br>[Song et al. · Nature Communications 2023 · Fig. 7](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Rosen2024_Fig3.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 3">](gallery/published/Rosen2024_Fig3.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 3](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|

<a id="step-29a"></a>

## 29a · 蛋白序列准备好了吗？

[Notebook](../notebooks/29a_samap_prepare.ipynb) · [Python](../templates/29a_samap_prepare.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/29a_samap_prepare/tables/29a_hs_ids.csv")
d.length.plot.hist()
```

**pysc 模拟数据**

<img src="gallery/demo/29a.png" width="590" alt="蛋白序列准备好了吗？ 29a">

检查长度单位和异常短序列，再查 mm 表。模拟蛋白均为 90 个氨基酸，单峰由生成方式决定。

**论文对照**　图 A 展示最终基因伙伴的表达。此处只核对输入 ID 和长度。

| [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) |
|---|

<a id="step-29b"></a>

## 29b · 双向命中的分数是否一致？

[Notebook](../notebooks/29b_samap_homology.ipynb) · [Python](../templates/29b_samap_homology.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/29b_samap_homology/tables/29b_reciprocal.csv")
d.plot.scatter(x='forward_bits', y='reverse_bits',alpha=.3)
```

**pysc 模拟数据**

<img src="gallery/demo/29b.png" width="590" alt="双向命中的分数是否一致？ 29b">

一个点是一对命中。远离对角线时检查序列长度和比对覆盖。双向命中允许多个伙伴。

**论文对照**　对比图 A 的表达证据。此处两轴都来自序列比对，后续 29e 才加入表达。

| [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) |
|---|

<a id="step-29c"></a>

## 29c · 两物种哪些细胞靠得近？

[Notebook](../notebooks/29c_samap_alignment.ipynb) · [Python](../templates/29c_samap_alignment.py) · [↑](#top)


```python
import scanpy as sc
a = sc.read_h5ad("results/29c_samap_alignment/objects/29c_joint.h5ad")
sc.pl.umap(a, color=['species','annotation'])
```

**pysc 模拟数据**

<img src="gallery/demo/29c_umap_annotation.png" width="370" alt="两物种哪些细胞靠得近？ 29c_umap_annotation"> <img src="gallery/demo/29c_umap_species.png" width="370" alt="两物种哪些细胞靠得近？ 29c_umap_species">

两图每个点都代表同一细胞。用 obsp['connectivities'] 查邻居，勿用二维距离判定同源。

**论文对照**　先看斑马鱼与蛙图 A，再看扁形动物图 A。论文圈出了候选群，模板保留原始标签。

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Tarashansky2021_Fig4.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 4">](gallery/published/Tarashansky2021_Fig4.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 4](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Song2023_Fig5.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 5">](gallery/published/Song2023_Fig5.png)<br>[Song et al. · Nature Communications 2023 · Fig. 5](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|---|

<a id="step-29d"></a>

## 29d · 名字不同的亚群如何对应？

[Notebook](../notebooks/29d_samap_transfer.ipynb) · [Python](../templates/29d_samap_transfer.py) · [↑](#top)

首页连线图选用[论文补充表 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx) 的 `Original mappings` 列。每个斑马鱼细胞群至多列出两个伙伴，[摘录表](gallery/samap_pairs.tsv) 保留原始行号。未画线的组合也可能有较低分数。下面的热图来自 pysc 模拟数据，展示如何查看完整的分数矩阵。

```python
import pandas as pd
d = pd.read_csv("results/29d_samap_transfer/tables/29d_scores.csv")
m=d.set_index(d.columns[0])
import seaborn as sns
sns.heatmap(m, cmap='Blues')
```

**pysc 模拟数据**

<img src="gallery/demo/29d_correspondence.png" width="590" alt="名字不同的亚群如何对应？ 29d_correspondence">

行是参考类型，列是查询类型。一个深色格可能由单向强连接造成，回查两个方向的表和 transfer.csv。

**论文对照**　图 2B 把强连接画成流带。热图保留完整分数，分数不代表细胞个数。

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Tarashansky2021_Fig4.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 4">](gallery/published/Tarashansky2021_Fig4.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 4](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Song2023_Fig7.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 7">](gallery/published/Song2023_Fig7.png)<br>[Song et al. · Nature Communications 2023 · Fig. 7](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|---|

<a id="step-29e"></a>

## 29e · 序列和表达支持同一个伙伴吗？

[Notebook](../notebooks/29e_samap_gene_pairs.ipynb) · [Python](../templates/29e_samap_gene_pairs.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/29e_samap_gene_pairs/tables/29e_partners.csv")
d.plot.scatter(x='blast',y='correlation',alpha=.4)
```

**pysc 模拟数据**

<img src="gallery/demo/29e.png" width="590" alt="序列和表达支持同一个伙伴吗？ 29e">

每点是一对基因。固定 left 再比较两个 rank。模拟数据可能没有排名反转，候选表可为空。

**论文对照**　看图 3A 的表达分布。候选排名变化不足以证明功能替代。SATURN 图 2 展示另一种特征解释方法。

| [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Rosen2024_Fig2.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 2">](gallery/published/Rosen2024_Fig2.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 2](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|

<a id="step-30"></a>

## 30 · 哪些细胞共享 Macrogene 特征？

[Notebook](../notebooks/30_cross_species_saturn.ipynb) · [Python](../templates/30_cross_species_saturn.py) · [↑](#top)


```python
import scanpy as sc
a = sc.read_h5ad("results/30_cross_species_saturn/objects/30_macrogenes.h5ad")
sc.pp.neighbors(a, use_rep='X_SATURN')
sc.tl.umap(a)
sc.pl.umap(a)
print(a.X.shape)
```

**仅论文图。尚未在本地完成 GPU 训练。**

先看细胞分布，再检查 X 里的 Macrogene 活性。解释单个基因还需训练权重和原物种表达。

**论文对照**　图 4a 按细胞类型和物种着色，图 2 解释基因权重，图 3 检查跨物种分类。模板只导出对象。

| [<img src="gallery/published/Rosen2024_Fig4.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 4">](gallery/published/Rosen2024_Fig4.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 4](https://doi.org/10.1038/s41592-024-02191-z) | [<img src="gallery/published/Rosen2024_Fig2.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 2">](gallery/published/Rosen2024_Fig2.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 2](https://doi.org/10.1038/s41592-024-02191-z) | [<img src="gallery/published/Rosen2024_Fig3.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 3">](gallery/published/Rosen2024_Fig3.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 3](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|---|

<a id="step-31"></a>

## 31 · 整合损失了多少细胞信息？

[Notebook](../notebooks/31_atlas_benchmark.ipynb) · [Python](../templates/31_atlas_benchmark.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/31_atlas_benchmark/tables/31_donor_alcs.csv")
d.set_index('species')[['before','after']].plot.bar(rot=0,ylim=(0,1))
```

**pysc 模拟数据**

<img src="gallery/demo/31.png" width="590" alt="整合损失了多少细胞信息？ 31">

按物种看留出供体的分类准确率。下降时再查哪些稀有群的召回率变低。

**论文对照**　图 3 看准确率损失，图 2 看混合与保留的取舍。这里用供体留出逻辑回归，表征学习仍使用全部细胞。

| [<img src="gallery/published/Song2023_Fig3.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 3">](gallery/published/Song2023_Fig3.png)<br>[Song et al. · Nature Communications 2023 · Fig. 3](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Song2023_Fig2.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 2">](gallery/published/Song2023_Fig2.png)<br>[Song et al. · Nature Communications 2023 · Fig. 2](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Song2023_Fig7.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 7">](gallery/published/Song2023_Fig7.png)<br>[Song et al. · Nature Communications 2023 · Fig. 7](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|---|

<a id="step-32"></a>

## 32 · 表达最像的细胞群是否互相匹配？

[Notebook](../notebooks/32_celltype_correspondence.ipynb) · [Python](../templates/32_celltype_correspondence.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/32_celltype_correspondence/tables/32_correspondence.csv")
import seaborn as sns
sns.heatmap(d.set_index('label'),center=0,vmin=-1,vmax=1)
```

**pysc 模拟数据**

<img src="gallery/demo/32.png" width="590" alt="表达最像的细胞群是否互相匹配？ 32">

横轴小鼠，纵轴人。限定发育窗口后对照行、列最大值和 matches.csv。并列时检查所有候选。

**论文对照**　图 2B 同样描述群体对应。这里按供体汇总 counts 后比较基因秩，和 SAMap 图连接强度量纲不同。

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Rosen2024_Fig4.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 4">](gallery/published/Rosen2024_Fig4.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 4](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|

<a id="step-33"></a>

## 33 · 发育顺序在哪一段错开？

[Notebook](../notebooks/33_trajectory_alignment.ipynb) · [Python](../templates/33_trajectory_alignment.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/33_trajectory_alignment/tables/33_alignment.csv")
d.plot(x='human_bin',y='mouse_bin',marker='o',legend=False,ylabel='mouse_bin')
```

**pysc 模拟数据**

<img src="gallery/demo/33.png" width="590" alt="发育顺序在哪一段错开？ 33">

水平或垂直段表示多个分箱对齐到另一侧的同一箱。先检查轨迹起点和采样密度。

**论文对照**　图 2C 对比实测时间点的匹配强度。这里画 DTW 拟时序路径，不能直接换算胚胎年龄。

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Song2023_Fig5.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 5">](gallery/published/Song2023_Fig5.png)<br>[Song et al. · Nature Communications 2023 · Fig. 5](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|

<a id="step-34"></a>

## 34 · 同源基因变化方向一致吗？

[Notebook](../notebooks/34_conserved_gene_programs.ipynb) · [Python](../templates/34_conserved_gene_programs.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/34_conserved_gene_programs/tables/34_effects.csv")
ax=d.plot.scatter(x='human',y='mouse')
ax.axhline(0,color='grey')
ax.axvline(0,color='grey')
```

**pysc 模拟数据**

<img src="gallery/demo/34.png" width="590" alt="同源基因变化方向一致吗？ 34">

每点一个基因。右上同升，左下同降。接近零先看效应量，正式检验需生物学重复。

**论文对照**　图 2 比较 Macrogene，图 3 比较基因伙伴。这里比较原物种内晚期减早期的 log CPM，窗口需手动设定。

| [<img src="gallery/published/Rosen2024_Fig2.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 2">](gallery/published/Rosen2024_Fig2.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 2](https://doi.org/10.1038/s41592-024-02191-z) | [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) |
|---|---|
