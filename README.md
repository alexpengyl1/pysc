<div align="center">

<a href="docs/guide.zh-CN.md"><img src="docs/cover.svg" width="100%" alt="pysc · Python workflows for cell atlases · scArches UMAP of 480 simulated cells"></a>

<b>简体中文</b>　·　<a href="README.en.md">English</a>

<a href="notebooks"><img src="https://img.shields.io/badge/notebooks-41-954529?style=flat-square" alt="41 notebooks"></a> <a href="templates"><img src="https://img.shields.io/badge/python-templates-3d3d3d?style=flat-square" alt="Python templates"></a> <a href="envs"><img src="https://img.shields.io/badge/conda-15_envs-3d3d3d?style=flat-square" alt="15 conda environments"></a> <a href="SKILL.md"><img src="https://img.shields.io/badge/Claude-skill-954529?style=flat-square" alt="Claude skill"></a>

[快速开始](docs/guide.zh-CN.md#快速开始)　·　[全部步骤](docs/guide.zh-CN.md#步骤总表)　·　[完整图集](docs/figure_gallery.zh-CN.md)　·　[安装 Skill](docs/guide.zh-CN.md#skill-zh)

</div>

<a id="中文"></a>

## 分析流程

**从 10x 计数和样本表开始，不需要现成图谱。** 完成 05 注释后，就能比较细胞组成、表达和发育轨迹。如果有两个团队测的人类造血样本，还可以把两份 05 一起建图，检查细胞群是否保留。后来新到一批样本，可以重新建图，也可以把它们映射到参考上。若再加入小鼠，从人、鼠各自的 05 出发。

<table>
<tr>
<td width="25%" valign="top">
<b>① 从头处理</b><br>
<sub>10x 矩阵 + 样本表</sub><br><br>
01 读取 → 02 质控 → 可选校正 → 05 注释<br><br>
<a href="#start-zh">从样本开始 →</a>
</td>
<td width="25%" valign="top">
<b>② 常规下游</b><br>
<sub>已有 05 注释</sub><br><br>
组成、差异表达、调控、通讯、轨迹、模块<br><br>
<a href="#native-zh">按问题选做 →</a>
</td>
<td width="25%" valign="top">
<b>③ 构建图谱</b><br>
<sub>多项研究或多个物种</sub><br><br>
<a href="#route-a-zh">A 同物种</a> · <a href="#resume-zh">B 接入公共图谱</a> · <a href="#route-c-zh">C 跨物种</a><br><br>
<a href="#route-a-zh">选一条路线 →</a>
</td>
<td width="25%" valign="top">
<b>④ 检查与解读</b><br>
<sub>建图或映射之后</sub><br><br>
批次混合、稀有群、预测可信度、跨物种对应<br><br>
<a href="#evaluate-zh">判断是否可靠 →</a>
</td>
</tr>
</table>

[![从 10x 计数到 05 注释，随后可直接做常规下游分析，或进入图谱路线。A 从零建同物种图谱，B 将新数据接入公共图谱，C 比较两个物种。每条路线都有评估和结果。](docs/workflow_zh.svg)](docs/workflow_zh.svg)

> [!TIP]
> **自上而下读图。** 05 后左侧按问题选做，右侧按数据选择图谱路线。A1 → A2 → A3 是建图顺序。B1、B2、B3 按目标选一条，C1、C2、C3 按资源选方法。01–34 对应 Notebook 文件名。已有处理结果可以[先检查 H5AD](docs/guide.zh-CN.md#inspect)再接下一步。[放大思维导图](docs/workflow_zh.svg)

<br>

<a id="start-zh"></a>

## ① 从样本得到每项研究的注释文件

每项研究、每个物种分别建项目目录。同一研究的多个样本放在一起。新来的查询样本也从这里开始。

| 步骤 | 怎么做 | 得到什么，下一步看什么 |
|:---|:---|:---|
| [**01**](notebooks/01_read_data.ipynb)<br>读取 | 把各样本的 10x 矩阵放入 `data/raw/`，在 `data/sample_info.csv` 按 `sample` 填写供体、组织、阶段、研究、平台、物种和技术批次 | `01_merged_raw.h5ad`。核对各样本细胞数和元数据 |
| [**02**](notebooks/02_qc_cluster.ipynb)<br>质控 | 逐样本检查基因数、线粒体比例和双细胞，过滤后标准化、聚类、找标志基因 | `02_processed.h5ad`。保留全基因表达和 `layers["counts"]`，检查是否某个样本损失过大 |
| **03 / 04**<br>批次 | 看同类细胞是否按技术批次分开。可沿用 02，或选 [03 Harmony / BBKNN](notebooks/03_integrate_harmony_bbknn.ipynb)、[04 scVI](notebooks/04_integrate_scvi.ipynb) 之一 | 选定 `02_processed.h5ad`、`03_integrated.h5ad` 或 `04_scvi.h5ad`。若疾病和批次完全重合，先检查研究设计 |
| [**05**](notebooks/05_annotate.ipynb)<br>注释 | 将 `IN_FILE` 指向上一步选定的文件。按物种和组织修改 marker、注释模型及簇到细胞类型的对应表 | `05_annotated.h5ad`。按供体复核 `cell_type`，未确定的查询填 `Unknown`，保留独立真值 |

> [!NOTE]
> **到这里已经能看单项研究的细胞分布。** 05 含表达、标签和上游 UMAP。若要跨研究建图，先[核对 05 的字段和基因 ID](docs/atlas.md#prepare-05)。01 合并后可能丢失基因注释，26 和 29a 需要从原始特征表补回 `var["ensembl_id"]`。

<br>

<a id="native-zh"></a>

## ② 常规单细胞下游分析

**做到 05 即可按问题选做，无需先建图谱。** 例如病例和对照已做过 03 或 04 并完成注释，想看某类细胞的比例是否变化就做 06，想看这类细胞内部哪些基因变化就做 07。两项可以独立运行。

| 生物学问题 | 从 05 取什么 | 运行哪些 Notebook，得到什么 |
|:---|:---|:---|
| **哪类细胞的比例变了？** | 样本、细胞类型和样本分组表 | [06 scCODA](notebooks/06_composition_sccoda.ipynb) → 按样本汇总细胞数，比较相对组成 |
| **同类细胞在不同条件下有哪些变化？** | 选定细胞类型、条件和 log1p 表达 | [07 差异表达与富集](notebooks/07_de_gsea_gseapy.ipynb) → 差异基因与候选通路 |
| **哪些转录因子可能参与调控？** | 原始计数、细胞标签，另备调控数据库 | [08a 导出](notebooks/08a_export_for_scenic.ipynb) → [08b 推断调控网络](notebooks/08b_pyscenic.ipynb) → [08c 画活性图](notebooks/08c_scenic_plot.ipynb) |
| **哪些细胞之间可能存在通讯？** | 细胞类型、log1p 表达和适用的物种数据库 | [09 CellPhoneDB](notebooks/09_ccc_cellphonedb.ipynb) 或 [10 LIANA](notebooks/10_ccc_liana.ipynb) → 候选配体与受体对 |
| **细胞沿哪条发育路径变化？** | 一条谱系与起止细胞，速度分析另需剪接和未剪接计数 | [11 Palantir](notebooks/11_trajectory_palantir.ipynb) 估计拟时序或 [13 scVelo](notebooks/13_velocity_scvelo.ipynb) 估计 RNA 速度 → 可选 [14 CellRank](notebooks/14_fate_cellrank.ipynb) 估计命运概率 |
| **哪些基因共同变化？** | 同一细胞类型的原始计数与每个细胞的总计数 | [19 Hotspot](notebooks/19_modules_hotspot.ipynb) → 共表达模块和细胞得分 |

> [!IMPORTANT]
> **已经建图或做过映射？** 按研究和细胞 ID 将核实的标签对应回各自的 05。用原始计数或标准化表达分析基因，不能用整合坐标代替表达。07 的逐细胞检验用于探索，正式条件比较以独立供体为重复。比较人鼠的保守与分化基因时，走 [C1 的 32 → 34](#route-c-zh)。

<br>

## ③ 构建图谱

三条路线互相独立，按手上的数据选一条。

<a id="route-a-zh"></a>

### A · 从零构建同物种图谱

**假设两个团队各有一批人类样本，希望共同定义细胞群。** 只有一项研究时，可以直接用 05 做[下游分析](#native-zh)。多项研究按下面三步走。

1. **A1　准备输入。** 每项研究各取一份 05。核对基因 ID 和测量范围，统一同义标签，保留原始名称。相同供体沿用相同 ID。基因集不一致时先明确共同测量范围，记录损失。无需运行跨物种的 26。
2. **A2　[27 联合建图](notebooks/27_atlas_integration.ipynb)。** 将默认人鼠 `FILES` 换为两份人类 05 的路径，设置 `LABELS` 和技术批次 `BATCH`。先查 `27_design.csv`，再由表达计算 PCA、由原始计数联合训练 scVI。保存 `27_atlas.h5ad` 和 `27_model/`。用 `X_scVI` [计算邻居和绘制 UMAP](docs/figure_gallery.zh-CN.md#step-27)，按研究、供体和标签分别看图。
3. **A3　[31 评估整合](notebooks/31_atlas_benchmark.ipynb)。** 先比较 PCA 与 scVI，再逐类检查稀有群、原始 marker 和留一供体分类表现。只有 27 时跳过 31 的查询验证块。若某一群只在校正后消失，回到 A1 检查标签和批次，再决定保留哪种表示。[看一组模拟分数的解读](docs/atlas.md#read-31)

<a id="resume-zh"></a>

### B · 把新样本接入公共图谱

**假设公共图谱有 8 名供体，你又测了 2 名。** 先把新样本做到 05，核对物种、基因和供体是否重叠。公共数据若只有 UMAP 或坐标表，先向发布者取得原始计数与注释，或兼容的参考模型。

| 你想做什么 | 需要拿到什么 | 从输入到结果 |
|:---|:---|:---|
| **B1**　让新旧样本一起定义细胞群 | 公共原始计数、注释及样本信息 | 将公共数据整理成 05 格式 → 和新 05 一起走 [A2 → A3](#route-a-zh) → 得到 10 人的新图谱，原有坐标会变 |
| **B2**　借用公共标签，允许重训参考 | 同一基因集的公共计数、参考标签和新样本计数 | [27](notebooks/27_atlas_integration.ipynb) 准备 10 人对象 → [28](notebooks/28_reference_mapping_scarches.ipynb) 把两名新供体列入 `HOLDOUT` → 丢弃联合坐标，只用 8 名参考供体重训 → 用 scArches 映射新细胞 |
| **B3**　保留发布者的参考坐标 | 兼容 28 的可信模型、参考细胞及标签、基因顺序和原始潜在坐标 | [载入参考的示例](docs/atlas.md#saved-reference) → 跳过 27 和 28 的参考重训 → 对齐查询基因，仅适配查询 → 验证参考坐标不漂移。其他模型按发布者的流程接入 |

**B2 与 B3 都输出** `28_mapped.h5ad` 和 `28_transfer.csv`。按 `role` 区分新旧细胞，使用 `X_scArches` 找邻居，使用 `X_joint_umap` 展示。二维图可以重排。看预测时同时检查投票支持度、距离和 `Unknown`。[查看 8 + 2 的运行细节](docs/guide.zh-CN.md#new-query)

<a id="route-c-zh"></a>

### C · 从两物种的样本构建跨物种图谱

**假设人和小鼠各有一批造血样本。** 每个物种分别完成 01 → 02 → 可选校正 → 05。同物种有多项研究时，[按物种合并核对过的 05](docs/atlas.md#prepare-05)，保留各自全基因表达和计数。可以直接开始以下任一路线，跳过 A 和 B。

| 路线与条件 | 按顺序建图 | 得到什么，接着做什么 |
|:---|:---|:---|
| **C1 · scVI**<br><sub>有一对一同源表，想比较表达或发育</sub> | [26 筛共享基因](notebooks/26_ortholog_mapping.ipynb) → 查看保留比例和丢失的 marker → [27 联合训练](notebooks/27_atlas_integration.ipynb) | `27_atlas.h5ad`。用共享基因计数做 [32 供体表达比较](notebooks/32_celltype_correspondence.ipynb)，有可比的早晚阶段再接 [34 保守与分化基因分析](notebooks/34_conserved_gene_programs.ipynb)。也可独立用共享基因表达做 [33 分物种拟时序与 DTW 对齐](notebooks/33_trajectory_alignment.ipynb) |
| **C2 · SAMap**<br><sub>有 Ensembl ID 和蛋白序列，想保留多对多关系</sub> | [29a 准备计数和序列](notebooks/29a_samap_prepare.ipynb) → [29b 双向比对](notebooks/29b_samap_homology.ipynb) → [29c 对齐细胞](notebooks/29c_samap_alignment.ipynb) | 用 `29c_joint.h5ad` 看联合图。用可信的 `29c_alignment.pkl` 分别做 [29d 细胞对应和标签转移](notebooks/29d_samap_transfer.ipynb) 或 [29e 基因对分析](notebooks/29e_samap_gene_pairs.ipynb)，可两项都做 |
| **C3 · SATURN**<br><sub>有预计算蛋白向量、细胞标签和 CUDA，想比较宏基因</sub> | [30 检查向量覆盖率 → 训练 → 导出](notebooks/30_cross_species_saturn.ipynb) | `30_macrogenes.h5ad`。用 `X_SATURN` 找邻居，用 `X` 查看宏基因活性，回到 05 查真实 RNA 表达 |

> [!WARNING]
> 32 和 33 需要人鼠共享基因表达。不得用联合坐标、SAMap 邻接图或 SATURN 宏基因矩阵代替。34 读取 `32_profiles.csv`，无需先跑 33。

<br>

<a id="evaluate-zh"></a>

## ④ 怎么判断图谱可靠？

[31 评估 Notebook](notebooks/31_atlas_benchmark.ipynb) 分为整合评估和映射验证两部分。其他方法按各自产物核查。下表区分已有输出和需要另行复核的证据。

| 建图或映射结果 | 先看什么 | 什么时候应当回查 |
|:---|:---|:---|
| **A、B1、C1 的联合图谱** | 31 按物种比较 `31_scores.csv` 的批次混合与标签分离，查 `31_preservation.csv` 的稀有群和 `31_donor_alcs.csv` 的分类准确率损失 | 混合改善但稀有群消失或分类变差，可能过度校正。缺少跨批次重复时无法判断混合。人鼠混在一起本身无法证明对应 |
| **B2、B3 的预测** | 有独立真值时，用 31 验证块看宏 F1、逐类召回率和拒识率。无真值时看 `28_transfer.csv` 的距离、支持度、拒识和原始 marker | 高票但距离很远时保留未知可能。没有真值就不报告准确率 |
| **C1 的人鼠对应** | 32 检查供体支持、双向最佳匹配和 marker。33 核对起止细胞和已知阶段。34 复核各供体变化方向 | 弱匹配保留 `Unmatched`。DTW 可强制对齐，若发育标志不符就不解释为同一进程 |
| **C2 的 SAMap 对应** | 29d 对读两个方向的分数、邻居总权重和拒识。可用 32 的供体表达交叉核对，再换供体复跑 | 单向高分或极少邻居就给出高票时需复核。两个分类结果共用同一图，不能充当独立验证 |
| **C3 的 SATURN 对应** | 30 先查 `30_coverage.csv`。另用未参与训练的标注、原物种 marker 和独立数据复核 | 关键蛋白缺失或只有训练标签支持时，仅报告候选对应 |

<sub>对象保存在 `results/<步骤目录>/objects/`，表格在 `tables/`，图片在 `figures/`。每次建图使用独立目录，避免同名结果互相覆盖。</sub>

<br>

## 结果展示

### 跨物种比较

**两个物种用不同的名字标注细胞，怎么找出对应关系？** 在斑马鱼和热带爪蟾的胚胎图谱中，SAMap 将斑马鱼的背侧组织者与爪蟾的斯佩曼组织者联系起来。再看眼原基，它在另一物种中有两个候选伙伴。

[![斑马鱼与热带爪蟾的细胞群对应关系。眼原基同时连到眼原基和 Optic。](docs/gallery/samap_pairs_zh.svg)](docs/figure_gallery.zh-CN.md#step-29d)

<sub>每条线表示论文报告的一对候选匹配。颜色只区分名称是否相同，线宽不表示匹配强度。点图查看 pysc 的分数热图和论文原图。据 [Tarashansky 等，eLife 2021](https://doi.org/10.7554/eLife.66747) [补充表 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx) 的原始映射重绘，选取 [6 个斑马鱼细胞群](docs/gallery/samap_pairs.tsv) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)</sub>

### 按路线看结果图

| 路线 | 结果图 |
|:---|:---|
| **A2 → A3 · B1** | [联合图谱](docs/figure_gallery.zh-CN.md#step-27) → [整合评估](docs/figure_gallery.zh-CN.md#step-31) |
| **B2 · B3** | [查询映射示例](docs/figure_gallery.zh-CN.md#step-28) → [有真值时验证](docs/figure_gallery.zh-CN.md#step-31) |
| **C1** | [同源基因](docs/figure_gallery.zh-CN.md#step-26) → [scVI 整合](docs/figure_gallery.zh-CN.md#step-27) |
| **C1 · 32 → 34** | [供体表达](docs/figure_gallery.zh-CN.md#step-32) → [可选阶段变化](docs/figure_gallery.zh-CN.md#step-34) |
| **C1 · 33** | [发育轨迹对齐](docs/figure_gallery.zh-CN.md#step-33) |
| **C2** | [蛋白序列](docs/figure_gallery.zh-CN.md#step-29a) → [双向比对](docs/figure_gallery.zh-CN.md#step-29b) → [联合图谱](docs/figure_gallery.zh-CN.md#step-29c) → [标签转移](docs/figure_gallery.zh-CN.md#step-29d) 或 [基因对](docs/figure_gallery.zh-CN.md#step-29e) |
| **C3** | [SATURN 论文图](docs/figure_gallery.zh-CN.md#step-30) |

<br>

<div align="center">

[完整图集](docs/figure_gallery.zh-CN.md)　·　[人鼠造血实例](docs/atlas.md)　·　[SAMap 指南](docs/samap.md)　·　[使用手册](docs/guide.zh-CN.md)

<sub>Curated by Yueling Peng　·　<a href="docs/atlas_sources.md">Sources</a>　·　<a href="docs/gallery/SOURCES.tsv">Figure credits</a>　·　<a href="README.en.md">English</a></sub>

</div>
