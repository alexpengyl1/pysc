# SAMap 29a–e · 跨物种细胞对应

[图谱分析结果图集](figure_gallery.zh-CN.md) · [Figure gallery](figure_gallery.md)

**先跑 29a → 29b → 29c，保存模型。** 之后可单独做 29d 标签转移或 29e 基因对分析。原版 29 仍可用于已准备好 FASTA 的单步分析，不用与新版串联。

**Fit once, analyze separately.** Use 29d for cell-level transfer, 29e for pairs of annotated populations. Both load the checkpoint saved by 29c. The original 29 remains a standalone shortcut.

## Inputs

Use the [05 data contract](atlas.md). Supply human and mouse files under data/ with nonnegative raw counts in layers["counts"], distinct cell names within each file, cell_type in obs and unique stable ensembl_id values in var. Use literal Unknown for unlabeled query cells. Prepare comparable tissues and developmental windows before alignment. Use a new project directory per comparison. The examples below assume the repository root as the working directory. Keep downloaded tools and analysis files out of commits.

人鼠数据分别完成质控、注释。对齐前先检查组织和阶段是否可比。一个物种内的重复基因 ID 应回到计数来源核实。29a 会给细胞条码加 hs: 或 mm: 前缀，保留原始条码。查询未注释时可运行 29d 预测，按类型汇总只会显示 Unknown，不能当作验证。29e 需要两侧独立注释。

## Environment

The pinned [upstream search script](https://github.com/atarashansky/SAMap/blob/8ffeaec17d738477d4a6302045098943a2726be7/map_genes.sh) and the Python package must match. Use a directory with no prior outputs. Register the kernel once.

```bash
# Step: install the isolated kernel and the authors' exact search script
# Input: sc-samap environment and upstream revision
# Output: Jupyter kernel and tools/SAMap/map_genes.sh
conda env create -f envs/sc-samap.yml
conda activate sc-samap
python -m ipykernel install --user --name sc-samap
python templates/00_check_env.py sc-samap
blastp -version
mkdir -p tools/SAMap
curl -fL https://raw.githubusercontent.com/atarashansky/SAMap/8ffeaec17d738477d4a6302045098943a2726be7/map_genes.sh -o tools/SAMap/map_genes.sh
```

## Run

Edit uppercase parameters in the scripts or matching notebooks before execution. For notebooks copy both utilities from templates/ and notebooks 29a–e into the project root. Relative paths assume that root.

```bash
# Step: build the reusable alignment
# Input: two annotated files, matched proteomes and the search script
# Output: ID audits, reciprocal hits, alignment model, graph and UMAPs
python templates/29a_samap_prepare.py
python templates/29b_samap_homology.py
python templates/29c_samap_alignment.py

# Step: review predictions and select a native cell-type pair for 29e
# Input: trusted local 29c model, labels and optional comparison tables
# Output: transfer scores, predictions and candidate partners
python templates/29d_samap_transfer.py
python templates/29e_samap_gene_pairs.py
```

| Step | Check before continuing | Result under results/ |
|---|---|---|
| 29a | The default Ensembl 112 archives use GRCh38 and GRCm39. Change RELEASE, URLs and assembly names together if needed. Local .fa and .fa.gz also work. | Gene audit CSVs show missing proteins. SHA256 records the actual archive contents. |
| 29b | Four BLAST threads balance local CPU use. Inspect both hit directions. A single gene may have several partners. | 29b_reciprocal.csv and maps/hsmm/ |
| 29c | Three rounds, K=20 and Pearson refinement follow upstream defaults. Two workers limit CPU use. Seed 42 cannot guarantee bitwise equality across graph backends. | 29c_alignment.pkl, 29c_joint.h5ad, UMAP by species and annotation |
| 29d | Read forward and reverse scores separately. Compare neighborhood support with logistic probabilities. | 29d_scores.csv, 29d_transfer.csv, 29d_probabilities.csv and heatmap |
| 29e | Set LEFT and RIGHT to exact names from 29d, e.g. hs_HSPC and mm_HSPC. Require multiple annotated populations per species and replicates per label. | 29e_markers.csv, 29e_partners.csv, 29e_candidate_switches.csv |

**29a 的选择规则**　读取 Ensembl FASTA 的 gene: 标记，若无则用首个字段。去掉版本号，只保留测量到的基因。每基因选最长蛋白，同长度选第一条。它未必是组织中最常见的异构体。先看 ID 表中关键 marker 是否匹配，再决定是否继续。

**29c 的使用边界**　只加载自己生成且可信的 pickle。模型包含输入数据，请按原数据的隐私要求保存。联合 h5ad 的 X 是按物种分块的 SAM 表达，跨物种空位没有表达量含义。保留原图 obsp["connectivities"]，差异分析回到 05 原始 counts。更换细胞或蛋白数据库时重跑 29a–c。只改标签时将 29d 和 29e 的 ANNOTATIONS 指向同一张 CSV，列为 cell 和 cell_type，覆盖联合对象的所有带前缀 ID。

**29d 的解读**　官方分数取两个方向平均连接权重中较大者，再按 K 归一化。一个方向很高时先查群体大小和注释粒度。每个查询细胞的标签来自指向已知参考类的加权投票。没有支持或低于 0.7 时拒识。另一路用图的 30 维 SVD 表示做逻辑回归。只有两者同意且模型概率也达到阈值才给出 consensus。检查 mass，单条弱连接也可能给出很高的投票占比。阈值需在留出的供体和未知类型上校准。

**29e 的解读**　GenePairFinder 使用 SAM 权重 0.2、最多 1000 个候选和标志基因名义 P 值 0.01。序列与表达排名变化提示需复核的基因对。检查谱系、基因树及独立供体表达后再解释。空表是允许的结果。

## Optional comparisons

- **32 → 29d**. Set PSEUDOBULK to `results/32_celltype_correspondence/tables/32_correspondence.csv`. Use matching tissue, stages and harmonized labels. 29d_comparison.csv keeps unmatched labels as missing. Compare partner ordering within each type. Spearman correlations and SAMap weights have different scales.
- **26 → 29e**. Set ORTHOLOGS to `results/26_ortholog_mapping/tables/26_pairs.csv` with human on the left. The optional alternative_partners table screens marker-supported partners whose refined weight exceeds that of a measured one-to-one partner by more than 0.3. Missing reference edges remain unscored. The margin is exploratory. A sequence hit alone cannot establish paralogy.
- The graph classifier follows the question in [the yolk sac study](atlas_sources.md), using normalized graph rows and truncated SVD here. It does not reproduce the authors' regression pipeline. It uses no query truth in training. Both predictors see the same joint graph and their agreement is not an independent accuracy estimate. Use at least two labeled reference classes.

## Tests

Run from the repository root with sc-samap registered and BLAST+ on PATH. Use a runner with nbclient and nbformat. The test only uses synthetic inputs and the staged upstream script. It does not download proteomes. The fixture rewrites tests/test_project/data/samap_test/ and the corresponding test results.

```bash
# Step: exercise the five notebooks in separate kernels
# Input: registered kernel, BLAST+ and pinned search script
# Output: test report and executed notebooks
mkdir -p tests/test_project/tools/SAMap
cp tools/SAMap/map_genes.sh tests/test_project/tools/SAMap/
python tests/run_all_tests.py 29_fixture 29a 29b 29c 29d 29e 29_contract
```

The two artificial species have 360 cells each, three shared marker blocks, 600 random peptide strings and a deliberately shorter duplicate. Tests verify isoform choice, reciprocal searches, reloads, directional scores, probability sums, gene pairs and exact-name comparison. The 26 and 32 inputs here are schema fixtures. Real human–mouse data may give weaker or absent matches.
