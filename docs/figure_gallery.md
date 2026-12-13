<a id="top"></a>

# Cross-species figure gallery

[README](../README.en.md) · [中文](figure_gallery.zh-CN.md) · [English](figure_gallery.md) · [SOURCES.tsv](gallery/SOURCES.tsv)

Choose a question. For standalone 29 scores see 29d. Two separate synthetic fixtures illustrate outputs and cannot rank methods. Only 29c and 29d save the displayed plots directly. Other examples use saved objects or tables. Click published figures for full resolution. All paper figures are reproduced unchanged under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

| Question | Notebook | Result |
|---|---|---|
| [How many genes survive filtering?](#step-26) | [26](../notebooks/26_ortholog_mapping.ipynb) | `26_retention.csv` |
| [Are cell identities still distinct after integration?](#step-27) | [27](../notebooks/27_atlas_integration.ipynb) | `27_atlas.h5ad` |
| [Which queries are difficult to label?](#step-28) | [28](../notebooks/28_reference_mapping_scarches.ipynb) | `28_transfer.csv` |
| [Are the protein inputs plausible?](#step-29a) | [29a](../notebooks/29a_samap_prepare.ipynb) | `29a_hs_ids.csv` |
| [Do reciprocal sequence hits agree?](#step-29b) | [29b](../notebooks/29b_samap_homology.ipynb) | `29b_reciprocal.csv` |
| [Which populations share neighborhoods?](#step-29c) | [29c](../notebooks/29c_samap_alignment.ipynb) | `29c_joint.h5ad` |
| [How do differently named populations match?](#step-29d) | [29d](../notebooks/29d_samap_transfer.ipynb) | `29d_scores.csv` |
| [Do sequence and expression favor the same partner?](#step-29e) | [29e](../notebooks/29e_samap_gene_pairs.ipynb) | `29e_partners.csv` |
| [Which cells share macrogene features?](#step-30) | [30](../notebooks/30_cross_species_saturn.ipynb) | `30_macrogenes.h5ad` |
| [Did integration reduce cell-type separation?](#step-31) | [31](../notebooks/31_atlas_benchmark.ipynb) | `31_donor_alcs.csv` |
| [Are the closest expression matches reciprocal?](#step-32) | [32](../notebooks/32_celltype_correspondence.ipynb) | `32_correspondence.csv` |
| [Where do developmental trajectories diverge?](#step-33) | [33](../notebooks/33_trajectory_alignment.ipynb) | `33_alignment.csv` |
| [Do orthologs change in the same direction?](#step-34) | [34](../notebooks/34_conserved_gene_programs.ipynb) | `34_effects.csv` |

<a id="step-26"></a>

## 26 · How many genes survive filtering?

[Notebook](../notebooks/26_ortholog_mapping.ipynb) · [Python](../templates/26_ortholog_mapping.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/26_ortholog_mapping/tables/26_retention.csv")
d.plot.bar(x='species', y='fraction', ylim=(0,1), rot=0)
```

**pysc simulation**

<img src="gallery/demo/26.png" width="590" alt="How many genes survive filtering? 26">

Check each native gene denominator and look for missing markers even when fractions agree.

**Published examples** · Panel b shows species separation after concatenation. This step only checks feature coverage.

| [<img src="gallery/published/Song2023_Fig4.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 4">](gallery/published/Song2023_Fig4.png)<br>[Song et al. · Nature Communications 2023 · Fig. 4](https://doi.org/10.1038/s41467-023-41855-w) |
|---|

<a id="step-27"></a>

## 27 · Are cell identities still distinct after integration?

[Notebook](../notebooks/27_atlas_integration.ipynb) · [Python](../templates/27_atlas_integration.py) · [↑](#top)


```python
import scanpy as sc
a = sc.read_h5ad("results/27_atlas_integration/objects/27_atlas.h5ad")
sc.pp.neighbors(a, use_rep='X_scVI')
sc.tl.umap(a)
sc.pl.umap(a, color=['species','label'])
```

**pysc simulation**

<img src="gallery/demo/27.png" width="590" alt="Are cell identities still distinct after integration? 27">

Compare species and labels at identical coordinates. If distinct types collapse, check accuracy in 31.

**Published examples** · Compare pancreas b–c and embryo b across algorithms. Here we fit one scVI model.

| [<img src="gallery/published/Song2023_Fig4.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 4">](gallery/published/Song2023_Fig4.png)<br>[Song et al. · Nature Communications 2023 · Fig. 4](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Song2023_Fig5.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 5">](gallery/published/Song2023_Fig5.png)<br>[Song et al. · Nature Communications 2023 · Fig. 5](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|

<a id="step-28"></a>

## 28 · Which queries are difficult to label?

[Notebook](../notebooks/28_reference_mapping_scarches.ipynb) · [Python](../templates/28_reference_mapping_scarches.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/28_reference_mapping_scarches/tables/28_transfer.csv")
d.boxplot(column='confidence', by='prediction')
```

**pysc simulation**

<img src="gallery/demo/28.png" width="590" alt="Which queries are difficult to label? 28">

Read vote fractions by prediction. Unknown marks rejection. Check errors on held-out labels even for high votes.

**Published examples** · These evaluate annotation agreement and cross-species classification. A scArches vote fraction cannot be compared directly to ARI.

| [<img src="gallery/published/Song2023_Fig7.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 7">](gallery/published/Song2023_Fig7.png)<br>[Song et al. · Nature Communications 2023 · Fig. 7](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Rosen2024_Fig3.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 3">](gallery/published/Rosen2024_Fig3.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 3](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|

<a id="step-29a"></a>

## 29a · Are the protein inputs plausible?

[Notebook](../notebooks/29a_samap_prepare.ipynb) · [Python](../templates/29a_samap_prepare.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/29a_samap_prepare/tables/29a_hs_ids.csv")
d.length.plot.hist()
```

**pysc simulation**

<img src="gallery/demo/29a.png" width="590" alt="Are the protein inputs plausible? 29a">

Check for truncated sequences in both species. All simulated peptides have length 90 by design.

**Published examples** · Panel A shows partner expression downstream. This audit checks input IDs and lengths only.

| [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) |
|---|

<a id="step-29b"></a>

## 29b · Do reciprocal sequence hits agree?

[Notebook](../notebooks/29b_samap_homology.ipynb) · [Python](../templates/29b_samap_homology.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/29b_samap_homology/tables/29b_reciprocal.csv")
d.plot.scatter(x='forward_bits', y='reverse_bits',alpha=.3)
```

**pysc simulation**

<img src="gallery/demo/29b.png" width="590" alt="Do reciprocal sequence hits agree? 29b">

Inspect lengths and coverage for off-diagonal hits. One gene can have multiple partners.

**Published examples** · Compare the expression evidence in A. Both axes here use sequence only, before 29e.

| [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) |
|---|

<a id="step-29c"></a>

## 29c · Which populations share neighborhoods?

[Notebook](../notebooks/29c_samap_alignment.ipynb) · [Python](../templates/29c_samap_alignment.py) · [↑](#top)


```python
import scanpy as sc
a = sc.read_h5ad("results/29c_samap_alignment/objects/29c_joint.h5ad")
sc.pl.umap(a, color=['species','annotation'])
```

**pysc simulation**

<img src="gallery/demo/29c_umap_annotation.png" width="370" alt="Which populations share neighborhoods? 29c_umap_annotation"> <img src="gallery/demo/29c_umap_species.png" width="370" alt="Which populations share neighborhoods? 29c_umap_species">

Each cell occupies the same position in both views. Check graph edges in obsp['connectivities'] before inferring correspondence.

**Published examples** · Compare fish and frog A with flatworms A. Authors highlight selected populations. Our views retain native labels.

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Tarashansky2021_Fig4.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 4">](gallery/published/Tarashansky2021_Fig4.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 4](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Song2023_Fig5.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 5">](gallery/published/Song2023_Fig5.png)<br>[Song et al. · Nature Communications 2023 · Fig. 5](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|---|

<a id="step-29d"></a>

## 29d · How do differently named populations match?

[Notebook](../notebooks/29d_samap_transfer.ipynb) · [Python](../templates/29d_samap_transfer.py) · [↑](#top)

The homepage diagram uses the `Original mappings` columns in [Supplementary file 3](https://cdn.elifesciences.org/articles/66747/elife-66747-supp3-v2.xlsx). The [extract](gallery/samap_pairs.tsv) retains source row numbers and up to two partners per zebrafish population. Unshown pairs may still have nonzero scores. The separate pysc simulation below shows how to inspect a full score matrix.

```python
import pandas as pd
d = pd.read_csv("results/29d_samap_transfer/tables/29d_scores.csv")
m=d.set_index(d.columns[0])
import seaborn as sns
sns.heatmap(m, cmap='Blues')
```

**pysc simulation**

<img src="gallery/demo/29d_correspondence.png" width="590" alt="How do differently named populations match? 29d_correspondence">

Rows are reference types and columns are query types. Check both directional tables and transfer.csv for asymmetric support.

**Published examples** · Figure 2B filters links into ribbons. The heatmap keeps all scores. They are not cell counts.

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Tarashansky2021_Fig4.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 4">](gallery/published/Tarashansky2021_Fig4.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 4](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Song2023_Fig7.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 7">](gallery/published/Song2023_Fig7.png)<br>[Song et al. · Nature Communications 2023 · Fig. 7](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|---|

<a id="step-29e"></a>

## 29e · Do sequence and expression favor the same partner?

[Notebook](../notebooks/29e_samap_gene_pairs.ipynb) · [Python](../templates/29e_samap_gene_pairs.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/29e_samap_gene_pairs/tables/29e_partners.csv")
d.plot.scatter(x='blast',y='correlation',alpha=.4)
```

**pysc simulation**

<img src="gallery/demo/29e.png" width="590" alt="Do sequence and expression favor the same partner? 29e">

One point per pair. Compare ranks within each left gene. A simulation may yield no switches.

**Published examples** · Inspect expression in 3A. A rank change alone cannot establish functional replacement. SATURN Fig. 2 interprets weighted features.

| [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Rosen2024_Fig2.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 2">](gallery/published/Rosen2024_Fig2.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 2](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|

<a id="step-30"></a>

## 30 · Which cells share macrogene features?

[Notebook](../notebooks/30_cross_species_saturn.ipynb) · [Python](../templates/30_cross_species_saturn.py) · [↑](#top)


```python
import scanpy as sc
a = sc.read_h5ad("results/30_cross_species_saturn/objects/30_macrogenes.h5ad")
sc.pp.neighbors(a, use_rep='X_SATURN')
sc.tl.umap(a)
sc.pl.umap(a)
print(a.X.shape)
```

**Published examples only. Local GPU training pending.**

Inspect the embedding and macrogene activities in X. Interpret individual genes using model weights and native expression.

**Published examples** · See 4a for the joint embedding, 2 for weights and 3 for transfer tests. The template exports the object only.

| [<img src="gallery/published/Rosen2024_Fig4.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 4">](gallery/published/Rosen2024_Fig4.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 4](https://doi.org/10.1038/s41592-024-02191-z) | [<img src="gallery/published/Rosen2024_Fig2.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 2">](gallery/published/Rosen2024_Fig2.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 2](https://doi.org/10.1038/s41592-024-02191-z) | [<img src="gallery/published/Rosen2024_Fig3.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 3">](gallery/published/Rosen2024_Fig3.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 3](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|---|

<a id="step-31"></a>

## 31 · Did integration reduce cell-type separation?

[Notebook](../notebooks/31_atlas_benchmark.ipynb) · [Python](../templates/31_atlas_benchmark.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/31_atlas_benchmark/tables/31_donor_alcs.csv")
d.set_index('species')[['before','after']].plot.bar(rot=0,ylim=(0,1))
```

**pysc simulation**

<img src="gallery/demo/31.png" width="590" alt="Did integration reduce cell-type separation? 31">

Compare held-out donor accuracy within each species. Inspect rare-type recall where accuracy falls.

**Published examples** · Fig. 3 measures accuracy loss and Fig. 2 balances mixing and conservation. Here logistic regression holds out donors after fitting representations on all cells.

| [<img src="gallery/published/Song2023_Fig3.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 3">](gallery/published/Song2023_Fig3.png)<br>[Song et al. · Nature Communications 2023 · Fig. 3](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Song2023_Fig2.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 2">](gallery/published/Song2023_Fig2.png)<br>[Song et al. · Nature Communications 2023 · Fig. 2](https://doi.org/10.1038/s41467-023-41855-w) | [<img src="gallery/published/Song2023_Fig7.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 7">](gallery/published/Song2023_Fig7.png)<br>[Song et al. · Nature Communications 2023 · Fig. 7](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|---|

<a id="step-32"></a>

## 32 · Are the closest expression matches reciprocal?

[Notebook](../notebooks/32_celltype_correspondence.ipynb) · [Python](../templates/32_celltype_correspondence.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/32_celltype_correspondence/tables/32_correspondence.csv")
import seaborn as sns
sns.heatmap(d.set_index('label'),center=0,vmin=-1,vmax=1)
```

**pysc simulation**

<img src="gallery/demo/32.png" width="590" alt="Are the closest expression matches reciprocal? 32">

Compare row and column maxima with matches.csv at matched stages. Inspect ties. Rows are human and columns mouse.

**Published examples** · Figure 2B shows population links. Donor pseudobulk Spearman correlations use a different scale from graph scores.

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Rosen2024_Fig4.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 4">](gallery/published/Rosen2024_Fig4.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 4](https://doi.org/10.1038/s41592-024-02191-z) |
|---|---|

<a id="step-33"></a>

## 33 · Where do developmental trajectories diverge?

[Notebook](../notebooks/33_trajectory_alignment.ipynb) · [Python](../templates/33_trajectory_alignment.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/33_trajectory_alignment/tables/33_alignment.csv")
d.plot(x='human_bin',y='mouse_bin',marker='o',legend=False,ylabel='mouse_bin')
```

**pysc simulation**

<img src="gallery/demo/33.png" width="590" alt="Where do developmental trajectories diverge? 33">

Flat or vertical segments map multiple bins to one. Check roots and sampling density first.

**Published examples** · Figure 2C compares observed stages. Our DTW path aligns pseudotime bins and cannot assign chronological age.

| [<img src="gallery/published/Tarashansky2021_Fig2.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 2">](gallery/published/Tarashansky2021_Fig2.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 2](https://doi.org/10.7554/eLife.66747) | [<img src="gallery/published/Song2023_Fig5.png" width="300" alt="Song et al. · Nature Communications 2023 · Fig. 5">](gallery/published/Song2023_Fig5.png)<br>[Song et al. · Nature Communications 2023 · Fig. 5](https://doi.org/10.1038/s41467-023-41855-w) |
|---|---|

<a id="step-34"></a>

## 34 · Do orthologs change in the same direction?

[Notebook](../notebooks/34_conserved_gene_programs.ipynb) · [Python](../templates/34_conserved_gene_programs.py) · [↑](#top)


```python
import pandas as pd
d = pd.read_csv("results/34_conserved_gene_programs/tables/34_effects.csv")
ax=d.plot.scatter(x='human',y='mouse')
ax.axhline(0,color='grey')
ax.axvline(0,color='grey')
```

**pysc simulation**

<img src="gallery/demo/34.png" width="590" alt="Do orthologs change in the same direction? 34">

Each point is a gene. Upper right rises in both species and lower left falls in both. Check effect sizes and validate with replicates.

**Published examples** · Fig. 2 compares macrogenes and Fig. 3 compares partners. Here each axis is late minus early log CPM within species using manually matched windows.

| [<img src="gallery/published/Rosen2024_Fig2.png" width="300" alt="Rosen et al. · Nature Methods 2024 · Fig. 2">](gallery/published/Rosen2024_Fig2.png)<br>[Rosen et al. · Nature Methods 2024 · Fig. 2](https://doi.org/10.1038/s41592-024-02191-z) | [<img src="gallery/published/Tarashansky2021_Fig3.jpg" width="300" alt="Tarashansky et al. · eLife 2021 · Fig. 3">](gallery/published/Tarashansky2021_Fig3.jpg)<br>[Tarashansky et al. · eLife 2021 · Fig. 3](https://doi.org/10.7554/eLife.66747) |
|---|---|
