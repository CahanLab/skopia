# Metacells

A metacell is a small group of highly similar cells whose profiles are combined into one. Summing the counts of a handful of near-identical cells removes most of the dropout and sampling noise of single cells, and the result is a dataset several times smaller that keeps far more heterogeneity than cluster averages do. The Metacells tool builds them by similarity or from your annotation and opens the result as a new dataset in its own tab, where every other tool works on it as on any single-cell dataset.

!!! where "Where to find it"
    **Analyze → Cells → Metacells → Open Metacells tool…**

## How it works

There are two ways to group the cells.

**By similarity** follows SuperCell ([Bilous et al. 2022](../../references.md#bilous2022)): walktrap community detection ([Pons & Latapy 2006](../../references.md#pons2006)) on the kNN graph the dataset already has, with the merge tree cut so that the number of metacells is the number of cells divided by *cells per metacell* (the graining level, gamma). No new embedding or graph is computed, so the metacells reflect the genes, PCs and neighbors you chose. Optionally, no metacell may mix the labels of a column you pick (the sample, or a cell type annotation): edges between cells with different labels are ignored, so the metacells are built separately inside each label. A review of the methods ([Bilous et al. 2024](../../references.md#bilous2024)) recommends building metacells per sample or condition for this reason, and per annotation when one is trusted.

**By annotation** makes one metacell per combination of the labels you pick, for example each cell type in each sample. This is a pseudobulk.

Either way the member cells are then **aggregated**: the sum of raw counts, or the mean of the current matrix.

???+ info "Method details"
    Each connected piece of the graph gets round(size / gamma) metacells, at least one, so the total is close to n / gamma but not exactly it; a cell left without edges is a metacell of its own. Walktrap uses walks of length 4 (igraph's default, as in SuperCell) and is deterministic. Its cost grows roughly with the square of the number of cells (2 s for 9,000 cells and 95 s for 50,000 on the development machine), so a connected piece above 20,000 cells is first cut into Leiden blocks and each block is partitioned on its own. Metacell sizes are uneven, as in SuperCell: walktrap follows the graph, so dense regions give larger metacells.

    Other metacell methods take different routes: MetaCell and Metacell-2 ([Baran et al. 2019](../../references.md#baran2019); [Ben-Kiki et al. 2022](../../references.md#benkiki2022)) partition a kNN graph with their own resampling and divide-and-conquer schemes, and SEACells ([Persad et al. 2023](../../references.md#persad2023)) uses kernel archetypal analysis. SuperCell's approach was chosen because it needs only the existing kNN graph and has one parameter with a direct meaning.

## Run it

1. For grouping by similarity, build a graph with **Neighbors** first ([PCA, neighbors, UMAP, Leiden](cell-analysis.md)). Grouping by annotation needs no graph.
2. Open **Analyze → Cells → Metacells** and click **Open Metacells tool…**.
3. Choose **By similarity** or **By annotation**.
4. By similarity: check **Cells per metacell** (the suggestion and its reason are shown), pick the **kNN graph**, and optionally click the columns under **Keep each metacell within**. By annotation: click the columns under **Group cells by**, in the order you want them named.
5. Choose how to **Aggregate**, and optionally the columns to **Report purity for**.
6. Click **Create metacell dataset**. The new dataset opens in its own tab, and the tool shows a summary: how many metacells, their sizes, the counts per metacell, and the purity of each column you asked about.
7. Use **File → Save** to keep it. It is not saved automatically.

With a cell mask active, only the masked cells are grouped.

In the new dataset, start at **Normalize** when it holds summed counts ([Preprocess](preprocess.md)). The embeddings it opens with are the member cells' mean positions, good for a first look; run PCA, Neighbors and UMAP on the metacells for analysis.

## Parameters

| Parameter | Default | What it does |
|---|---|---|
| **Mode** | By similarity (By annotation when the dataset has no graph) | How cells are grouped |
| **Cells per metacell** | suggested from the data | Graining level, gamma: the mean number of cells per metacell |
| **kNN graph** | the dataset default graph | The graph walktrap runs on |
| **Keep each metacell within** | none | Label columns no metacell may mix |
| **Group cells by** | none | By annotation: one metacell per combination of these columns' labels |
| **Aggregate** | Automatic | **Sum of raw counts** (the `counts` layer, else `X` when it holds whole numbers) or **Mean of X as it stands**. Automatic sums when raw counts exist and averages otherwise. |
| **Report purity for** | none | Label columns whose purity is reported and stored, besides the grouping columns |
| **Membership column** | `metacell` | Column added to the source dataset with each cell's metacell id |

**The suggested cells per metacell** aims at 160,000 total counts per metacell, Metacell-2's default target: 160,000 divided by the median counts per cell, kept within 10 to 50. That range is the one SuperCell documents and over which the review found downstream results consistent. A dataset without raw counts gets 20, SuperCell 2.0's default. The suggestion is lowered when it would leave fewer than 50 metacells. Do not choose the value by a clustering score such as silhouette or modularity; the review found those misleading for this purpose. Choose it by how many counts and how many metacells you need.

**Sum or mean.** Summed raw counts are right for anything downstream, including differential expression: the new dataset is normalized like any other. Means of a normalized matrix suit display and scoring only.

## What it writes

In the **source dataset**:

| Where | What |
|---|---|
| `obs['metacell']` | Each cell's metacell id; NaN outside the cell mask |

The **new dataset** (`<source name>_metacells.h5ad`, one row per metacell):

| Where | What |
|---|---|
| `X` | The aggregate: summed counts or means |
| `layers['counts']` | The summed counts, for a sum |
| `obs_names` | `mc_0`, `mc_1`, … by similarity; the labels joined with ` | ` by annotation |
| `obs['metacell_id']`, `obs['n_cells']` | The id used in the source's membership column, and the number of member cells |
| `obs[<label column>]` | Each label column of the source, as the majority label of the member cells, with the source's colors. A text column with more labels than metacells (cell barcodes, say) is left out. |
| `obs[<label column>_purity]` | For the grouping columns and those you asked for: the share of member cells carrying the majority label |
| `obs[<numeric column>]` | The mean over the member cells; a true/false column becomes the share that are true |
| `obsm[...]` | Every embedding, as the mean position of the member cells |
| `uns['skopia_metacells']` | The run: source file, mode, cells per metacell, graph, grouping columns, aggregation, time |

Graphs, PCA loadings and other results of the source are not carried over: they describe the cells, not the metacells.

## Tips and pitfalls

!!! warning "Metacells are not equally reliable"
    A metacell of 3 cells is noisier than one of 60. Skopia's tests do not weight by `n_cells`, so check that a result does not rest on the smallest metacells; filtering on `n_cells` in the new dataset is a simple guard. The review recommends size-aware downstream methods where available.

- **Per-cell QC columns become means.** `total_counts` in the new dataset is the mean of the member cells' values, not the metacell's own total. Recompute QC metrics on the metacells if you need them.
- **Purity is your check on the grouping.** Ask for the purity of an annotation you did not constrain on. Low purity means metacells mix what you consider different cells: lower the cells per metacell, or keep metacells within that column.
- **Constraining adds metacells.** Each label and each connected piece is rounded separately, and stray cells become their own metacells, so a constrained run gives somewhat more metacells than n / gamma (1,003 against an expected 919 for 9,186 limb mesenchyme cells at 10 per metacell kept within 13 cell types).
- **Rare populations.** A population smaller than the cells per metacell can be absorbed by its neighbors. Keep metacells within an annotation that names it, or lower the value.
- **Do not treat metacells as cells for counting.** Proportions of metacells are not proportions of cells; use `n_cells`.
- **Two runs give two tabs with the same name.** The tab shows the number of metacells; rename on save.

## Related

- [PCA, neighbors, UMAP, Leiden](cell-analysis.md)
- [Tight clusters](tight-clusters.md)
- [Datasets, split view and compare](../data/datasets.md)
- [Merge spots](../spatial/merge-spots.md): the spatial counterpart
- [Preprocess](preprocess.md)
