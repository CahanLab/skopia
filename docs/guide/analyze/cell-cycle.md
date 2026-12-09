# Cell cycle

Dividing cells of any type share a large gene program. Left among the highly variable genes, it pulls the S and G2/M cells of a cell type together in the PCA and the clusters, and in a batch integration it helps decide which cells are paired across samples. This step scores every cell for S and G2/M and flags the genes that follow the scores, so that feature selection can leave them out. It regresses nothing out and removes no gene: cell types and stages do differ in how much they divide, and that difference stays in the data.

!!! where "Where to find it"
    **Analyze → Preprocess → Cell cycle → Open Cell cycle tool…**

## How it works

The handling is the one in cryten, the Cahan lab's clustering pipeline, ported to Skopia.

1. **Scores.** Every cell gets an S and a G2/M score from two gene lists (scanpy's `score_genes_cell_cycle`; the shipped lists are those of [Tirosh et al. 2016](../../references.md#tirosh2016)). A score is the mean of the listed genes minus the mean of control genes of similar average expression.
2. **Genes that follow the scores.** The two lists name about a hundred genes, and the program is several times larger. A gene is *cell-cycle related* if it is listed, or if its Pearson correlation with the S or the G2/M score is above a threshold (0.15). Only genes that rise with a score count. A highly expressed gene falls a little in dividing cells because the program takes a share of the counts, and that dilution is no reason to drop it.
3. **Within groups of similar cells.** A marker of a cell type that divides more than the others follows the scores across all cells without belonging to the program. Inside the cell types it does not. So the correlation is taken within groups: the group mean is removed from the gene and from the score first. The groups come from a clustering in which no gene that follows the scores over all cells is a feature, so the cycle cannot have shaped them. Label columns you pick, such as the sample, are crossed with those groups.
4. **Leaving the genes out.** The flagged genes go to a True/False `.var` column, `cell_cycle_related`. [Highly Variable Genes](preprocess.md#leave-out-genes-in) leaves the genes of that column out of its candidates by default. PCA and [Integrate batches](integration.md) read the HVG column, so they follow without a setting of their own.

The scores are relative to the cells scored. They average about zero whether 2% or all of the cells divide, so they cannot say how many cells divide, and the **phase** (scanpy's rule: S or G2M, whichever score is higher, if it is above zero) labels about half of a resting population S or G2M all the same. The absolute measure is `pct_cell_cycle`, the percent of a cell's counts that fall on the listed genes. cryten's documentation gives two medians for orientation: 0.12% in resting human blood (PBMC 10k v3) and 1.87% in mouse embryos at gastrulation (a subset of [Pijuan-Sala et al. 2019](../../references.md#pijuansala2019)).

???+ info "Method details"
    The automatic groups are made as cryten makes them: up to 4,000 highly variable genes (`cell_ranger` on the log values) among the detected genes that do not follow the scores over all cells, a PCA of centered, unscaled values with 30 components, scanpy's neighbor graph with 15 neighbors, and Leiden at resolution 0.1 (2 iterations). The resolution is low on purpose, since the groups only have to hold cell types apart.

    With the same settings the port gives cryten's numbers: the test suite compares scores, correlations, groups and the flagged genes with cryten 0.26.0 when that package can be imported. Where the port departs: the grouping PCA always uses 30 components (cryten can choose the number from the elbow of the variance); a listed gene stays flagged when no cell in scope expresses it; and the groups can be crossed with label columns.

## Run it

1. Normalize and log-transform ([Preprocess](preprocess.md)). The tool refuses raw counts.
2. Open **Analyze → Preprocess → Cell cycle** and click **Open Cell cycle tool…**.
3. Check the line under **S and G2/M gene lists**. It says how many genes of each list these cells express and where the lists came from; the species is guessed from the gene names.
4. In a dataset made by [Combine datasets](../data/combine.md), the `sample` column is preselected under **And within**, so that a difference between samples is not read as a correlation.
5. Click **Run**. On 8,261 cells and 14,913 genes it took 24 s on a MacBook.
6. Read the gene table once per tissue. A cell type marker among the *found* genes means the groups were too coarse: add a label column, or raise the threshold.
7. Run **Highly Variable Genes** again. Its **Leave out genes in** row now has `cell_cycle_related` lit, and the result says how many genes were left out. Then run PCA or Integrate batches as usual.

With a cell mask active, only the masked cells are scored. The other cells get no score and the phase `unassigned`, and the gene flag describes the masked cells.

## Parameters

| Parameter | Default | What it does |
|---|---|---|
| **S and G2/M gene lists** | shipped lists | The lists of [Tirosh et al. 2016](../../references.md#tirosh2016) for human or mouse, or **Two .var columns** that hold your own lists as True/False columns (a gene set's `⋯` → **Save as .var column…** writes one). A file that carries its own gene annotation with `cell_cycle_s` and `cell_cycle_g2m` columns, as a cryten object does, is read from those |
| **Species** | guessed from the gene names | `human` or `mouse`, for the shipped lists |
| **Also flag genes that rise with a score** | on | Off scores the cells and flags only the listed genes |
| **Correlation above** | 0.15 | A gene is flagged when its correlation with the S or the G2/M score, within the groups, is above this |
| **Within groups of similar cells, found automatically** | on | Step 3 above. Off, the label columns alone are the groups |
| **And within** | `sample` after a Combine | Label columns crossed with the automatic groups. At least one grouping is required |
| **Resolution of the automatic groups** | 0.1 | Leiden resolution of the grouping (under *More settings*) |
| **Gene flag** | `cell_cycle_related` | The `.var` column written. Highly Variable Genes leaves out `cell_cycle_related` by default; under another name, pick the column there yourself |

Each list needs 5 detected genes. A run on a dataset that already has the columns replaces them.

## What it writes

| Where | What |
|---|---|
| `obs['S_score']`, `obs['G2M_score']` | The two scores; empty (NaN) for cells outside the mask |
| `obs['phase']` | `G1`, `S` or `G2M` by scanpy's rule; `unassigned` outside the mask |
| `obs['pct_cell_cycle']` | Percent of the cell's counts in the listed genes. Written only when the file has a `counts` layer |
| `var['cell_cycle_related']` | True for the listed genes and for every gene found to follow a score |
| `uns['skopia_cell_cycle']` | The run as a JSON string: parameters, counts, and the table of related genes with their correlations within the groups and over all cells |
| `uns['phase_colors']` | Colors of the phase labels |
| the analysis record | One `cell_cycle` step; the [exported code](../reproducibility.md) replays it through Skopia's own call |

`.X`, the layers and every gene stay as they were. The step refuses to overwrite an `obs['phase']` column that holds other labels, or a gene flag column that is not True/False.

## Tips

!!! tip "Why exclude genes and not components"
    Measured on three combined mouse hindlimb samples (E11.5, E13.5, E15.5; 8,261 cells; [Kelly et al. 2020](../../references.md#kelly2020)), integrated with fastMNN (earliest first, 50 components, k = 20) on about 3,200 genes (2,000 per sample by `cell_ranger`, union), and scored as the share of a cell's 15 nearest neighbors in its own phase:

    | Genes left out | Genes flagged | Neighbors in the cell's own phase |
    |---|---|---|
    | none | 0 | 0.82 |
    | correlation above 0.25 | 306 | 0.55 |
    | correlation above 0.15 (default) | 614 | 0.53 |
    | correlation above 0.10 | 1,129 | 0.52 |
    | correlation above 0.05 | 2,802 | 0.49 |

    Chance is 0.34, and neighbors drawn at random from the same sample and the same automatic group would give 0.40, since samples and cell types differ in how much they divide. Taking only the 60 listed genes that were among the highly variable genes out of the gene set gave 0.74. Keeping every gene and dropping the corrected components that follow a score instead gave 0.66 with 7 of the 50 dropped (correlation with a score of 0.3 or more) and 0.58 with 15 dropped (0.2 or more). Every measure here derives from the same scores that define the found genes, so part of the fall is by construction.

!!! warning "Some of the cycle stays"
    In the table, the strongest 300 genes account for nearly all of the effect, and lowering the threshold to 0.05 flags 2,802 genes for little more. The embedding does not reach the 0.40 that composition alone would give. A lower threshold is therefore not the way to remove the rest, and it risks dropping genes that mark cell types.

!!! note "Samples mixed slightly less"
    In the same runs the share of neighbors from another sample went from 0.40 to 0.37 with the default exclusion (0.67 would be full mixing). Dividing cells of different samples had been pairing through the shared program.

!!! note "What was not checked"
    Whether distinct cell types stay apart after the exclusion was not measured: these samples have no cell type labels that were made without the cycle genes.

## Related

- [Preprocess](preprocess.md): Highly Variable Genes and its **Leave out genes in** row
- [Integrate batches (fastMNN)](integration.md)
- [PCA, neighbors, UMAP, Leiden](cell-analysis.md)
- [Exclude Genes by type](preprocess.md#by-gene-type): the same two lists as named sets, for removing or marking the listed genes alone
