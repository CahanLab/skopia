# Integrate batches (fastMNN)

Samples prepared on different days, by different people or at different developmental stages differ for technical reasons as well as biological ones, and a PCA of the combined data often separates them by sample before it separates them by cell type. Integration removes the differences between batches that are shared by all cells of a kind, so that the same cell type from different samples sits together. Skopia does it with fastMNN, the mutual-nearest-neighbors method of Bioconductor's batchelor package. The result is a new embedding of corrected principal components that Neighbors, UMAP and Leiden then use; the expression matrix is not changed.

!!! where "Where to find it"
    **Analyze → Cells → Integrate batches (fastMNN) → Open Integration tool…**

## How it works

A mutual nearest neighbor (MNN) pair is two cells from different batches, each among the other's nearest neighbors in the other batch. Such pairs are taken to be the same kind of cell, so the difference between the two cells of a pair estimates the batch difference at that place ([Haghverdi et al. 2018](../../references.md#haghverdi2018)). The method needs only that the batches share some populations; a population found in one batch forms no pairs and is carried along with its neighbors.

fastMNN ([Lun 2018](../../references.md#lun2018); described for users in the OSCA book, [Amezquita et al. 2020](../../references.md#amezquita2020)) does this in a shared PCA space and merges the batches one at a time:

1. **Cosine normalization.** Each cell's log-expression over the chosen genes is divided by its length, which puts batches that were normalized separately on one scale.
2. **Multi-batch PCA.** One PCA is computed for all batches, with every batch given the same total weight, so the largest batch does not define the components.
3. **Merging along a tree.** At each step one set of cells is the reference and the other is moved onto it. MNN pairs are found between the two sides, the average difference across pairs gives the batch vector, the spread of each side along that vector is removed, and each cell of the moved side is shifted by a locally weighted average of the differences of its nearest paired cells. The merged set is the reference for the next step.

The **merge order** matters because each merge needs populations that both sides hold. In a developmental time course adjacent stages share most of their cell types and distant stages share few, so the stages should be merged in order. [Pijuan-Sala et al. 2019](../../references.md#pijuansala2019) merged their mouse gastrulation atlas this way: the samples of one stage first, largest first, and then the stages from the latest to the earliest. The tool offers three ways to set the order (see [Parameters](#parameters)).

The **variance lost** is the diagnostic to read after a run. Removing each side's spread along the batch vector also removes any biological variation that happens to lie along it. For every merge the tool reports the share of each batch's variance that was removed. The batchelor documentation treats values above 10% as a reason to look closer: they mean the two sides differed in more than batch, usually because they share too few cell types.

???+ info "Method details"
    This is a port of `batchelor::fastMNN` to Python, written from the batchelor source (version 1.29.1); nothing is called through R. Genes are centered on the mean of the batch means and each cell is weighted by 1 / sqrt(cells in its batch) when the components are found; all cells are then projected without weights (`multiBatchPCA`). In a merge, each side is first flattened along the batch vectors that the other side's earlier merges removed. The MNN search is exact, with `k` neighbors each way. The batch vector is the mean, over the moved side's paired cells, of each one's mean difference to its partners. Both sides are then flattened along it (every cell of a side gets the side's mean position along the vector), which is the step whose cost the variance lost reports and the way fastMNN avoids pairs forming only on the facing surfaces of two populations. The differences are recomputed on the flattened coordinates and each moved cell is shifted by a tricube-weighted average over its `k` nearest paired cells, with a bandwidth of *smoothing bandwidth* times the distance to the middle one.

    Where the port departs from batchelor: the PCA uses ARPACK where batchelor's default is IRLBA (both converge to the same components); the automatic order flattens each candidate pair afresh, where batchelor flattens one side cumulatively while it loops over candidates; a cell whose paired neighbors all fall outside the bandwidth gets their plain average, where batchelor returns a missing value; `restrict`, `weights` and `correct.all` are not offered and the low-rank reconstructed expression is not returned. The vectorized code is tested against a line-by-line transcription of the R function for two and three batches (agreement to 1e-9). **It has not been compared with a run of the R package itself.**

    Agreement, in the result table, is batchelor's `batch.size`: the length of the mean batch vector divided by the root-mean-square length of the per-pair vectors.

## Run it

1. Put the samples in one dataset with [Combine datasets](../data/combine.md). Combine records each cell's source in a `sample` column, which the tool preselects.
2. Normalize and log-transform ([Preprocess](preprocess.md)). The tool refuses raw counts.
3. Optional, and worth it when the samples hold many dividing cells: run [Cell cycle](cell-cycle.md), so that the next step leaves the genes of the division program out.
4. Run **Highly Variable Genes** with **Detect within groups of** set to the sample column and **Add union column** set to `true`. The union (`highly_variable__union`) holds every gene that is variable in at least one sample, and the tool preselects it.
5. Open **Analyze → Cells → Integrate batches (fastMNN)** and click **Open Integration tool…**.
6. Check the **Batch column** and choose the **Merge order**. The line under the list writes the order out, for example `((E11 + E13) + E15) + E18`: the left side of each `+` stays put and the right side is moved onto it. It is the backend's own plan for the settings as they stand.
7. Click **Integrate**. The result panel lists each merge with its pairs, agreement and variance lost.
8. Open **Analyze → Cells → Neighbors**. **PC source** now starts on the integrated embedding (`X_fastmnn`). Run Neighbors, then UMAP and Leiden as usual ([PCA, neighbors, UMAP, Leiden](cell-analysis.md)). A plain PCA is not needed.
9. Color the new UMAP by the batch column to see whether the batches mix, and by marker genes to check that distinct cell types are still apart.

With a cell mask active, only the masked cells are integrated. With a [saved subset](../cells/subsets.md) active, the result is the subset's own (`X_fastmnn_<name>`) and is listed in the subset tree.

## Parameters

| Parameter | Default | What it does |
|---|---|---|
| **Batch column** | `sample` after a Combine | The label column naming each cell's batch. Every cell in scope needs a label, and every batch needs at least `k` cells. A column of sample numbers stored as numbers is not listed; convert it to categorical in [the .obs manager](../data/obs-manager.md) first |
| **Merge order: As listed** | the column's order | A progressive merge: the first batch is the reference and each next one is merged onto everything before it. Arrows reorder the list; *reverse* and *largest first* are shortcuts. The starting order is the column's own: its categories (for a Combine, the order the files were listed), otherwise sorted with numbers read as numbers, so `E7.5` comes before `E10.5` |
| **Merge order: Group by group** | off | For batches nested in a coarser column, such as samples within stages. The samples of each group are merged first (largest first), then the groups in the order shown, which you can change. Each batch must belong to one group |
| **Merge order: Automatic** | off | At each step the two sets with the most MNN pairs between them are merged. Every pair of batches is searched first, so it takes longer. The order found is shown in the result and stored |
| **Genes** | `highly_variable__union`, else `highly_variable`, else all genes | A boolean `.var` column, or every gene |
| **Components** | 50 | Components of the multi-batch PCA, and the width of the result. Lowered, with a note, when the data allow fewer |
| **Neighbors (k)** | 20 | Neighbors searched each way when finding MNN pairs, and the paired cells averaged when a cell is moved |
| **Scale k with batch size** | off | Use this share of each side's cells as `k` when that is more than `k` (batchelor's `prop.k`) |
| **Cosine-normalize each cell** | on | Step 1 above. Turn off only when the batches were normalized together and you want distances on the original scale |
| **Smoothing bandwidth** | 3 | Width of the weighting when a cell is moved, in units of the distance to its middle paired neighbor (`ndist`) |
| **Skip a merge when agreement is under** | 0 (never) | Leaves a merge uncorrected when the pairs show no consistent difference (`min.batch.skip`) |
| **Read expression from** | `.X` | A layer holding log-normalized values, when `.X` does not |
| **Embedding name** | `fastmnn` | The result is `obsm['X_<name>']`. A run under an existing name replaces that run |

## What it writes

| Where | What |
|---|---|
| `obsm['X_fastmnn']` | Cells × components, the corrected coordinates; empty (NaN) for cells outside the mask. `X_fastmnn_<subset>` on a saved subset |
| `uns['skopia_fastmnn']['X_fastmnn']` | The run as a JSON string: parameters, the batches, the merge tree, and for each merge the pairs, agreement and variance lost per batch |
| the analysis record | One `fastmnn` step holding the resolved merge tree, so the [exported code](../reproducibility.md) replays the same merges, an automatic order included |

Nothing else changes: `.X`, the layers, `X_pca` and existing graphs are left as they were. The corrected coordinates are for building the graph, the UMAP and the clusters. Differential expression and marker genes should still be computed on the expression values, with the batch in mind.

## Tips

!!! tip "Choosing the order for a time course"
    With one sample per stage, use **As listed** in stage order. With several samples per stage, add a stage column and use **Group by group**. Start from a stage that is large and holds most cell types; batchelor's advice is that the reference should be the most diverse batch. Pijuan-Sala et al. started from the latest stage. Try both ends and compare the variance lost.

!!! tip "Dividing cells"
    The division program is shared across samples and cell types, so it shapes the components and the pairs. On three hindlimb samples (E11.5 to E15.5, 8,261 cells, 50 components, k = 20), 82% of a cell's 15 nearest neighbors in the integrated embedding were in its own cell-cycle phase; with the cell-cycle-related genes left out of the highly variable genes it was 53% (34% by chance). The components cannot be inspected or dropped after the run, and leaving the genes out did more than dropping components did. See [Cell cycle](cell-cycle.md).

!!! tip "Reading the result"
    Few pairs and low agreement at one merge mean the two sides share little; check where that batch sits in the order. Variance lost above 10% is the signal to change the order, lower `k`, or accept that those batches should not be forced together. If the same cell type stays split by batch, raise `k`. If distinct cell types are pulled together, lower it.

!!! warning "Mixing is not the goal by itself"
    Stages of a time course hold different cells, so full mixing of the samples would be an error. Judge the result by whether cell types that exist in several samples sit together while types unique to one stage stay apart.

One measurement, to show the size of the effect. Four mouse hindlimb samples (E11.5, E13.5, E15.5, E18.5; [Kelly et al. 2020](../../references.md#kelly2020)), 10,272 cells, combined, filtered to genes detected in at least 8 cells, normalized and log-transformed; 4,205 genes in the union of 2,000 highly variable genes per sample; 50 components, k = 20. Scores use each cell's 15 nearest neighbors in the embedding.

| Embedding | Neighbors from another sample | Same-sample neighbors in the cell's own cluster | Largest variance lost |
|---|---|---|---|
| PCA of the combined data, same genes | 0.17 | 0.88 | |
| fastMNN, earliest stage first | 0.42 | 0.87 | 1.6% |
| fastMNN, latest stage first | 0.42 | 0.83 | 3.9% |
| fastMNN, automatic order | 0.43 | 0.85 | 4.6% |

Full mixing of these four samples would give 0.75 in the first column. The third column is a check that structure within a sample survives: clusters were called on each sample alone (Leiden, resolution 1.0, 17 to 19 clusters per sample), and the score is the share of a cell's nearest neighbors from its own sample that carry its cluster. These samples have no cell type labels, so whether distinct types were merged across stages was not tested directly. Each run took under 3 s on an Apple Silicon laptop. On a synthetic matrix of 100,000 cells in 20 batches and 2,000 genes, the PCA took 21 s and the merges 10 s on the same machine.

A second case shows the limit. A 713-cell sample of the [Pijuan-Sala et al. 2019](../../references.md#pijuansala2019) atlas (seven stages of 72 to 136 cells; 36 annotated cell types with a median of 20 cells each; 2,000 genes, 50 components, k = 20) was integrated by stage, earliest first. The share of a cell's 15 nearest neighbors from another stage rose from 0.60 to 0.75, and the share carrying the cell's own cell type fell from 0.65 to 0.57 (0.60 at k = 3; the other merge orders gave 0.56 to 0.59). With about three cells of a type in each stage, the pairs cannot match types reliably, and some resolution between types is lost. A batch needs enough cells of every population it shares with the others. Check a result against known markers before using it, and distrust it when the batches are this small.

## Related

- [Combine datasets](../data/combine.md): put the samples in one dataset first
- [Preprocess](preprocess.md): normalization and highly variable genes within each sample
- [PCA, neighbors, UMAP, Leiden](cell-analysis.md): Neighbors reads the integrated embedding
- [Named subsets and the subset tree](../cells/subsets.md): integrate one population on its own
- [Reproducibility](../reproducibility.md): the recorded step and its code export
- [What Skopia writes to AnnData](../../reference/anndata-keys.md)
