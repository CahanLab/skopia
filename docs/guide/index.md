# User guide

The guide describes each part of Skopia in detail: what a tool does, where it is, its parameters and defaults, what it writes into the dataset, and the choices behind it. Use it to look things up; the [tutorials](../tutorials/index.md) are the place to learn a workflow from start to finish.

Every page starts with a **Where to find it** box giving the menu path, and most end with a table of the `.obs`, `.obsm`, `.obsp`, `.var` and `.uns` keys the tool writes. The [AnnData keys reference](../reference/anndata-keys.md) collects those tables in one place.

## Sections

[Data](data/datasets.md)
:   Loading several datasets, split view and Compare; combining datasets; saving and exporting; how Skopia decides whether a matrix holds counts or log values; the `.obs` manager.

[Viewing](viewing/embedding.md)
:   Navigating and adjusting embeddings, coloring cells by metadata, genes, gene sets or two things at once, the Display settings and highlight layers, shapes and text labels.

[Cells](cells/selecting.md)
:   Selecting cells and the cell mask, labeling and annotating, and named subsets that scope the clustering chain to part of the data.

[Analyze](analyze/preprocess.md)
:   Preprocessing, cell-cycle scoring, batch integration, PCA through Leiden, tight clusters, metacells, diffusion maps and pseudotime, differential expression and markers, cell typing with PySingleCellNet, differentiation potency with stemFinder, copy-number inference, trajectories along drawn lines, and datasets with more than one genome.

[Genes](genes/gene-panel.md)
:   The Genes panel and gene mask, gene sets and how they are scored, the gene-set library, analyzing a set, enrichment tests, and gene programs.

[Spatial](spatial/neighbors-autocorrelation.md)
:   Spatial graphs and autocorrelation, Contour zones, sections and territories, cell-type neighborhoods, ligand-receptor signaling, Localize, and merging spots.

[Plots and figures](plots/expression.md)
:   Expression heatmaps and dot plots, composition barplots, Panels, and the Figures tab that keeps every saved figure.

[Reproducibility](reproducibility.md)
:   The analysis record and notebook export, and the configuration file that sets every default.

!!! note "Labels are quoted as the app shows them"
    The docs use American spelling, but a UI label is quoted exactly as it appears, so a few labels read *Colour* or *Neighbours*.
