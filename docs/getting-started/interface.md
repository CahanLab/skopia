# The interface

A map of the Skopia window. Each region gets a sentence or two and a link to the guide page that covers it in detail.

<!-- screenshot: the full window on the toy dataset, with the header, Cells panel, center tabs and Genes panel labeled -->

The window has four parts: the **header** across the top, the **Cells** panel on the left, the **center** with its tabs, and the **Genes** panel on the right. The Cells panel collapses with the ◀ at its top corner.

## Header

At the left, under the Skopia name, is the version (hover it for the commit), then the loaded file's name and its cell and gene counts. When cells are selected, the header also reports how many, with **Invert** and **Clear**.

The menus and buttons, left to right:

**File**
:   **Load…**, **Combine datasets…**, **Export…**, **Analysis record…**, **Clear all gene sets…** and **New session…**. Loading is covered in [Load your data](loading-data.md) and [Datasets, split view and compare](../guide/data/datasets.md); combining in [Combine datasets](../guide/data/combine.md); export and new sessions in [Save and export](../guide/data/save-export.md); the analysis record in [Analysis record and notebook export](../guide/reproducibility.md).

**◫ Compare**
:   Shows two embeddings of the same dataset side by side (a UMAP beside the tissue, say), with one shared selection. It appears only when one dataset is on screen and it has more than one embedding. See [Datasets, split view and compare](../guide/data/datasets.md).

**Select**
:   Selects cells with **Lasso** or **Polygon**; the arrow beside the button switches tools. See [Select, mask and delete](../guide/cells/selecting.md).

**Add**
:   Draws on the embedding: shapes (**Lasso**, **Polygon**), lines (**Pencil**, **Smooth Curve**, **Segmented Line**) and **Text** labels. See [Shapes and text labels](../guide/viewing/annotations.md); lines are also the input to [Lines and trajectories](../guide/analyze/trajectories.md).

**Adjust**
:   Changes the embedding's geometry: **Rotate**, **Quilt** (move or rotate a lassoed piece, for stitching tissue sections) and **Flip** (**Flip Horizontal**, **Flip Vertical**). See [Navigate and adjust embeddings](../guide/viewing/embedding.md). **Add** and **Adjust** are hidden while the plot is in 3D.

**Analyze**
:   Opens the analysis dialog, with tabs **Preprocess**, **Cells**, **Genes**, **Spatial** and **Multi-genome**. The [User guide](../guide/index.md) has a page per group of tools, starting with [Preprocess](../guide/analyze/preprocess.md) and [PCA, neighbors, UMAP, Leiden](../guide/analyze/cell-analysis.md).

**Cell Typing**
:   Classifies cells with PySingleCellNet, or trains a classifier from a labeled `.obs` column. It needs the optional `pyscn` environment ([Install](installation.md#optional-cell-typing-with-pysinglecellnet)). See [Cell typing](../guide/analyze/cell-typing.md).

**Display**
:   Point size, opacity, color scales, background, grid, and how gene sets are scored for coloring. See [Display settings and highlights](../guide/viewing/display.md).

## Cells panel (left)

Lists every `.obs` column of the active dataset. Each column has a **Color** button and a `⋯` menu (merge labels, show labels on the plot); a categorical column expands to its labels, which you can tick to select cells or double-click to rename. With cells selected, the panel offers **Mask** and **Delete**; the masked cells can be saved as a named subset, and saved subsets are listed under **Subsets**. The **⚙ .obs** button beside the title opens a table of all columns for renaming, converting and deleting them. The **Shapes** and **Lines** you draw are listed below the panel.

See [Color cells](../guide/viewing/coloring.md), [Labels and annotations](../guide/cells/labels.md), [Select, mask and delete](../guide/cells/selecting.md), [Named subsets and the subset tree](../guide/cells/subsets.md) and [The .obs manager](../guide/data/obs-manager.md).

## Center tabs

**Embedding**
:   The scatter plot of cells. The **View** box at its bottom left picks the **Embedding:** and the expression **Source:** (`.X` or a layer, with its detected scale). See [Navigate and adjust embeddings](../guide/viewing/embedding.md) and [Expression scale detection](../guide/data/expression-scale.md).

**Expression**
:   Heatmaps and dot plots of genes by cells or groups. See [Expression heatmaps and dot plots](../guide/plots/expression.md).

**Barplot**
:   Stacked composition barplots: what each group is made of. See [Composition barplots](../guide/plots/barplot.md).

**Figures**
:   Saved figures (enrichment heatmaps and networks, composition barplots, expression heatmaps and dot plots, CNV heatmaps, saved Panels figures), drawn from results stored in the dataset with their provenance. See [The Figures tab](../guide/plots/figures.md).

**Panels**
:   Multi-panel embedding figures. While this tab shows, clicking a gene or a **Color** button colors the active panel instead of the Embedding. See [Panels](../guide/plots/panels.md).

## Genes panel (right)

Search and browse genes (click one to color by it), switch the gene identifier column with **Gene IDs**, and build gene sets in folders. Buttons at the top import gene lists from a file and browse external libraries (MSigDB, Enrichr, STRING). See [The Genes panel](../guide/genes/gene-panel.md), [Gene sets](../guide/genes/gene-sets.md) and [Gene set library and bundles](../guide/genes/library.md).

## Dataset tabs and Split

Skopia can hold several datasets at once. When a second one is loaded, a row of tabs appears above the center tabs, one per dataset: the active tab is the dataset the panels, menus and analyses act on. Double-click a tab to rename it, drag to reorder, and use **+** to load another. **Split**, at the right end of the row, shows every loaded dataset side by side; click a plot to make its dataset active. The row stays hidden while only one dataset is loaded.

See [Datasets, split view and compare](../guide/data/datasets.md).
