# Publication figures

<div class="sk-tutorial-facts" markdown>
<span class="sk-level beginner">Beginner</span>
<span>10 minutes</span>
<span>Data: any dataset; the screenshots use the seqFISH section from [Gene sets and scores](gene-sets.md)</span>
</div>

A figure panel in a paper usually shows one tissue several ways: the cell types, two or three genes, a program score. The **Panels** tab lays out those views side by side on the same embedding, with shared cells and camera, and exports the grid as one PNG. A saved Panels figure is a specification stored in the dataset, so it can be reopened and re-exported months later with the same colorings ([Panels](../guide/plots/panels.md)).

This tutorial uses the seqFISH dataset and the `Endothelium` set from [Gene sets and scores on a seqFISH embryo](gene-sets.md). Any dataset works: substitute your own genes and columns.

## 1. Open Panels

Click **Panels** in the tabs above the plot. There is no setup step: Skopia makes a 2×2 figure of all cells on the current embedding (`spatial` here). The first panel is active, outlined in teal.

While Panels is showing, the usual coloring actions in the Cells and Genes panels color the **active panel** instead of the main embedding.

## 2. Color each panel

1. With the top-left panel active, search `Sox2` in the Genes panel and click it. The panel shows Sox2 with its own color bar, and its title becomes `Sox2`.
2. Click the top-right panel, then **Color** next to `celltype_mapped_refined` in the Cells panel. The labels are drawn on the panel.
3. Click the bottom-left panel, search `Hoxb9` and click it.
4. Click the bottom-right panel and click **🎨** on the `Endothelium` set.

<figure markdown>
![A 2x2 Panels figure](../assets/screens/t6-panels.jpg)
<figcaption>Panels, 2×2 layout on the seqFISH section: Sox2, the published cell types, Hoxb9 and the Endothelium set score. Point size 1.5.</figcaption>
</figure>

Titles follow the coloring until you edit one: click a title on the plot to rename it. The sidebar on the right holds the active panel's settings (coloring, color scale, background, border) and the figure-wide overlay.

## 3. Adjust the figure

The toolbar sets what is shared by every panel: **Layout** (1×1 up to 3×3), **Background**, **Point size**, **Opacity** and **Grid**. Pan and zoom on any panel and the others follow, so the panels always show the same region.

To show highlight layers on every panel, add them with **🖍️** in the Genes panel while Panels is open, or copy the main embedding's layers with **Copy from Embedding**.

## 4. Save and export

- **Save** stores the figure in the dataset as a figure record. The toolbar changes from **Not saved** to **Saved as fig_N**, and the figure is listed in the **Figures** tab, from which **Open in Panels** reopens it with the scoring settings it was saved with.
- **Export PNG** downloads the grid. Choose the scale first in **Export DPI**: 2× (~150 DPI) is the default; 4× (~300 DPI) is what most journals ask for.

The saved record is written into the `.h5ad` when you save the file (**File → Export…**), and saving it is a step in the [analysis record](../guide/reproducibility.md).

## Other figure kinds

The **Figures** tab holds every saved figure, of seven kinds. The heatmap of marker genes from [the first tutorial](first-analysis.md#5-what-makes-each-cluster-different) is one (**Save as figure** in the Expression tab); composition barplots, dot plots, enrichment heatmaps and CNV heatmaps are others. Each is stored as its inputs and parameters, not as pixels, and is redrawn from the data when opened ([The Figures tab](../guide/plots/figures.md)).
