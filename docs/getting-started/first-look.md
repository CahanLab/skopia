# Launch and first look

Five minutes on the bundled toy dataset: move around the plot, color cells by a label and by a gene, and select a group of cells. Nothing here changes the data.

## Launch

If Skopia is not running, start it as in [Install](installation.md#5-launch): `pixi run backend` in one terminal, wait for `Application startup complete.`, then `pixi run dev` in a second terminal, and open <http://localhost:5173>.

Without a file named, the backend loads `toy_spatial.h5ad`, a synthetic tissue section with 1,000 cells, 76 genes and two cell types, `Mesen` and `Primor`. The gene names say which region expresses them: `MesenAnt_3` is a gene of the anterior mesenchyme. The header shows the file name and the cell and gene counts.

## Move around the plot

The center of the window shows each cell as a point at its coordinates, on the **Embedding** tab. For this dataset the coordinates are the cells' positions in the section.

- **Pan:** click and drag in the plot.
- **Zoom:** scroll with the mouse wheel or trackpad.
- **Switch embeddings:** the **View** box at the bottom left of the plot has an **Embedding:** dropdown listing every embedding in the file. After you compute PCA or UMAP, they appear here too.

Pan and zoom stay where you left them when the data changes in place (a filter, a deleted cell, a normalization). The view re-centers only when you switch embeddings.

More: [Navigate and adjust embeddings](../guide/viewing/embedding.md).

## Color by a metadata column

1. In the **Cells** panel on the left, find the `cell_type` column.
2. Click **Color** next to it. The `Primor` cells form a disc in the middle and `Mesen` surrounds it.
3. To write each category's name on the plot, open the column's `⋯` menu and choose **Show labels on plot**.
4. Click **Color** again to turn the coloring off.

More: [Color cells](../guide/viewing/coloring.md) and [Labels and annotations](../guide/cells/labels.md).

## Color by a gene

1. In the **Genes** panel on the right, type `MesenAnt` in the **Search genes...** box.
2. Click `MesenAnt_3`. The plot colors each cell by its expression of that gene. It is a marker of the anterior mesenchyme, so the high values sit on one side of the `Mesen` cells.
3. Click another gene to replace the coloring.

Point size, opacity, the color scale and the background are under **Display** in the toolbar. More: [The Genes panel](../guide/genes/gene-panel.md) and [Display settings and highlights](../guide/viewing/display.md).

## Select cells

1. Click **Select** in the toolbar. The small arrow beside it chooses the tool: **Lasso** (click and drag a freehand outline) or **Polygon** (click to add corners, double-click to close).
2. Draw around a group of cells. The header reports how many are selected, with **Invert** and **Clear** buttons.
3. Hold ++shift++ while you draw to add to the current selection instead of replacing it.
4. Press ++escape++ to leave selection mode.

A selection is what many tools act on. The Cells panel offers **Mask** (hide the cells from analysis, keep them in the data) and **Delete** (remove them from the dataset, after a confirmation). Both change the session, so leave them for now.

More: [Select, mask and delete](../guide/cells/selecting.md).

## Next

- [The interface](interface.md) maps every menu and panel in the window.
- [From counts to clusters](../tutorials/first-analysis.md) runs a full analysis on this dataset: normalization, highly variable genes, PCA, neighbors, UMAP and Leiden clustering.
