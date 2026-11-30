---
hide:
  - toc
---

# Tutorials

Each tutorial is a complete piece of work on a small dataset, done in the browser from start to finish. Every step was run on Skopia 0.7.0 and the numbers quoted are the ones that run produced. If yours differ slightly, that is usually a newer scanpy; if they differ a lot, the [troubleshooting page](../reference/troubleshooting.md) is the place to look.

Start with the first one. The others can be taken in any order, though sub-clustering and the notebook export build on the first tutorial's session.

<div class="sk-tutorials" markdown>

<div class="sk-tutorial" markdown>
![](../assets/screens/thumbs/t1-spatial-leiden.jpg)
<div markdown>
### [From counts to clusters](first-analysis.md)
<span class="sk-level beginner">Beginner</span><span class="sk-meta">20 minutes, bundled `toy_spatial.h5ad`</span>

Normalize raw counts, run PCA, a neighbor graph, UMAP and Leiden, then find each cluster's marker genes and plot them as a heatmap.
</div>
</div>

<div class="sk-tutorial" markdown>
![](../assets/screens/thumbs/t2-leiden-combined.jpg)
<div markdown>
### [Spatial domains across sections](spatial-domains.md)
<span class="sk-level intermediate">Intermediate</span><span class="sk-meta">20 minutes, bundled `toy_spatial_3sections.h5ad`</span>

Build a spatial graph that respects section boundaries, see why clustering on it alone gives patches, and combine it with the expression graph to find domains that recur across three sections.
</div>
</div>

<div class="sk-tutorial" markdown>
![](../assets/screens/thumbs/t3-endothelium-score.jpg)
<div markdown>
### [Gene sets and scores on a seqFISH embryo](gene-sets.md)
<span class="sk-level beginner">Beginner</span><span class="sk-meta">15 minutes, public seqFISH section, 19,416 cells</span>

Type in a marker set, color the tissue by its score, compare two programs with bivariate coloring, and pin the high-scoring cells as a highlight layer.
</div>
</div>

<div class="sk-tutorial" markdown>
![](../assets/screens/thumbs/t4-subset-umap.jpg)
<div markdown>
### [Sub-clustering a population](subclustering.md)
<span class="sk-level intermediate">Intermediate</span><span class="sk-meta">10 minutes, continues the first tutorial</span>

Save one cell type as a named subset and re-run the clustering chain on it alone, without touching the dataset's own clusters.
</div>
</div>

<div class="sk-tutorial" markdown>
![](../assets/screens/thumbs/t5-pred-densest.jpg)
<div markdown>
### [Place dissociated cells on a tissue map](localize.md)
<span class="sk-level advanced">Advanced</span><span class="sk-meta">15 minutes, bundled Localize benchmark pair</span>

Predict tissue coordinates for scRNA-seq cells from a spatial reference, check the prediction against held-out spots, and learn which aggregation to trust for a cell type found in two places.
</div>
</div>

<div class="sk-tutorial" markdown>
![](../assets/screens/thumbs/t6-panels.jpg)
<div markdown>
### [Publication figures](figures.md)
<span class="sk-level beginner">Beginner</span><span class="sk-meta">10 minutes, any dataset</span>

Lay out several colorings of one embedding as a multi-panel figure, save it into the dataset, and export a PNG at print resolution.
</div>
</div>

<div class="sk-tutorial" markdown>
![](../assets/screens/thumbs/analysis-record.jpg)
<div markdown>
### [From clicks to a notebook](reproducible-record.md)
<span class="sk-level intermediate">Intermediate</span><span class="sk-meta">10 minutes, continues the first tutorial</span>

Annotate the analysis record, export it as a Jupyter notebook, and re-run the notebook outside Skopia to get the same clusters.
</div>
</div>

</div>
