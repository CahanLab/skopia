---
hide:
  - navigation
  - toc
---

<div class="sk-hero" markdown>

<div markdown>
# Explore single-cell and spatial data in your browser

<p class="sk-lede">Skopia opens an <code>.h5ad</code> file and runs the standard single-cell and spatial transcriptomics analyses on it from menus, drawing the cells as you work. Every step it runs is recorded and can be exported as a Jupyter notebook that reproduces the analysis.</p>

[Install Skopia](getting-started/installation.md){ .md-button .md-button--primary }
[First tutorial](tutorials/first-analysis.md){ .md-button }

<p class="sk-status">In active development by the <a href="https://cahanlab.org/">Cahan Lab</a> at Johns Hopkins. Runs locally on macOS, Linux and Windows; your data never leaves your computer. Before 1.0, a minor version may change behavior: see <a href="about/versioning/">Versioning</a>.</p>
</div>

<div class="sk-hero-shot" markdown>
![A seqFISH section of a mouse embryo in Skopia, colored by cell type](assets/screens/hero-seqfish.jpg)
</div>

</div>

<p class="sk-meta">The screenshot shows a seqFISH section of a mouse embryo, 19,416 cells colored by the published cell-type labels (<a href="references/#lohoff2022">Lohoff et al. 2022</a>).</p>

## What do you want to do?

<div class="sk-questions" markdown>

<section markdown>
### Get going

- [Install Skopia and open the toy dataset](getting-started/installation.md)
- [Find your way around the window](getting-started/interface.md)
- [Load my own `.h5ad`](getting-started/loading-data.md)
- [Learn the whole workflow on a small dataset](tutorials/first-analysis.md)
</section>

<section markdown>
### Clusters and cell types

- [Normalize, cluster and embed](guide/analyze/cell-analysis.md)
- [Keep the cell cycle out of feature selection](guide/analyze/cell-cycle.md)
- [Integrate samples or the stages of a time course](guide/analyze/integration.md)
- [Find the marker genes of each cluster](guide/analyze/differential-expression.md)
- [Classify cells against a reference atlas](guide/analyze/cell-typing.md)
- [Sub-cluster one population without losing the rest](tutorials/subclustering.md)
- [Order cells along a trajectory](guide/analyze/diffusion.md)
- [Cluster only the cells that cluster reliably](guide/analyze/tight-clusters.md)
- [Reduce a dataset to metacells or pseudobulks](guide/analyze/metacells.md)
</section>

<section markdown>
### Tissue and space

- [Find spatial domains across sections](tutorials/spatial-domains.md)
- [Find genes with a spatial pattern](guide/spatial/neighbors-autocorrelation.md)
- [Draw zones from a gene-set gradient](guide/spatial/contour.md)
- [Place dissociated cells on a tissue map](tutorials/localize.md)
- [Ask which cells signal to their neighbors](guide/spatial/ligand-receptor.md)
</section>

<section markdown>
### Genes and programs

- [Score cells for a set of marker genes](tutorials/gene-sets.md)
- [Import sets from MSigDB, Enrichr or GO](guide/genes/library.md)
- [Test a cluster for enriched pathways](guide/genes/enrichment.md)
- [Find co-expressed gene programs](guide/genes/gene-programs.md)
- [Infer copy-number changes in tumor cells](guide/analyze/cnv.md)
</section>

<section markdown>
### Figures and records

- [Make a multi-panel figure](tutorials/figures.md)
- [Plot marker heatmaps and dot plots](guide/plots/expression.md)
- [Export the analysis as a notebook](tutorials/reproducible-record.md)
- [See what Skopia wrote into my file](reference/anndata-keys.md)
</section>

<section markdown>
### Credit and help

- [Cite Skopia and the methods it uses](references.md)
- [Fix a problem](reference/troubleshooting.md)
- [Report a bug or ask a question](https://github.com/CahanLab/skopia/issues)
</section>

</div>
