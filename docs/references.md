# How to cite and references

## Citing Skopia

Skopia does not have a paper yet. If you used it in work you publish, cite the
software with the version you ran and the repository:

- **Version.** The version is shown under the Skopia title in the app (for
  example `v0.7.0`) and is stamped into what you export: an exported `.h5ad`
  carries it in `uns['skopia_provenance']`, and an exported notebook records it
  in its header. A build run from a source checkout between releases reports a
  label such as `0.7.0+g1a2b3c4`; cite that full label, since it names the
  exact commit.
- **Repository.** <https://github.com/CahanLab/skopia>. GitHub's **Cite this
  repository** button on that page gives the citation in APA and BibTeX from
  the repository's `CITATION.cff` file.

A BibTeX entry for version 0.7.0:

```bibtex
@software{skopia_0_7_0,
  author  = {{Cahan Lab}},
  title   = {Skopia},
  version = {0.7.0},
  year    = {2026},
  url     = {https://github.com/CahanLab/skopia}
}
```

Replace `version` and `year` with the release you used.

## Cite the methods you used

Skopia runs published methods and draws on public databases, and the authors
of those deserve the citation for the results they produced. The
[analysis record and the exported notebook](guide/reproducibility.md) list
every step you ran, with its parameters, so you can go through them and cite
the methods behind those steps from the sections below. Each entry says which
part of Skopia uses it. Where Skopia reimplements a method rather than calling
the authors' package, the entry says so, and says when the port departs from
the original; a methods section should say the same.

## Software Skopia is built on

- <a id="csardi2006"></a>Csárdi G, Nepusz T. 2006. The igraph software package
  for complex network research. *InterJournal, Complex Systems* 1695.
  <https://igraph.org><br>
  Used for: the graphs behind Leiden clustering of genes
  ([Gene programs and modules](guide/genes/gene-programs.md)).
- <a id="gillies2026"></a>Gillies S, van der Wel C, Van den Bossche J, et al.
  2026. Shapely (version 2.2.0). Software.
  <https://doi.org/10.5281/zenodo.5597138><br>
  Used for: turning hand-drawn cuts into regions
  ([Sections and territories](guide/spatial/sections-territories.md)). Cite
  the Shapely version installed in your environment.
- <a id="harris2020"></a>Harris CR, Millman KJ, van der Walt SJ, et al. 2020.
  Array programming with NumPy. *Nature* 585:357-362.
  <https://doi.org/10.1038/s41586-020-2649-2><br>
  Used for: numerical work throughout the backend.
- <a id="mcinnes2018b"></a>McInnes L, Healy J, Saul N, et al. 2018. UMAP:
  Uniform Manifold Approximation and Projection. *Journal of Open Source
  Software* 3:861. <https://doi.org/10.21105/joss.00861><br>
  Used for: the `umap-learn` package behind cell UMAPs (through scanpy) and the
  gene map layout ([PCA, neighbors, UMAP, Leiden](guide/analyze/cell-analysis.md),
  [Analyze a gene set](guide/genes/gene-set-analysis.md)).
- <a id="mckinney2010"></a>McKinney W. 2010. Data structures for statistical
  computing in Python. *Proceedings of the Python in Science Conference*
  56-61. <https://doi.org/10.25080/Majora-92bf1922-00a><br>
  Used for: pandas, which holds `.obs` and `.var` tables throughout.
- <a id="palla2022"></a>Palla G, Spitzer H, Klein M, et al. 2022. Squidpy: a
  scalable framework for spatial omics analysis. *Nat Methods* 19:171-178.
  <https://doi.org/10.1038/s41592-021-01358-2><br>
  Used for: spatial neighbor graphs and Moran's I / Geary's C
  ([Spatial neighbors and autocorrelation](guide/spatial/neighbors-autocorrelation.md));
  the permutation test in [Cell-type neighborhoods](guide/spatial/neighborhood.md)
  follows squidpy's `nhood_enrichment`.
- <a id="pedregosa2011"></a>Pedregosa F, Varoquaux G, Gramfort A, et al. 2011.
  Scikit-learn: machine learning in Python. *J Mach Learn Res* 12:2825-2830.
  <https://jmlr.org/papers/v12/pedregosa11a.html><br>
  Used for: DBSCAN and k-means gene clustering, the PCA inside copy-number
  clone calling, and the MDS fallback of the gene map.
- <a id="seabold2010"></a>Seabold S, Perktold J. 2010. Statsmodels:
  econometric and statistical modeling with Python. *Proceedings of the
  Python in Science Conference* 92-96.
  <https://doi.org/10.25080/Majora-92bf1922-011><br>
  Used for: the FDR correction of gene association along a line
  ([Lines and trajectories](guide/analyze/trajectories.md)) and of spatial
  autocorrelation, which Skopia corrects over the finite p-values only
  ([Spatial neighbors and autocorrelation](guide/spatial/neighbors-autocorrelation.md)).
- <a id="virshup2023"></a>Virshup I, Bredikhin D, Heumos L, et al. 2023. The
  scverse project provides a computational ecosystem for single-cell omics
  data analysis. *Nat Biotechnol* 41:604-606.
  <https://doi.org/10.1038/s41587-023-01733-8><br>
  Used for: the ecosystem anndata, scanpy and squidpy belong to.
- <a id="virshup2024"></a>Virshup I, Rybakov S, Theis FJ, et al. 2024.
  anndata: access and store annotated data matrices. *Journal of Open Source
  Software* 9:4371. <https://doi.org/10.21105/joss.04371><br>
  Used for: the AnnData object Skopia reads, edits and saves
  ([Load your data](getting-started/loading-data.md),
  [What Skopia writes to AnnData](reference/anndata-keys.md)).
- <a id="virtanen2020"></a>Virtanen P, Gommers R, Oliphant TE, et al. 2020.
  SciPy 1.0: fundamental algorithms for scientific computing in Python.
  *Nat Methods* 17:261-272. <https://doi.org/10.1038/s41592-019-0686-2><br>
  Used for: sparse matrices, the hypergeometric test, hierarchical clustering,
  Delaunay triangulation and linear assignment.
- <a id="wolf2018"></a>Wolf FA, Angerer P, Theis FJ. 2018. SCANPY: large-scale
  single-cell gene expression data analysis. *Genome Biol* 19:15.
  <https://doi.org/10.1186/s13059-017-1382-0><br>
  Used for: preprocessing, highly variable genes, PCA, kNN graphs, UMAP,
  Leiden, diffusion maps and pseudotime, and the differential expression
  tests ([Preprocess](guide/analyze/preprocess.md),
  [PCA, neighbors, UMAP, Leiden](guide/analyze/cell-analysis.md),
  [Diffusion maps and pseudotime](guide/analyze/diffusion.md),
  [Differential expression and markers](guide/analyze/differential-expression.md)).

## Methods Skopia runs through a library

- <a id="barjoseph2001"></a>Bar-Joseph Z, Gifford DK, Jaakkola TS. 2001. Fast
  optimal leaf ordering for hierarchical clustering. *Bioinformatics* 17 Suppl
  1:S22-S29. <https://doi.org/10.1093/bioinformatics/17.suppl_1.s22><br>
  Used for: the `cluster` group order of dot plots, through SciPy
  ([Expression heatmaps and dot plots](guide/plots/expression.md)).
- <a id="crouse2016"></a>Crouse DF. 2016. On implementing 2D rectangular
  assignment algorithms. *IEEE Trans Aerosp Electron Syst* 52:1679-1696.
  <https://doi.org/10.1109/TAES.2016.140952><br>
  Used for: the `injective` aggregation in Localize, which gives every cell a
  different reference spot, through SciPy's `linear_sum_assignment`
  ([Localize](guide/spatial/localize.md)).
- <a id="ester1996"></a>Ester M, Kriegel HP, Sander J, et al. 1996. A
  density-based algorithm for discovering clusters in large spatial databases
  with noise. *Proceedings of the Second International Conference on Knowledge
  Discovery and Data Mining (KDD-96)*. AAAI Press.
  <https://aaai.org/papers/kdd96-037-a-density-based-algorithm-for-discovering-clusters-in-large-spatial-databases-with-noise/><br>
  Used for: the DBSCAN option when clustering the genes of a set, through
  scikit-learn ([Analyze a gene set](guide/genes/gene-set-analysis.md)).
- <a id="geary1954"></a>Geary RC. 1954. The contiguity ratio and statistical
  mapping. *The Incorporated Statistician* 5:115.
  <https://doi.org/10.2307/2986645><br>
  Used for: Geary's C, through squidpy
  ([Spatial neighbors and autocorrelation](guide/spatial/neighbors-autocorrelation.md)).
- <a id="haghverdi2015"></a>Haghverdi L, Buettner F, Theis FJ. 2015. Diffusion
  maps for high-dimensional single-cell analysis of differentiation data.
  *Bioinformatics* 31:2989-2998. <https://doi.org/10.1093/bioinformatics/btv325><br>
  Used for: diffusion maps, through scanpy
  ([Diffusion maps and pseudotime](guide/analyze/diffusion.md)).
- <a id="haghverdi2016"></a>Haghverdi L, Büttner M, Wolf FA, et al. 2016.
  Diffusion pseudotime robustly reconstructs lineage branching. *Nat Methods*
  13:845-848. <https://doi.org/10.1038/nmeth.3971><br>
  Used for: diffusion pseudotime (DPT), through scanpy
  ([Diffusion maps and pseudotime](guide/analyze/diffusion.md)).
- <a id="mcinnes2018a"></a>McInnes L, Healy J, Melville J. 2018. UMAP: Uniform
  Manifold Approximation and Projection for dimension reduction. *arXiv*
  1802.03426. <https://arxiv.org/abs/1802.03426><br>
  Used for: UMAP embeddings of cells and of genes
  ([PCA, neighbors, UMAP, Leiden](guide/analyze/cell-analysis.md)).
- <a id="moran1950"></a>Moran PAP. 1950. Notes on continuous stochastic
  phenomena. *Biometrika* 37:17-23. <https://doi.org/10.1093/biomet/37.1-2.17><br>
  Used for: Moran's I, through squidpy
  ([Spatial neighbors and autocorrelation](guide/spatial/neighbors-autocorrelation.md)).
- <a id="satija2015"></a>Satija R, Farrell JA, Gennert D, et al. 2015. Spatial
  reconstruction of single-cell gene expression data. *Nat Biotechnol*
  33:495-502. <https://doi.org/10.1038/nbt.3192><br>
  Used for: the `seurat` flavor of highly variable gene selection, through
  scanpy ([Preprocess](guide/analyze/preprocess.md)).
- <a id="stuart2019"></a>Stuart T, Butler A, Hoffman P, et al. 2019.
  Comprehensive integration of single-cell data. *Cell* 177:1888-1902.e21.
  <https://doi.org/10.1016/j.cell.2019.05.031><br>
  Used for: the `seurat_v3` flavor of highly variable gene selection, through
  scanpy ([Preprocess](guide/analyze/preprocess.md)).
- <a id="traag2019"></a>Traag VA, Waltman L, van Eck NJ. 2019. From Louvain to
  Leiden: guaranteeing well-connected communities. *Sci Rep* 9:5233.
  <https://doi.org/10.1038/s41598-019-41695-z><br>
  Used for: Leiden clustering of cells (through scanpy), of genes (through
  `leidenalg`), and of copy-number clones
  ([PCA, neighbors, UMAP, Leiden](guide/analyze/cell-analysis.md),
  [Gene programs and modules](guide/genes/gene-programs.md),
  [Copy-number inference](guide/analyze/cnv.md)).
- <a id="ward1963"></a>Ward JH. 1963. Hierarchical grouping to optimize an
  objective function. *J Am Stat Assoc* 58:236-244.
  <https://doi.org/10.1080/01621459.1963.10500845><br>
  Used for: the `hierarchical` clone method in copy-number inference and the
  default linkage that groups NMF programs into meta-programs, through SciPy
  ([Copy-number inference](guide/analyze/cnv.md),
  [Gene programs and modules](guide/genes/gene-programs.md)).
- <a id="zheng2017"></a>Zheng GXY, Terry JM, Belgrader P, et al. 2017.
  Massively parallel digital transcriptional profiling of single cells.
  *Nat Commun* 8:14049. <https://doi.org/10.1038/ncomms14049><br>
  Used for: the `cell_ranger` flavor of highly variable gene selection,
  through scanpy ([Preprocess](guide/analyze/preprocess.md)).

## Methods Skopia reimplements or adapts

"Reimplemented" means Skopia computes the published method in its own code
instead of calling the authors' package. "Adapted" means Skopia follows the
method's idea but changes part of it; the entry says which part.

- <a id="andreatta2021"></a>Andreatta M, Carmona SJ. 2021. UCell: robust and
  scalable single-cell gene signature scoring. *Comput Struct Biotechnol J*
  19:3796-3798. <https://doi.org/10.1016/j.csbj.2021.06.043><br>
  Reimplemented. Used for: UCell scores of gene sets, including directional
  (up and down) sets ([Gene sets](guide/genes/gene-sets.md)).
- <a id="benjamini1995"></a>Benjamini Y, Hochberg Y. 1995. Controlling the
  false discovery rate: a practical and powerful approach to multiple testing.
  *J R Stat Soc Series B Stat Methodol* 57:289-300.
  <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x><br>
  Reimplemented for enrichment, ligand-receptor scores and cell-type
  neighborhoods; run through statsmodels for line association and spatial
  autocorrelation. Used for: every adjusted p-value (q-value) Skopia reports
  ([Enrichment](guide/genes/enrichment.md),
  [Ligand-receptor signaling](guide/spatial/ligand-receptor.md),
  [Cell-type neighborhoods](guide/spatial/neighborhood.md)).
- <a id="cichocki2009"></a>Cichocki A, Phan AH. 2009. Fast local algorithms
  for large scale nonnegative matrix and tensor factorizations. *IEICE Trans
  Fundam Electron Commun Comput Sci* E92-A:708-721.
  <https://doi.org/10.1587/transfun.E92.A.708><br>
  Reimplemented. Used for: the NMF factorization (fast hierarchical
  alternating least squares) behind gene programs and gene-set decomposition
  ([Gene programs and modules](guide/genes/gene-programs.md)).
- <a id="cuturi2013"></a>Cuturi M. 2013. Sinkhorn distances: lightspeed
  computation of optimal transportation distances. *Advances in Neural
  Information Processing Systems* 26:2292-2300.
  <https://arxiv.org/abs/1306.0895><br>
  Reimplemented, in the log domain. Used for: the `transport` aggregation in
  Localize, which places all query cells at once subject to the tissue being
  occupied ([Localize](guide/spatial/localize.md)).
- <a id="korotkevich2016"></a>Korotkevich G, Sukhov V, Budin N, et al. 2016.
  Fast gene set enrichment analysis. *bioRxiv* 060012.
  <https://doi.org/10.1101/060012><br>
  Adapted: Skopia borrows fgsea's idea of one permutation pool shared across
  set sizes to make the GSEA null fast for whole libraries
  ([Enrichment](guide/genes/enrichment.md)).
- <a id="langfelder2008"></a>Langfelder P, Horvath S. 2008. WGCNA: an R
  package for weighted correlation network analysis. *BMC Bioinformatics*
  9:559. <https://doi.org/10.1186/1471-2105-9-559><br>
  Reimplemented (biweight midcorrelation). Used for: `bicor`, the default
  expression similarity of the gene map and of gene co-expression modules
  ([Analyze a gene set](guide/genes/gene-set-analysis.md)).
- <a id="langfelder2012"></a>Langfelder P, Horvath S. 2012. Fast R functions
  for robust correlations and hierarchical clustering. *J Stat Softw* 46(11).
  <https://doi.org/10.18637/jss.v046.i11><br>
  Reimplemented. Used for: the same `bicor` computation as
  [Langfelder and Horvath 2008](#langfelder2008).
- <a id="liu2026"></a>Liu J, Manabe H, Qian W, et al. 2026. CytoSignal detects
  locations and dynamics of ligand-receptor signaling at cellular resolution
  from spatial transcriptomic data. *Nat Genet* 58:1396-1408.
  <https://doi.org/10.1038/s41588-026-02624-9><br>
  Reimplemented: a NumPy/SciPy port of CytoSignal's per-cell ligand-receptor
  score (diffusion-dependent and contact-dependent modes) and its spatial
  permutation test. CytoSignal's velocity analysis is not included, and mouse
  genes are matched to the human database by symbol case, as CytoSignal does.
  Used for: [Ligand-receptor signaling](guide/spatial/ligand-receptor.md).
- <a id="marcenko1967"></a>Marčenko VA, Pastur LA. 1967. Distribution of
  eigenvalues for some sets of random matrices. *Mathematics of the
  USSR-Sbornik* 1:457-483. <https://doi.org/10.1070/SM1967v001n04ABEH001994><br>
  Used for: the noise floor `(1 + sqrt(g / n_cells))^2` that decides whether a
  gene set's correlation matrix holds one expression pattern or several
  ([Analyze a gene set](guide/genes/gene-set-analysis.md)).
- <a id="patel2014"></a>Patel AP, Tirosh I, Trombetta JJ, et al. 2014.
  Single-cell RNA-seq highlights intratumoral heterogeneity in primary
  glioblastoma. *Science* 344:1396-1401.
  <https://doi.org/10.1126/science.1254257><br>
  Adapted, with [Tirosh et al. 2016](#tirosh2016): the inferCNV approach of
  subtracting a normal reference and smoothing expression along each
  chromosome in gene windows. Skopia's clone calling, reference rules and
  defaults are its own. Used for: [Copy-number inference](guide/analyze/cnv.md).
- <a id="pesquita2008"></a>Pesquita C, Faria D, Bastos H, et al. 2008. Metrics
  for GO based protein semantic similarity: a systematic evaluation. *BMC
  Bioinformatics* 9 Suppl 5:S4. <https://doi.org/10.1186/1471-2105-9-S5-S4><br>
  Reimplemented (simGIC, information-content-weighted Jaccard over GO
  ancestors). Used for: the GO channel of the gene map
  ([Analyze a gene set](guide/genes/gene-set-analysis.md)).
- <a id="satopaa2011"></a>Satopaa V, Albrecht J, Irwin D, et al. 2011. Finding
  a "Kneedle" in a haystack: detecting knee points in system behavior. *31st
  International Conference on Distributed Computing Systems Workshops* 166-171.
  <https://doi.org/10.1109/ICDCSW.2011.20><br>
  Adapted: Skopia uses Kneedle's normalized difference curve but its own
  threshold rule, so its elbow can differ from the published algorithm's.
  Used for: choosing the number of components in gene PCA
  ([Gene programs and modules](guide/genes/gene-programs.md)).
- <a id="schapiro2017"></a>Schapiro D, Jackson HW, Raghuraman S, et al. 2017.
  histoCAT: analysis of cell phenotypes and interactions in multiplex image
  cytometry data. *Nat Methods* 14:873-876.
  <https://doi.org/10.1038/nmeth.4391><br>
  Reimplemented: the label-permutation test of whether two cell types
  neighbor each other more or less than their abundances predict, as in
  histoCAT and [squidpy](#palla2022).
  Used for: [Cell-type neighborhoods](guide/spatial/neighborhood.md).
- <a id="schurch2020"></a>Schürch CM, Bhate SS, Barlow GL, et al. 2020.
  Coordinated cellular neighborhoods orchestrate antitumoral immunity at the
  colorectal cancer invasive front. *Cell* 182:1341-1359.e19.
  <https://doi.org/10.1016/j.cell.2020.07.005><br>
  Reimplemented: per-cell neighborhood composition windows.
  Used for: [Cell-type neighborhoods](guide/spatial/neighborhood.md).
- <a id="subramanian2005"></a>Subramanian A, Tamayo P, Mootha VK, et al. 2005.
  Gene set enrichment analysis: a knowledge-based approach for interpreting
  genome-wide expression profiles. *Proc Natl Acad Sci U S A* 102:15545-15550.
  <https://doi.org/10.1073/pnas.0506580102><br>
  Reimplemented: the preranked running-sum test with a gene-permutation null
  split by sign. Used for: GSEA ([Enrichment](guide/genes/enrichment.md)).
  The same paper introduced MSigDB ([Gene set collections](#gene-set-collections)).
- <a id="haghverdi2018"></a>Haghverdi L, Lun ATL, Morgan MD, Marioni JC. 2018.
  Batch effects in single-cell RNA-sequencing data are corrected by matching
  mutual nearest neighbors. *Nat Biotechnol* 36:421-427.
  <https://doi.org/10.1038/nbt.4091><br>
  Mutual nearest neighbors as anchors for batch correction. Reimplemented,
  in the fastMNN form of [Lun 2018](#lun2018). Used for:
  [Integrate batches](guide/analyze/integration.md).
- <a id="lun2018"></a>Lun ATL. 2018. Further MNN algorithm development.
  <https://marionilab.github.io/FurtherMNN2018/theory/description.html>; the
  batchelor package, Bioconductor, <https://doi.org/10.18129/B9.bioc.batchelor><br>
  fastMNN. Reimplemented from the batchelor source (version 1.29.1): cosine
  normalization, a PCA that weights batches equally, and merges along a tree
  with the variance lost per batch. The port uses ARPACK for the PCA, an exact
  neighbor search only, and leaves out `restrict`, `weights`, `correct.all`
  and the reconstructed expression; it is tested against a transcription of
  the R function and has not been compared with a run of the R package. Used
  for: [Integrate batches](guide/analyze/integration.md).
- <a id="pons2006"></a>Pons P, Latapy M. 2006. Computing communities in large
  networks using random walks. *J Graph Algorithms Appl* 10:191-218.
  <https://doi.org/10.7155/jgaa.00124><br>
  Walktrap, run through igraph ([Csárdi & Nepusz 2006](#csardi2006)). Used
  for: grouping cells into [Metacells](guide/analyze/metacells.md) by
  similarity.
- <a id="bilous2022"></a>Bilous M, Tran L, Cianciaruso C, et al. 2022.
  Metacells untangle large and complex single-cell transcriptome networks.
  *BMC Bioinformatics* 23:336. <https://doi.org/10.1186/s12859-022-04861-1><br>
  SuperCell. Reimplemented: walktrap on the kNN graph cut at n / gamma
  groups, with the optional per-label constraint; Skopia runs it on the graph
  the dataset already has and cuts very large graphs into Leiden blocks
  instead of sampling cells. Used for: [Metacells](guide/analyze/metacells.md).
- <a id="tseng2005"></a>Tseng GC, Wong WH. 2005. Tight clustering: a
  resampling-based approach for identifying stable and tight patterns in
  data. *Biometrics* 61:10-16.
  <https://doi.org/10.1111/j.0006-341X.2005.031032.x><br>
  Adapted: the idea of keeping only the points whose cluster survives
  resampling and leaving the rest unassigned, carried out with an ensemble of
  Leiden partitions on the kNN graph. Used for:
  [Tight clusters](guide/analyze/tight-clusters.md).
- <a id="tirosh2016"></a>Tirosh I, Izar B, Prakadan SM, et al. 2016.
  Dissecting the multicellular ecosystem of metastatic melanoma by single-cell
  RNA-seq. *Science* 352:189-196. <https://doi.org/10.1126/science.aad0501><br>
  Adapted, with [Patel et al. 2014](#patel2014). Used for:
  [Copy-number inference](guide/analyze/cnv.md).
- <a id="yerly2024"></a>Yerly L, Andreatta M, Garnica J, et al. 2024. Wounding
  triggers invasive progression in human basal cell carcinoma. *bioRxiv*.
  <https://doi.org/10.1101/2024.05.31.596823><br>
  The citation the GeneNMF package (Andreatta and Carmona,
  <https://github.com/carmonalab/GeneNMF>) asks for. Adapted: Skopia ports
  GeneNMF's program extraction (specificity reweighting and cumulative-weight
  gene cutoff) and meta-program consolidation to Python, and factorizes with
  [fast HALS](#cichocki2009) instead of RcppML while keeping RcppML's L1
  normalization. Used for:
  [Gene programs and modules](guide/genes/gene-programs.md) and the NMF option
  of gene-set decomposition ([Analyze a gene set](guide/genes/gene-set-analysis.md)).

## Background, benchmarks and conventions cited in the guide

Works that informed a default or a design choice without being a method
Skopia runs.

- <a id="amezquita2020"></a>Amezquita RA, Lun ATL, Becht E, et al. 2020.
  Orchestrating single-cell analysis with Bioconductor. *Nat Methods*
  17:137-145. <https://doi.org/10.1038/s41592-019-0654-x><br>
  The paper behind the OSCA book
  (<https://bioconductor.org/books/release/OSCA/>), whose integration chapter
  describes fastMNN, its merge order and the variance lost for users. Cited
  in: [Integrate batches](guide/analyze/integration.md).
- <a id="baran2019"></a>Baran Y, Bercovich A, Sebe-Pedros A, et al. 2019.
  MetaCell: analysis of single-cell RNA-seq data using K-nn graph partitions.
  *Genome Biol* 20:206. <https://doi.org/10.1186/s13059-019-1812-2><br>
  Cited for: the metacell concept ([Metacells](guide/analyze/metacells.md)).
- <a id="batson2019"></a>Batson J, Royer L, Webber J. 2019. Molecular
  cross-validation for single-cell RNA-seq. *bioRxiv* 786269.
  <https://doi.org/10.1101/786269><br>
  Cited for: the normalization recommendation in [Preprocess](guide/analyze/preprocess.md).
- <a id="benkiki2022"></a>Ben-Kiki O, Bercovich A, Lifshitz A, Tanay A. 2022.
  Metacell-2: a divide-and-conquer metacell algorithm for scalable scRNA-seq
  analysis. *Genome Biol* 23:100. <https://doi.org/10.1186/s13059-022-02667-1><br>
  Cited for: the target of 160,000 counts per metacell behind the suggested
  cells per metacell ([Metacells](guide/analyze/metacells.md)).
- <a id="bilous2024"></a>Bilous M, Hérault L, Gabriel AA, et al. 2024. Building
  and analyzing metacells in single-cell genomics data. *Mol Syst Biol*
  20:744-766. <https://doi.org/10.1038/s44320-024-00045-6><br>
  Cited for: the range of cells per metacell, summing raw counts, building
  metacells per sample or annotation, and not choosing the graining by a
  clustering score ([Metacells](guide/analyze/metacells.md)).
- <a id="debruine2021"></a>DeBruine ZJ, Pospisilik JA, Triche TJ. 2021. Fast
  and interpretable non-negative matrix factorization for atlas-scale single
  cell data. *bioRxiv*. <https://doi.org/10.1101/2021.09.01.458620><br>
  RcppML. Cited for: the scaling convention of NMF programs in
  [Gene programs and modules](guide/genes/gene-programs.md).
- <a id="geman2004"></a>Geman D, d'Avignon C, Naiman DQ, Winslow RL. 2004.
  Classifying gene expression profiles from pairwise mRNA comparisons.
  *Stat Appl Genet Mol Biol* 3:Article19. <https://doi.org/10.2202/1544-6115.1071><br>
  The top-scoring-pair idea behind PySingleCellNet's features. Cited in
  [Cell typing](guide/analyze/cell-typing.md).
- <a id="heumos2023"></a>Heumos L, Schaar AC, Lance C, et al. 2023. Best
  practices for single-cell analysis across modalities. *Nat Rev Genet*
  24:550-572. <https://doi.org/10.1038/s41576-023-00586-w><br>
  Cited for: QC thresholds and the default of not scaling before PCA
  ([Preprocess](guide/analyze/preprocess.md),
  [PCA, neighbors, UMAP, Leiden](guide/analyze/cell-analysis.md)).
- <a id="persad2023"></a>Persad S, Choo ZN, Dien C, et al. 2023. SEACells
  infers transcriptional and epigenomic cellular states from single-cell
  genomics data. *Nat Biotechnol* 41:1746-1757.
  <https://doi.org/10.1038/s41587-023-01716-9><br>
  Cited as an alternative metacell method in
  [Metacells](guide/analyze/metacells.md).
- <a id="pijuansala2019"></a>Pijuan-Sala B, Griffiths JA, Guibentif C, et al.
  2019. A single-cell molecular map of mouse gastrulation and early
  organogenesis. *Nature* 566:490-495.
  <https://doi.org/10.1038/s41586-019-0933-9><br>
  The merge order for a developmental time course that *Group by group*
  builds: the samples of a stage first, largest first, then the stages in
  order (theirs ran from the latest to the earliest), read from the atlas's
  published analysis code. Cited in:
  [Integrate batches](guide/analyze/integration.md).
- <a id="rousseeuw1987"></a>Rousseeuw PJ. 1987. Silhouettes: a graphical aid
  to the interpretation and validation of cluster analysis. *J Comput Appl
  Math* 20:53-65. <https://doi.org/10.1016/0377-0427(87)90125-7><br>
  Cited for: choosing the number of gene clusters in
  [Analyze a gene set](guide/genes/gene-set-analysis.md).
- <a id="schmid2025"></a>Schmid KT, Symeonidi A, Hlushchenko D, et al. 2025.
  Benchmarking scRNA-seq copy number variation callers. *Nat Commun* 16:8777.
  <https://doi.org/10.1038/s41467-025-62359-9><br>
  The ground truth and metrics Skopia's CNV defaults were tuned on
  ([Copy-number inference](guide/analyze/cnv.md)).
- <a id="squair2021"></a>Squair JW, Gautier M, Kathe C, et al. 2021. Confronting
  false discoveries in single-cell differential expression. *Nat Commun*
  12:5692. <https://doi.org/10.1038/s41467-021-25960-2><br>
  Cited for: tests that ignore variation between biological replicates give
  false discoveries, so several metacells from one sample are not replicates
  ([Metacells](guide/analyze/metacells.md)).
- <a id="tasic2016"></a>Tasic B, Menon V, Nguyen TN, et al. 2016. Adult mouse
  cortical cell taxonomy revealed by single cell transcriptomics. *Nat
  Neurosci* 19:335-346. <https://doi.org/10.1038/nn.4216><br>
  Cited for: core and intermediate cells, the precedent for
  [Tight clusters](guide/analyze/tight-clusters.md).
- <a id="tasic2018"></a>Tasic B, Yao Z, Graybuck LT, et al. 2018. Shared and
  distinct transcriptomic cell types across neocortical areas. *Nature*
  563:72-78. <https://doi.org/10.1038/s41586-018-0654-5><br>
  Cited with [Tasic et al. 2016](#tasic2016) in
  [Tight clusters](guide/analyze/tight-clusters.md).
- <a id="vandenbrink2017"></a>van den Brink SC, Sage F, Vértesy Á, et al.
  2017. Single-cell sequencing reveals dissociation-induced gene expression in
  tissue subpopulations. *Nat Methods* 14:935-936.
  <https://doi.org/10.1038/nmeth.4437><br>
  Cited for: the dissociation-stress gene list in
  [Preprocess](guide/analyze/preprocess.md).

## Databases and annotation resources

- <a id="ashburner2000"></a>Ashburner M, Ball CA, Blake JA, et al. 2000. Gene
  Ontology: tool for the unification of biology. *Nat Genet* 25:25-29.
  <https://doi.org/10.1038/75556><br>
  Used for: GO annotations and GO slims in the
  [Gene set library](guide/genes/library.md), the GO channel of the gene map,
  and the [Developmental GO slim](dev-goslim.md).
- <a id="baldarelli2024"></a>Baldarelli RM, Smith CL, Ringwald M, et al. 2024.
  Mouse Genome Informatics: an integrated knowledgebase system for the
  laboratory mouse. *Genetics* 227(1):iyae031.
  <https://doi.org/10.1093/genetics/iyae031><br>
  Used for: MGI gene links in the [Genes panel](guide/genes/gene-panel.md),
  the MGI mouse GO slim, and the MGI orthologs behind the mouse
  transcription factor census.
- <a id="dyer2025"></a>Dyer SC, Austine-Orimoloye O, Azov AG, et al. 2025.
  Ensembl 2025. *Nucleic Acids Res* 53:D948-D957.
  <https://doi.org/10.1093/nar/gkae1071><br>
  Used for: Ensembl gene IDs in the shipped symbol tables and the Ensembl links
  in the [Genes panel](guide/genes/gene-panel.md).
- <a id="efremova2020"></a>Efremova M, Vento-Tormo M, Teichmann SA, et al.
  2020. CellPhoneDB: inferring cell-cell communication from combined
  expression of multi-subunit ligand-receptor complexes. *Nat Protoc*
  15:1484-1506. <https://doi.org/10.1038/s41596-020-0292-x><br>
  Used for: the bundled ligand-receptor table, built from the CellPhoneDB v5
  data release ([Ligand-receptor signaling](guide/spatial/ligand-receptor.md)).
- <a id="frankish2023"></a>Frankish A, Carbonell-Sala S, Diekhans M, et al.
  2023. GENCODE: reference annotation for the human and mouse genomes in 2023.
  *Nucleic Acids Res* 51:D942-D949. <https://doi.org/10.1093/nar/gkac1071><br>
  Used for: the shipped gene ID to symbol tables, the gene positions for
  [Copy-number inference](guide/analyze/cnv.md), and the gene types behind
  Exclude Genes by type ([Preprocess](guide/analyze/preprocess.md)).
- <a id="geneontology2023"></a>Gene Ontology Consortium, Aleksander SA,
  Balhoff J, et al. 2023. The Gene Ontology knowledgebase in 2023. *Genetics*
  224(1):iyad031. <https://doi.org/10.1093/genetics/iyad031><br>
  Used for: the same GO resources as [Ashburner et al. 2000](#ashburner2000).
- <a id="oliveira2025"></a>Oliveira MF, Romero JP, Chung M, et al. 2025.
  High-definition spatial transcriptomic profiling of immune cell populations
  in colorectal cancer. *Nat Genet* 57:1512-1523.
  <https://doi.org/10.1038/s41588-025-02193-3><br>
  The Visium HD platform paper. Used for: reading Visium HD
  `feature_slice.h5` files ([Load your data](getting-started/loading-data.md),
  [Merge spots](guide/spatial/merge-spots.md)).
- <a id="smith2026"></a>Smith CM, Hayamizu TF, Finger JH, et al. 2026. The
  mouse Gene Expression Database (GXD): 2026 update. *Nucleic Acids Res*
  54:D1190-D1196. <https://doi.org/10.1093/nar/gkaf1236><br>
  Used for: the MGI GXD source of mouse tissue expression sets
  ([Gene set library](guide/genes/library.md)).
- <a id="szklarczyk2023"></a>Szklarczyk D, Kirsch R, Koutrouli M, et al. 2023.
  The STRING database in 2023: protein-protein association networks and
  functional enrichment analyses for any sequenced genome of interest.
  *Nucleic Acids Res* 51:D638-D646. <https://doi.org/10.1093/nar/gkac1000><br>
  Used for: STRING interaction partners as gene sets
  ([Gene set library](guide/genes/library.md)) and the STRING channel of the
  gene map ([Analyze a gene set](guide/genes/gene-set-analysis.md)).
- <a id="troule2025"></a>Troulé K, Petryszak R, Cakir B, et al. 2025.
  CellPhoneDB v5: inferring cell-cell communication from single-cell
  multiomics data. *Nat Protoc* 20:3412-3440.
  <https://doi.org/10.1038/s41596-024-01137-1><br>
  Used for: the CellPhoneDB v5 release the bundled ligand-receptor table is
  built from ([Ligand-receptor signaling](guide/spatial/ligand-receptor.md)).
- <a id="turei2021"></a>Türei D, Valdeolivas A, Gul L, et al. 2021. Integrated
  intra- and intercellular signaling knowledge for multicellular omics
  analysis. *Mol Syst Biol* 17:e9923. <https://doi.org/10.15252/msb.20209923><br>
  Used for: the OmniPath source of ligand and receptor partner sets
  ([Gene set library](guide/genes/library.md)).
- <a id="wu2013"></a>Wu C, Macleod I, Su AI. 2013. BioGPS and MyGene.info:
  organizing online, gene-centric information. *Nucleic Acids Res* 41:D561-D565.
  <https://doi.org/10.1093/nar/gks1114><br>
  Used for: gene descriptions and identifiers in the
  [Genes panel](guide/genes/gene-panel.md).
- <a id="xin2016"></a>Xin J, Mark A, Afrasiabi C, et al. 2016. High-performance
  web services for querying gene and variant annotation. *Genome Biol* 17:91.
  <https://doi.org/10.1186/s13059-016-0953-9><br>
  Used for: the MyGene.info service behind the
  [Genes panel](guide/genes/gene-panel.md) gene descriptions.

## Gene set collections

- <a id="castanza2023"></a>Castanza AS, Recla JM, Eby D, et al. 2023.
  Extending support for mouse data in the Molecular Signatures Database
  (MSigDB). *Nat Methods* 20:1619-1620.
  <https://doi.org/10.1038/s41592-023-02014-7><br>
  Used for: the mouse MSigDB collections
  ([Gene set library](guide/genes/library.md)).
- <a id="chen2013"></a>Chen EY, Tan CM, Kou Y, et al. 2013. Enrichr:
  interactive and collaborative HTML5 gene list enrichment analysis tool.
  *BMC Bioinformatics* 14:128. <https://doi.org/10.1186/1471-2105-14-128><br>
  Used for: Enrichr libraries ([Gene set library](guide/genes/library.md)).
- <a id="jolma2026"></a>Jolma A, Laverty KU, Fathi A, et al. 2026. An expanded
  codebook of human transcription factor DNA-binding specificity. *Nature*
  657:275-283. <https://doi.org/10.1038/s41586-026-10798-9><br>
  Used for: the human transcription factor census bundle (Supplementary
  Table 14, which re-assesses the [Lambert et al. 2018](#lambert2018) list;
  [Gene set library](guide/genes/library.md)).
- <a id="kuleshov2016"></a>Kuleshov MV, Jones MR, Rouillard AD, et al. 2016.
  Enrichr: a comprehensive gene set enrichment analysis web server 2016
  update. *Nucleic Acids Res* 44:W90-W97. <https://doi.org/10.1093/nar/gkw377><br>
  Used for: Enrichr libraries ([Gene set library](guide/genes/library.md)).
- <a id="lambert2018"></a>Lambert SA, Jolma A, Campitelli LF, et al. 2018. The
  human transcription factors. *Cell* 172:650-665.
  <https://doi.org/10.1016/j.cell.2018.01.029><br>
  Used for: the transcription factor census bundles, human and, through
  orthologs, mouse ([Gene set library](guide/genes/library.md)).
- <a id="liberzon2011"></a>Liberzon A, Subramanian A, Pinchback R, et al.
  2011. Molecular signatures database (MSigDB) 3.0. *Bioinformatics*
  27:1739-1740. <https://doi.org/10.1093/bioinformatics/btr260><br>
  Used for: MSigDB collections ([Gene set library](guide/genes/library.md)).
- <a id="liberzon2015"></a>Liberzon A, Birger C, Thorvaldsdóttir H, et al.
  2015. The Molecular Signatures Database (MSigDB) hallmark gene set
  collection. *Cell Syst* 1:417-425.
  <https://doi.org/10.1016/j.cels.2015.12.004><br>
  Used for: the MSigDB Hallmark collection
  ([Gene set library](guide/genes/library.md)).
- <a id="mullerdott2023"></a>Müller-Dott S, Tsirvouli E, Vazquez M, et al.
  2023. Expanding the coverage of regulons from high-confidence prior
  knowledge for accurate estimation of transcription factor activities.
  *Nucleic Acids Res* 51:10934-10949. <https://doi.org/10.1093/nar/gkad841><br>
  Used for: CollecTRI transcription factor regulons, fetched through OmniPath
  ([Gene set library](guide/genes/library.md)).
- <a id="weirauch2014"></a>Weirauch MT, Yang A, Albu M, et al. 2014.
  Determination and inference of eukaryotic transcription factor sequence
  specificity. *Cell* 158:1431-1443.
  <https://doi.org/10.1016/j.cell.2014.08.009><br>
  The CIS-BP database paper. Used for: the mouse transcription factors with no
  human ortholog in the mouse census bundle, taken from CIS-BP 3.10
  ([Gene set library](guide/genes/library.md)).
- <a id="xie2021"></a>Xie Z, Bailey A, Kuleshov MV, et al. 2021. Gene set
  knowledge discovery with Enrichr. *Curr Protoc* 1:e90.
  <https://doi.org/10.1002/cpz1.90><br>
  Used for: Enrichr libraries ([Gene set library](guide/genes/library.md)).

MSigDB itself was introduced in [Subramanian et al. 2005](#subramanian2005).

## Cell typing and differentiation from the Cahan lab

- <a id="noller2024"></a>Noller K, Cahan P. 2024. Cell cycle expression
  heterogeneity predicts degree of differentiation. *Brief Bioinform*
  25(6):bbae536. <https://doi.org/10.1093/bib/bbae536><br>
  The stemFinder method, run through the PyStemFinder package
  (<https://github.com/CahanLab/PyStemFinder>). Used for:
  [Differentiation (stemFinder)](guide/analyze/stemfinder.md).
- <a id="tan2019"></a>Tan Y, Cahan P. 2019. SingleCellNet: a computational tool
  to classify single cell RNA-seq data across platforms and across species.
  *Cell Syst* 9:207-213.e2. <https://doi.org/10.1016/j.cels.2019.06.004><br>
  The method behind PySingleCellNet
  (<https://github.com/CahanLab/PySingleCellNet>), an optional dependency.
  Used for: [Cell typing (PySingleCellNet)](guide/analyze/cell-typing.md).

## Data used in these docs

- <a id="kelly2020"></a>Kelly NH, Huynh NPT, Guilak F. 2020. Single cell
  RNA-sequencing reveals cellular heterogeneity and trajectories of lineage
  specification during murine embryonic limb development. *Matrix Biol*
  89:1-10. <https://doi.org/10.1016/j.matbio.2019.12.004><br>
  The four mouse hindlimb samples (E11.5 to E18.5, GEO GSE142425) behind the
  measurement in [Integrate batches](guide/analyze/integration.md).

- <a id="lohoff2022"></a>Lohoff T, Ghazanfar S, Missarova A, et al. 2022.
  Integration of spatial and single-cell transcriptomic data elucidates mouse
  organogenesis. *Nat Biotechnol* 40:74-85.
  <https://doi.org/10.1038/s41587-021-01006-2><br>
  The seqFISH mouse embryo section (8-12 somite stage) in the screenshots and
  the [gene sets tutorial](tutorials/gene-sets.md), as distributed by
  [squidpy](#palla2022).
