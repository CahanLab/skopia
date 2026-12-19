# Expression trends and template matching

A **trend plot** draws expression on y against a cell position on x: position along a drawn line or distance from it, a numeric `.obs` column such as a pseudotime, one dimension of an embedding, or the ordered groups of a label column such as stages. Lines can be single genes, every member of a gene set, a set's score, or several sets at once, so the dynamics of gene programs can be compared. **Template matching** then takes a pattern you draw along the same x axis and ranks the genes whose profiles follow it.

!!! where "Where to find it"
    The **Expression** tab, then **Settings** → **Plot: Trend**. For a drawn line, **Line Tools** (the ⚙ beside a line in the Shapes panel) → **Plot expression along this line** opens the tab already set up. Template matching is **Find genes that follow a pattern…** under the trend plot.

## How it works

Every plotted cell gets one x value. For a line, a cell's x is its nearest point on the line, by arc length from 0 at the first point to 1 at the last ([Lines and trajectories](../analyze/trajectories.md) uses the same projection); **distance from it** and **signed distance** (left of the direction of drawing, or outside a closed shape, is positive) are the other measures. A line uses the cells projected onto it (Shapes → select cells, then **+** on the line) when it has any, and every plotted cell otherwise. Several lines can be pooled; a cell projected onto two of them counts once for each in the plot's means, and once in the matching test below. A cell with no coordinates in the line's embedding (a subset's own embedding, outside the subset) is left out, and the plot says how many.

Cells are then gathered into **points along x**:

- **Sliding windows** (default): cells ordered by x, 50 windows each holding 10% of the cells, their starts evenly spaced in rank. A dense stretch of x gets more windows. Each window's x is the median of its cells.
- **Bins**: 20 bins of equal width, or of equal cell counts.
- A **groups** axis has one point per label, in the order you drag them into. It ignores the windowing.

Each point's value is the mean of its cells. **Split cells by** one or more label columns gives a separate series per label combination (stage × cluster, for example); a point holding fewer than 10 cells of a series is left as a gap in that series' line, and the plot says which points are gaps. A set's score is computed as the Display panel scores sets (Display → gene set scoring), over every cell, then averaged per point like a gene.

The **y** scale is per line: **each line scaled 0..1** (default, for comparing shapes), **each line as a z-score**, or **expression values**. With splits, panels come one per set or gene with the splits colored; without, one panel holds every line.

**Template matching** compares each gene's profile over the points with your template. The score is Pearson's r (or Spearman's) between the two. Whether a match is beyond chance is a permutation test over cells: positions are shuffled among the plotted cells, and the mean and variance of the statistic under that shuffle are computed exactly, so no shuffling loop runs. The z score gives a normal p (one-sided for *follow* or *mirror*, two-sided for *both*), and q is the Benjamini-Hochberg adjustment over the genes tested ([Benjamini and Hochberg 1995](../../references.md#benjamini1995)). Genes seen in fewer than 10 cells and genes with no variation over the points are not tested. The test is on the template-weighted sum of the gene's point means, so it is the same for both scores: Spearman changes r and the order of the list, not z, p or q.

<!-- screenshot: Expression tab with a trend plot along L1, the template editor open below it and the dashed template drawn over the plot -->

## Run it

1. Draw a line through the populations you want to follow ([Shapes](../viewing/annotations.md)). Start it before the first population and end it after the last: cells behind the first point all project onto position 0.
2. Select the cells along the path and add them to the line (**+** in the Shapes panel). Without a selection every plotted cell is projected, including clusters far from the line, which then land at whatever position is nearest and blur the profile.
3. In Line Tools, click **Plot expression along this line**, or open **Expression → Settings**, choose **Trend**, and pick the x axis there.
4. Tick gene sets under **Rows**, and type single genes under **Single genes** if you want them too. Click **Generate Trend Plot**.
5. Click **Find genes that follow a pattern…**. Choose a starting shape (**rising**, **falling**, **peak**, **dip**, **switches on**, **switches off**) and its center, or click a plotted line to start from its profile, then drag the control points up and down. The dashed line on the plot is the template as matched.
6. Click **Find matching genes**. Tick genes in the list and **Plot ticked** to draw them (they replace the typed genes, the sets stay), **Save as gene set** to keep them (Gene Panel → **Template Match**), or **CSV** for the whole list.

**Save as figure** keeps the plot as an `expression_trend` figure in the [Figures tab](figures.md#expression-trend).

## Parameters

| Setting | Default | What it does |
|---|---|---|
| X axis | a drawn line if there is one, else a numeric column (a name like `dpt_pseudotime` first), else a label column, else an embedding dimension | What a cell's x is |
| Line measure | position along it | **position along it**, **distance from it** or **signed distance** |
| Reversed | off | Per line: 1 at the first point, 0 at the last |
| Points along x | sliding windows | **Sliding windows of cells** or **Bins** |
| Windows, cells per window | 50, 10% | A window holds at least the gap floor's cells, so a small selection still draws |
| Bins, spacing | 20, equal width | **equal width** or **equal cell counts** |
| Split cells by | none | One series per label combination |
| Gap under | 10 cells | A point with fewer cells in a series is a gap |
| Gene sets as | each member and the set's score | Or **each member**, or **the set's score** |
| Panels | automatic | One per split (rows colored) or one per set or gene (splits colored) |
| y | each line scaled 0..1 | Or a z-score per line, or expression values |
| Band | none | ± SEM or ± SD of the point's cells |
| Show cells as dots | off | A sample of up to 2,000 cells per series; continuous x with expression values only |

Template matching:

| Setting | Default | What it does |
|---|---|---|
| Score | Pearson r | Or Spearman r |
| Match | genes that follow it | Or **genes that mirror it** (r < 0), or **both** |
| q ≤ | 0.05 | Blank lists every tested gene by r |
| top | 100 | Genes listed |
| expressed in ≥ | 10 cells | Genes seen in fewer cells are not tested |
| Genes | all genes | A gene subset (a `.var` column, or gene sets) limits the candidates |

The match uses the plot's x axis, points and cells. A split is pooled: the ranking is over all the plotted cells, not per series.

## What it writes

The trend plot writes nothing to the AnnData. **Save as figure** adds an `expression_trend` entry to `uns['skopia_figures']` (see [the Figures tab](figures.md#what-it-writes)); its position records the line names and, for lines with selected cells, their cell indices. **Save as gene set** adds a set to the browser's gene-set library, in the **Template Match** category, named for the match and the template (`follow peak at 20%`, `mirror Cardiac (score)`); like every gene set, it is kept by the running backend and is not written into the `.h5ad` (see [Gene sets](../genes/gene-sets.md)).

## Tips and pitfalls

!!! warning "q treats cells as independent"
    The permutation shuffles positions among cells. Cells from one embryo or sample are more alike than cells from different ones, so q is far smaller than a test across samples would give. On the bundled Grosswendt demo (700 cells; x the five stages in order, WT_65 to WT_85; a peak template at WT_75, Pearson), Phlda2 matched at r 0.98 with q = 1.5e-8, although its r rests on five points. Use r and q to rank genes, and check a gene you care about across samples before calling it stage-dependent. The SEM band has the same limitation.

!!! warning "A narrow template overstates rare genes"
    The normal tail is too small for genes seen in few cells when the template is narrow. On simulated null genes (no pattern; 2,000 cells; 50 windows of 10%; a peak over the first 30% of x), 2.7% of genes seen in 10 cells had p < 0.01 and 0.47% had p < 0.001, and 2 of 3,000 passed q ≤ 0.05; genes seen in 30 cells gave 1.9% and 0.17%, and none passed. A rising template was close to nominal. Raise **expressed in ≥** when a narrow template ranks genes that only a few cells express.

!!! tip "Compare levels with expression values"
    Scaled 0..1 per line, a barely expressed gene fills the y range as fully as a strong one, and a series with two points always runs from 0 to 1. With **Split cells by**, switch **y** to **expression values** to compare how much each group expresses.

!!! note "A line in a UMAP is not a trajectory"
    Position along a line drawn on a UMAP orders cells along a path you can see; distances in a UMAP are distorted. For an ordering derived from the data, use a pseudotime column as x (see [Diffusion maps and pseudotime](../analyze/diffusion.md)).

!!! tip "Results go stale, not away"
    Changing the axis, the points or the cells after a match marks the list as stale, and editing the template marks it as run on another template. Run again to update it.

An example run on the bundled Grosswendt demo (700 cells; `normalize_total` 1e4 and log1p; UMAP from 30 PCs and 15 neighbors), with a line drawn on the UMAP from the Epiblast cells through Meso.Nascent to Meso.Cardio and those 300 cells added to it: 50 windows of 10% of the cells, a **peak** template at 20% of the line, Pearson, genes expressed in at least 10 cells. Of 10,690 genes tested, 558 had q ≤ 0.05; the first were Fst, Mixl1 and Tcf7 (r 0.95, 0.95, 0.94), each peaking at about 21% of the line.

## Related

- [Lines and trajectories](../analyze/trajectories.md)
- [Expression heatmaps and dot plots](expression.md)
- [Diffusion maps and pseudotime](../analyze/diffusion.md)
- [Gene sets](../genes/gene-sets.md)
- [The Figures tab](figures.md)
