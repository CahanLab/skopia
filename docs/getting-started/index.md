# Get started

Skopia is a browser app for exploring and analyzing single-cell RNA-seq and spatial transcriptomics data stored as AnnData (`.h5ad`). A Python backend holds the data and runs the analysis (Scanpy and Squidpy among others), and the page in your browser draws the cells and the menus that drive it.

## What you need

- A computer running macOS, Linux or Windows. Skopia runs locally; your data does not leave the machine.
- A web browser.
- Your data as an `.h5ad` file, or nothing at all: a small toy dataset loads automatically when you start Skopia without one. Skopia also reads 10x Genomics `.h5`, 10x matrix folders and Seurat `.rds` files; see [Load your data](loading-data.md).

## The pages in this section

Read them in order the first time.

1. [Install](installation.md): you leave with Skopia installed and running at <http://localhost:5173>, and know how to update it.
2. [Launch and first look](first-look.md): five minutes on the toy dataset; you can pan and zoom, color cells by a label or a gene, and select cells.
3. [The interface](interface.md): a map of the window, with a link from each menu and panel to the guide page that covers it.
4. [Load your data](loading-data.md): the ways to open your own files, what an `.h5ad` should contain, and what survives a browser refresh or a backend restart.

After that, [From counts to clusters](../tutorials/first-analysis.md) walks through a full analysis on the same toy dataset.
