# Gene set library and bundles

The Gene set library imports annotated gene sets from public resources (MSigDB, Enrichr, Gene Ontology, STRING, OmniPath and MGI GXD), checked against your dataset before anything is imported. Skopia also ships curated bundles that load from the Import dialog without a download.

!!! where "Where to find it"
    **Genes panel → Library** (or `⋯` → **Gene set library…**) for the online sources.
    **Genes panel → Import** for the shipped bundles, under *or load a bundled library*.

## How the library works

A library is downloaded once into a local cache and searched offline after that: by set name, or by a gene the set must contain. Searching, paging, the overlap counts and the [Enrichment](enrichment.md) tool all read the cached file, never the network. The cache lives in `~/.cache/skopia/gene_set_sources/<source>/<species>/` (under `$XDG_CACHE_HOME` when that is set).

Before you import, every set is checked against the loaded dataset: how many of its members are present, and how many of those fall in each boolean `.var` column you tick (`highly_variable`, `spatially_variable`, …). Names match exactly first, then ignoring case, so a human-symbol library works on mouse data; a set with case-only matches is flagged. The imported set holds only the genes present in your dataset, in the dataset's own spelling.

## Import sets

1. Open **Library**. Check **Species:**. It is guessed from your gene names (Ensembl prefixes, else symbol case: `COL1A1` reads as human, `Col1a1` as mouse); override it if the guess is wrong.
2. Pick a source on the left, then a library. Libraries marked ✓ are cached. For any other, click **Fetch** (the count in brackets is the number of sets). Fetching runs as a background task with progress.
3. Search set names in the box (for example `collagen`, `NABA`, `chondro`), or enter a gene in **…containing gene**.
4. Narrow by the dataset: under **Count members in:**, tick the boolean `.var` columns to count, then set **show sets with ≥ N present and ≥ M (any column)**. "ECM sets with at least ten HVGs in this tissue" is one search.
5. Tick the sets you want. The header checkbox ticks every set the search returned, across all pages, not only the 50 on screen; picks persist as you page.
6. Name the destination under **into folder** (default `<library> (<source>)`) and click **Import**.

The sets land as a folder in Manual. Sets with no genes present are skipped and counted. An import of more than 100 sets lands as a collapsed folder, because the panel draws every set of an open folder.

Each imported set records its source, library and version; hover the set name to see them. The library browser marks sets you have already imported from that library (`✓ imported`).

| Parameter | Default | What it does |
|---|---|---|
| **show sets with ≥ … present** | 1 | Hide sets with fewer members present in the dataset. |
| **and ≥ … (any column)** | 0 | Hide sets with fewer present members in any ticked `.var` column. |

## Sources

### MSigDB

The Molecular Signatures Database from the Broad Institute ([Liberzon et al. 2011](../../references.md#liberzon2011); [Liberzon et al. 2015](../../references.md#liberzon2015)), human and mouse ([Castanza et al. 2023](../../references.md#castanza2023)), from the newest release. When the release index cannot be reached, Skopia uses release 2026.1, so a cached library keeps its version offline.

| Collection | Human | Mouse |
|---|---|---|
| Hallmark | `h.all` | `mh.all` |
| Chemical and genetic perturbations (includes the NABA matrisome sets) | `c2.cgp` | `m2.cgp` |
| Reactome, WikiPathways, BioCarta pathways | `c2.cp.*` | `m2.cp.*` |
| KEGG MEDICUS and PID pathways | `c2.cp.*` | not offered |
| Transcription factor targets (GTRD) | `c3.tft.gtrd` | `m3.gtrd` |
| GO biological process, cellular component, molecular function | `c5.go.*` | `m5.go.*` |
| Human phenotype ontology / Mouse phenotype ontology | `c5.hpo` | `m5.mpt` |
| Oncogenic signatures, ImmuneSigDB | `c6.all`, `c7.immunesigdb` | not offered |
| Cell type signatures (single-cell atlas markers) | `c8.all` | `m8.all` |

### Enrichr

Every library in the Enrichr catalogue ([Chen et al. 2013](../../references.md#chen2013); [Kuleshov et al. 2016](../../references.md#kuleshov2016); [Xie et al. 2021](../../references.md#xie2021)): GO, Reactome, KEGG, WikiPathways, PanglaoDB, CellMarker, Tabula Muris and more (228 libraries when the source was added). Most are human-symbol libraries; Skopia tags each with its own species and matches symbols ignoring case, so they work on mouse data.

### Gene Ontology

The ontology (`go-basic.obo`) and the species' annotation file (GAF) from the GO Consortium ([Ashburner et al. 2000](../../references.md#ashburner2000); [Gene Ontology Consortium 2023](../../references.md#geneontology2023)), human and mouse.

- **GO annotations (*species*)**: one set per GO term with 5 to 500 genes. A term's set includes genes annotated to its descendants. Closure follows `is_a` and `part_of` only, so a *regulation of X* annotation does not make a gene a member of *X*.
- **GO slims**, built from the same two files with no extra download: **GO slim: generic** (about 140 terms, any species), **GO slim: AGR** (the Alliance of Genome Resources slim, about 50 terms) and, for mouse, **GO slim: mouse (MGI)** (about 45 terms). One set per slim term, descendants included, with no size cap: the large terms are the point of a slim. On mouse the generic slim gives 133 sets, since 7 of its terms have no annotated mouse gene.

Fetching **GO annotations** also switches on the GO semantic channel of the [gene map](gene-set-analysis.md#gene-map). Refetching it is what refreshes the slims.

### STRING

STRING v12 ([Szklarczyk et al. 2023](../../references.md#szklarczyk2023)) is a query, not a library. Enter seed genes (space, comma or newline separated) or pick one of your gene sets under **Seed genes from a gene set**; each seed becomes one set, the seed first, then its interaction partners by descending combined score. Seeds STRING does not know are listed. The query is live and not cached.

| Parameter | Default | What it does |
|---|---|---|
| **partners / seed** | 30 | Partners kept per seed gene. |
| **min score** | 400 | STRING combined-score floor, 0 to 1000 (400 is medium confidence, 700 high). |

STRING is also a channel of the [gene map](gene-set-analysis.md#gene-map).

### OmniPath

Two libraries from the OmniPath web service ([Türei et al. 2021](../../references.md#turei2021)), mouse and human:

- **CollecTRI regulons** ([Müller-Dott et al. 2023](../../references.md#mullerdott2023)): one set per transcription factor, its activated targets as the set and its repressed targets as the down genes. An imported regulon is therefore a directional set, and UCell scores it as TF activity (see [Directional sets](gene-sets.md#directional-sets)). Targets of unknown sign count as activated, as in CollecTRI itself.
- **Ligand–receptor pairs**: the receptors of each ligand and the ligands of each receptor, from CellPhoneDB, CellChatDB, CellTalkDB, ICELLNET, connectomeDB2020, Cellinker and Baccin2019 as OmniPath curates them. A complex contributes every subunit.

UniProt accessions that OmniPath prints where a symbol is missing are dropped.

### MGI GXD

The Mouse Gene Expression Database ([Smith et al. 2026](../../references.md#smith2026)), mouse only. One library per Theiler stage, TS1 to TS28, labeled with the embryonic day (TS19 is E11.5). Each set is the genes GXD has recorded as detected in one anatomical structure at that stage (in situ, blot and RNA-seq assays; the assay mix is in the set's description). A whole stage is about 35 MB and takes about ten seconds to fetch.

## Shipped bundles

The **Import** dialog lists bundles that ship with Skopia under *or load a bundled library*. **Load** copies a bundle into Manual as editable sets, honoring the dialog's **Convert gene symbols to match your data** choice. A loaded bundle reads **✓ Loaded**; clicking again adds another copy.

### Developmental signaling pathways (mouse, human)

Twenty-three developmental signaling pathways, one folder each: Wnt (canonical), Wnt/PCP, BMP, TGFβ/Activin/Nodal, FGF, Hedgehog, Notch, retinoic acid, Hippo/YAP, JAK-STAT, EGF/ErbB, PDGF, VEGF, IGF/insulin, HGF/MET, GDNF/RET, Eph/ephrin, semaphorin/plexin, Slit/Robo, netrin, endothelin, prostaglandin and hypoxia/HIF.

Within a folder the sets split the pathway's genes by role, in a fixed order: **ligands, receptors, modulators, effectors, inhibitors, targets**. The targets set is the pathway's transcriptional readout (for example *Axin2*, *Lef1*, *Sp5* for Wnt; *Id1* to *Id4* for BMP; *Ptch1*, *Gli1*, *Hhip* for Hedgehog). A gene with two roles is in both sets. Pick a whole folder as heatmap rows to see a pathway laid out by role. 116 sets and 808 genes per species. The mouse table is the source; human is derived with explicit ortholog overrides (*Fgf15* to *FGF19*, *T* to *TBXT*, and others), and every symbol is checked against the shipped Ensembl tables when the bundle is built.

### Developmental GO slim, coarse and fine (mouse, human)

A GO slim for developmental biology, at two depths:

- **Coarse**: 32 sets, one per major developmental process or organ system, on two axes: mechanism (pattern specification, cell fate commitment, gastrulation, the signaling pathways, ECM, …) and anatomy (nervous, circulatory, skeletal, limb, placenta, …). Sized for enrichment of marker and DE lists (30 to 2,296 mouse genes).
- **Fine**: about 200 narrower terms, nested as folders under the coarse terms (chondrocyte differentiation under skeletal; the named pathways under signaling). Sized for scoring cells.

Each set is the GO term's annotated genes with descendants included. How each term was chosen is documented term by term in [Developmental GO slim](../../dev-goslim.md).

### Transcription factors (human, mouse)

One *All TFs* set per species plus folders that split it by DNA-binding domain (a gene with two domains is in both; families under 5 genes are pooled). Every set name carries the species, so both bundles can be loaded together.

- **Human** (1,552 genes): the Codebook update ([Jolma et al. 2026](../../references.md#jolma2026)) of the Lambert census ([Lambert et al. 2018](../../references.md#lambert2018)): the 1,639 Lambert TFs minus the 83 that Codebook re-assessed as unlikely to be sequence-specific, minus 4 with no Ensembl gene or symbol. Older symbols are updated through their Ensembl IDs (*ARNTL* is *BMAL1*, *T* is *TBXT*). A second folder splits by motif evidence: known motif 1,314, inferred 104, likely TF with no motif 134.
- **Mouse** (1,475 genes): no curated mouse census exists, so this is the MGI orthologs of the human census plus CIS-BP 3.10 mouse TFs with no human ortholog ([Weirauch et al. 2014](../../references.md#weirauch2014)), such as the *Rhox* and *Obox* families. A provenance folder separates the sources; 16 CIS-BP genes whose human ortholog was never assessed sit in an *Ortholog unassessed (review)* set. The mouse KRAB zinc-finger expansion is only partly covered.

Loaded, the *All TFs* set is a choice for *Show only* in marker selections ([Differential expression and markers](../analyze/differential-expression.md)).

### Limb Development Basics

Twenty-eight marker sets for embryonic mouse limb cell types, tissues and positional identity.

## Configuration

Under `gene_set_sources:` in `config.yaml` ([Configure defaults](../configuration.md)):

| Key | Default | What it does |
|---|---|---|
| `cache_dir` | `null` (`~/.cache/skopia/gene_set_sources`) | Where libraries are cached. |
| `catalogue_ttl_days` | 7 | How long a source's list of libraries is cached before it is fetched again. The **refresh** button beside the library filter re-lists a source immediately. GO, MGI GXD and OmniPath list their libraries from code, so they are never stale. |

The STRING score floor and partner count are set in the dialog for each query.

## Tips and pitfalls

!!! tip
    Fetch the libraries you care about before running [Enrichment](enrichment.md) or the [gene map](gene-set-analysis.md#gene-map): both read only what is already cached.

!!! warning
    A library set with many case-only matches is a cross-species set. Most orthologs share a symbol up to case, but not all (mouse *Fgf15* is human *FGF19*), so a human library on mouse data can miss some members.

!!! note
    Fetching needs network access; once cached, a library works offline. A fetch that fails names the URL it tried.

## Related

- [Gene sets](gene-sets.md): organizing and scoring what you import
- [Enrichment (ORA and GSEA)](enrichment.md): testing a gene list against cached libraries
- [Analyze a gene set](gene-set-analysis.md): the gene map's annotation, STRING and GO channels
- [Developmental GO slim](../../dev-goslim.md)
