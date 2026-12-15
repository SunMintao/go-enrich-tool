# go-enrich-tool 0.4.0 - CLI Reference

Global invocation: `go-enrich <subcommand> [parameters]` (module form:
`python -m go_enrich.cli <subcommand>`). All five subcommands are also exposed
in the Gooey GUI with the same parameters.

## enrich - GO enrichment with optional context awareness

| Parameter | Default | Description |
|---|---|---|
| `--go-anno` | required | GO annotation Excel with ID / Annotation columns |
| `--gene-list` | required | target gene list Excel (first column, header row skipped) |
| `--output` | `go_enrichment_result.xlsx` | result workbook |
| `--ontology` | `BP` | namespace filter: BP / CC / MF / ALL |
| `--use-obo` / `--obo-path` | on / `go-basic.obo` | namespace info from the ontology file (bundled by default) |
| `--context` | None | context tag(s), comma-separated (e.g. `phosphate` or `cold,phosphate`); empty = disabled |
| `--context-dir` | None | mapping-table directory (explicit > CWD/context_mappings > bundled package data) |
| `--context-prior-cutoff` | 0.7 | prior threshold for force-inclusion |
| `--max-forced-terms` | 20 | cap on context_forced terms per run |
| `--p-cutoff` | 0.05 | adjusted p-value significance threshold |

## cluster - three-layer similarity pipeline + functional clustering

| Parameter | Default | Description |
|---|---|---|
| `--input` / `--sheet` | required / `Sheet1` | enrichment result workbook and sheet |
| `--output-prefix` | `go_clustering` | prefix for all generated files |
| `--p-cutoff` | 0.05 | significance cutoff for filtering |
| `--p-value-type` | `adjusted` | `adjusted` or `raw` p-values for filtering |
| `--min-genes` | 1 | minimum target-gene count (statistically significant terms with fewer genes are filtered; context-forced terms exempt) |
| `--logp-median-ratio` | on | screen terms below the -log(p) median |
| `--keep-top-n` | 15 | fallback term count when filtering empties the table |
| `--no-merge-identical` | off | keep terms with identical gene sets unmerged |
| `--similarity` | `jaccard` | gene-overlap measure: jaccard / ochiai |
| `--parallel` | on | multiprocessing for the overlap matrix (n > 100) |
| `--semantic-weight` | 0.0 | lambda0 of the go3 semantic layer (> 0 enables; needs `pip install go3`) |
| `--semantic-method` | `lin` | lin / resnik / wang |
| `--no-adaptive-fusion` | off | use fixed lambda0 instead of lambda_ij = lambda0(1 - S_gene) |
| `--context-alpha` | 0.15 | strength of the context bias on context_forced/both pairs (0 disables) |
| `--context-mode` | `min` | bias combination: min / sum / product |
| `--embed-method` | `umap` | umap / mds / tsne |
| `--random-state` | 42 | random seed (UMAP still varies across processes) |
| `--cluster-method` | `meanshift` | meanshift / hdbscan |
| `--k-neighbors` | 8 | neighbors for Mean-Shift bandwidth estimation |
| `--min-bandwidth` | None | explicit bandwidth floor; None = auto-suggested when new features are active, 0.3 otherwise |
| `--hdbscan-min-cluster-size` | 3 | HDBSCAN minimum cluster size |
| `--auto-fallback` | on | retry with adjusted parameters when clustering degenerates (all points in one cluster) |
| `--filter-fallback` | on | widen the input to terms with raw p < 0.05 when fewer than 3 significant terms pass |
| `--no-filter-fallback` | off | keep the network identical to the admitted terms for small-sample groups |
| `--similarity-threshold` | 0.3 | edge cutoff for network figures and Cytoscape export |
| `--no-plots` | off | tables only, skip all figures |
| `--wordcloud-dir` | `wordclouds` | word cloud output directory |
| `--cytoscape` | on | export Cytoscape node/edge files |

## compare - multi-group GO network comparison

| Parameter | Default | Description |
|---|---|---|
| `--go-anno` | required | background annotation shared by all groups (standard ID/Annotation format) |
| `--gene-lists` | required, repeatable | `GROUP=path` per group, 1-3 groups (order defines legend) |
| `--contexts` | None, repeatable | `GROUP=tag1,tag2` per group; groups without an entry get no context |
| `--context-prior-cutoff` | 0.7 | prior threshold for per-group force-inclusion |
| `--max-forced-terms` | 20 | per-group forced-term cap |
| `--context-dir` | None | mapping-table directory override |
| `--p-cutoff` | 0.05 | per-group significance admission cutoff |
| `--similarity` | `jaccard` | gene-overlap measure |
| `--semantic-weight` | 0.0 | go3 semantic fusion weight for the union network (> 0 enables) |
| `--semantic-method` | `lin` | lin / resnik / wang |
| `--context-alpha` | 0.15 | context bias strength on the union network (per-group priors merged by max; 0 disables) |
| `--context-mode` | `min` | bias combination mode |
| `--similarity-threshold` | 0.3 | edge cutoff |
| `--embed-method` | `umap` | umap / mds / tsne |
| `--random-state` | 42 | random seed |
| `--min-bandwidth` | 0.3 | Mean-Shift bandwidth floor |
| `--output-prefix` | `multi_compare` | prefix for the output quartet |
| `--no-plots` | off | tables only |

## convert - annotation format conversion

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | annotation in any Excel layout |
| `--output` | required | standard ID/Annotation workbook |
| `--obo` | `go-basic.obo` | ontology file (bundled by default) |

## download-go - NCBI GO annotation download

| Parameter | Default | Description |
|---|---|---|
| `--species` | required (unless listing) | latin name, underscore-separated (e.g. `Solanum_lycopersicum` plant, `Bos_taurus` vertebrate_mammalian) |
| `--output` | `go_annotation.xlsx` | standard annotation workbook |
| `--assembly` | None | pin a specific NCBI assembly directory |
| `--kingdom` | None | NCBI RefSeq kingdom to search (archaea / bacteria / fungi / invertebrate / plant / protozoa / vertebrate_mammalian / vertebrate_other); default searches all kingdoms |
| `--keep-gaf` | off | keep the intermediate GAF file |
| `--list-species` | off | print species available on NCBI RefSeq (all kingdoms by default; --kingdom narrows) and exit |
| `--obo` | `go-basic.obo` | ontology file used during conversion |
