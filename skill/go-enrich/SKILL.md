---
name: go-enrich
description: Run GO enrichment analysis, context-aware enrichment, GO-term functional clustering, and multi-group GO network comparison with the go-enrich-tool 0.4.0 CLI. Use when the user asks for GO enrichment analysis (GO 富集分析), GO annotation download from NCBI, GO annotation format conversion, functional-module clustering of enrichment results, or multi-group comparison of differential gene lists.
---

# GO Enrichment Analysis with go-enrich-tool 0.4.0

go-enrich-tool is a Python CLI (plus a Gooey GUI and a packaged Windows exe) that
covers the full pipeline from raw NCBI annotation to publication-ready GO
networks. Version 0.4.0 adds three capabilities on top of the v0.3.0
gene-overlap clustering:

1. **Three-layer similarity fusion** - network edge weights combine gene
   overlap (Jaccard/Ochiai), go3 semantic similarity (quantile-aligned), and a
   context-prior bias.
2. **Context-aware enrichment** - terms that fail the statistical cutoff but
   match a built-in context mapping table (prior >= 0.7) and share at least one
   gene with the target list are force-included, with a full audit trail.
3. **Multi-group comparison (`compare`)** - 1-3 groups are enriched
   independently, merged into one network, and classified as Share (>= 2 groups)
   or group-specific, with per-group gene lists kept separate.

## When to use which subcommand

| User goal | Subcommand | Typical next step |
|---|---|---|
| Get GO annotation for a species of any kingdom (plant, vertebrate, invertebrate, fungi, bacteria) | `download-go` | feed the output to `enrich` |
| Annotation is in a non-standard Excel layout | `convert` | then `enrich` |
| Enrich one gene list (optionally with a biological context) | `enrich` | then `cluster` |
| Partition enrichment results into functional modules | `cluster` | interpret clusters / figures |
| Compare 2-3 gene lists (time course, treatments) in one network | `compare` | read Share/specific classes |

## Input file formats

- **GO annotation** (`--go-anno`): Excel with `ID` and `Annotation` columns.
  `ID` = gene ID; `Annotation` = `GO:NNNNNNN,description; GO:NNNNNNN,description; ...`
  (semicolon-separated pairs). If the user only has raw NCBI data, run
  `download-go` (GAF -> standard Excel) or `convert` (arbitrary Excel layout ->
  standard format) first. Feeding a raw Gene/GO table to `enrich` fails with
  `KeyError: 'ID'`.
- **Gene list** (`--gene-list` / `--gene-lists`): Excel whose first column holds
  gene IDs; row 1 is skipped as a header.
- **OBO file**: bundled (`go-basic.obo`, data-version releases/2026-05-19);
  override with `--obo-path` only if the user supplies their own.

## Workflow 1: obtain standard GO annotation

```bash
# List species available on NCBI RefSeq (all kingdoms), then download + convert in one step
go-enrich download-go --list-species
go-enrich download-go --species Cucumis_sativus --output go_annotation.xlsx

# Or convert an existing annotation in any Excel layout
go-enrich convert --input raw_annotation.xlsx --output go_annotation.xlsx
```

## Workflow 2: enrichment (plain or context-aware)

```bash
# Plain enrichment
go-enrich enrich --go-anno go_annotation.xlsx --gene-list id.xlsx \
    --ontology BP --output enrich_result.xlsx

# Context-aware enrichment (0.4.0): force-include biologically expected terms
go-enrich enrich --go-anno go_annotation.xlsx --gene-list id.xlsx \
    --ontology BP --context phosphate --output enrich_result.xlsx
```

Context behavior (important to explain to the user):

- `--context` accepts comma-separated tags (e.g. `--context cold,phosphate`);
  when merging tables, the same term takes the maximum prior, and
  `Context_Tag` records all contributing tags.
- A term is marked `context_forced` (force-included) when it fails the
  statistical cutoff, is in the merged mapping table with
  prior >= `--context-prior-cutoff` (default 0.7), and has `Count_all >= 1`.
  Terms that pass the cutoff AND are in the table are marked `both`.
- The statistical test itself is never altered; forced terms are appended at
  the result level and capped by `--max-forced-terms` (default 20, ranked by
  prior x log(1+Count), truncated candidates recorded as `truncated`).
- Every result row carries `Source` (statistical / both / context_forced /
  empty), `Context_Prior`, and `Context_Tag`; force-included terms are also
  audited with `Context_SeedRoot` and `Context_Evidence` in the
  `Context_Audit` sheet and the `*_context_summary.txt` file.

## Workflow 3: cluster enrichment results into functional modules

```bash
# Three-layer pipeline: gene overlap + go3 semantics + context bias
go-enrich cluster --input enrich_result.xlsx --output-prefix go_clustering \
    --semantic-weight 0.4 --context-alpha 0.15

# v0.3.0-equivalent behavior (gene overlap only)
go-enrich cluster --input enrich_result.xlsx --output-prefix go_clustering
```

Notes for parameter choices:

- `--semantic-weight` (lambda0, default 0) enables the go3 semantic layer;
  requires `pip install go3`. With the semantic layer or context bias active
  and `--min-bandwidth` not given, Mean-Shift uses an automatic suggested
  bandwidth; pass `--min-bandwidth 0.3` explicitly to reproduce v0.3.0 runs.
- `--context-alpha` (default 0.15) scales the context bias
  `W = min(w_i, w_j)` applied only to pairs where both terms are
  context-forced; set 0 to disable.
- Filtering defaults: adjusted p <= `--p-cutoff` (0.05), `--min-genes 1`,
  and a -log(p) median-ratio screen. `--p-value-type raw` switches to raw
  p-values (the v0.3.0 manuscript case used this). Context-forced/both terms
  are exempt from statistical filtering and always kept.
- When fewer than 3 significant terms pass, the filter widens the input to
  terms with raw p < 0.05 so that small groups still produce a network
  (disable with `--no-filter-fallback` to keep the network identical to the
  admitted terms, e.g. for small-sample groups). `--auto-fallback` only
  controls the cluster retry when everything lands in one cluster.
- Terms with identical gene sets are merged (representative = smallest
  cross-group adjusted p; absorbed GO IDs recorded in `Merged_GOs`).
  Disable with `--no-merge-identical`.
- Embedding: UMAP (default), MDS, or t-SNE via `--embed-method`; UMAP results
  are not deterministic across processes even with `--random-state`.
- When the semantic layer is active, the tool warns if the fused matrix lowers
  the silhouette by more than 0.05 versus gene overlap alone - lower
  `--semantic-weight` in that case.

## Workflow 4: multi-group comparison

```bash
go-enrich compare \
    --go-anno go_annotation.xlsx \
    --gene-lists id1_0h=0h.xlsx --gene-lists id2_12h=12h.xlsx --gene-lists id3_24h=24h.xlsx \
    --contexts id1_0h=phosphate --contexts id2_12h=cold,phosphate --contexts id3_24h=cold,phosphate \
    --output-prefix compare_all
```

- Each group is enriched independently (BH within group); admission =
  significant terms (adjusted p <= `--p-cutoff`) plus `context_forced` terms.
- Terms admitted in >= 2 groups are `Share`; others are `Specific:<group>`.
- Terms with identical gene sets merge into one representative; the merged
  representative takes the maximum context prior among itself and the absorbed
  terms.
- Edge weights use the same pipeline as `cluster`: gene-overlap similarity plus
  context bias (priors merged by max across groups; `--context-alpha 0.15`
  default, 0 disables). Node colors encode group membership; Share nodes are
  group-colored pies; context terms get a red ring in the static scatter.

## Reading the outputs

Output file and column dictionaries: see [references/outputs.md](references/outputs.md).
Complete parameter tables: see [references/cli_reference.md](references/cli_reference.md).
The 39 built-in context tags and the prior ladder: see
[references/context_tags.md](references/context_tags.md).

Quick pointers:

- `enrich` -> `go_enrichment_result.xlsx` (Sheet1 results + `Context_Audit`
  sheet) and `*_context_summary.txt` audit file.
- `cluster` -> `{prefix}_results.xlsx` (Cluster, Silhouette, Merged_GOs,
  Source ...), similarity matrix, stats txt, top-10 table, Cytoscape
  nodes/edges, and six figures (scatter / heatmap / bubble / network /
  cluster-bubble / top-10 bubble + interactive HTML + word clouds).
- `compare` -> `{prefix}_matrix.xlsx` (Term_Groups wide table + Groups_Overview),
  `{prefix}_summary.txt`, static scatter, interactive network.

## Common pitfalls

1. **`KeyError: 'ID'`** on `enrich`: the annotation is not in the standard
   ID/Annotation layout - run `convert` (or `download-go`) first.
2. **Empty enrichment for small gene lists**: check background coverage; the
   tool warns about target genes missing from the annotation.
3. **Clusters differ between runs**: UMAP is process-nondeterministic; use
   `--embed-method mds` for reproducible embeddings or compare similarity
   matrices instead of cluster labels.
4. **`go3` missing**: semantic layer degrades gracefully to gene overlap with a
   warning; install with `pip install go3` to enable it.
5. **Context tag unknown**: `enrich`/`compare` fail fast and list all available
   tags; the bundled tables live in
   `src/go_enrich/data/context_mappings/` (39 tags, see
   [references/context_tags.md](references/context_tags.md)).
6. **Too many tiny clusters**: raise `--min-bandwidth` or switch
   `--cluster-method hdbscan`; conversely, fused over-merging - lower
   `--semantic-weight`.
7. **GUI/exe users**: the Gooey GUI exposes the same parameters per
   subcommand; the packaged exe (`go-enrich-tool-0.4.0.exe`, ~191 MB) bundles
   the OBO file and all 39 context tables, no Python needed.

## Reporting results

When summarizing for the user, always state: the subcommand and key parameters
used, the number of terms entering the network, the Source breakdown
(statistical / context_forced / both), the number of clusters, and - for
`compare` - the Share/specific counts with the group definitions. Quote
specific GO IDs with their descriptions rather than cluster numbers alone.
