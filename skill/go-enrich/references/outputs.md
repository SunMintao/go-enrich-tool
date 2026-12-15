# Output Files and Column Dictionary

## enrich

`go_enrichment_result.xlsx`

- **Sheet1** (full table, one row per GO term):
  `GO_level_1` (namespace label), `GO`, `Description`, `DiffRatio` (k/n),
  `BgRatio` (K/N), `P-value`, `Adjusted P-value` (BH), `All_index`
  (semicolon-joined target genes hitting the term), `Count_all` (hit count),
  plus the context columns:
  - `Source`: `statistical` (significant, not in mapping table) / `both`
    (significant AND in table) / `context_forced` (force-included) / empty
    (neither; kept for the audit trail)
  - `Context_Prior`: mapped prior (0.0 when unmapped)
  - `Context_Tag`: matching tag(s), comma-joined for multi-context runs
- **Context_Audit** sheet (only with `--context`): one row per forced/both term
  with `go_id, description, source, prior, count_all, p_value, adjusted_p,
  seed_root, evidence`.

`{enrich_output_stem}_context_summary.txt` (only with `--context`): run
parameters (tag, mapping file, cutoffs), counts, the truncated-candidate list
with scores, and the full forced/both details (prior, count, p, adjusted p,
seed_root, evidence).

## cluster

All files share `{output_prefix}`:

- `{prefix}_results.xlsx` - one row per surviving term:
  `GO`, `Description`, `P-value`, `Adjusted P-value`, `Cluster` (integer label,
  C0..Ck), `Silhouette` (per-term, precomputed distance), `Is_Boundary`
  (silhouette < 0.1), `X_coord`, `Y_coord`, `Count_all`, `Source`,
  `Context_Prior`, `Context_Tag`, `Merged_GOs` (absorbed identical-set GO IDs),
  `Gene_Set`, `All_index`.
- `{prefix}_similarity_matrix.xlsx` - the final fused similarity matrix
  (S_final) with GO IDs as row/column labels.
- `{prefix}_similarity_stats.txt` - mean/median/p75/max similarity summary.
- `{prefix}_top10_go_terms.xlsx` - top-10 table ranked by the composite score
  (-log10 adjusted p x log(1+Count)) for reference against the classic Top N
  view.
- `{prefix}_cytoscape_nodes.txt` / `{prefix}_cytoscape_edges.txt` - Cytoscape
  import files (edges above `--similarity-threshold`).
- Figures: `{prefix}_scatter.png` (cluster scatter; circles = statistical,
  triangles = context_forced, stars = both), `{prefix}_heatmap.png`,
  `{prefix}_bubble.png`, `{prefix}_network.png` (static network with dashed
  cluster ellipses and red rings on context terms),
  `{prefix}_cluster_bubble.png`, `{prefix}_top10_bubble.png`,
  `{prefix}_network.html` (interactive pyvis network), and one word cloud per
  cluster under `{prefix}_wordclouds/`.

## compare

All files share `{output_prefix}`:

- `{prefix}_matrix.xlsx`
  - **Term_Groups** sheet: one row per union term with `GO`, `Description`,
    `Category` (`Share` or `Specific:<group>`), `Cluster`, `Merged_GOs`,
    `Total_Count` (deduplicated union of per-group hits), then per group:
    `{group}_Source`, `{group}_Context_Prior`, `{group}_Context_SeedRoot`,
    `{group}_Context_Evidence` (forced rows only), `{group}_Count`,
    `{group}_Genes` (semicolon-joined, per-group hit lists are deliberately
    kept separate).
  - **Groups_Overview** sheet: per-group `Admitted_Terms`, `Statistical`,
    `Context_Forced`, `Specific_Terms`, `Shared_Terms_In`.
- `{prefix}_summary.txt` - group order, per-group admitted and forced counts,
  union size, Share/specific counts, cluster count.
- `{prefix}_scatter.png` - static network: group-colored nodes, Share nodes as
  group-colored pies (sectors = admitting groups), red rings on context terms,
  dashed ellipses on clusters, gray edges above the similarity threshold.
- `{prefix}_network.html` - interactive pyvis network; hover shows the
  category, per-group Source, gene lists, and the full context audit triple
  for forced terms.

## Reading rules for agents

1. Quote GO IDs together with descriptions; never report bare cluster numbers.
2. For `enrich`/`compare` runs with context, always report the Source
   breakdown and point the user to the Context_Audit sheet / audit file for
   traceability of forced terms (prior, seed_root, evidence).
3. `Merged_GOs` is an audit trail, not lost information - when the user asks
   "where did term X go", check whether X was absorbed into a representative.
4. `Is_Boundary` marks terms sitting between clusters; treat their cluster
   assignment as tentative in biological interpretation.
