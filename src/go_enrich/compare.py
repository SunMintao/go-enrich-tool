#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Multi-group GO network comparison (the ``compare`` subcommand).

Data flow (per the D1/D2 design decisions):
    per-group differential genes -> independent enrichment (BH within group)
    -> only significant terms admitted (Adjusted P <= p_cutoff)
    -> union term space (one network)
    -> classify: admitted in >= 2 groups -> Share; exactly 1 -> Specific:<group>
    -> per-term gene sets (union of hits across groups) -> run_similarity_pipeline
       (S_gene by default, optional semantic fusion, context bias W = min(w_i, w_j))
    -> UMAP/MDS/t-SNE + Mean-Shift -> pyvis network + static scatter
    -> wide table: one row per GO, per-group counts and gene lists kept separate
       (the same GO maps to different gene lists per group -- the core output)

Output files (prefixed with --output-prefix):
    {prefix}_network.html     interactive network (group-colored nodes, hover
                              shows per-group genes, Source and audit details)
    {prefix}_scatter.png      static scatter (same coloring, dashed cluster
                              ellipses, red rings on context terms)
    {prefix}_matrix.xlsx      Term_Groups wide table + Groups_Overview sheet
    {prefix}_summary.txt      summary (per-group admitted counts, Share /
                              Specific counts, number of clusters)
"""

from __future__ import annotations

import logging
import os
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, Wedge
from sklearn.manifold import MDS, TSNE
from sklearn.cluster import MeanShift
from sklearn.neighbors import NearestNeighbors
import umap
from pyvis.network import Network

from .enrichment import (read_go_annotation, read_gene_list, enrichment_analysis,
                         parse_obo_namespace, resolve_context_dir,
                         load_context_mapping, load_multi_context_mapping)
from .utils import get_default_obo_path
from .similarity_pipeline import run_similarity_pipeline

LOGGER = logging.getLogger("go_enrich.compare")

CATEGORY_SHARE = "Share"                      # admitted in >= 2 groups
SHARE_COLOR = "#7f7f7f"                       # uniform gray for Share nodes
MAX_GENES_IN_HOVER = 15                       # per-group gene list cap in hover


def load_group_gene_lists(gene_list_args):
    """Parse the --gene-lists entries ("GROUP=path", repeatable).

    Returns {group: [gene, ...]} in input order. Raises ValueError /
    FileNotFoundError on duplicate group names, missing files or bad format.
    Each list is read with the existing read_gene_list (header row + first
    column gene IDs).
    """
    groups = {}
    for item in gene_list_args:
        if "=" not in item:
            raise ValueError(
                "Invalid --gene-lists entry, expected GROUP=PATH, got: %r" % item)
        group, path = item.split("=", 1)
        group, path = group.strip(), path.strip()
        if not group or not path:
            raise ValueError(
                "Group name and path cannot be empty in --gene-lists: %r" % item)
        if group in groups:
            raise ValueError("Duplicate group name: %s" % group)
        if not os.path.exists(path):
            raise FileNotFoundError(
                "Gene list file not found for group %s: %s" % (group, path))
        genes = read_gene_list(path)
        if not genes:
            raise ValueError("Gene list is empty for group %s: %s" % (group, path))
        groups[group] = genes
        LOGGER.info("Group %s: %d genes (%s)", group, len(genes), path)
    return groups


def enrich_groups(gene2gos, go_descriptions, all_genes, group_lists,
                  go_namespace=None, ontology="BP"):
    """Run enrichment independently per group (D1: BH correction within group).

    Returns {group: DataFrame}, each the output of enrichment_analysis
    (GO / Description / P-value / Adjusted P-value / Count_all / All_index ...).
    """
    tables = {}
    for group, genes in group_lists.items():
        df = enrichment_analysis(gene2gos, go_descriptions, all_genes, genes,
                                 go_namespace, ontology)
        tables[group] = df
        LOGGER.info("Group %s: %d terms enriched", group, len(df))
    return tables


def build_union_terms(admitted):
    """Union of the per-group admitted sets (significant U context_forced).

    Returns (union_terms as an order-preserving deduplicated list, admitted
    unchanged).
    """
    raw = []
    for group in admitted:
        raw.extend(admitted[group])
        LOGGER.info("Group %s admitted terms: %d", group, len(admitted[group]))
    seen, union_terms = set(), []
    for go in raw:
        if go not in seen:
            seen.add(go)
            union_terms.append(go)
    return union_terms, admitted


def parse_context_args(context_args, group_order):
    """Parse the --contexts entries ("GROUP=tag1,tag2", repeatable).

    Group names must be present in --gene-lists; returns {group: [tag, ...]}
    (only for the groups actually specified).
    """
    per_group = {}
    for item in context_args:
        if "=" not in item:
            raise ValueError(
                "Invalid --contexts entry, expected GROUP=tag1,tag2, got: %r" % item)
        group, tags_part = item.split("=", 1)
        group = group.strip()
        tags = [t.strip() for t in tags_part.split(",") if t.strip()]
        if not group or not tags:
            raise ValueError(
                "Group name and tags cannot be empty in --contexts: %r" % item)
        if group not in group_order:
            raise ValueError(
                "Group %s in --contexts is not present in --gene-lists" % group)
        if group in per_group:
            raise ValueError("Group %s specified multiple times in --contexts" % group)
        per_group[group] = tags
    return per_group


def admit_group_terms(df, p_cutoff, context_mapping=None,
                      context_prior_cutoff=0.7, max_forced=20):
    """Per-group admission (multi-group version of the A2 three-tier logic).

    Returns (admitted_set, df_with_source, n_forced):
      admitted_set:   significant terms U context_forced terms (D1: when a
                      context is given, forced terms also enter the union)
      df_with_source: DataFrame with an added Source column
                      (statistical / context_forced)
      n_forced:       number of force-included terms
    Forced candidates = not significant + present in the mapping table
    + prior >= context_prior_cutoff + Count_all >= 1, ranked by
    prior * log1p(Count) descending and truncated to max_forced (ties broken
    by GO ascending, consistent with A2).
    """
    df = df.copy()
    df["Source"] = ""                    # not admitted by default; filled below
    sig_mask = (df["Adjusted P-value"] <= p_cutoff) & (df["Count_all"] >= 1)
    df.loc[sig_mask, "Source"] = "statistical"
    admitted = set(df.loc[sig_mask, "GO"])

    n_forced = 0
    if context_mapping:
        cand_mask = ((~sig_mask) & df["GO"].isin(context_mapping)
                     & (df["Count_all"] >= 1))
        candidates = df[cand_mask].copy()
        if not candidates.empty:
            candidates["_prior"] = candidates["GO"].map(
                lambda go: context_mapping[go]["prior"])
            candidates = candidates[candidates["_prior"] >= context_prior_cutoff]
        if not candidates.empty:
            scores = [context_mapping[go]["prior"] * np.log1p(int(cnt))
                      for go, cnt in zip(candidates["GO"], candidates["Count_all"])]
            candidates = candidates.assign(_score=scores).sort_values(
                ["_score", "GO"], ascending=[False, True])
            if len(candidates) > max_forced:
                candidates = candidates.head(max_forced)
            df.loc[candidates.index, "Source"] = "context_forced"
            admitted |= set(candidates["GO"])
            n_forced = len(candidates)
    LOGGER.info("Admitted %d terms (%d statistical + %d context_forced)",
                len(admitted), len(admitted) - n_forced, n_forced)
    return admitted, df, n_forced


def merge_identical_terms(union_terms, term_genes, admitted, adjp_lookup):
    """Merge terms with identical gene sets into one representative.

    Aligned with merge_identical_sets in the single-group cluster command:
    terms with identical gene sets sit at distance 0 in the similarity network,
    so their nodes and labels would overlap completely. Representative choice:
    smallest cross-group adjusted p-value first, then GO ID ascending
    (deterministic). The representative inherits the admitted-group membership
    of all its members (a module admitted by several groups is counted there).

    Inputs:
      union_terms: list of admitted terms; term_genes: {go: set(hit genes)}
      admitted: {group: set(go)}; adjp_lookup: {go: {group: adjP}}
    Returns (rep_terms order-preserving, rep_groups {rep: set(groups)},
    merged_map {rep: [absorbed go, ...]}).
    """
    by_set = {}
    for go in union_terms:
        by_set.setdefault(frozenset(term_genes[go]), []).append(go)

    def rep_key(go):
        per_group = adjp_lookup.get(go, {})
        best = min(per_group.values()) if per_group else 1.0
        return (best, go)

    rep_terms, rep_groups, merged_map = [], {}, {}
    for _key, gos in by_set.items():
        gos_sorted = sorted(gos, key=rep_key)
        rep = gos_sorted[0]
        rep_terms.append(rep)
        merged_map[rep] = gos_sorted[1:]
        groups = set()
        for go in gos_sorted:
            groups |= {g for g in admitted if go in admitted[g]}
        rep_groups[rep] = groups
    # Rebuild {group: set(rep)} preserving the group definition order
    new_admitted = {group: set() for group in admitted}
    for rep, groups in rep_groups.items():
        for group in groups:
            new_admitted[group].add(rep)
    return rep_terms, new_admitted, merged_map


def build_hit_genes(union_terms, gene2gos, group_lists):
    """Hit genes per term x group = background genes of the term INTERSECT the
    group's differential genes.

    Background = all background genes annotated with the term (inverse mapping
    of gene2gos). Returns {go: {group: set(gene)}} -- the per-group lists are
    naturally different (the core compare output).
    """
    term2genes = defaultdict(set)
    for gene, gos in gene2gos.items():
        for go in gos:
            term2genes[go].add(gene)
    hits = {}
    for go in union_terms:
        background = term2genes.get(go, set())
        hits[go] = {group: background & set(genes)
                    for group, genes in group_lists.items()}
    return hits


def classify_categories(union_terms, admitted):
    """D2: admitted (significant) in >= 2 groups -> Share; exactly 1 -> Specific:<group>.

    Every admitted term has Count >= 1 in its admitting group (a necessary
    condition of significance), so hit groups equal significant groups.
    Returns {go: {"category": str, "groups": [group, ...]}} (groups in input
    order).
    """
    result = {}
    for go in union_terms:
        groups = [g for g in admitted if go in admitted[g]]
        category = CATEGORY_SHARE if len(groups) >= 2 else "Specific:%s" % groups[0]
        result[go] = {"category": category, "groups": groups}
    return result


def build_term_gene_sets(hits):
    """Term gene sets (merged definition) = union of per-group hit genes."""
    return {go: set().union(*per_group.values()) for go, per_group in hits.items()}


def group_colors(group_order):
    """One tab10 color (hex) per group; recycled when K > 10."""
    palette = plt.cm.tab10(np.linspace(0, 1, 10))
    return {group: "#%02x%02x%02x" % (int(palette[i % 10][0] * 255),
                                      int(palette[i % 10][1] * 255),
                                      int(palette[i % 10][2] * 255))
            for i, group in enumerate(group_order)}


def node_colors(categories, group_order):
    """Node color per term: Share gray, group-specific in group color."""
    colors = group_colors(group_order)
    return {go: (SHARE_COLOR if info["category"] == CATEGORY_SHARE
                 else colors[info["groups"][0]])
            for go, info in categories.items()}


def embed_and_cluster(distance_matrix, embed_method="umap", random_state=42,
                      k_neighbors=8, min_bandwidth=0.3):
    """Lightweight embedding + Mean-Shift (mirrors core; D is a precomputed
    distance matrix).

    Returns (coords_2d, labels). Raises ValueError when n < 3 (too few terms
    to embed).
    """
    n = distance_matrix.shape[0]
    if n < 3:
        raise ValueError("Need at least 3 admitted terms to embed (got %d)" % n)
    if embed_method == "mds":
        coords = MDS(n_components=2, dissimilarity="precomputed",
                     random_state=random_state, max_iter=3000, eps=1e-9).fit_transform(distance_matrix)
    elif embed_method == "tsne":
        coords = TSNE(n_components=2, metric="precomputed",
                      random_state=random_state, perplexity=min(30, n - 1)).fit_transform(distance_matrix)
    else:
        coords = umap.UMAP(n_components=2, metric="precomputed",
                           random_state=random_state).fit_transform(distance_matrix)
    # Bandwidth estimation with a lower clamp, matching the meanshift branch of
    # core.perform_clustering; k_neighbors is clamped to the sample count
    # (NearestNeighbors would go out of range when n < 9)
    k_eff = min(k_neighbors, n - 1)
    nbrs = NearestNeighbors(n_neighbors=max(k_eff, 1)).fit(coords)
    distances, _ = nbrs.kneighbors(coords)
    bandwidth = max(float(np.mean(distances[:, -1])), float(min_bandwidth))
    LOGGER.info("Mean-Shift bandwidth=%.4f", bandwidth)
    labels = MeanShift(bandwidth=bandwidth, bin_seeding=True, cluster_all=True).fit_predict(coords)
    LOGGER.info("Clustering done: %d clusters", len(np.unique(labels)))
    return coords, labels


# --------------------------------------------------------------------------
# Visualization and output
# --------------------------------------------------------------------------

def _cluster_ellipse(pts, color, n_std=2.0):
    """Cluster confidence ellipse (dashed outline, same style as
    core.plot_network_view).

    pts holds the 2-D coordinates of all nodes in the cluster; returns None
    when fewer than 2 points (covariance undefined).
    """
    if len(pts) < 2:
        return None
    mean = pts.mean(axis=0)
    cov = np.cov(pts, rowvar=False)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    width, height = 2 * n_std * np.sqrt(np.maximum(vals, 1e-12))
    return Ellipse(xy=mean, width=width, height=height, angle=theta,
                   edgecolor=color, facecolor="none", linestyle="--", linewidth=1.5)


def plot_compare_scatter(coords, terms, descriptions, categories, group_order,
                         labels, similarity_matrix, threshold, save_path,
                         group_source=None, term_source=None, total_counts=None):
    """Static network scatter (cluster ellipses + group coloring + translucent
    GO labels, styled after the single-group network view):

    - term pairs with similarity > threshold are drawn as gray edges (same
      criterion as the pyvis network);
    - node colors encode group membership: Share gray, group-specific in the
      group color;
    - Share nodes are drawn as pies whose sectors are the admitting groups
      (enlarged vs. plain nodes so the sector composition stays readable);
    - terms admitted via context forcing in any group get a red ring overlay
      (same style as the single-group network view);
    - dashed ellipses outline the clusters;
    - every node carries its Description in a white translucent box
      (alpha = 0.6 so nodes remain visible underneath).
    """
    colors = group_colors(group_order)
    group_source = group_source or {}
    term_source = term_source or {}
    cat_array = [categories[go]["category"] for go in terms]
    fig, ax = plt.subplots(figsize=(16, 13))
    n = len(terms)
    for i in range(n):
        for j in range(i + 1, n):
            if similarity_matrix[i, j] > threshold:
                ax.plot([coords[i, 0], coords[j, 0]],
                        [coords[i, 1], coords[j, 1]],
                        color="gray", alpha=0.3, linewidth=0.6, zorder=1)

    # Cluster ellipses (dashed outlines, tab20 colors keyed by cluster id)
    cluster_colors = plt.cm.tab20(np.linspace(0, 1, 20))
    for cl in np.unique(labels):
        pts = coords[labels == cl]
        ellipse = _cluster_ellipse(pts, cluster_colors[int(cl) % 20])
        if ellipse is not None:
            ax.add_patch(ellipse)

    # Nodes: group-specific = plain group-colored circles; Share = pie whose
    # sectors are the admitting groups (visible per-group participation)
    share_mask = np.array([c == CATEGORY_SHARE for c in cat_array])
    for group in group_order:
        mask = np.array([c == "Specific:%s" % group for c in cat_array])
        if mask.any():
            ax.scatter(coords[mask, 0], coords[mask, 1], s=110,
                       c=colors[group], alpha=0.9, edgecolors="black", zorder=4)
    n_share = int(share_mask.sum())
    if n_share:
        # Share node = hand-drawn Wedge pie (avoids the aspect side effect of
        # ax.pie); radius in data coordinates, visually much larger than the
        # s=110 plain nodes so the sectors stay readable
        pie_r = 0.055
        for i in np.where(share_mask)[0]:
            parts = categories[terms[i]]["groups"]
            k = len(parts)
            for sector, group in enumerate(parts):
                ax.add_patch(Wedge((coords[i, 0], coords[i, 1]), pie_r,
                                   theta1=360.0 * sector / k,
                                   theta2=360.0 * (sector + 1) / k,
                                   facecolor=colors[group], edgecolor="black",
                                   linewidth=0.8, zorder=4))

    # Context terms (admitted via context forcing in any group): a large, thin
    # red ring overlay so it circles the node without hiding the pie sectors
    ctx_mask = np.array([term_source.get(go, "statistical") != "statistical"
                         for go in terms])
    if ctx_mask.any():
        ax.scatter(coords[ctx_mask, 0], coords[ctx_mask, 1], s=320,
                   facecolors="none", edgecolors="red", linewidths=1.2,
                   zorder=5)

    # GO labels: Description truncated to 40 chars; plain text without a
    # background box. When two labels would overlap, only the one on the
    # higher-priority node is shown (priority: Share nodes first, then gene
    # count desc, then GO ID ascending for stability).
    def _label_priority(i):
        go = terms[i]
        cat = categories.get(go, {}).get("category", "")
        share_rank = 0 if cat == CATEGORY_SHARE else 1
        cnt = 0
        if total_counts is not None:
            try:
                cnt = int(total_counts.get(go, 0) or 0)
            except (TypeError, ValueError):
                cnt = 0
        return (share_rank, -cnt, go)

    label_order = sorted(range(len(terms)), key=_label_priority)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    placed = []
    for i in label_order:
        go = terms[i]
        desc = str(descriptions.get(go, "")) if pd.notna(descriptions.get(go)) else ""
        if len(desc) > 40:
            desc = desc[:40] + "..."
        if not desc:
            continue
        t = ax.annotate(desc, (coords[i, 0], coords[i, 1]),
                        fontsize=7, ha="center", va="bottom", zorder=5)
        bb = t.get_window_extent(renderer=renderer)
        if any(bb.overlaps(b) for b in placed):
            t.remove()
        else:
            placed.append(bb)

    ax.set_xlabel("Dimension 1")
    ax.set_ylabel("Dimension 2")
    ax.set_title("Multi-group GO term network (dashed ellipses = clusters)")
    # Legend: one color patch per group; the pie sectors reuse the group colors
    handles = []
    for group in group_order:
        handles.append(Line2D([0], [0], marker="o", linestyle="none", markersize=11,
                              markerfacecolor=colors[group], markeredgecolor="black",
                              label=group))
    if ctx_mask.any():
        handles.append(Line2D([0], [0], marker="o", linestyle="none", markersize=11,
                              markerfacecolor="none", markeredgecolor="red",
                              markeredgewidth=2.2, label="context terms"))
    ax.legend(handles=handles, loc="best")
    fig.text(0.01, 0.01,
             "Node colors: groups (Share = admitted in >=2 groups; pie sectors "
             "show the admitting groups). Red rings: context terms. Dashed "
             "ellipses: clusters (labels C0..Ck match the Cluster column).",
             fontsize=8, style="italic")
    plt.tight_layout(rect=[0, 0.02, 1, 1])
    plt.savefig(save_path, dpi=600)
    plt.close()
    print("Scatter plot saved: %s" % save_path)


def plot_compare_network(coords, terms, descriptions, categories, hits,
                         group_order, similarity_matrix, threshold, save_path,
                         group_source=None, forced_details=None):
    """pyvis interactive network: node colors as in the scatter; hover lists
    the per-group hit genes plus Source / audit details.

    group_source: {group: {go: Source}}; forced_details: {group: {go: mapping
    entry}} (context_forced rows additionally show prior/seed_root/evidence/tags).
    """
    colors = node_colors(categories, group_order)
    group_source = group_source or {}
    forced_details = forced_details or {}
    net = Network(height="800px", width="100%", bgcolor="#ffffff")
    for idx, go in enumerate(terms):
        info = categories[go]
        per_group_lines = []
        for group in group_order:
            src = group_source.get(group, {}).get(go, "")
            genes = sorted(hits[go][group])
            shown = ", ".join(genes[:MAX_GENES_IN_HOVER])
            if len(genes) > MAX_GENES_IN_HOVER:
                shown += ", ..."
            line = "%s [Source=%s] (n=%d): %s" % (group, src or "-", len(genes), shown or "-")
            if src == "context_forced" and go in forced_details.get(group, {}):
                detail = forced_details[group][go]
                line += ("<br>&nbsp;&nbsp;prior=%.2f, seed_root=%s, evidence=%s, tag=%s"
                         % (detail["prior"], detail["seed_root"],
                            detail["evidence"], detail["tag"]))
            per_group_lines.append(line)
        title = (f"GO:{go}<br>{descriptions.get(go, '')}"
                 f"<br>Category: {info['category']}"
                 + "".join(f"<br>{line}" for line in per_group_lines))
        net.add_node(idx, label=str(descriptions.get(go, go))[:30],
                     title=title, color=colors[go], size=20)
    n = len(terms)
    for i in range(n):
        for j in range(i + 1, n):
            if similarity_matrix[i, j] > threshold:
                net.add_edge(i, j, value=float(similarity_matrix[i, j]),
                             title="Sim: %.2f" % similarity_matrix[i, j])
    net.set_options('{"physics": {"enabled": true, "stabilization": {"iterations": 100}}}')
    net.save_graph(save_path)
    print("Interactive network saved: %s" % save_path)


def write_matrix_xlsx(out_path, terms, descriptions, categories, hits, group_order,
                      labels, group_source, admitted, forced_details=None,
                      merged_map=None):
    """Wide table: one row per GO, per-group counts and gene lists kept
    separate (the core compare output).

    Term_Groups columns: GO / Description / Category / Cluster / Merged_GOs /
    Total_Count / {group}_Source / the three {group}_Context_* audit columns /
    {group}_Count / {group}_Genes. Merged_GOs lists the GO IDs with identical
    gene sets absorbed into this row (semicolon-joined, audit-safe).
    Groups_Overview: per-group Source distribution of admitted terms plus
    Specific / Share participation counts.
    """
    forced_details = forced_details or {}
    merged_map = merged_map or {}
    rows = []
    for go in terms:
        info = categories[go]
        # Total_Count = size of the deduplicated union of per-group hit genes
        # (a gene hitting both groups is counted once)
        unique_genes = set().union(*hits[go].values())
        row = {
            "GO": go,
            "Description": descriptions.get(go, ""),
            "Category": info["category"],
            "Cluster": int(labels[terms.index(go)]),
            "Merged_GOs": ";".join(merged_map.get(go, [])),
            "Total_Count": len(unique_genes),
        }
        for group in group_order:
            row["%s_Source" % group] = group_source[group].get(go, "")
            detail = forced_details.get(group, {}).get(go)
            row["%s_Context_Prior" % group] = detail["prior"] if detail else ""
            row["%s_Context_SeedRoot" % group] = detail["seed_root"] if detail else ""
            row["%s_Context_Evidence" % group] = detail["evidence"] if detail else ""
            row["%s_Count" % group] = len(hits[go][group])
            row["%s_Genes" % group] = ";".join(sorted(hits[go][group]))
        rows.append(row)
    matrix_df = pd.DataFrame(rows)

    overview_rows = []
    for group in group_order:
        specific = sum(1 for go in terms
                       if categories[go]["category"] == "Specific:%s" % group)
        shared_in = sum(1 for go in terms
                        if categories[go]["category"] == CATEGORY_SHARE
                        and group in categories[go]["groups"])
        # Source counts cover admitted terms only (not all enriched terms)
        admitted_source = [group_source[group][go] for go in admitted[group]
                           if go in group_source[group]]
        source_counts = pd.Series(admitted_source).value_counts().to_dict()
        overview_rows.append({
            "Group": group,
            "Admitted_Terms": specific + shared_in,
            "Statistical": int(source_counts.get("statistical", 0)),
            "Context_Forced": int(source_counts.get("context_forced", 0)),
            "Specific_Terms": specific,
            "Shared_Terms_In": shared_in,
        })
    overview_df = pd.DataFrame(overview_rows)

    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        matrix_df.to_excel(writer, sheet_name="Term_Groups", index=False)
        overview_df.to_excel(writer, sheet_name="Groups_Overview", index=False)
    print("Comparison matrix saved: %s" % out_path)
    return matrix_df, overview_df


def write_summary_txt(out_path, group_order, admitted, union_terms, categories,
                      n_clusters, forced_counts=None):
    """Summary txt: per-group admitted counts (incl. forced), Share/Specific
    counts, number of clusters."""
    n_share = sum(1 for go in union_terms
                  if categories[go]["category"] == CATEGORY_SHARE)
    forced_counts = forced_counts or {}
    lines = []
    lines.append("Groups (input order): %s" % ", ".join(group_order))
    lines.append("Per-group admitted terms (significant + context_forced): %s"
                 % ", ".join("%s=%d" % (g, len(admitted[g])) for g in group_order))
    lines.append("Per-group context_forced: %s"
                 % ", ".join("%s=%d" % (g, forced_counts.get(g, 0)) for g in group_order))
    lines.append("Union terms: %d" % len(union_terms))
    lines.append("Share terms (>=2 groups admitted): %d" % n_share)
    for group in group_order:
        n_specific = sum(1 for go in union_terms
                         if categories[go]["category"] == "Specific:%s" % group)
        lines.append("Specific terms (%s): %d" % (group, n_specific))
    lines.append("Clusters: %d" % n_clusters)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("Summary saved: %s" % out_path)


# --------------------------------------------------------------------------
# Main entry point
# --------------------------------------------------------------------------

def run_compare(go_anno, gene_list_args, ontology="BP", use_obo=True,
                obo_path="go-basic.obo", p_cutoff=0.05,
                context_args=None, context_prior_cutoff=0.7, max_forced_terms=20,
                context_dir=None,
                similarity="jaccard", semantic_weight=0.0, semantic_method="lin",
                context_alpha=0.15, context_mode='min',
                similarity_threshold=0.3, embed_method="umap", random_state=42,
                min_bandwidth=0.3, output_prefix="multi_compare", no_plots=False):
    """Main entry of the compare subcommand (returns exit code: 0 ok / 1 error).

    context_args: ["GROUP=tag1,tag2", ...] (multiple tags allowed; merging per
    load_multi_context_mapping); groups without an entry get no context.
    Per-group admitted set = significant terms U context_forced terms (D1).
    """
    gene2gos, all_genes, go_descriptions = read_go_annotation(go_anno)
    LOGGER.info("Background annotation: %d genes", len(all_genes))

    try:
        group_lists = load_group_gene_lists(gene_list_args)
    except (ValueError, FileNotFoundError) as exc:
        LOGGER.error("%s", exc)
        return 1
    group_order = list(group_lists.keys())

    try:
        per_group_contexts = parse_context_args(context_args or [], group_order)
        group_mappings = {}
        for group, tags in per_group_contexts.items():
            merged, _paths = load_multi_context_mapping(tags, context_dir)
            group_mappings[group] = merged
    except (ValueError, FileNotFoundError) as exc:
        LOGGER.error("%s", exc)
        return 1

    go_namespace = None
    if use_obo:
        if obo_path == "go-basic.obo" and not os.path.exists(obo_path):
            default = get_default_obo_path()
            if default:
                obo_path = str(default)
                print("Using built-in obo file: %s" % obo_path)
        go_namespace = parse_obo_namespace(obo_path)

    group_tables = enrich_groups(gene2gos, go_descriptions, all_genes,
                                 group_lists, go_namespace, ontology)

    # Per-group admission: significant U context_forced (multi-group A2 logic)
    admitted = {}
    group_source = {}
    forced_counts = {}
    forced_details = {}
    for group in group_order:
        admitted_set, df_annotated, n_forced = admit_group_terms(
            group_tables[group], p_cutoff, group_mappings.get(group),
            context_prior_cutoff, max_forced_terms)
        admitted[group] = admitted_set
        group_source[group] = dict(zip(df_annotated["GO"], df_annotated["Source"]))
        forced_counts[group] = n_forced
        # Forced audit details (prior/seed_root/evidence/tag) for the wide
        # table and hover
        forced_go = df_annotated.loc[df_annotated["Source"] == "context_forced", "GO"]
        forced_details[group] = {go: group_mappings.get(group, {}).get(go)
                                 for go in forced_go}

    union_terms, _admitted = build_union_terms(admitted)
    if not union_terms:
        LOGGER.error("No admitted terms in any group (significant or "
                     "context_forced, adjP<=%.2f); cannot build the comparison "
                     "network. Try relaxing --p-cutoff or check the inputs.",
                     p_cutoff)
        return 1

    # Merge per-group context admission into the union terms (prior = max
    # across groups: forced in any group is enough; consistent with the
    # W = min(w_i, w_j) semantics of the single-group cluster command)
    raw_source = {t: "statistical" for t in union_terms}
    raw_prior = {t: 0.0 for t in union_terms}
    for group in group_order:
        mapping = group_mappings.get(group) or {}
        for go, s in group_source.get(group, {}).items():
            if go not in raw_prior or s != "context_forced":
                continue
            try:
                p = float(mapping.get(go, {}).get("prior") or 0.0)
            except (TypeError, ValueError):
                p = 0.0
            if p > raw_prior[go]:
                raw_prior[go] = p
                raw_source[go] = "context_forced"

    # Merge terms with identical gene sets into one representative (aligned
    # with the single-group merge_identical_sets; otherwise identical terms
    # sit at distance 0 with fully overlapping nodes and labels)
    hits_all = build_hit_genes(union_terms, gene2gos, group_lists)
    term_genes_all = build_term_gene_sets(hits_all)
    adjp_lookup = {}
    for group, df in group_tables.items():
        for go, adjp in zip(df["GO"], df["Adjusted P-value"]):
            adjp_lookup.setdefault(go, {})[group] = float(adjp)
    union_terms, admitted, merged_map = merge_identical_terms(
        union_terms, term_genes_all, admitted, adjp_lookup)
    n_merged = sum(len(v) for v in merged_map.values())
    if n_merged:
        LOGGER.info("Merged %d identical-gene-set terms into %d representatives",
                    n_merged, len(merged_map))
    hits = {go: hits_all[go] for go in union_terms}
    term_genes = {go: term_genes_all[go] for go in union_terms}

    # After the identical-set merge, a representative takes the maximum prior
    # among itself and the absorbed terms
    term_source = {t: raw_source.get(t, "statistical") for t in union_terms}
    term_prior = {t: float(raw_prior.get(t, 0.0)) for t in union_terms}
    for rep, merged_list in merged_map.items():
        for go in merged_list:
            if raw_prior.get(go, 0.0) > term_prior.get(rep, 0.0):
                term_prior[rep] = float(raw_prior[go])
                term_source[rep] = raw_source.get(go, "context_forced")

    categories = classify_categories(union_terms, admitted)

    # Reuse the unified similarity pipeline (context bias same as the
    # single-group cluster: W = min(w_i, w_j), alpha adjustable)
    pipeline = run_similarity_pipeline(
        term_genes=term_genes, terms=union_terms,
        term_source=term_source, term_prior=term_prior,
        similarity=similarity, semantic_weight=semantic_weight,
        semantic_method=semantic_method,
        context_alpha=context_alpha, context_mode=context_mode)
    n_ctx = sum(1 for v in term_prior.values() if v > 0)
    LOGGER.info("Context bias: alpha=%.2f (mode=%s), %d context-related terms",
                context_alpha, context_mode, n_ctx)
    try:
        coords, labels = embed_and_cluster(pipeline["D"], embed_method=embed_method,
                                           random_state=random_state,
                                           min_bandwidth=min_bandwidth)
    except ValueError as exc:
        LOGGER.error("%s", exc)
        return 1

    descriptions = {go: go_descriptions.get(go, "") for go in union_terms}
    matrix_df, overview_df = write_matrix_xlsx(
        output_prefix + "_matrix.xlsx", union_terms, descriptions, categories,
        hits, group_order, labels, group_source, admitted, forced_details,
        merged_map)
    write_summary_txt(output_prefix + "_summary.txt", group_order, admitted,
                      union_terms, categories, len(np.unique(labels)),
                      forced_counts)

    if not no_plots:
        total_counts = dict(zip(matrix_df["GO"], matrix_df["Total_Count"]))
        plot_compare_scatter(coords, union_terms, descriptions, categories,
                             group_order, labels, pipeline["S_final"],
                             similarity_threshold, output_prefix + "_scatter.png",
                             group_source=group_source, term_source=term_source,
                             total_counts=total_counts)
        plot_compare_network(coords, union_terms, descriptions, categories,
                             hits, group_order, pipeline["S_final"],
                             similarity_threshold, output_prefix + "_network.html",
                             group_source=group_source,
                             forced_details=forced_details)

    print("Compare done: %d union terms, Share=%d, groups=%d" % (
        len(union_terms),
        sum(1 for go in union_terms if categories[go]["category"] == CATEGORY_SHARE),
        len(group_order)))
    return 0
