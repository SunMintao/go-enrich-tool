#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""A/B experiment: the difference between with/without the context bias
(context_alpha) in the single-group three-layer network.

For each of the three groups, run the cluster pipeline twice with everything
identical except context_alpha (0.15 vs 0.0; MDS + Mean-Shift, semantic weight
0.4, min_bandwidth fixed at 0.3), and compare:
  1. number of network edges in S_final (>= 0.3);
  2. mean S_final over context-term (context_forced/both) pairs and the number
     of such pairs with an edge;
  3. co-cluster rate of context terms (same-cluster pairs / all pairs);
  4. silhouette coefficient.

Writes tmp_ab_test/ab_summary.csv and prints a pivot comparison.
"""
import os
import sys
import itertools

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(BASE, 'src'))

import numpy as np
import pandas as pd
from go_enrich.core import run_clustering

OUT = os.path.join(BASE, 'examples', 'output')
TMP = os.path.join(BASE, 'tmp_ab_test3')
os.makedirs(TMP, exist_ok=True)


def edge_stats(S, thr=0.3):
    iu = np.triu_indices(len(S), 1)
    vals = S[iu]
    return int((vals >= thr).sum())


def context_pair_stats(S, df, go2i):
    mask = df['Source'].isin(['context_forced', 'both'])
    idx = [go2i[g] for g in df.loc[mask, 'GO']]
    if len(idx) < 2:
        return dict(n_forced=len(idx), n_pairs=0, mean_sim=float('nan'),
                    max_sim=float('nan'), n_edges=0)
    vals = [S[i, j] for i, j in itertools.combinations(idx, 2)]
    return dict(n_forced=len(idx), n_pairs=len(vals),
                mean_sim=float(np.mean(vals)), max_sim=float(np.max(vals)),
                n_edges=int(sum(1 for v in vals if v >= 0.3)))


def co_cluster_rate(df):
    mask = df['Source'].isin(['context_forced', 'both'])
    gos = df.loc[mask, 'GO'].tolist()
    cl = dict(zip(df['GO'], df['Cluster']))
    pairs = list(itertools.combinations(gos, 2))
    if not pairs:
        return dict(n_pairs=0, n_same=0, rate=float('nan'))
    same = sum(1 for a, b in pairs if cl[a] == cl[b])
    return dict(n_pairs=len(pairs), n_same=same, rate=same / len(pairs))


rows = []
for g in ['0h', '12h', '24h']:
    src = os.path.join(OUT, g, 'enrich_%s.xlsx' % g)
    for tag, alpha in [('with', 0.15), ('without', 0.0)]:
        prefix = os.path.join(TMP, '%s_%s' % (g, tag))
        an = run_clustering(input_file=src, output_prefix=prefix,
                            embed_method='mds', cluster_method='meanshift',
                            semantic_weight=0.4, context_alpha=alpha,
                            min_bandwidth=None, filter_fallback=False,
                            no_plots=True, export_cytoscape=True,
                            wordcloud_dir=os.path.join(TMP, 'wc'))
        df = an.results_df   # the Cluster column is written to results_df by compile_results
        S = an.pipeline_result['S_final']
        go2i = {go: i for i, go in enumerate(df['GO'])}
        cp = context_pair_stats(S, df, go2i)
        cc = co_cluster_rate(df)
        rows.append(dict(
            group=g, tag=tag, n_terms=len(df),
            n_clusters=int(df['Cluster'].nunique()),
            silhouette=an.silhouette_avg,
            edges_gt03=edge_stats(S),
            ctx_forced=cp['n_forced'], ctx_pairs=cp['n_pairs'],
            ctx_mean_sim=cp['mean_sim'], ctx_max_sim=cp['max_sim'],
            ctx_edges=cp['n_edges'],
            cocl_pairs=cc['n_pairs'], cocl_same=cc['n_same'], cocl_rate=cc['rate'],
        ))
        print('[done] %s %s: terms=%d clusters=%d sil=%.4f edges=%d '
              'ctx_mean=%.3f ctx_edges=%d cocl_rate=%.3f'
              % (g, tag, len(df), rows[-1]['n_clusters'], an.silhouette_avg,
                 rows[-1]['edges_gt03'], cp['mean_sim'], cp['n_edges'],
                 cc['rate']))

res = pd.DataFrame(rows)
res.to_csv(os.path.join(TMP, 'ab_summary.csv'), index=False)
print('\n===== A/B comparison (with = alpha 0.15 / without = alpha 0) =====')
cols = ['group', 'tag', 'n_terms', 'n_clusters', 'silhouette', 'edges_gt03',
        'ctx_forced', 'ctx_mean_sim', 'ctx_edges', 'cocl_rate']
print(res[cols].round(4).to_string(index=False))
