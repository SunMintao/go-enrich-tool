#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Unified similarity pipeline (Stage B, Steps 1-6).

Single entry point for GO-term similarity computation on enrichment results:

    Step 1  compute_gene_overlap_matrix   gene-set overlap (jaccard/ochiai)
    Step 2  compute_semantic_matrix       go3 semantic similarity (optional dep)
    Step 3  quantile_align + adaptive_fuse  semantic distribution alignment +
                                            adaptive fusion
    Step 4  apply_source_bias             context bias based on Source /
                                            Context_Prior
    Step 5  D = 1 - S_final               similarity -> distance
    Step 6  suggest_cluster_params        heuristic clustering parameter hint

Backward compatibility: with semantic_weight=0 and no context bias, S_final is
element-wise identical to the v0.3.0 S_gene (np.allclose(atol=1e-9)).

Style constraints: after every matrix operation, force symmetrization via
(S + S.T) / 2 and reset the diagonal to 1.0 without assuming upstream
guarantees; float comparisons always use np.allclose(atol=1e-9).
"""

from __future__ import annotations

import logging
import math
from multiprocessing import Pool
from functools import partial

import numpy as np

LOGGER = logging.getLogger("similarity_pipeline")

# Source values participating in the context bias (the two context tiers of A2)
CONTEXT_SOURCES = ("context_forced", "both")

# Semantic measures supported by go3 (lin/resnik depend on IC; wang is topological)
SEMANTIC_METHODS = ("lin", "resnik", "wang")


# --------------------------------------------------------------------------
# Step 1: gene-set overlap similarity (extracted from core.calculate_similarity,
# behavior identical)
# --------------------------------------------------------------------------

def _pair_similarity(si, sj, method):
    """Similarity for a single gene-set pair; si/sj are sets, method is
    jaccard/ochiai."""
    inter = len(si & sj)
    if method == "jaccard":
        union = len(si | sj)
        return inter / union if union > 0 else 0.0
    if method == "ochiai":
        denom = math.sqrt(len(si) * len(sj))
        return inter / denom if denom > 0 else 0.0
    raise ValueError("method must be 'jaccard' or 'ochiai'")


def compute_gene_overlap_matrix(term_genes, terms, method="jaccard", parallel=True):
    """Step 1: gene-set overlap similarity matrix.

    Inputs:
      term_genes: dict{go_id: set[str] or frozenset}
      terms: list[str], row/column order of the matrix (input order kept)
      method: "jaccard" or "ochiai"
      parallel: try multiprocessing when the term count > 100 (same behavior
                as core; falls back to serial on failure)
    Output:
      np.ndarray (N, N), range [0, 1], diagonal 1.0, force-symmetrized.
    """
    n = len(terms)
    if n == 0:
        raise ValueError("terms is empty; cannot compute a similarity matrix")
    sets = [term_genes[t] for t in terms]

    S = np.eye(n, dtype=np.float64)
    if parallel and n > 100:
        try:
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            worker = partial(_pair_worker, sets=sets, method=method)
            with Pool() as pool:
                results = pool.map(worker, pairs)
            for (i, j), val in zip(pairs, results):
                S[i, j] = val
                S[j, i] = val
            LOGGER.info("Step1 gene-overlap matrix (parallel): n=%d method=%s", n, method)
        except Exception as exc:                       # spawn/pickle failures etc., fall back to serial
            LOGGER.warning("Parallel computation failed, falling back to serial: %s", exc)
            _fill_upper(S, sets, method)
    else:
        _fill_upper(S, sets, method)

    np.fill_diagonal(S, 1.0)
    S = (S + S.T) / 2.0                                # force symmetrization (idempotent)
    np.fill_diagonal(S, 1.0)
    return S


def _fill_upper(S, sets, method):
    """Fill the upper triangle serially and mirror it (same loop structure as
    the v0.3.0 calculate_similarity)."""
    n = len(sets)
    for i in range(n):
        for j in range(i + 1, n):
            sim = _pair_similarity(sets[i], sets[j], method)
            S[i, j] = sim
            S[j, i] = sim


def _pair_worker(pair, sets, method):
    """multiprocessing worker: compute one pair similarity (frozenset/set both
    pickle fine)."""
    i, j = pair
    return _pair_similarity(sets[i], sets[j], method)


# --------------------------------------------------------------------------
# Step 2: go3 semantic similarity (optional dependency)
# --------------------------------------------------------------------------

def compute_semantic_matrix(terms, method="lin", obo_path=None):
    """Step 2: go3 semantic similarity matrix.

    API differences from the spec pseudocode (adapted to the actual go3
    interface):
      - the loader is go3.load_go_terms(path) (the spec's go3.load_obo does
        not exist)
      - go3.term_similarity_matrix(terms, method=..., counter=...) returns a
        (term_order, matrix) tuple, and counter (TermCounter, source of IC)
        is a required argument
      - IC is built as a uniform prior over all OBO terms (equal frequency per
        term, constructed programmatically via GAFAnnotation), deterministic
        and reproducible, independent of any GAF file

    Inputs:
      terms: list[str] of GO IDs
      method: "lin" / "resnik" / "wang"
      obo_path: OBO file path; None uses the bundled go-basic.obo
    Output:
      np.ndarray (N, N), range [0, 1], diagonal 1.0, symmetrized.
    Raises RuntimeError on failure (callers may degrade to the
    semantic_weight=0 equivalent behavior).
    """
    try:
        import go3
    except ImportError as exc:
        raise RuntimeError("go3 is not installed; run: pip install go3") from exc

    if obo_path is None:
        from .utils import get_default_obo_path
        obo_path = get_default_obo_path()
    all_py_terms = go3.load_go_terms(str(obo_path))
    # Uniform-prior TermCounter: one equal-frequency annotation per term, so
    # the IC is uniquely determined by the OBO topology
    ns_map = {"biological_process": "P", "molecular_function": "F", "cellular_component": "C"}
    annos = [go3.GAFAnnotation("uniform_prior_%d" % i, term.id, "IEA",
                               aspect=ns_map.get(term.namespace, "P"))
             for i, term in enumerate(all_py_terms)]
    counter = go3.build_term_counter(annos)
    LOGGER.info("Step2 go3 IC built: obo=%s terms=%d", obo_path, len(all_py_terms))

    try:
        order, mat = go3.term_similarity_matrix(list(terms), method=method, counter=counter)
    except Exception as exc:
        raise RuntimeError("go3.term_similarity_matrix failed (method=%s): %s" % (method, exc)) from exc

    S = np.asarray(mat, dtype=np.float64)
    if list(order) != list(terms):                     # defensive: reorder if go3 changed the order
        index = {term_id: k for k, term_id in enumerate(order)}
        try:
            idx = [index[t] for t in terms]
        except KeyError as exc:
            raise RuntimeError("go3 did not return a similarity for term %s" % exc) from exc
        S = S[np.ix_(idx, idx)]
    if S.shape != (len(terms), len(terms)):
        raise RuntimeError("go3 returned a matrix of unexpected shape: %s, expected (%d, %d)"
                           % (S.shape, len(terms), len(terms)))

    np.fill_diagonal(S, 1.0)
    S = (S + S.T) / 2.0
    return np.clip(S, 0.0, 1.0)


# --------------------------------------------------------------------------
# Step 3: quantile alignment + adaptive fusion
# --------------------------------------------------------------------------

def quantile_align(S):
    """Quantile-normalize the off-diagonal elements to a uniform [0,1]
    distribution (rank-preserving; equal values map to equal outputs).

    Only upper-triangle elements participate in the transform, then the result
    is mirrored back to keep symmetry; the diagonal is set to 1.0.
    Input S is an (N, N) symmetric ndarray; the output has the same shape and
    range [0, 1].
    """
    S = np.asarray(S, dtype=np.float64)
    R = S.copy()
    iu = np.triu_indices(S.shape[0], k=1)
    vals = S[iu]
    if vals.size:
        uniq = np.unique(vals)
        if uniq.size == 1:
            aligned = np.full(vals.shape, 1.0)         # degenerate all-equal case treated as fully similar
        else:
            aligned = np.interp(vals, uniq, np.linspace(0.0, 1.0, uniq.size))
        R[iu] = aligned
        R[(iu[1], iu[0])] = aligned                    # mirror to the lower triangle
    np.fill_diagonal(R, 1.0)
    R = np.clip(R, 0.0, 1.0)
    return (R + R.T) / 2.0


def adaptive_fuse(S_gene, S_sem, lambda0=0.4, adaptive=True):
    """Step 3: adaptive fusion.

    With adaptive=True, lambda_ij = lambda0 * (1 - S_gene_ij) and the diagonal
    weight is 0; S_fused = (1 - Lambda) * S_gene + Lambda * S_sem.
    Inputs are two (N, N) matrices of the same shape; output (N, N), range
    [0, 1], symmetric, diagonal 1.0.
    """
    S_gene = np.asarray(S_gene, dtype=np.float64)
    S_sem = np.asarray(S_sem, dtype=np.float64)
    if S_gene.shape != S_sem.shape:
        raise ValueError("S_gene and S_sem shapes differ: %s vs %s" % (S_gene.shape, S_sem.shape))
    if adaptive:
        L = lambda0 * (1.0 - S_gene)
    else:
        L = np.full_like(S_gene, float(lambda0))
    np.fill_diagonal(L, 0.0)
    S = (1.0 - L) * S_gene + L * S_sem
    S = np.clip(S, 0.0, 1.0)
    S = (S + S.T) / 2.0
    np.fill_diagonal(S, 1.0)
    return S


# --------------------------------------------------------------------------
# Step 4: context bias based on Source
# --------------------------------------------------------------------------

def apply_source_bias(S, terms, term_source, term_prior, alpha=0.15, mode="min"):
    """Step 4: apply the similarity bias to context_forced / both terms only.

    w_i = term_prior[t] if source in ("context_forced","both") else 0.0;
    mode="min"     : W = np.minimum.outer(w, w)   (0 between forced and statistical)
    mode="sum"     : W = w[:, None] + w[None, :]
    mode="product" : W = np.outer(w, w)
    S_biased = clip(S + alpha * W, 0, 1); symmetrized; diagonal 1.0.
    When term_source is all statistical, w is all 0 and the output equals the
    input (backward compatible).
    """
    S = np.asarray(S, dtype=np.float64)
    w = np.array([
        float(term_prior.get(t, 0.0)) if term_source.get(t) in CONTEXT_SOURCES else 0.0
        for t in terms
    ], dtype=np.float64)
    if mode == "min":
        W = np.minimum.outer(w, w)
    elif mode == "sum":
        W = w[:, None] + w[None, :]
    elif mode == "product":
        W = np.outer(w, w)
    else:
        raise ValueError("mode must be 'min', 'sum' or 'product'")
    S = S + float(alpha) * W
    np.fill_diagonal(S, 1.0)
    S = np.clip(S, 0.0, 1.0)
    S = (S + S.T) / 2.0
    np.fill_diagonal(S, 1.0)
    return S


# --------------------------------------------------------------------------
# Step 6: clustering parameter hint
# --------------------------------------------------------------------------

def suggest_cluster_params(S):
    """Heuristic meanshift bandwidth hint based on the fused similarity
    distribution.

    Input S is an (N, N) similarity matrix; returns {"min_bandwidth": float},
    hint = clip((median + p75) / 2, 0.1, 0.8).
    """
    S = np.asarray(S, dtype=np.float64)
    off_diag = S[~np.eye(S.shape[0], dtype=bool)]
    median_sim = float(np.median(off_diag))
    p75_sim = float(np.percentile(off_diag, 75))
    suggested_bandwidth = float(np.clip((median_sim + p75_sim) / 2, 0.1, 0.8))
    return {"min_bandwidth": suggested_bandwidth}


# --------------------------------------------------------------------------
# Unified entry point
# --------------------------------------------------------------------------

def _log_matrix_stats(step, S):
    """Log off-diagonal statistics at INFO level (skipped for degenerate cases
    such as n=1)."""
    if S is None or S.shape[0] < 2:
        return
    off = S[~np.eye(S.shape[0], dtype=bool)]
    LOGGER.info("%s: n=%d min=%.4f max=%.4f median=%.4f",
                step, S.shape[0], float(off.min()), float(off.max()), float(np.median(off)))


def run_similarity_pipeline(
    term_genes, terms, term_source, term_prior,
    similarity="jaccard",
    semantic_weight=0.0,
    semantic_method="lin",
    adaptive_fusion=True,
    context_alpha=0.15,
    context_mode="min",
    obo_path=None,
    parallel=True,
):
    """Unified similarity pipeline (Steps 1-6), the only similarity entry of
    the cluster subcommand.

    Inputs:
      term_genes: dict{go_id: set[str]}
      terms: list[str] (matrix row/column order, input order kept)
      term_source: dict{go_id: str}, Source in statistical/context_forced/both
      term_prior: dict{go_id: float}, context priors (0.0 for non-context)
      similarity: gene-overlap measure jaccard/ochiai
      semantic_weight: base semantic weight lambda0; Step 2/3 run when > 0
      semantic_method: go3 measure lin/resnik/wang
      adaptive_fusion: True uses lambda_ij = lambda0 * (1 - S_gene_ij), False
                       a fixed lambda0
      context_alpha: context bias strength (0 skips Step 4)
      context_mode: min/sum/product
      obo_path: OBO file for semantic computation; None uses the bundled one
      parallel: whether the gene-overlap matrix tries multiprocessing
    Returns dict:
      {
        "S_gene":  ndarray,            # Step 1
        "S_sem":   ndarray or None,    # aligned semantic matrix (None when disabled)
        "S_fused": ndarray,            # Step 3 (a copy of S_gene when disabled)
        "S_final": ndarray,            # final similarity matrix after Step 4
        "D":       ndarray,            # Step 5 distance matrix (diagonal 0, range [0,1])
        "cluster_params": {"min_bandwidth": float},
        "flags": {"semantic_used": bool, "context_bias_used": bool},
      }
    All matrices are (N, N), range [0, 1], symmetric, diagonal 1.0 (D has
    diagonal 0).
    """
    terms = list(terms)
    term_source = dict(term_source)
    term_prior = {t: float(p) for t, p in dict(term_prior).items()}

    # Step 1
    S_gene = compute_gene_overlap_matrix(term_genes, terms, method=similarity, parallel=parallel)
    _log_matrix_stats("Step1 S_gene", S_gene)

    # Step 2/3 (degrade gracefully: when go3 is missing or fails, behave as
    # semantic_weight=0)
    S_sem = None
    S_fused = S_gene.copy()
    semantic_used = False
    if semantic_weight > 0:
        try:
            S_sem_raw = compute_semantic_matrix(terms, method=semantic_method, obo_path=obo_path)
            _log_matrix_stats("Step2 S_sem(raw)", S_sem_raw)
            S_sem = quantile_align(S_sem_raw)
            _log_matrix_stats("Step3a S_sem(aligned)", S_sem)
            S_fused = adaptive_fuse(S_gene, S_sem, lambda0=semantic_weight, adaptive=adaptive_fusion)
            semantic_used = True
        except RuntimeError as exc:
            LOGGER.warning("Semantic matrix failed, degrading to the "
                           "--semantic-weight 0 equivalent behavior: %s", exc)
            S_sem = None
            S_fused = S_gene.copy()
    else:
        LOGGER.info("Step2/3 skipped (semantic_weight=0)")
    _log_matrix_stats("Step3b S_fused", S_fused)

    # Step 4
    has_context = any(term_source.get(t) in CONTEXT_SOURCES for t in terms)
    context_bias_used = context_alpha > 0 and has_context
    if context_bias_used:
        S_final = apply_source_bias(S_fused, terms, term_source, term_prior,
                                    alpha=context_alpha, mode=context_mode)
    else:
        S_final = S_fused.copy()
    _log_matrix_stats("Step4 S_final", S_final)

    # Step 5
    D = 1.0 - S_final
    np.fill_diagonal(D, 0.0)
    D = np.clip(D, 0.0, 1.0)

    # Step 6
    cluster_params = suggest_cluster_params(S_final)
    LOGGER.info("Step6 suggested min_bandwidth=%.4f", cluster_params["min_bandwidth"])

    return {
        "S_gene": S_gene,
        "S_sem": S_sem,
        "S_fused": S_fused,
        "S_final": S_final,
        "D": D,
        "cluster_params": cluster_params,
        "flags": {"semantic_used": semantic_used, "context_bias_used": context_bias_used},
    }
