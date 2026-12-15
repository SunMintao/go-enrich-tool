import pandas as pd
import numpy as np
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
import requests
import os
import re
import sys
import logging
from collections import defaultdict
from pathlib import Path
from .utils import get_default_obo_path   # new added

LOGGER = logging.getLogger("go_enrich.enrichment")

# --------------------------- 1. Read GO annotation ---------------------------
def read_go_annotation(file_path):
    """
    Read go_annotation.xlsx and return:
    gene2gos: dict {gene: set of GO ids}
    all_genes: list of all genes (background gene set)
    go_descriptions: dict {GO_id: description}
    """
    df = pd.read_excel(file_path)
    # Assume columns are 'ID' and 'Annotation'
    gene2gos = {}
    all_genes = []
    go_descriptions = {}
    for idx, row in df.iterrows():
        gene = str(row['ID']).strip()
        ann = str(row['Annotation'])
        if pd.isna(ann) or ann == 'nan':
            continue
        go_terms = ann.split(';')
        go_ids = set()
        for term in go_terms:
            term = term.strip()
            if ',' in term:
                go_id, desc = term.split(',', 1)
                go_id = go_id.strip()
                desc = desc.strip()
                go_ids.add(go_id)
                if go_id not in go_descriptions:
                    go_descriptions[go_id] = desc
            else:
                # If no comma, maybe only GO ID? skip
                continue
        gene2gos[gene] = go_ids
        all_genes.append(gene)
    return gene2gos, all_genes, go_descriptions

def read_gene_list(file_path):
    """Read id.xlsx and return target gene list (first column)"""
    df = pd.read_excel(file_path, skiprows=1, header=None)
    genes = df[0].dropna().astype(str).str.strip().tolist()
    return genes

# --------------------------- 2. Obtain GO classification (namespace) ---------------------------
def download_obo(url="http://purl.obolibrary.org/obo/go/go-basic.obo", local_path="go-basic.obo"):
    """Download obo file from network if not present locally"""
    if not os.path.exists(local_path):
        print("Downloading go-basic.obo ...")
        r = requests.get(url)
        with open(local_path, 'wb') as f:
            f.write(r.content)
    return local_path

def parse_obo_namespace(obo_path):
    """
    Parse obo file and return dict {GO_id: namespace}
    where namespace is 'biological_process', 'cellular_component', or 'molecular_function'
    """
    go_namespace = {}
    with open(obo_path, 'r') as f:
        current_id = None
        for line in f:
            line = line.strip()
            if line.startswith("id: GO:"):
                current_id = line.split(": ")[1]
            elif line.startswith("namespace: ") and current_id:
                ns = line.split(": ")[1]
                go_namespace[current_id] = ns
                current_id = None  # reset to avoid misuse for next term
    return go_namespace

# --------------------------- 3. Enrichment analysis ---------------------------
def enrichment_analysis(gene2gos, go_descriptions, all_genes, target_genes, go_namespace=None, ontology='BP'):
    """
    Perform enrichment analysis for specified ontology (BP/CC/MF) or all GO terms.
    Return DataFrame.
    """
    N = len(all_genes)
    n = len(target_genes)
    target_set = set(target_genes)

    # Collect all GO terms appearing
    all_go_terms = set()
    for gos in gene2gos.values():
        all_go_terms.update(gos)

    # Filter by ontology if namespace is provided and ontology is not 'ALL'
    if go_namespace and ontology != 'ALL':
        onto_map = {'BP': 'biological_process', 'CC': 'cellular_component', 'MF': 'molecular_function'}
        wanted_ns = onto_map.get(ontology, ontology)
        go_terms = [go for go in all_go_terms if go_namespace.get(go) == wanted_ns]
    else:
        go_terms = list(all_go_terms)

    # Count background genes for each GO term (K)
    bg_counts = defaultdict(int)
    for gene, gos in gene2gos.items():
        for go in gos:
            if go in go_terms:
                bg_counts[go] += 1

    # Count target genes for each GO term (k) and list of genes
    target_counts = defaultdict(int)
    target_genes_list = defaultdict(list)
    for gene in target_set:
        if gene in gene2gos:
            for go in gene2gos[gene]:
                if go in go_terms:
                    target_counts[go] += 1
                    target_genes_list[go].append(gene)

    # Prepare results list
    results = []
    for go in go_terms:
        if go not in bg_counts or bg_counts[go] == 0:
            continue
        K = bg_counts[go]
        k = target_counts.get(go, 0)
        # p-value using hypergeometric test (right-tailed)
        pval = hypergeom.sf(k-1, N, K, n) if k > 0 else 1.0
        diff_ratio = f"{k}/{n} {k/n*100:.2f}%" if n>0 else "0/0 0%"
        bg_ratio = f"{K}/{N} {K/N*100:.2f}%" if N>0 else "0/0 0%"
        all_index = ';'.join(target_genes_list.get(go, []))
        results.append({
            'GO': go,
            'Description': go_descriptions.get(go, ''),
            'DiffRatio': diff_ratio,
            'BgRatio': bg_ratio,
            'P-value': pval,
            'All_index': all_index,
            'Count_all': k
        })

    df_res = pd.DataFrame(results)
    if df_res.empty:
        return df_res

    # Multiple testing correction (Benjamini-Hochberg)
    _, pvals_adj, _, _ = multipletests(df_res['P-value'].values, method='fdr_bh')
    df_res['Adjusted P-value'] = pvals_adj

    # Sort by p-value
    df_res = df_res.sort_values('P-value').reset_index(drop=True)

    # Add GO_level_1 column based on namespace if available
    if go_namespace:
        df_res['GO_level_1'] = df_res['GO'].apply(lambda x: go_namespace.get(x, ''))
        df_res['GO_level_1'] = df_res['GO_level_1'].map({
            'biological_process': 'Biological process',
            'cellular_component': 'Cellular component',
            'molecular_function': 'Molecular function'
        }).fillna('')
    else:
        df_res['GO_level_1'] = ''

    # Reorder columns to match expected format
    cols = ['GO_level_1', 'GO', 'Description', 'DiffRatio', 'BgRatio', 'P-value', 'Adjusted P-value', 'All_index', 'Count_all']
    df_res = df_res[cols]
    return df_res

# --------------------------- 4. Context-aware enrichment (A2-A4) ---------------------------
DEFAULT_CONTEXT_DIR = "context_mappings"


def load_multi_context_mapping(tags, context_dir=None):
    """Merge one or more context mapping tables (e.g. --context cold,phosphate).

    Merge rule: per term the prior is the maximum across tables, evidence /
    seed_root follow the entry with the largest prior, and the tag field is the
    comma-joined list of all tags (e.g. "cold,phosphate").
    Returns (merged_mapping, used_paths); raises FileNotFoundError when a tag
    has no mapping file (the error lists all available tags).
    """
    resolved = resolve_context_dir(context_dir)
    merged, paths = {}, []
    for tag in tags:
        mapping, path = load_context_mapping(tag, resolved)
        paths.append(path)
        for go, entry in mapping.items():
            current = merged.get(go)
            if current is None or entry["prior"] > current["prior"]:
                merged[go] = {"prior": entry["prior"], "evidence": entry["evidence"],
                              "seed_root": entry["seed_root"], "tag": ",".join(tags)}
    LOGGER.info("Merged context mappings: tags=%s, %d terms total",
                ",".join(tags), len(merged))
    return merged, paths

# Fixed column order of the Context_Audit sheet (A3)
AUDIT_COLUMNS = ["go_id", "description", "source", "prior", "count_all",
                 "p_value", "adjusted_p", "seed_root", "evidence"]


def resolve_context_dir(context_dir=None):
    """Three-tier resolution of --context-dir (D5): explicit path >
    CWD/context_mappings > bundled package directory.

    Returns the first directory that exists; when none exists, returns the
    first candidate (the caller reports the error and lists available tags).
    """
    candidates = []
    if context_dir:
        candidates.append(Path(context_dir))
    else:
        candidates.append(Path(DEFAULT_CONTEXT_DIR))
        candidates.append(Path(__file__).resolve().parent / "data" / "context_mappings")
    for candidate in candidates:
        if candidate.is_dir():
            return candidate
    return candidates[0]


def list_available_context_tags(context_dir):
    """Scan all *.tsv files in the directory and return the sorted list of
    available context_tag names."""
    return sorted(path.stem for path in Path(context_dir).glob("*.tsv"))


def load_context_mapping(tag, context_dir=None):
    """Load context_mappings/{tag}.tsv (the headerless 5-column TSV from A1).

    Returns (mapping, mapping_path):
      mapping: dict{go_id: {"prior": float, "evidence": str, "seed_root": str,
               "tag": str}} (the A2.4 audit needs seed_root/evidence, so full
               row info is stored rather than the prior alone)
      mapping_path: mapping file path string (written to the audit file)
    Raises FileNotFoundError when the file is missing; the error lists all
    available tags (A4).
    """
    context_dir = resolve_context_dir(context_dir)
    mapping_path = Path(context_dir) / ("%s.tsv" % tag)
    if not mapping_path.exists():
        available = list_available_context_tags(context_dir)
        raise FileNotFoundError(
            "Context mapping file not found: %s\nAvailable context_tags "
            "(%d under %s):\n  %s"
            % (mapping_path, len(available), context_dir, ", ".join(available))
        )
    mapping = {}
    with open(mapping_path, "r", encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) != 5:
                raise ValueError("Malformed mapping table (expected 5 columns): "
                                 "%s line %d" % (mapping_path, line_no))
            go_id, prior, evidence, seed_root, file_tag = parts
            mapping[go_id] = {
                "prior": float(prior),
                "evidence": evidence,
                "seed_root": seed_root,
                "tag": file_tag,
            }
    return mapping, str(mapping_path)


def _audit_row(row, mapping_entry, source):
    """Convert one result row plus a mapping entry into an audit record dict
    (shared by Context_Audit / forced_log)."""
    return {
        "go_id": row["GO"],
        "description": row["Description"],
        "source": source,
        "prior": mapping_entry["prior"],
        "count_all": int(row["Count_all"]),
        "p_value": float(row["P-value"]),
        "adjusted_p": float(row["Adjusted P-value"]),
        "seed_root": mapping_entry["seed_root"],
        "evidence": mapping_entry["evidence"],
    }


def classify_terms(enrichment_df, gene_set, context_mapping,
                   p_cutoff=0.05, prior_cutoff=0.7, max_forced=20):
    """A2: three-tier Source labeling plus three context columns (D1: keep the
    full table and only append columns).

    Inputs:
      enrichment_df: enrichment result DataFrame with GO, Description,
                     P-value, Adjusted P-value, Count_all, All_index
      gene_set: user target gene set, set[str] (reserved; Count_all already
                carries the intersection information)
      context_mapping: dict{go_id: {"prior","evidence","seed_root","tag"}},
                       loaded by load_context_mapping; None disables context
    Outputs:
      result_df: full-table copy with the Source, Context_Prior, Context_Tag
                 columns added
      forced_log: dict with statistical_count / forced / truncated / both for
                  auditing

    Source values:
      statistical      passes the statistical cutoff (Adjusted P <= p_cutoff)
                       and is not in the mapping table
      both             passes the cutoff AND in the mapping table (literal
                       reading of the A2.1 table; prior >= cutoff not required)
      context_forced   not significant + prior >= prior_cutoff +
                       Count_all >= 1, and not truncated
      ""               not significant and not context-related (kept in the
                       table, outside the result-filtering semantics)
    When context_forced candidates exceed max_forced they are ranked by
    prior*log1p(Count_all) descending and truncated (ties broken by go_id
    ascending for determinism); truncated candidates stay in the table with an
    empty Source and are recorded in forced_log["truncated"].
    """
    result_df = enrichment_df.copy()
    forced_log = {"statistical_count": 0, "forced": [], "truncated": [], "both": []}
    if result_df.empty:
        return result_df, forced_log

    result_df["Source"] = ""
    result_df["Context_Prior"] = 0.0
    result_df["Context_Tag"] = ""

    significant = result_df["Adjusted P-value"] <= p_cutoff
    if context_mapping is None:
        stat_mask = significant
        forced_log["statistical_count"] = int(stat_mask.sum())
        result_df.loc[stat_mask, "Source"] = "statistical"
        return result_df, forced_log

    in_mapping = result_df["GO"].isin(context_mapping)
    result_df.loc[in_mapping, "Context_Prior"] = result_df.loc[in_mapping, "GO"].map(
        lambda go_id: context_mapping[go_id]["prior"])
    if context_mapping:
        context_tag = next(iter(context_mapping.values()))["tag"]
        result_df.loc[in_mapping, "Context_Tag"] = context_tag

    # both: significant and in the mapping table; statistical: significant
    # and not in the mapping table
    both_mask = significant & in_mapping
    stat_mask = significant & ~in_mapping
    result_df.loc[both_mask, "Source"] = "both"
    result_df.loc[stat_mask, "Source"] = "statistical"
    forced_log["statistical_count"] = int(stat_mask.sum())

    # Forced candidates: not significant + prior above the cutoff + must have
    # gene overlap (hard constraint 1 of A2.2)
    forced_cand_mask = ((~significant) & in_mapping
                        & (result_df["Context_Prior"] >= prior_cutoff)
                        & (result_df["Count_all"] >= 1))
    forced_cands = result_df[forced_cand_mask].copy()
    if not forced_cands.empty:
        scores = forced_cands["Context_Prior"] * np.log1p(forced_cands["Count_all"])
        forced_cands = forced_cands.assign(_score=scores).sort_values(
            ["_score", "GO"], ascending=[False, True])

        # Count cap (hard constraint 2 of A2.2): applies to context_forced
        # candidates only
        if len(forced_cands) > max_forced:
            kept = forced_cands.head(max_forced)
            dropped = forced_cands.iloc[max_forced:]
        else:
            kept, dropped = forced_cands, forced_cands.iloc[0:0]

        result_df.loc[kept.index, "Source"] = "context_forced"
        for _idx, row in kept.iterrows():
            forced_log["forced"].append(_audit_row(row, context_mapping[row["GO"]], "context_forced"))
        for _idx, row in dropped.iterrows():
            forced_log["truncated"].append(_audit_row(row, context_mapping[row["GO"]], "truncated"))
            forced_log["truncated"][-1]["score"] = float(row["_score"])
    for _idx, row in result_df[both_mask].iterrows():
        forced_log["both"].append(_audit_row(row, context_mapping[row["GO"]], "both"))

    return result_df, forced_log


def write_context_summary(summary_path, context_tag, mapping_path, n_mapping_terms,
                          prior_cutoff, max_forced, forced_log):
    """A2.4: write the {enrich_output_stem}_context_summary.txt audit file
    (utf-8 + LF)."""
    lines = []
    ap = lines.append
    ap("Context tag: %s" % context_tag)
    ap("Mapping file: %s (%d terms loaded)" % (mapping_path, n_mapping_terms))
    ap("Prior cutoff: %s" % prior_cutoff)
    ap("Max forced terms: %d" % max_forced)
    ap("Statistical terms: %d" % forced_log.get("statistical_count", 0))
    ap("Context forced terms: %d" % len(forced_log["forced"]))
    ap("Both: %d" % len(forced_log["both"]))
    ap("Truncated terms (if any):")
    if not forced_log["truncated"]:
        ap("  (none)")
    for record in forced_log["truncated"]:
        ap("  %s  prior=%.2f  Count_all=%d  score=%.4f"
           % (record["go_id"], record["prior"], record["count_all"], record["score"]))
    ap("Forced term details:")
    for record in forced_log["forced"]:
        ap("  %s  prior=%.2f  Count_all=%d  p=%.4g  adj.p=%.4g  seed_root=%s  evidence=%s"
           % (record["go_id"], record["prior"], record["count_all"], record["p_value"],
              record["adjusted_p"], record["seed_root"], record["evidence"]))
    ap("Both term details:")
    for record in forced_log["both"]:
        ap("  %s  prior=%.2f  Count_all=%d  p=%.4g  adj.p=%.4g  seed_root=%s  evidence=%s"
           % (record["go_id"], record["prior"], record["count_all"], record["p_value"],
              record["adjusted_p"], record["seed_root"], record["evidence"]))
    with open(summary_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


# --------------------------- Main program ---------------------------
def run_enrichment(go_anno_file, gene_list_file, output_file, ontology='BP', use_obo=True,
                   obo_path='go-basic.obo', context=None, context_dir=None,
                   context_prior_cutoff=0.7, max_forced_terms=20, p_cutoff=0.05):
    """Main enrichment workflow (A2-A4 extensions).

    New parameters (all with defaults, backward compatible with existing
    callers such as the GUI):
      context: context tag (e.g. cold); None/empty disables context
      context_dir: mapping directory (default three-tier resolution:
                   explicit > CWD > bundled package)
      context_prior_cutoff: prior cutoff for force-inclusion (default 0.7)
      max_forced_terms: cap on force-included terms (default 20)
      p_cutoff: statistical significance cutoff (Adjusted P-value, default 0.05)
    """
    # Load the context mapping (fail fast: an invalid tag errors out
    # immediately and lists available tags, A4)
    # context accepts comma-separated tags (e.g. "cold,phosphate"); see
    # load_multi_context_mapping for the multi-table merge rule
    context_mapping = None
    mapping_path = None
    if context:
        try:
            tags = [t.strip() for t in str(context).split(",") if t.strip()]
            if len(tags) == 1:
                context_mapping, mapping_path = load_context_mapping(tags[0], context_dir)
            else:
                context_mapping, paths = load_multi_context_mapping(tags, context_dir)
                mapping_path = "; ".join(paths)
        except FileNotFoundError as exc:
            print(f"Error: {exc}")
            sys.exit(1)

    # Read data
    gene2gos, all_genes, go_descriptions = read_go_annotation(go_anno_file)
    target_genes = read_gene_list(gene_list_file)

    # Ensure target genes are in background
    missing = set(target_genes) - set(all_genes)
    if missing:
        print(f"Warning: {len(missing)} target genes not found in annotation file: {missing}")

    # Obtain GO classification
    go_namespace = None
    if use_obo:
        if obo_path == 'go-basic.obo' and not os.path.exists(obo_path):
            default = get_default_obo_path()
            if default:
                obo_path = default
                print(f"Using built-in obo file: {obo_path}")
        try:
            obo_path = download_obo(local_path=obo_path)
            go_namespace = parse_obo_namespace(obo_path)
        except Exception as e:
            print(f"Failed to load obo file: {e}. Proceeding without GO classification.")
            go_namespace = None

    # Perform enrichment analysis
    df_res = enrichment_analysis(gene2gos, go_descriptions, all_genes, target_genes, go_namespace, ontology)

    # A2: three-tier Source labeling plus context columns (D1: full table
    # kept, columns appended only)
    df_res, forced_log = classify_terms(
        df_res, set(target_genes), context_mapping,
        p_cutoff=p_cutoff, prior_cutoff=context_prior_cutoff, max_forced=max_forced_terms)

    # A3: write the Excel file. With context enabled a second Context_Audit
    # sheet is added; otherwise the single-sheet behavior is unchanged.
    if not df_res.empty:
        if context:
            with pd.ExcelWriter(output_file) as writer:
                df_res.to_excel(writer, index=False, sheet_name="Sheet1")
                audit_df = pd.DataFrame(forced_log["forced"] + forced_log["both"])
                if audit_df.empty:
                    audit_df = pd.DataFrame(columns=AUDIT_COLUMNS)
                else:
                    audit_df = audit_df[AUDIT_COLUMNS]
                audit_df.to_excel(writer, index=False, sheet_name="Context_Audit")
        else:
            df_res.to_excel(output_file, index=False)
        print(f"Results saved to {output_file}")
    else:
        print("No significant GO terms found.")

    # A2.4: audit file (written only when --context is enabled, regardless of
    # whether the result table is empty)
    if context:
        summary_path = str(Path(output_file).with_suffix("")) + "_context_summary.txt"
        write_context_summary(summary_path, context, mapping_path, len(context_mapping),
                              context_prior_cutoff, max_forced_terms, forced_log)
        print(f"Context summary saved to {summary_path}")