#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GUI entry point for go-enrich-tool, built with Gooey.

Wraps the five subcommands (enrich / cluster / compare / convert / download-go)
into a graphical interface. The underlying analysis reuses the same functions
as the command-line interface, so all outputs are identical.
"""

import sys
import os

from gooey import Gooey, GooeyParser

try:
    from .enrichment import run_enrichment
    from .core import run_clustering
    from .compare import run_compare
    from .convert import convert_any_go_annotation
    from .ncbi_go import run_download_go, list_species
except ImportError:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from enrichment import run_enrichment
    from core import run_clustering
    from compare import run_compare
    from convert import convert_any_go_annotation
    from ncbi_go import run_download_go, list_species


def _build_enrich(subs):
    p = subs.add_parser("enrich", help="GO enrichment analysis")
    g = p.add_argument_group("Input files")
    g.add_argument("--go-anno", required=True, widget="FileChooser",
                   help="GO annotation file (Excel, with ID and Annotation columns)")
    g.add_argument("--gene-list", required=True, widget="FileChooser",
                   help="Target gene list (Excel, first column holds gene IDs)")
    g = p.add_argument_group("Output and options")
    g.add_argument("--output", widget="FileSaver", default="go_enrichment_result.xlsx",
                   help="Result output Excel file")
    g.add_argument("--ontology", choices=["BP", "CC", "MF", "ALL"], default="BP",
                   help="GO ontology namespace")
    g.add_argument("--use-obo", action="store_true", default=True,
                   help="Use the GO ontology file for category information")
    g.add_argument("--obo-path", default="go-basic.obo",
                   help="Local obo file path (bundled file used by default)")
    g = p.add_argument_group("Context awareness (optional)")
    g.add_argument("--context", default="",
                   help="Context tags, comma-separated (e.g. phosphate or cold,phosphate); "
                        "leave empty to disable")
    g.add_argument("--context-prior-cutoff", type=float, default=0.7, widget="DecimalField",
                   help="Prior cutoff for force-inclusion (default 0.7)")
    g.add_argument("--max-forced-terms", type=int, default=20, widget="IntegerField",
                   help="Maximum number of force-included terms (default 20)")
    g.add_argument("--p-cutoff", type=float, default=0.05, widget="DecimalField",
                   help="Statistical significance cutoff (adjusted p, default 0.05)")


def _build_cluster(subs):
    p = subs.add_parser("cluster", help="Cluster GO enrichment results")
    g = p.add_argument_group("Input and output")
    g.add_argument("--input", required=True, widget="FileChooser",
                   help="GO enrichment result Excel file")
    g.add_argument("--sheet", default="Sheet1", help="Excel sheet name")
    g.add_argument("--output-prefix", default="go_clustering",
                   help="Output file prefix (multiple files are generated)")

    g = p.add_argument_group("Filtering")
    g.add_argument("--p-cutoff", type=float, default=0.05, widget="DecimalField",
                   help="Significance cutoff (adjusted p)")
    g.add_argument("--min-genes", type=int, default=1, widget="IntegerField",
                   help="Minimum number of genes")
    g.add_argument("--keep-top-n", type=int, default=15, widget="IntegerField",
                   help="Number of top terms kept in the automatic fallback")
    g.add_argument("--p-value-type", choices=["adjusted", "raw"], default="adjusted",
                   help="Which p-value to filter on: adjusted or raw")
    g.add_argument("--logp-median-ratio", action="store_true", default=True,
                   help="Filter using the median ratio of -log10 p-values")
    g.add_argument("--no-merge-identical", action="store_true",
                   help="Do not merge terms with identical gene sets")

    g = p.add_argument_group("Similarity and embedding")
    g.add_argument("--similarity", choices=["jaccard", "ochiai"], default="jaccard",
                   help="Similarity measure")
    g.add_argument("--parallel", action="store_true", default=True,
                   help="Enable parallel computation")
    g.add_argument("--embed-method", choices=["umap", "mds", "tsne"], default="umap",
                   help="Dimensionality reduction method")
    g.add_argument("--random-state", type=int, default=42, widget="IntegerField",
                   help="Random seed")

    g = p.add_argument_group("Clustering")
    g.add_argument("--cluster-method", choices=["meanshift", "hdbscan"], default="meanshift",
                   help="Clustering algorithm")
    g.add_argument("--k-neighbors", type=int, default=8, widget="IntegerField",
                   help="Number of neighbors for Mean-Shift bandwidth estimation")
    g.add_argument("--min-bandwidth", type=float, default=0.3, widget="DecimalField",
                   help="Minimum Mean-Shift bandwidth")
    g.add_argument("--hdbscan-min-cluster-size", type=int, default=3, widget="IntegerField",
                   help="HDBSCAN minimum cluster size")
    g.add_argument("--auto-fallback", action="store_true", default=True,
                   help="Automatically adjust parameters when clustering fails")

    g = p.add_argument_group("Visualization and export")
    g.add_argument("--similarity-threshold", type=float, default=0.3, widget="DecimalField",
                   help="Edge similarity threshold for the network")
    g.add_argument("--no-plots", action="store_true", help="Skip plots (tables only)")
    g.add_argument("--wordcloud-dir", default="wordclouds", widget="DirChooser",
                   help="Word cloud output directory")
    g.add_argument("--cytoscape", action="store_true", default=True,
                   help="Export Cytoscape-compatible files")


def _build_compare(subs):
    p = subs.add_parser("compare", help="Multi-group GO network comparison (Share/specific coloring)")
    g = p.add_argument_group("Background annotation")
    g.add_argument("--go-anno", required=True, widget="FileChooser",
                   help="GO annotation file (Excel, ID and Annotation columns, shared by all groups)")
    g.add_argument("--ontology", choices=["BP", "CC", "MF", "ALL"], default="BP",
                   help="GO ontology namespace")
    g.add_argument("--use-obo", action="store_true", default=True,
                   help="Use the GO ontology file for category information")
    g.add_argument("--obo-path", default="go-basic.obo",
                   help="Local obo file path (bundled file used by default)")
    g = p.add_argument_group("Group 1")
    g.add_argument("--group1-name", default="G1", help="Group name (legend and table columns)")
    g.add_argument("--group1-file", widget="FileChooser", default="",
                   help="Differential gene list of this group (Excel, first column gene IDs)")
    g.add_argument("--contexts-1", default="",
                   help="Context tags of this group, comma-separated (e.g. phosphate or "
                        "cold,phosphate); leave empty to disable")
    g = p.add_argument_group("Group 2 (optional)")
    g.add_argument("--group2-name", default="G2", help="Group name")
    g.add_argument("--group2-file", widget="FileChooser", default="",
                   help="Differential gene list of this group")
    g.add_argument("--contexts-2", default="",
                   help="Context tags of this group, comma-separated; leave empty to disable")
    g = p.add_argument_group("Group 3 (optional)")
    g.add_argument("--group3-name", default="G3", help="Group name")
    g.add_argument("--group3-file", widget="FileChooser", default="",
                   help="Differential gene list of this group")
    g.add_argument("--contexts-3", default="",
                   help="Context tags of this group, comma-separated; leave empty to disable")
    g = p.add_argument_group("Output and parameters")
    g.add_argument("--output-prefix", default="multi_compare",
                   help="Output file prefix (generates the _matrix/_network/_scatter/"
                        "_summary quartet)")
    g.add_argument("--p-cutoff", type=float, default=0.05, widget="DecimalField",
                   help="Per-group significance admission cutoff (default 0.05)")
    g.add_argument("--similarity", choices=["jaccard", "ochiai"], default="jaccard",
                   help="Gene-overlap similarity measure")
    g.add_argument("--semantic-weight", type=float, default=0.0, widget="DecimalField",
                   help="go3 semantic fusion weight (>0 enables; requires pip install go3)")
    g.add_argument("--context-alpha", type=float, default=0.15, widget="DecimalField",
                   help="Context bias strength (default 0.15; set 0 to disable)")
    g.add_argument("--context-mode", choices=["min", "sum", "product"], default="min",
                   help="Context bias combination mode")
    g.add_argument("--similarity-threshold", type=float, default=0.3, widget="DecimalField",
                   help="Edge similarity threshold for the network")
    g.add_argument("--embed-method", choices=["umap", "mds", "tsne"], default="umap",
                   help="Dimensionality reduction method")


def _build_convert(subs):
    p = subs.add_parser("convert", help="GO annotation format conversion")
    g = p.add_argument_group("Input and output")
    g.add_argument("--input", required=True, widget="FileChooser",
                   help="Input file (any Excel-format GO annotation)")
    g.add_argument("--output", required=True, widget="FileSaver",
                   help="Output standard-format file (.xlsx)")
    g.add_argument("--obo", default="go-basic.obo",
                   help="GO ontology file path (bundled file used by default)")


def _build_download(subs):
    p = subs.add_parser("download-go", help="Download GO annotation from NCBI RefSeq (all kingdoms)")
    g = p.add_argument_group("Species and output")
    g.add_argument("--species", default="",
                   help="Species latin name (underscore-separated), e.g. Solanum_lycopersicum or Mus_musculus")
    g.add_argument("--output", widget="FileSaver", default="go_annotation.xlsx",
                   help="Output standard GO annotation Excel file")
    g.add_argument("--assembly", default="",
                   help="Assembly directory name (optional, e.g. GCF_036512215.1-RS_2024_09)")
    g = p.add_argument_group("Options")
    g.add_argument("--obo", default="go-basic.obo",
                   help="GO ontology file path (bundled file used by default)")
    g.add_argument("--kingdom", default="(auto search all kingdoms)",
                   nargs="?",
                   choices=["(auto search all kingdoms)", "archaea", "bacteria", "fungi",
                            "invertebrate", "plant", "protozoa", "vertebrate_mammalian",
                            "vertebrate_other"],
                   help="NCBI RefSeq kingdom to search (default: search all kingdoms)")
    g.add_argument("--keep-gaf", action="store_true",
                   help="Keep the downloaded GAF file after conversion")
    g.add_argument("--list-species", action="store_true",
                   help="List species available on NCBI RefSeq, all kingdoms by default (no download)")


@Gooey(
    program_name="go-enrich-tool",
    program_description="GO enrichment analysis and clustering tool (graphical interface)",
    navigation="TABBED",
    tabbed_groups=True,
    clear_before_run=True,
    show_success_modal=True,
    show_failure_modal=True,
    default_size=(980, 740),
)
def main():
    parser = GooeyParser(description="GO enrichment analysis and clustering tool")
    subs = parser.add_subparsers(dest="command", help="Choose a function")
    _build_enrich(subs)
    _build_cluster(subs)
    _build_compare(subs)
    _build_convert(subs)
    _build_download(subs)
    args = parser.parse_args()

    if args.command == "enrich":
        run_enrichment(
            go_anno_file=args.go_anno,
            gene_list_file=args.gene_list,
            output_file=args.output,
            ontology=args.ontology,
            use_obo=args.use_obo,
            obo_path=args.obo_path,
            context=args.context or None,
            context_prior_cutoff=args.context_prior_cutoff,
            max_forced_terms=args.max_forced_terms,
            p_cutoff=args.p_cutoff,
        )
    elif args.command == "cluster":
        run_clustering(
            input_file=args.input,
            sheet_name=args.sheet,
            output_prefix=args.output_prefix,
            p_cutoff=args.p_cutoff,
            min_genes=args.min_genes,
            logp_median_ratio=args.logp_median_ratio,
            keep_top_n=args.keep_top_n,
            merge_identical=not args.no_merge_identical,
            similarity_metric=args.similarity,
            parallel=args.parallel,
            embed_method=args.embed_method,
            random_state=args.random_state,
            cluster_method=args.cluster_method,
            k_neighbors=args.k_neighbors,
            min_bandwidth=args.min_bandwidth,
            hdbscan_min_cluster_size=args.hdbscan_min_cluster_size,
            auto_fallback=args.auto_fallback,
            similarity_threshold=args.similarity_threshold,
            no_plots=args.no_plots,
            wordcloud_dir=args.wordcloud_dir,
            export_cytoscape=args.cytoscape,
            p_value_type=args.p_value_type,
        )
    elif args.command == "compare":
        # Three group slots: a group counts only when name and file are both
        # filled (1-3 groups supported)
        gene_list_args = []
        context_args = []
        for slot in (1, 2, 3):
            name = str(getattr(args, "group%d_name" % slot)).strip()
            path = str(getattr(args, "group%d_file" % slot)).strip()
            contexts = str(getattr(args, "contexts%d" % slot)).strip()
            if name and path:
                gene_list_args.append("%s=%s" % (name, path))
                if contexts:
                    context_args.append("%s=%s" % (name, contexts))
            elif name or path:
                print("Group slot %d needs both a name and a gene list file; "
                      "this group is skipped." % slot)
        if not gene_list_args:
            print("Fill in at least one complete group (name + gene list file).")
            return
        rc = run_compare(
            go_anno=args.go_anno,
            gene_list_args=gene_list_args,
            ontology=args.ontology,
            use_obo=args.use_obo,
            obo_path=args.obo_path,
            p_cutoff=args.p_cutoff,
            context_args=context_args,
            similarity=args.similarity,
            semantic_weight=args.semantic_weight,
            context_alpha=args.context_alpha,
            context_mode=args.context_mode,
            similarity_threshold=args.similarity_threshold,
            embed_method=args.embed_method,
            output_prefix=args.output_prefix,
        )
        if rc != 0:
            print("compare failed (rc=%d); check the log above." % rc)
    elif args.command == "convert":
        convert_any_go_annotation(args.input, args.output, obo_path=args.obo)
    elif args.command == "download-go":
        kingdom = args.kingdom or None
        if kingdom == "(auto search all kingdoms)":
            kingdom = None
        if args.list_species:
            if kingdom:
                for s in list_species(kingdom=kingdom):
                    print(s)
            else:
                for kd, s in list_species():
                    print(f"{kd}\t{s}")
        else:
            if not args.species:
                print("Fill in the species latin name (e.g. Solanum_lycopersicum or Mus_musculus), "
                      "or check --list-species to see available species.")
                return
            run_download_go(
                species=args.species,
                output_file=args.output,
                obo_path=args.obo,
                assembly=args.assembly or None,
                keep_gaf=args.keep_gaf,
                kingdom=kingdom,
            )


if __name__ == "__main__":
    main()
