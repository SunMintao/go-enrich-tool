#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Download GO annotation (GAF) from NCBI RefSeq and convert it to the standard format.

Supported source: NCBI RefSeq genomes of all annotated kingdoms
    https://ftp.ncbi.nlm.nih.gov/genomes/refseq/{kingdom}/{species}/
      annotation_releases/{assembly}/{assembly}_gene_ontology.gaf.gz

Kingdoms: archaea, bacteria, fungi, invertebrate, plant, protozoa,
vertebrate_mammalian, vertebrate_other.  When no kingdom is given the species
directory is searched across all kingdoms automatically.

The converted standard file uses gene symbols (the GAF "DB Object Symbol" column),
falling back to the NCBI gene ID (GAF "DB Object ID") when the symbol is empty.
"""

import os
import re
import gzip
from urllib.parse import unquote

import pandas as pd
import requests

from .utils import get_default_obo_path, parse_obo_file

NCBI_REFSEQ_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/"
# kingdoms whose species directories may carry gene_ontology GAF files;
# viral genomes are excluded (no gene-ontology annotations)
KINGDOMS = ["archaea", "bacteria", "fungi", "invertebrate",
            "plant", "protozoa", "vertebrate_mammalian", "vertebrate_other"]


def _list_remote_dir(url):
    """List a remote NCBI FTP directory over HTTPS; return (dirs, files)."""
    resp = requests.get(url, timeout=60)
    resp.raise_for_status()
    dirs, files = [], []
    for m in re.finditer(r'href="([^"]+)"', resp.text):
        href = m.group(1)
        if href in ('../', './') or href.startswith('?') or href.startswith('/'):
            continue  # skip parent-directory and query links
        name = unquote(href).rstrip('/')
        if not name:
            continue
        if href.endswith('/'):
            if name not in dirs:
                dirs.append(name)
        else:
            if name not in files:
                files.append(name)
    return dirs, files


def list_species(kingdom=None):
    """Return available species names on NCBI RefSeq.

    With ``kingdom`` given, return the species of that kingdom; otherwise
    search all kingdoms and return ``(kingdom, species)`` tuples so that
    cross-kingdom name collisions stay distinguishable.
    """
    if kingdom:
        if kingdom not in KINGDOMS:
            raise ValueError(f"Unknown kingdom '{kingdom}'; choose from {KINGDOMS}")
        dirs, _ = _list_remote_dir(NCBI_REFSEQ_BASE + kingdom + '/')
        return sorted(dirs)
    out = []
    for kd in KINGDOMS:
        try:
            dirs, _ = _list_remote_dir(NCBI_REFSEQ_BASE + kd + '/')
        except requests.RequestException:
            continue
        out.extend((kd, d) for d in sorted(dirs))
    return out


def resolve_gaf_url(species, assembly=None, kingdom=None):
    """Resolve the GAF file URL for a species. Return (gaf_url, assembly_dir).

    With ``kingdom`` given, look only inside that kingdom; otherwise search
    every kingdom in order and use the first species directory found.
    """
    kingdoms = [kingdom] if kingdom else KINGDOMS
    last_err = None
    for kd in kingdoms:
        base = f"{NCBI_REFSEQ_BASE}{kd}/{species}/"
        try:
            dirs, _ = _list_remote_dir(base)
        except requests.RequestException as exc:
            last_err = exc
            continue
        if 'annotation_releases' in dirs:
            release_dir = 'annotation_releases'
        elif 'all_assembly_versions' in dirs:
            release_dir = 'all_assembly_versions'
        else:
            last_err = ValueError(f"No annotation directory found for species "
                                  f"'{species}' under {base}")
            continue

        rel_url = base + release_dir + '/'
        asm_dirs, _ = _list_remote_dir(rel_url)
        gcf_dirs = sorted(d for d in asm_dirs if d.startswith('GCF_'))
        if not gcf_dirs:
            last_err = ValueError(f"No GCF_ assembly found under {rel_url}")
            continue

        if assembly:
            if assembly not in asm_dirs:
                raise ValueError(f"Assembly '{assembly}' not found under {rel_url}; available: {asm_dirs}")
            _, files = _list_remote_dir(rel_url + assembly + '/')
            gaf_files = sorted(f for f in files if f.endswith('_gene_ontology.gaf.gz'))
            if not gaf_files:
                last_err = ValueError(f"No *_gene_ontology.gaf.gz found under {rel_url}{assembly}/")
                continue
            return rel_url + assembly + '/' + gaf_files[0], assembly

        # no assembly given: try assemblies newest-first, take the first one
        # that actually carries a gene_ontology GAF (the latest release may
        # ship without one)
        for asm_dir in sorted(gcf_dirs, reverse=True):
            _, files = _list_remote_dir(rel_url + asm_dir + '/')
            gaf_files = sorted(f for f in files if f.endswith('_gene_ontology.gaf.gz'))
            if gaf_files:
                return rel_url + asm_dir + '/' + gaf_files[0], asm_dir
        last_err = ValueError(f"No *_gene_ontology.gaf.gz found under any assembly of {rel_url}")
        continue
    raise ValueError(f"Species '{species}' with a GO annotation (GAF) was not found on "
                     f"NCBI RefSeq across kingdoms {kingdoms}; last error: {last_err}")


def download_gaf(gaf_url, output_dir='.'):
    """Download a (gzipped) GAF file into output_dir; return the local path."""
    os.makedirs(output_dir, exist_ok=True)
    fname = gaf_url.rstrip('/').split('/')[-1]
    local = os.path.join(output_dir, fname)
    resp = requests.get(gaf_url, stream=True, timeout=600)
    resp.raise_for_status()
    with open(local, 'wb') as f:
        for chunk in resp.iter_content(1024 * 1024):
            if chunk:
                f.write(chunk)
    return local


def parse_gaf(gaf_path):
    """Parse a GAF 2.x file into {gene: set(go_ids)}, keyed by Symbol (fallback GeneID), skipping NOT annotations."""
    gene2go = {}
    opener = gzip.open if str(gaf_path).endswith('.gz') else open
    with opener(gaf_path, 'rt', encoding='utf-8') as f:
        for line in f:
            if line.startswith('!'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 5:
                continue
            # GAF 2.x columns: 0=DB, 1=DB Object ID (GeneID), 2=DB Object Symbol, 3=Qualifier, 4=GO ID
            gene = cols[2].strip() or cols[1].strip()
            go_id = cols[4].strip()
            qualifiers = [q.strip() for q in cols[3].split('|')] if cols[3].strip() else []
            if not gene or not go_id.startswith('GO:'):
                continue
            if 'NOT' in qualifiers:
                continue
            gene2go.setdefault(gene, set()).add(go_id)
    return gene2go


def gaf_to_standard(gaf_path, output_path, obo_path=None):
    """Convert a GAF file to the standard two-column format (ID, Annotation)."""
    if obo_path and os.path.exists(obo_path):
        pass
    elif obo_path == 'go-basic.obo' or not obo_path:
        default = get_default_obo_path()
        if default:
            obo_path = default
            print(f"Using built-in obo file: {obo_path}")
    go_names = parse_obo_file(obo_path)
    gene2go = parse_gaf(gaf_path)

    rows = []
    for gene in sorted(gene2go):
        parts = []
        for go in sorted(gene2go[gene]):
            desc = go_names.get(go, '')
            parts.append(f"{go},{desc}" if desc else go)
        rows.append({'ID': gene, 'Annotation': '; '.join(parts)})
    df = pd.DataFrame(rows)
    df.to_excel(output_path, index=False, engine='openpyxl')
    print(f"Converted {len(df)} genes from {gaf_path} to {output_path}")
    return df


def run_download_go(species, output_file, obo_path=None, assembly=None, keep_gaf=False,
                    kingdom=None):
    """Download GO annotation for a species and convert it to the standard format."""
    print(f"Resolving GO annotation for species '{species}' from NCBI RefSeq "
          f"({kingdom if kingdom else 'all kingdoms'}) ...")
    gaf_url, asm_dir = resolve_gaf_url(species, assembly=assembly, kingdom=kingdom)
    print(f"Found GAF file: {gaf_url}")
    local_gaf = download_gaf(gaf_url)
    print(f"Downloaded: {local_gaf}")
    gaf_to_standard(local_gaf, output_file, obo_path=obo_path)
    if not keep_gaf:
        os.remove(local_gaf)
        print(f"Removed temporary GAF file: {local_gaf}")
    return output_file
