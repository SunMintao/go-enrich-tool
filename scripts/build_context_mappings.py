#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage A1: build the GO mapping tables for the seven context categories
(context_mappings/).

Builds the mapping tables of 39 context_tags from the bundled go-basic.obo,
with a three-tier construction logic:

    Tier 1  hierarchy      seeds expanded downward via is_a / part_of BFS,
                           prior = 1.00 / 0.90 / 0.80
    Tier 2  obo_synonym    synonym hit not already covered by tier 1,
                           prior = 0.70
           keyword_match   name hit not already covered by tier 1, prior = 0.70
    Tier 3  inferred       not implemented (--infer only prints a placeholder
                           warning)

Usage:
    python scripts/build_context_mappings.py \
        --obo go-basic.obo --output-dir context_mappings/ \
        [--context all|cold|salt|...] [--validate] [--infer] [--verbose]

Reproducibility constraints: headerless TSV with fixed 5 columns
(go_id/prior/evidence/seed_root/context_tag), utf-8 + LF line endings, sorted
by prior descending then go_id ascending; repeated runs are byte-identical.
"""

from __future__ import annotations

import argparse
import itertools
import logging
import re
import sys
from collections import Counter, deque
from datetime import datetime
from pathlib import Path

LOGGER = logging.getLogger("build_context_mappings")

# --------------------------------------------------------------------------
# Constants and seed configuration (A1.3; list order is the D4 "definition
# order" -- changing it affects tie-breaking between entries)
# --------------------------------------------------------------------------

PRIOR_SEED = 1.00       # the seed term itself
PRIOR_DIRECT = 0.90     # direct descendants at hierarchy distance 1
PRIOR_DEEP = 0.80       # deeper descendants at hierarchy distance >= 2
PRIOR_LAYER2 = 0.70     # synonym / keyword hits

EVIDENCE_HIERARCHY = "hierarchy"
EVIDENCE_SYNONYM = "obo_synonym"
EVIDENCE_KEYWORD = "keyword_match"

# Overlap allowed by design (A1.3): ethylene appearing under both hormone and
# ethylene_gas is expected; pairwise overlaps among these three are listed as
# "allowed overlap" in --validate, not as warnings.
ALLOWED_OVERLAP_TAGS = frozenset({"ethylene", "ethylene_gas", "hormone"})

# gas has no independent seeds; it is the union of the entries of the source
# tags below (D1). When the same go_id is contributed by several source tags,
# the first in this definition order wins (D4).
GAS_SOURCE_TAGS = ("ethylene_gas", "ozone", "NO", "H2S")

# Pan tags with hierarchy expansion only and empty keywords (D2; gas is not
# among them -- its construction is governed by D1)
PAN_TAGS = frozenset({"abiotic_stress", "biotic_stress", "nutrition", "hormone", "chemical"})

# ros is prone to false positives (cross/gross/necrosis etc.), so it uses
# word-boundary matching (D8); all other keywords are substring matches
WORD_BOUNDARY_KEYWORDS = frozenset({"ros"})

CONTEXT_CATEGORIES = [
    ("Abiotic stress", [
        ("cold", ["GO:0009409"]),
        ("heat", ["GO:0009408"]),
        ("drought", ["GO:0009414"]),
        ("salt", ["GO:0009651"]),
        ("osmotic", ["GO:0006970"]),
        ("oxidative", ["GO:0006979"]),
        ("abiotic_stress", ["GO:0009628", "GO:0006950"]),
    ]),
    ("Biotic stress", [
        ("defense", ["GO:0006952"]),
        ("fungus", ["GO:0009620"]),
        ("bacterium", ["GO:0009617"]),
        # GO:0098542 = "defense response to other organism", the current primary
        # ID of GO:0009814 written in spec A1.3 (GO:0009814 is obsolete in the
        # current GO release and merged in as an alt_id of GO:0098542)
        ("biotic_stress", ["GO:0006952", "GO:0098542"]),
    ]),
    ("Nutrition", [
        ("nitrogen", ["GO:0006995"]),
        ("phosphate", ["GO:0016036"]),
        ("iron", ["GO:0010106"]),
        ("potassium", ["GO:0051365"]),
        ("magnesium", ["GO:0010350"]),
        ("sulfur", ["GO:0010438"]),
        ("nutrition", ["GO:0031667", "GO:0009267"]),
    ]),
    ("Hormone", [
        ("auxin", ["GO:0009733", "GO:0009734"]),
        ("cytokinin", ["GO:0009735", "GO:0009736"]),
        ("ABA", ["GO:0009737", "GO:0009738"]),
        ("GA", ["GO:0009739", "GO:0009740"]),
        ("BR", ["GO:0009741", "GO:0009742"]),
        ("SA", ["GO:0009751", "GO:0009863"]),
        ("JA", ["GO:0009753", "GO:0009867"]),
        ("ethylene", ["GO:0009723", "GO:0009873"]),
        ("hormone", ["GO:0009725", "GO:0009755"]),
    ]),
    ("Light treatment", [
        ("photomorphogenesis", ["GO:0009640"]),
        ("blue_light", ["GO:0009637", "GO:0009785"]),
        ("red_light", ["GO:0009639", "GO:0010114"]),
        ("light", ["GO:0009416"]),
    ]),
    ("Chemical treatment", [
        ("xenobiotic", ["GO:1990961", "GO:0042178"]),
        ("toxic", ["GO:0009636"]),
        ("chemical", ["GO:0042221"]),
    ]),
    ("Gas treatment", [
        ("ethylene_gas", ["GO:0009723"]),
        ("ozone", ["GO:0010193"]),
        ("NO", ["GO:0006809"]),
        ("H2S", ["GO:0070814"]),
        ("gas", None),  # union of source tags, no independent seeds (D1)
    ]),
]


def iter_category_tags():
    """Yield (category_name, tag, seeds) in definition order; gas has None seeds."""
    for category, tags in CONTEXT_CATEGORIES:
        for tag, seeds in tags:
            yield category, tag, seeds


ALL_TAGS = [tag for _, tag, _ in iter_category_tags()]
SEEDS_BY_TAG = {tag: seeds for _, tag, seeds in iter_category_tags() if seeds is not None}

# Tier-2 keyword table (A1.3, lowercase substring matching; see
# WORD_BOUNDARY_KEYWORDS for the D8 correction). Tags not listed here (the 5
# pan tags plus gas) get no keyword matching (D2 / D1).
KEYWORDS = {
    "cold": ["cold", "low temperature", "freezing", "chilling"],
    "heat": ["heat", "high temperature", "thermotolerance"],
    "drought": ["drought", "water deprivation", "dehydration", "desiccation"],
    "salt": ["salt", "salinity", "sodium chloride"],
    "osmotic": ["osmotic", "osmosis", "turgor"],
    "oxidative": ["oxidative", "superoxide", "hydrogen peroxide", "ros"],
    "defense": ["defense", "pathogen", "fungus", "fungal", "bacterium",
                "bacterial", "incompatible", "hypersensitive", "resistance"],
    "fungus": ["defense", "pathogen", "fungus", "fungal", "bacterium",
               "bacterial", "incompatible", "hypersensitive", "resistance"],
    "bacterium": ["defense", "pathogen", "fungus", "fungal", "bacterium",
                  "bacterial", "incompatible", "hypersensitive", "resistance"],
    "nitrogen": ["nitrogen", "nitrate", "ammonium"],
    "phosphate": ["phosphate", "phosphorus"],
    "iron": ["iron", "ferrous", "ferric"],
    "potassium": ["potassium"],
    "magnesium": ["magnesium"],
    "sulfur": ["sulfur", "sulphate", "sulfate"],
    "auxin": ["auxin", "indoleacetic"],
    "cytokinin": ["cytokinin"],
    "ABA": ["abscisic"],
    "GA": ["gibberellin"],
    "BR": ["brassinosteroid"],
    "SA": ["salicylic"],
    "JA": ["jasmonic"],
    "ethylene": ["ethylene"],
    "ethylene_gas": ["ethylene"],
    "photomorphogenesis": ["photomorphogenesis", "de-etiolation"],
    "blue_light": ["blue light"],
    "red_light": ["red light", "far-red", "phytochrome"],
    "light": ["light stimulus", "light signaling", "photoperiod"],
    "xenobiotic": ["xenobiotic", "detoxification"],
    "toxic": ["toxic", "toxin"],
    "ozone": ["ozone"],
    "NO": ["nitric oxide"],
    "H2S": ["hydrogen sulfide", "h2s"],
}

SYNONYM_TYPES = ("EXACT", "RELATED", "BROAD", "NARROW")
SYNONYM_RE = re.compile(r'"((?:[^"\\]|\\.)*)"\s*(?:(EXACT|RELATED|BROAD|NARROW)\s*)?(\[.*)?$')


def get_default_obo_path():
    """Locate the bundled go-basic.obo (package data directory one level above
    scripts/); fall back to CWD when absent."""
    here = Path(__file__).resolve().parent
    candidate = here.parent / "src" / "go_enrich" / "data" / "go-basic.obo"
    if candidate.exists():
        return candidate
    return Path("go-basic.obo")


# --------------------------------------------------------------------------
# OBO parser (hand-written with the standard library only; no pronto etc.)
# --------------------------------------------------------------------------

class OboParser:
    """Hand-written OBO 1.2 parser.

    Parses the file header (format-version / data-version) and the
    id / name / namespace / is_a / relationship: part_of / synonym fields of
    every [Term] stanza; [Typedef] and obsolete terms are skipped. Depends on
    the Python standard library only.
    """

    def __init__(self, obo_path):
        self.obo_path = str(obo_path)
        self.header = {}          # header key-value pairs, e.g. format-version / data-version
        self._terms = {}          # go_id -> term dict
        self._child_index = {}    # parent_id -> [(child_id, relation)]
        self._parsed = False

    # -- parsing -----------------------------------------------------------

    def parse(self):
        """Parse the OBO file line by line; raises ValueError on format errors
        such as a missing id."""
        stanza = None
        current = {}
        with open(self.obo_path, "r", encoding="utf-8") as fh:
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line or line.startswith("!"):
                    continue
                if line.startswith("[") and line.endswith("]"):
                    self._flush(stanza, current)
                    stanza, current = line[1:-1], {}
                    continue
                if ":" not in line:
                    continue
                key, _, value = line.partition(":")
                key, value = key.strip(), value.strip()
                if stanza is None:                       # file header
                    self.header[key] = value
                elif stanza == "Term":
                    self._collect(current, key, value)
        self._flush(stanza, current)
        self._build_child_index()
        self._parsed = True

    def _flush(self, stanza, current):
        """Commit one stanza: [Term] is stored, [Typedef] etc. are ignored,
        a missing id raises a format error."""
        if stanza != "Term":
            return
        term_id = current.get("id")
        if not term_id:
            raise ValueError("Found a [Term] stanza without an id (malformed OBO)")
        if current.get("is_obsolete"):
            return                                       # go-basic has none; defensive skip
        current["id"] = term_id
        current.setdefault("name", "")
        current.setdefault("namespace", "")
        current.setdefault("is_a", [])
        current.setdefault("relationship", [])
        current.setdefault("synonyms", [])
        self._terms[term_id] = current

    def _collect(self, current, key, value):
        """Collect one field value inside a [Term] stanza."""
        if key == "id":
            current["id"] = value.split()[0]
        elif key == "name":
            current["name"] = value
        elif key == "namespace":
            current["namespace"] = value
        elif key == "is_a":
            target = value.split("!")[0].split()
            if target:
                current.setdefault("is_a", []).append(target[0])
        elif key == "relationship":
            parts = value.split("!")[0].split()
            if len(parts) >= 2:
                current.setdefault("relationship", []).append((parts[0], parts[1]))
        elif key == "synonym":
            parsed = self._parse_synonym(value)
            if parsed is not None:
                current.setdefault("synonyms", []).append(parsed)
        elif key == "is_obsolete":
            current["is_obsolete"] = value.strip().lower() == "true"

    @staticmethod
    def _parse_synonym(value):
        """Parse a synonym field: returns (text, type or None); None on parse
        failure.

        Handles both `synonym: "text" EXACT [source]` and untyped
        `synonym: "text" [source]`; all of EXACT/RELATED/BROAD/NARROW are kept
        (required by tier 2 of A1.4).
        """
        match = SYNONYM_RE.match(value)
        if not match:
            return None
        text = re.sub(r"\\(.)", r"\1", match.group(1))   # unescape quotes etc.
        return text, match.group(2)

    def _build_child_index(self):
        """Build the parent -> child index: is_a and part_of each contribute a
        directed edge (parent first, child second)."""
        for term_id, term in self._terms.items():
            for parent in term["is_a"]:
                self._child_index.setdefault(parent, []).append((term_id, "is_a"))
            for relation, target in term["relationship"]:
                if relation == "part_of":
                    self._child_index.setdefault(target, []).append((term_id, "part_of"))

    # -- query interface ----------------------------------------------------

    def get_term(self, go_id):
        """Return the term dict by ID (id/name/namespace/is_a/relationship/
        synonyms); None when absent."""
        self._ensure_parsed()
        return self._terms.get(go_id)

    def get_namespace(self, go_id):
        """Return the namespace string of the term; empty string when absent."""
        term = self.get_term(go_id)
        return term["namespace"] if term else ""

    def iter_terms(self):
        """Yield all term dicts in ascending go_id order (deterministic
        traversal)."""
        self._ensure_parsed()
        for term_id in sorted(self._terms):
            yield self._terms[term_id]

    def get_descendants(self, go_id, relations=("is_a", "part_of")):
        """BFS downward over descendants; returns [(descendant_id, distance)].

        distance is the shortest hierarchy distance to the seed (the first BFS
        arrival is the shortest), excluding the seed itself; raises KeyError
        when go_id does not exist.
        """
        self._ensure_parsed()
        if go_id not in self._terms:
            raise KeyError("Term %s does not exist in the OBO" % go_id)
        wanted = frozenset(relations)
        visited = {go_id}
        result = []
        queue = deque(
            (child, 1) for child, relation in self._child_index.get(go_id, ())
            if relation in wanted
        )
        while queue:
            term_id, distance = queue.popleft()
            if term_id in visited:
                continue
            visited.add(term_id)
            result.append((term_id, distance))
            for child, relation in self._child_index.get(term_id, ()):
                if relation in wanted and child not in visited:
                    queue.append((child, distance + 1))
        return result

    def _ensure_parsed(self):
        if not self._parsed:
            raise RuntimeError("Call OboParser.parse() first")


# --------------------------------------------------------------------------
# Three-tier construction logic
# --------------------------------------------------------------------------

def _keep_best(records, go_id, prior, evidence, seed_root):
    """Record one entry: overwrite only on a strictly higher prior (D4: ties
    keep the first arrival)."""
    current = records.get(go_id)
    if current is None or prior > current["prior"]:
        records[go_id] = {"prior": prior, "evidence": evidence, "seed_root": seed_root}


def build_hierarchy_layer(parser, seeds):
    """Tier 1: the seeds themselves (1.00) plus is_a/part_of BFS descendants
    (0.90 / 0.80).

    Returns {go_id: {"prior","evidence","seed_root"}}; the seed_root of a
    hierarchy entry is its true ancestor (per D3).
    """
    records = {}
    for seed in seeds:
        _keep_best(records, seed, PRIOR_SEED, EVIDENCE_HIERARCHY, seed)
        for term_id, distance in parser.get_descendants(seed):
            prior = PRIOR_DIRECT if distance == 1 else PRIOR_DEEP
            _keep_best(records, term_id, prior, EVIDENCE_HIERARCHY, seed)
    return records


def _compile_keyword_matchers(keywords):
    """Compile keyword matchers: ros uses \\b word boundaries (D8), the rest
    are substring matches."""
    matchers = []
    for keyword in keywords:
        if keyword in WORD_BOUNDARY_KEYWORDS:
            matchers.append((keyword, re.compile(r"\b" + re.escape(keyword) + r"\b")))
        else:
            matchers.append((keyword, None))
    return matchers


def _keyword_hit(matcher, text):
    """Whether a single matcher hits (text must already be lower())."""
    keyword, pattern = matcher
    if pattern is not None:
        return pattern.search(text) is not None
    return keyword in text


def build_keyword_layer(parser, keywords, existing_ids, seed_root_anchor):
    """Tier 2: scan all terms, match name/synonym against the keywords, and add
    only terms not already covered by tier 1.

    Any synonym hit is recorded as obo_synonym (D6: synonym takes precedence
    over name), otherwise a name hit is recorded as keyword_match;
    prior = 0.70. seed_root_anchor is the first seed of the context (D3: a
    traceability anchor only, not a true ancestor). Returns the new records
    dict; with empty keywords (pan tags / gas) returns an empty dict (D1/D2).
    """
    new_records = {}
    if not keywords:
        return new_records
    matchers = _compile_keyword_matchers(keywords)
    for term in parser.iter_terms():
        term_id = term["id"]
        if term_id in existing_ids:
            continue
        name = term["name"].lower()
        synonyms = [text.lower() for text, _ in term["synonyms"]]
        hit_synonym = any(_keyword_hit(matcher, text)
                          for matcher in matchers for text in synonyms)
        hit_name = any(_keyword_hit(matcher, name) for matcher in matchers)
        if not (hit_synonym or hit_name):
            continue
        evidence = EVIDENCE_SYNONYM if hit_synonym else EVIDENCE_KEYWORD
        new_records[term_id] = {
            "prior": PRIOR_LAYER2,
            "evidence": evidence,
            "seed_root": seed_root_anchor,
        }
    return new_records


def build_one_context(parser, tag, seed_map, built_cache):
    """Build the full record set of a single context_tag; returns (records,
    n_seeds).

    gas (D1): the union of the entries of the four GAS_SOURCE_TAGS, with no
    keyword tier; seed_root keeps the original seed of the contributing source
    tag (the traceability anchor lands on the specific gas subtype); when the
    same go_id has multiple sources, the first in source-tag definition order
    wins (D4).
    """
    if tag == "gas":
        records = {}
        for source_tag in GAS_SOURCE_TAGS:
            source_records, _ = build_one_context(parser, source_tag, seed_map, built_cache)
            for go_id, rec in source_records.items():
                _keep_best(records, go_id, rec["prior"], rec["evidence"], rec["seed_root"])
        return records, len({rec["seed_root"] for rec in records.values()})

    seeds = seed_map[tag]
    if tag in built_cache:
        return built_cache[tag], len(seeds)
    records = build_hierarchy_layer(parser, seeds)
    keywords = None if tag in PAN_TAGS else KEYWORDS.get(tag)
    keyword_records = build_keyword_layer(parser, keywords, records.keys(), seeds[0])
    records.update(keyword_records)
    built_cache[tag] = records
    return records, len(seeds)


def audit_seed_roots(tag, records, seed_map):
    """Defensive audit (check #6): every seed_root must fall inside the seed
    set of this context.

    The valid seed set of gas = the union of the seeds of the four source tags.
    Raises RuntimeError on violation. Returns the number of valid seeds.
    """
    if tag == "gas":
        valid = {s for source in GAS_SOURCE_TAGS for s in seed_map[source]}
    else:
        valid = set(seed_map[tag])
    bad = [go_id for go_id, rec in records.items() if rec["seed_root"] not in valid]
    if bad:
        raise RuntimeError(
            "context_tag=%s has out-of-scope seed_root entries (untraceable): %s"
            % (tag, bad[:5])
        )
    return len(valid)


# --------------------------------------------------------------------------
# Output: TSV / console report / README
# --------------------------------------------------------------------------

CATEGORY_OF = {tag: category for category, tag, _ in iter_category_tags()}

# Wording required by the D7 decision
README_REPRO_SENTENCE = ("The TSV files are guaranteed to be byte-identical "
                         "(usable for CI verification); the generation timestamp "
                         "in README.md is refreshed on every run, which is an "
                         "expected difference.")


def write_tsv(out_path, tag, records):
    """Write one TSV: headerless 5 columns, utf-8 + LF endings, sorted by prior
    descending then go_id ascending.

    Generates an empty file when records is empty (A1.5 #6). Returns the sorted
    lines (for console spot checks).
    """
    ordered = sorted(records.items(), key=lambda item: (-item[1]["prior"], item[0]))
    lines = ["%s\t%.2f\t%s\t%s\t%s\n" % (go_id, rec["prior"], rec["evidence"],
                                         rec["seed_root"], tag)
             for go_id, rec in ordered]
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines(lines)
    return lines


def print_build_report(tag, n_seeds, lines, out_path):
    """Print one statistics line plus the first 3 data lines per generated file
    for manual spot checks (A1.6 / deliverable #3)."""
    counts = Counter(line.split("\t")[2] for line in lines)
    print("context_tag=%s terms=%d seeds=%d hierarchy=%d synonym=%d keyword=%d" % (
        tag, len(lines), n_seeds,
        counts.get(EVIDENCE_HIERARCHY, 0),
        counts.get(EVIDENCE_SYNONYM, 0),
        counts.get(EVIDENCE_KEYWORD, 0)))
    print("  output: %s" % out_path)
    if not lines:
        print("  head: (empty file)")
        return
    for line in lines[:3]:
        print("  head: " + line.rstrip("\n"))


def write_readme(out_path, parser, tag_stats, selected_tags):
    """Generate context_mappings/README.md (all content blocks required by
    A1.6).

    tag_stats: {tag: {"category","terms","seeds","hierarchy","synonym",
    "keyword"}}. The seed table copies the tags and seed GO IDs from A1.3;
    seed names reflect the actual names in the OBO at generation time.
    """
    ap_lines = []
    ap = ap_lines.append
    ap("# GO context mapping tables (context_mappings) -- Stage A1")
    ap("")
    ap("- Generated at: %s" % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    ap("- OBO file: `%s`" % parser.obo_path)
    ap("- OBO version: format-version=%s, data-version=%s" % (
        parser.header.get("format-version", "unknown"),
        parser.header.get("data-version", "unknown")))
    ap("- Total OBO terms: %d" % sum(1 for _ in parser.iter_terms()))
    ap("- Generation script: `scripts/build_context_mappings.py`")
    ap("- Number of context_tags generated in this run: %d" % len(selected_tags))
    ap("")
    ap("## Reproducibility")
    ap("")
    ap(README_REPRO_SENTENCE)
    ap("")
    ap("The TSV is headerless with a fixed column order: `go_id`, `prior`, "
       "`evidence`, `seed_root`, `context_tag`; utf-8 encoding, LF line "
       "endings; sorted by prior descending, then go_id ascending.")
    ap("")
    ap("## Construction logic and prior ladder")
    ap("")
    ap("| Tier | evidence | prior | Description |")
    ap("|---|---|---|---|")
    ap("| 1 | hierarchy | 1.00 | the seed term itself |")
    ap("| 1 | hierarchy | 0.90 | direct descendants of a seed (distance = 1) |")
    ap("| 1 | hierarchy | 0.80 | deeper descendants of a seed (distance >= 2) |")
    ap("| 2 | obo_synonym | 0.70 | synonym field hit (EXACT/RELATED/BROAD/NARROW all types) |")
    ap("| 2 | keyword_match | 0.70 | name field hit |")
    ap("| 3 | inferred | - | not implemented; `--infer` is a placeholder |")
    ap("")
    ap("Tier 2 matches both name and synonym (after lowercasing); when both "
       "hit, obo_synonym wins. Terms already covered by tier 1 are not added "
       "again and keep the higher tier-1 prior.")
    ap("")
    ap("## Keyword matching notes")
    ap("")
    ap("Except for ros, tier 2 uses loose substring matching; ros uses "
       "word-boundary matching (\\bros\\b) because of its false-positive risk "
       "(cross, gross, necrosis, etc.).")
    ap("")
    ap("The five pan tags abiotic_stress, biotic_stress, nutrition, hormone and "
       "chemical do hierarchy expansion only (no keywords); gas is the union of "
       "its source tags and has no keyword tier.")
    ap("")
    ap("## seed_root traceability")
    ap("")
    ap("- For hierarchy entries, seed_root is the true ancestor (the seed from "
       "which the BFS expansion started).")
    ap("- For tier-2 entries (obo_synonym / keyword_match), seed_root is the "
       "traceability anchor (the first seed of the context) and **does not "
       "represent a true ancestral relation**; use the evidence column to "
       "distinguish them in audits.")
    ap("- gas has no independent seeds: seed_root keeps the original seed of the "
       "contributing source tag (ethylene_gas / ozone / NO / H2S), so the anchor "
       "lands on the specific gas subtype.")
    ap("")
    ap("## Allowed overlaps")
    ap("")
    ap("ethylene appearing under both hormone and ethylene_gas is expected "
       "behavior; --validate lists it as an \"allowed overlap\", not a warning.")
    ap("")
    ap("## Seed table of the seven context categories")
    ap("")
    ap("| context_tag | Category | Seed GO ID | Seed name (read from the OBO at generation time) |")
    ap("|---|---|---|---|")
    for category, tag, seeds in iter_category_tags():
        if seeds is None:
            ap("| %s | %s | (no independent seeds) | Union of the entries of %s |"
               % (tag, category, ", ".join(GAS_SOURCE_TAGS)))
            continue
        for index, seed in enumerate(seeds):
            term = parser.get_term(seed)
            name = term["name"] if term else "(not found in the OBO)"
            ap("| %s | %s | %s | %s |"
               % (tag if index == 0 else "", category if index == 0 else "", seed, name))
    ap("")
    ap("Note: the biotic_stress seed GO:0098542 (defense response to other "
       "organism) is the current primary ID of GO:0009814 as written in spec "
       "A1.3 -- GO:0009814 is obsolete in the current GO release, merged in as "
       "an alt_id of GO:0098542 with unchanged semantics.")
    ap("")
    ap("## Term counts per context_tag")
    ap("")
    ap("| Category | context_tag | Seeds | hierarchy | obo_synonym | keyword_match | Total |")
    ap("|---|---|---|---|---|---|---|")
    totals = Counter()
    for tag in selected_tags:
        stats = tag_stats[tag]
        totals["hierarchy"] += stats["hierarchy"]
        totals["synonym"] += stats["synonym"]
        totals["keyword"] += stats["keyword"]
        totals["terms"] += stats["terms"]
        ap("| %s | %s | %d | %d | %d | %d | %d |" % (
            stats["category"], tag, stats["seeds"], stats["hierarchy"],
            stats["synonym"], stats["keyword"], stats["terms"]))
    ap("| **Total** | | | %d | %d | %d | %d |" % (
        totals["hierarchy"], totals["synonym"], totals["keyword"], totals["terms"]))
    ap("")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(ap_lines))


# --------------------------------------------------------------------------
# --validate mode
# --------------------------------------------------------------------------

def _collect_seed_map(parser, selected_tags):
    """Build the seed map used by this run and check seed existence and
    namespace.

    Returns (seed_map, missing, non_bp):
    - missing: seed absent from the OBO -> fatal in both modes (A1.7, exit 1);
    - non_bp: namespace other than biological_process -> warning + seed skipped
      in build mode (A1.6), counted as severe in --validate mode (A1.7).
    non_bp seeds are removed from seed_map.
    """
    seed_map = {tag: list(seeds) for tag, seeds in SEEDS_BY_TAG.items()}
    tags_needed = set(selected_tags)
    if "gas" in tags_needed:
        tags_needed.update(GAS_SOURCE_TAGS)
    missing, non_bp = [], []
    for tag in sorted(tags_needed):
        if tag not in seed_map:
            continue                     # gas has no independent seeds; its four source tags are already checked (D1)
        for seed in seed_map[tag]:
            term = parser.get_term(seed)
            if term is None:
                missing.append((tag, seed))
            elif term["namespace"] != "biological_process":
                non_bp.append((tag, seed, term["namespace"]))
    for tag, seed, _namespace in non_bp:
        seed_map[tag] = [s for s in seed_map[tag] if s != seed]
    return seed_map, missing, non_bp


def _tag_seeds(tag, seed_map):
    """Seed list of a tag; gas takes the union of the source-tag seeds (D1)."""
    if tag == "gas":
        return [s for source in GAS_SOURCE_TAGS for s in seed_map[source]]
    return seed_map[tag]


def _seed_descendant_sets(parser, seed_map):
    """Cache of the full descendant sets of all seeds, used for structural
    containment checks between two tags."""
    cache = {}
    for tag in SEEDS_BY_TAG:
        for seed in _tag_seeds(tag, seed_map):
            if seed in cache:
                continue
            if parser.get_term(seed) is None:
                cache[seed] = set()          # missing seeds are reported separately by the seed check
            else:
                cache[seed] = {d for d, _ in parser.get_descendants(seed)}
    return cache


def _seeds_related(tag_a, tag_b, seed_map, desc_cache):
    """Whether any ancestor-descendant (or identical) relation exists between
    the seeds of the two tags (the structural-containment criterion)."""
    for seed_a in _tag_seeds(tag_a, seed_map):
        for seed_b in _tag_seeds(tag_b, seed_map):
            if (seed_a == seed_b
                    or seed_a in desc_cache.get(seed_b, ())
                    or seed_b in desc_cache.get(seed_a, ())):
                return True
    return False


def run_validate(parser, selected_tags):
    """--validate mode: no files written, checks and report only (A1.6/A1.7).

    Severe problems (exit 1): missing seeds, seed namespace not BP, a tag with
    0 terms. Warnings (exit 0): unexpected term overlaps, term count < 5.
    """
    severe, warnings = [], []

    # 1) Seed existence and namespace (checklist #1)
    seed_map, missing, non_bp = _collect_seed_map(parser, selected_tags)
    if missing:
        ids = sorted({seed for _, seed in missing})
        severe.append("Seeds missing from the OBO (%d in total): %s"
                      % (len(ids), ", ".join(ids)))
    if non_bp:
        severe.append("Seed namespace is not biological_process (%d in total): "
                      % len(non_bp)
                      + ", ".join("%s(%s)" % (s, ns) for _, s, ns in non_bp))

    # Build all selected tags in memory (no files written) and run the
    # traceability audit (check #6)
    built_cache = {}
    tag_data = {}
    for tag in selected_tags:
        records, n_seeds = build_one_context(parser, tag, seed_map, built_cache)
        audit_seed_roots(tag, records, seed_map)
        tag_data[tag] = (records, n_seeds)

    # 2) Overlap check (D5 three-tier classification)
    desc_cache = _seed_descendant_sets(parser, seed_map)
    allowed_pairs, structural_pairs, unexpected_pairs = [], [], []
    for tag_a, tag_b in itertools.combinations(selected_tags, 2):
        shared = set(tag_data[tag_a][0]) & set(tag_data[tag_b][0])
        if not shared:
            continue
        if tag_a in ALLOWED_OVERLAP_TAGS and tag_b in ALLOWED_OVERLAP_TAGS:
            allowed_pairs.append((tag_a, tag_b, shared))
        elif _seeds_related(tag_a, tag_b, seed_map, desc_cache):
            structural_pairs.append((tag_a, tag_b, shared))
        else:
            unexpected_pairs.append((tag_a, tag_b, shared))
    for tag_a, tag_b, shared in unexpected_pairs:
        examples = sorted(shared)[:10]
        detail = ", ".join("%s(%s)" % (go_id, parser.get_term(go_id)["name"])
                           for go_id in examples)
        warnings.append("Unexpected overlap %s <-> %s sharing %d terms: %s"
                        % (tag_a, tag_b, len(shared), detail))

    # 3) Minimum term count (checklist #3)
    for tag in selected_tags:
        n_terms = len(tag_data[tag][0])
        if n_terms == 0:
            severe.append("context_tag=%s has 0 terms" % tag)
        elif n_terms < 5:
            warnings.append("context_tag=%s has only %d terms (below the minimum of 5)"
                            % (tag, n_terms))

    # 4) Print the report
    unexpected_tags = {t for pair in unexpected_pairs for t in pair[:2]}
    print("=" * 78)
    print("--validate report (%d context_tags selected)" % len(selected_tags))
    print("=" * 78)
    print("1) Seed check: %d missing, %d with a non-BP namespace"
          % (len(missing), len(non_bp)))
    print("")
    print("2) Per-tag statistics (tier 1 = hierarchy, tier 2 = synonym + keyword):")
    header = "%-22s %6s %10s %8s %8s %7s %7s" % (
        "context_tag", "seeds", "hierarchy", "synonym", "keyword", "total", "status")
    print("    " + header)
    print("    " + "-" * (len(header)))
    for tag in selected_tags:
        records, n_seeds = tag_data[tag]
        counts = Counter(rec["evidence"] for rec in records.values())
        status = "WARN" if (tag in unexpected_tags or len(records) < 5) else "OK"
        print("    %-22s %6d %10d %8d %8d %7d %7s" % (
            tag, n_seeds,
            counts.get(EVIDENCE_HIERARCHY, 0),
            counts.get(EVIDENCE_SYNONYM, 0),
            counts.get(EVIDENCE_KEYWORD, 0),
            len(records), status))
    print("")
    print("3) Overlap classification: %d allowed-overlap pairs, %d structural-"
          "containment pairs, %d unexpected pairs"
          % (len(allowed_pairs), len(structural_pairs), len(unexpected_pairs)))
    if allowed_pairs:
        for tag_a, tag_b, shared in allowed_pairs:
            print("   [allowed overlap] %s <-> %s: %d shared terms"
                  % (tag_a, tag_b, len(shared)))
    if structural_pairs:
        print("   [structural containment] (an ancestor-descendant relation "
              "exists between seeds; expected inclusion):")
        for tag_a, tag_b, shared in structural_pairs:
            print("   [structural containment] %s <-> %s: %d shared terms"
                  % (tag_a, tag_b, len(shared)))
    if warnings:
        print("")
        print("4) Warnings (for manual review):")
        for message in warnings:
            print("   [WARNING] %s" % message)
    print("")
    if severe:
        print("Verdict: %d severe problem(s) found, exit code 1" % len(severe))
        for message in severe:
            print("   [SEVERE] %s" % message)
        return 1
    print("Verdict: no severe problems (%d warning(s) for manual review), "
          "exit code 0" % len(warnings))
    return 0


# --------------------------------------------------------------------------
# Build-mode entry point and command line
# --------------------------------------------------------------------------

def run_build(parser, selected_tags, seed_map, out_dir):
    """Build mode: write one TSV per tag with a report, then generate
    README.md. Returns the exit code."""
    out_dir.mkdir(parents=True, exist_ok=True)
    built_cache = {}
    tag_stats = {}
    for tag in selected_tags:
        records, n_seeds = build_one_context(parser, tag, seed_map, built_cache)
        audit_seed_roots(tag, records, seed_map)
        out_path = out_dir / ("%s.tsv" % tag)
        lines = write_tsv(out_path, tag, records)
        if not lines:
            LOGGER.warning("context_tag=%s produced 0 terms; an empty file was "
                           "written (other contexts unaffected)", tag)
        print_build_report(tag, n_seeds, lines, out_path)
        counts = Counter(rec["evidence"] for rec in records.values())
        tag_stats[tag] = {
            "category": CATEGORY_OF[tag],
            "terms": len(records),
            "seeds": n_seeds,
            "hierarchy": counts.get(EVIDENCE_HIERARCHY, 0),
            "synonym": counts.get(EVIDENCE_SYNONYM, 0),
            "keyword": counts.get(EVIDENCE_KEYWORD, 0),
        }
    readme_path = out_dir / "README.md"
    write_readme(readme_path, parser, tag_stats, selected_tags)
    print("README written: %s" % readme_path)
    return 0


def resolve_selected_tags(context_args):
    """Parse --context: default all (39 tags); repeatable (definition order
    kept); raises ValueError when all is mixed with concrete tags or an
    unknown tag is given."""
    if not context_args:
        return list(ALL_TAGS)
    if "all" in context_args:
        if len(context_args) > 1:
            raise ValueError("--context all cannot be combined with concrete tags")
        return list(ALL_TAGS)
    unknown = [tag for tag in context_args if tag not in ALL_TAGS]
    if unknown:
        raise ValueError("Unknown context_tag: %s (available: %s)"
                         % (", ".join(unknown), " ".join(ALL_TAGS)))
    return [tag for tag in ALL_TAGS if tag in set(context_args)]


def parse_args(argv=None):
    """Command-line argument definitions (A1.6)."""
    parser = argparse.ArgumentParser(
        prog="build_context_mappings.py",
        description="Build the seven-category context GO mapping tables from "
                    "go-basic.obo (Stage A1)",
    )
    parser.add_argument("--obo", default=None,
                        help="OBO file path (default: auto-locate the bundled "
                             "src/go_enrich/data/go-basic.obo)")
    parser.add_argument("--output-dir", default="context_mappings",
                        help="Output directory (default: context_mappings/)")
    parser.add_argument("--context", action="append", default=None,
                        help="Build only the given tags, repeatable; default: all")
    parser.add_argument("--validate", action="store_true",
                        help="Validation mode: no files written, checks and a "
                             "report only")
    parser.add_argument("--infer", action="store_true",
                        help="Tier-3 inference placeholder (not implemented in "
                             "this version; prints a WARNING only)")
    parser.add_argument("--verbose", action="store_true",
                        help="Enable DEBUG-level logging")
    return parser.parse_args(argv)


def main(argv=None):
    """Entry point: returns the process exit code (0 ok / 1 error, 2 for
    argparse usage errors)."""
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s %(message)s",
    )
    if args.infer:
        # Tier-3 placeholder (A1.4: the flag is parsed but not implemented, and
        # execution is not interrupted)
        LOGGER.warning("WARNING: inference layer not implemented in this version")

    try:
        selected_tags = resolve_selected_tags(args.context)
    except ValueError as exc:
        LOGGER.error("%s", exc)
        return 1

    obo_path = Path(args.obo) if args.obo else get_default_obo_path()
    if not obo_path.exists():
        LOGGER.error("OBO file not found: %s (use --obo to specify a path)", obo_path)
        return 1
    parser = OboParser(obo_path)
    try:
        parser.parse()
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        LOGGER.error("OBO file missing or malformed: %s", exc)
        return 1
    LOGGER.info("OBO version: format-version=%s, data-version=%s, terms=%d",
                parser.header.get("format-version", "unknown"),
                parser.header.get("data-version", "unknown"),
                sum(1 for _ in parser.iter_terms()))

    seed_map, missing, non_bp = _collect_seed_map(parser, selected_tags)
    if missing:
        ids = sorted({seed for _, seed in missing})
        LOGGER.error("The following seed GO IDs are missing from the OBO "
                     "(%d in total): %s", len(ids), ", ".join(ids))
        return 1
    for tag, seed, namespace in non_bp:
        LOGGER.warning("Seed %s (%s) has namespace %s, not biological_process; "
                       "skipping this seed in this build", seed, tag, namespace)

    if args.validate:
        return run_validate(parser, selected_tags)
    return run_build(parser, selected_tags, seed_map, Path(args.output_dir))


if __name__ == "__main__":
    sys.exit(main())
