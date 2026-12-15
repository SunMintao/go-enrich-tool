# Built-in Context Tags (39) and the Prior Ladder

The 39 context mapping tables ship with the package in
`src/go_enrich/data/context_mappings/{tag}.tsv` (headerless, 5 columns:
`go_id`, `prior`, `evidence`, `seed_root`, `context_tag`; utf-8 + LF, sorted by
prior descending then go_id ascending - byte-identical across rebuilds).
Regenerate or validate with
`python scripts/build_context_mappings.py [--validate]` from go-basic.obo
(data-version releases/2026-05-19).

## Prior ladder

| Tier | evidence | prior | Rule |
|---|---|---|---|
| 1 | `hierarchy` | 1.00 | the seed term itself |
| 1 | `hierarchy` | 0.90 | direct descendant of a seed (is_a/part_of distance 1) |
| 1 | `hierarchy` | 0.80 | deeper descendant (distance >= 2) |
| 2 | `obo_synonym` | 0.70 | synonym field hit (EXACT/RELATED/BROAD/NARROW) |
| 2 | `keyword_match` | 0.70 | name field hit (lowercase substring; `ros` uses word boundaries) |
| 3 | `inferred` | - | placeholder, not implemented |

For tier-2 entries, `seed_root` is a traceability anchor (the first seed of the
context), not a true ancestor; for tier-1 entries it is the real seed the BFS
started from. The `gas` tag has no independent seeds - it is the union of the
ethylene_gas / ozone / NO / H2S tables, and `seed_root` keeps the contributing
gas subtype.

## The seven categories and their tags

**Abiotic stress (7):** `cold`, `heat`, `drought`, `salt`, `osmotic`,
`oxidative`, `abiotic_stress`

**Biotic stress (4):** `defense`, `fungus`, `bacterium`, `biotic_stress`
(seeds include GO:0098542, the current primary ID of the obsolete GO:0009814)

**Nutrition (7):** `nitrogen`, `phosphate`, `iron`, `potassium`, `magnesium`,
`sulfur`, `nutrition`

**Hormone (9):** `auxin`, `cytokinin`, `ABA`, `GA`, `BR`, `SA`, `JA`,
`ethylene`, `hormone`

**Light treatment (4):** `photomorphogenesis`, `blue_light`, `red_light`,
`light`

**Chemical treatment (3):** `xenobiotic`, `toxic`, `chemical`

**Gas treatment (5):** `ethylene_gas`, `ozone`, `NO`, `H2S`, `gas` (union tag)

## Usage rules

- `enrich --context` takes one or more tags separated by commas;
  `compare --contexts GROUP=tag1,tag2` assigns tags per group.
- Multi-tag merge: per term the prior is the maximum across the merged tables;
  evidence/seed_root follow the entry with the highest prior; `Context_Tag`
  stores the comma-joined tag list (e.g. `cold,phosphate`).
- Five pan tags (`abiotic_stress`, `biotic_stress`, `nutrition`, `hormone`,
  `chemical`) do hierarchy expansion only (no keyword tier); `gas` is built
  from its source tags only.
- Allowed overlap (never a warning in `--validate`): pairwise overlaps among
  `ethylene`, `ethylene_gas`, `hormone`.
- Example sizes: `phosphate` covers 1,301 terms; most single-tag tables cover
  tens to thousands of terms depending on the ontology subtree.
