# Changelog

## [0.2] - 2026-12-22

Multi-seed and novelty-assessment release:

- Inputs are now **list collections**, one seed per element, matching the Logan
  Protein Search tool's one-sequence-per-run constraint. All downstream steps
  map per seed; seeds from different families no longer share a single
  alignment or phylogeny.
- HMM profiles input is now a **single multi-profile HMM library** (e.g. Pfam-A
  subset), removing the per-seed profile pairing problem and enabling
  domain-architecture novelty assessment.
- New **reference novelty classification**: cluster representatives are searched
  against a user-supplied reference protein set (e.g. UniProt) with DIAMOND;
  candidates are classified `in-reference` / `known-family-variant` /
  `distant-reference-match` / `no-reference-hit` by best-hit identity.
- New **annotated candidate table** output: per-candidate identity statistics,
  Pfam domain list, novel-domain flags (domains absent from the seed's own
  complement), best reference hit, and novelty class.
- New **interactive annotated tree** output: self-contained HTML rendering of
  each per-seed phylogeny, tip colour switchable between identity to seed,
  reference novelty, and domain novelty. Rendered by the custom `tree_annotator`
  tool (`tools/tree_annotator/`), which is not yet published to the ToolShed;
  upstreaming to tools-iuc is planned.
- hmmscan now scans seeds plus cluster representatives so candidate domain
  complements can be compared against the seed's own domains.
- Fixed: YAML boolean pitfall in the DIAMOND makedb tool state (`tax_select`
  must be the string "no", not a bare `no` which parses as boolean false and
  crashes server-side workflow import).

## [0.1] - 2026-12-21

Initial release of the protein-centric Logan discovery workflows: an end-to-end
workflow wrapping Logan Protein Search plus postprocessing, and a CI-tested
postprocessing workflow starting from existing search outputs. Postprocessing
filters MMseqs2 alignments (user-editable awk program), parses Prodigal-derived
hit headers, joins alignment statistics with hit metadata, clusters candidates
with CD-HIT, builds a MAFFT/FastTree phylogeny of seeds plus cluster
representatives, verifies domains with hmmscan, and emits deduplicated SRA
accession and ORF identifier lists for nucleotide-level follow-up.

### Validation-driven fixes (planemo end-to-end test passing)

- Replaced multi-input concatenation (`tp_cat`) with Galaxy's built-in `cat1`
  tool (input1 plus input2 nested in the queries repeat): multi-input data
  parameters REDUCE list collections into one merged file, which mixed both
  seeds into a single alignment/tree. cat1's two separate single inputs
  zip-map same-length collections element-wise, verified end-to-end by
  planemo test.
- DIAMOND `fields` is a multiple-select parameter and must be given as a YAML
  list; a comma-separated string was silently ignored, causing default field
  order and mis-parsed percent identity downstream (novelty misclassification).
- Domain-table awk extraction now splits `$0` explicitly instead of relying on
  field positions: the awk wrapper defaults to tab FS while hmmscan domtblout
  is space-delimited, which silently produced empty output.
- Discovered upstream bug in the iuc FASTTREE wrapper: its version command runs
  bare `FastTree`, which reads stdin and hangs forever when the job runner
  leaves stdin as an open pipe. Fixed in the tools-iuc checkout
  (`FastTree < /dev/null ...`).

