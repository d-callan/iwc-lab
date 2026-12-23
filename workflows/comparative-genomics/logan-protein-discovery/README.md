# Logan Protein Discovery

Protein-centric discovery of distant homologs across the [Logan](https://github.com/IndexThePlanet/Logan) planetary assemblies, turning raw Logan Protein Search outputs into a filtered, annotated candidate protein set for hypothesis generation.

## Workflows

- **`logan-protein-discovery.gxwf.yml`** — end-to-end: Logan Protein Search plus postprocessing in one invocation. Requires a Galaxy server hosting the Logan Protein Search tool and its large managed database (currently usegalaxy.eu). **Not CI-tested** because the database is a multi-terabyte managed resource; validate live before relying on it.
- **`logan-protein-postprocess.gxwf.yml`** — postprocessing only, starting from existing Logan Protein Search outputs. CI-tested with small synthetic fixtures in `test-data/`. Use this when you already ran the search (possibly with non-default parameters) and want the postprocessing steps as a reusable unit.

Most steps use existing Galaxy tools (Galaxy Text Processing awk/join/cat, seqkit, CD-HIT, MAFFT, FastTree, HMMER, DIAMOND). One step — the interactive tree rendering — uses `tree_annotator`, a small custom tool in `tools/tree_annotator/` that is **not yet published to the ToolShed**. To run the full workflow, install that tool into your Galaxy instance (or run everything up to it and render locally with `tree_annotator.py`, which is dependency-free Python). Upstreaming to tools-iwc-lab is planned (test fixtures and .shed.yml already included).

## Inputs

- **Query proteins** (`fasta` list collection): seed protein sequences, **one sequence per collection element**, e.g. an enzyme or defense-system effector. The Logan Protein Search tool accepts exactly one query sequence per run, so the workflow maps one search per element and keeps all downstream analysis per-seed (seeds from different families should never share one phylogeny). Each seed is also included in its own phylogeny so novel Logan clades can be placed relative to it.
- **Logan database** (`text`, end-to-end workflow only): database choice offered by the Logan Protein Search tool (e.g. `2026-12-nonhuman-db-flat`).
- **HMM profiles** (`hmm3`): HMMER3 profile library for domain annotation and domain-architecture novelty assessment — e.g. Pfam-A or a family-relevant subset. A single multi-profile library covering all seeds is used, which also removes any need to pair per-seed profiles with collection elements. Pressed automatically by the hmmscan wrapper.
- **Reference proteins** (`fasta`): reference protein set for novelty classification, e.g. UniProtKB/Swiss-Prot or a family-relevant subset. A DIAMOND database is built inside the workflow; cluster representatives are searched against it and each candidate is classified by best-hit identity. Novelty is a database-membership statement indexed by the reference you supply — pick it deliberately and record its version/date.
- **MMseqs2 filter program** (`text`): awk program filtering the MMseqs2 alignment table; edit the numeric thresholds to tune the search window. Default keeps 0.2 <= fident <= 0.95, alnlen >= 100, evalue <= 1e-5.
- Postprocess workflow additionally takes the three Logan Protein Search outputs directly:
  - **Diversified hits**: list collection of `PLM_similar_proteins.tsv` (query, hit header, sequence, cosine distance), one element per seed
  - **Matched proteins**: list collection of `aligned_proteins.fasta`, one element per seed
  - **MMseqs2 alignments**: list collection of `aligned_proteins.mmseqs2` produced with MMseqs2 output format *BLAST tabular, with column headers* (outfmt 4), one element per seed
  - All collections must have the same element order so per-seed inputs align.

## Outputs

- **Master discovery table**: inner join of filtered MMseqs2 alignment statistics with hit metadata parsed from the Prodigal-derived headers — ORF id, seed, identity/alignment/evalue stats, plus `sra_accession`, `contig_id`, start/end coordinates, strand, completeness, cosine distance, and amino acid sequence.
- **Filtered proteins** / **Representative proteins** / **Cluster report**: matched proteins passing all filters, CD-HIT cluster representatives (90% identity), and cluster membership.
- **Homolog alignment** and **Homolog phylogeny**: MAFFT alignment and FastTree phylogeny of seeds plus cluster representatives.
- **HMMER domain hits** / **HMMER Pfam table**: hmmscan domain annotation of seeds plus cluster representatives against the HMM library.
- **Reference search results**: DIAMOND best-hit table of cluster representatives against the reference proteins.
- **Annotated candidate table**: the primary hypothesis-generation output — per-candidate identity statistics, SRA accession, Pfam domain list, novel-domain flags (domains absent from the seed), best reference hit, and novelty classification (`in-reference` / `known-family-variant` / `distant-reference-match` / `no-reference-hit`).
- **Interactive annotated tree**: self-contained HTML rendering of each per-seed phylogeny. Tip colour is switchable between identity to seed, reference novelty class, and domain novelty; hovering shows the full annotation.
- **Candidate SRA accessions** / **Candidate ORF identifiers**: deduplicated accession and ORF lists ready for nucleotide-level follow-up (e.g. kmindex, LexicMap, or [disassembler](https://github.com/nekrut/disassembler) in a future workflow version).

## Filtering logic

1. **MMseqs2 statistics filter** (user-editable awk program): default identity window 0.2–0.95 deliberately excludes trivial near-self hits (>0.95) and noise-level matches (<0.2).
2. **Completeness filter** (fixed in the `parse_plm` awk program): only complete ORFs (`partial=00` in the Prodigal header) are kept, because partial ORFs truncated at contig edges give misleading alignment/tree/domain interpretation. To include partial ORFs, edit the awk `code` parameter of the `parse_plm` step when configuring the workflow.
3. **Inner join**: only ORFs present in both the filtered alignments and the parsed hit metadata survive.

ORF identifiers have the form `<SRA accession>_<contig>_<orf index>`; the accession is the first underscore-delimited token, so contig ids containing underscores are handled correctly.

## Notes

- The MMseqs2 output format is fixed to outfmt 4 in the end-to-end workflow because the postprocessing expects that exact column layout.
- `cosine_distance` in the master table is the embedding-search distance and can be compared with the MMseqs2 identity to spot alignment-sensitive embedding hits (distant by alignment but close in embedding space or vice versa).
- The end-to-end and postprocess workflows intentionally duplicate the postprocessing steps rather than nesting a subworkflow, keeping both files self-contained for deployment.

## Planned extensions (v0.2)

- Fetch nucleotide contigs for candidate ORFs from the Logan assemblies and wire population-level haplotype reconstruction with disassembler.
- Optional SRA/ENA run metadata enrichment of the accession list.

## Canonical input data

The workflow takes two reference inputs that must come from canonical sources,
never hand-built. Helper scripts in `scripts/` fetch them:

**HMM profiles** — the full Pfam-A library:
```
bash scripts/fetch_pfam.sh /path/to/pfam_dir
```
Downloads `Pfam-A.hmm.gz` from the EBI Pfam FTP (current release),
decompresses, and runs `hmmpress` (required before hmmscan). Upload
`Pfam-A.hmm` to Galaxy with datatype `hmm`. Source: EBI Pfam,
https://www.ebi.ac.uk/interpro/entry/pfam/ — cite the Pfam paper
(Mistry et al., NAR 2021, doi:10.1093/nar/gkaa913).

**Reference proteins** — a UniProtKB query result per protein family:
```
python3 scripts/fetch_reference.py \
    --query '(protein_name:cas12a) OR (gene:cas12a) OR (protein_name:cpf1)' \
    --out cas12a_reference.fasta
```
The query is verbatim UniProtKB search syntax (develop it at uniprot.org).
This fasta IS the novelty boundary: candidates are classified by identity to
their best hit in this set, so the query is a scientific decision — too narrow
(e.g. reviewed-only) inflates apparent novelty; too broad deflates it.
Verified example yields (2026-12): cas12a/cpf1 name+gene query = 73 entries;
PETase hydrolase name query = 469 entries. Source: UniProtKB REST API —
cite The UniProt Consortium (NAR 2025, doi:10.1093/nar/gkae1010).

Current limitation: one shared reference fasta serves all seeds in a run.
Per-seed reference inputs are conceptually cleaner for multi-family runs.

### Choosing the query: `uniprot_reference_builder`

Because the query *is* a scientific decision, `tools/uniprot_reference_builder/`
contains a Galaxy tool that makes it explicit and auditable. Given one seed
protein it:

1. has an LLM (optional, bring-your-own credentials) **propose** candidate
   UniProt queries of varying breadth — the LLM never decides anything;
2. applies **deterministic gates** (no model): non-empty result set, under
   10,000 entries, and the seed's own UniProt entry must be inside the result
   set (checked exactly with a conjunctive accession query);
3. has a SystemOne decision-model judge (`jev` dialect, optional) **score the
   survivors** against sampled evidence and pick the winner — or refuse all.

Without credentials the tool degrades to gates-only mode with header-derived
heuristic candidates; the report records that no judge was involved. If every
candidate fails gates or the judge rejects all of them, the tool *refuses*
(nonzero exit) rather than emit a bad reference — a wrong novelty boundary is
worse than no answer. The tabular decision report (every candidate, entry
counts, gate outcomes, judge verdicts, winner) is the citable provenance
artifact.

Validated gates-only yields (2026-12): Cas12a seed → 28 entries; PETase seed →
469 entries (matching the manual query above). Like `tree_annotator`, this tool
is local to this repo pending upstreaming to tools-iwc-lab.
