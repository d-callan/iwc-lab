# Logan Protein Discovery

Protein-centric discovery of distant homologs across the [Logan](https://github.com/IndexThePlanet/Logan) planetary assemblies, turning raw Logan Protein Search outputs into a filtered, annotated candidate protein set for hypothesis generation.

## Workflows

- **`logan-protein-discovery.gxwf.yml`** — end-to-end: Logan Protein Search plus postprocessing in one invocation. Requires a Galaxy server hosting the Logan Protein Search tool and its large managed database (currently usegalaxy.eu). **Not CI-tested** because the database is a multi-terabyte managed resource; validate live before relying on it.
- **`logan-protein-postprocess.gxwf.yml`** — postprocessing only, starting from existing Logan Protein Search outputs. CI-tested with small synthetic fixtures in `test-data/`. Use this when you already ran the search (possibly with non-default parameters) and want the postprocessing steps as a reusable unit.

Both workflows use only existing Galaxy tools (Galaxy Text Processing awk/join/cat, seqkit, CD-HIT, MAFFT, FastTree, HMMER); no custom tool wrappers are required.

## Inputs

- **Query proteins** (`fasta`): seed protein sequence(s), e.g. an enzyme or defense-system effector. Also included in the final phylogeny so novel Logan clades can be placed relative to the seeds.
- **Logan database** (`text`, end-to-end workflow only): database choice offered by the Logan Protein Search tool (e.g. `2026-12-nonhuman-db-flat`).
- **HMM profiles** (`hmm3`): HMMER3 profiles for domain verification, e.g. a Pfam family or a concatenated family set. Pressed automatically by the hmmscan wrapper.
- **MMseqs2 filter program** (`text`): awk program filtering the MMseqs2 alignment table; edit the numeric thresholds to tune the search window. Default keeps 0.2 <= fident <= 0.95, alnlen >= 100, evalue <= 1e-5.
- Postprocess workflow additionally takes the three Logan Protein Search outputs directly:
  - **Diversified hits**: `PLM_similar_proteins.tsv` (query, hit header, sequence, cosine distance)
  - **Matched proteins**: `aligned_proteins.fasta`
  - **MMseqs2 alignments**: `aligned_proteins.mmseqs2` produced with MMseqs2 output format *BLAST tabular, with column headers* (outfmt 4)

## Outputs

- **Master discovery table**: inner join of filtered MMseqs2 alignment statistics with hit metadata parsed from the Prodigal-derived headers — ORF id, seed, identity/alignment/evalue stats, plus `sra_accession`, `contig_id`, start/end coordinates, strand, completeness, cosine distance, and amino acid sequence.
- **Filtered proteins** / **Representative proteins** / **Cluster report**: matched proteins passing all filters, CD-HIT cluster representatives (90% identity), and cluster membership.
- **Homolog alignment** and **Homolog phylogeny**: MAFFT alignment and FastTree phylogeny of seeds plus cluster representatives.
- **HMMER domain hits** / **HMMER Pfam table**: hmmscan verification of conserved domains on the filtered candidates.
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
