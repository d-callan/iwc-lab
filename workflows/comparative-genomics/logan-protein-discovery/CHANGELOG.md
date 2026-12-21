# Changelog

## [0.1] - 2026-12-21

Initial release of the protein-centric Logan discovery workflows: an end-to-end
workflow wrapping Logan Protein Search plus postprocessing, and a CI-tested
postprocessing workflow starting from existing search outputs. Postprocessing
filters MMseqs2 alignments (user-editable awk program), parses Prodigal-derived
hit headers, joins alignment statistics with hit metadata, clusters candidates
with CD-HIT, builds a MAFFT/FastTree phylogeny of seeds plus cluster
representatives, verifies domains with hmmscan, and emits deduplicated SRA
accession and ORF identifier lists for nucleotide-level follow-up.
