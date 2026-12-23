#!/usr/bin/env bash
# Fetch Pfam-A and prepare it for hmmscan (workflow input "HMM profiles").
#
# Source:  EBI Pfam FTP (current release), Pfam-A.hmm.gz
# Format:  HMMER3 HMM library (hmmpress binary format after step 3)
# Transforms applied (all documented here, none elsewhere):
#   - decompress
#   - hmmpress (builds the .h3{fmmp} binary aux files hmmscan requires)
# No content filtering: the full library is used so domain calls are
# comprehensive; hmmscan runtime is minutes for a few thousand queries.
#
# Usage: bash fetch_pfam.sh [output_dir]     (default: cwd)
set -euo pipefail
OUTDIR="${1:-.}"
mkdir -p "$OUTDIR"
cd "$OUTDIR"

URL="https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"
echo "downloading $URL (~1 GB compressed) ..."
curl -L --retry 3 -o Pfam-A.hmm.gz "$URL"
echo "decompressing ..."
gunzip -f Pfam-A.hmm.gz
echo "hmmpress ..."
hmmpress Pfam-A.hmm
echo "done: $OUTDIR/Pfam-A.hmm (+ .h3f/.h3i/.h3m/.h3p)"
echo "upload Pfam-A.hmm to Galaxy as datatype 'hmm' and use it as the workflow's HMM profiles input"
