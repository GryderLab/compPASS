#!/bin/bash
# compPASS test: L3.6pl DMSO vs enitociclib Pol II ChIP-seq, reads on chr19:1-20 Mb (GSE271732, replicate 1, read 1)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export COMPASS_DATASOURCE="$HERE/data"
export COMPASS_OUTPUTDIR="$HERE/output"
mkdir -p "$COMPASS_OUTPUTDIR"
bash "$HERE/../scripts/run_compPASS_pipeline.sh" -A DMSO_chr19 -B CDK9i_chr19 -n DMSO,CDK9i -o test_run -p F
