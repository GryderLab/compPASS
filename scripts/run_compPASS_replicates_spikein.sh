#!/bin/bash
# compPASS v2.0: spike-in replicate mode is now part of run_compPASS_replicates.sh (set SPIKE_COUNTS).
# Kept for compatibility with v1.0 revision scripts: SPIKE_COUNTS=spike.tsv bash run_compPASS_replicates_spikein.sh -s samples.tsv ...
exec bash "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/run_compPASS_replicates.sh" "$@"
