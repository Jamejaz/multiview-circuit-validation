#!/usr/bin/env bash
# Fetch the Muskit repository at the commit used in the study (needed only for step 08, multiview_analysis/08_muskit_external).
set -euo pipefail
cd "$(dirname "$0")"
if [ ! -d muskit ]; then git clone https://github.com/Simula-COMPLEX/muskit.git muskit; fi
cd muskit && git checkout 5e697b4
echo "Muskit ready at external/muskit (Experimental Data/ contains the four programs)."
