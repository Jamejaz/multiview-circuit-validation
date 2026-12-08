"""Repository-relative locations used by every analysis script."""
from pathlib import Path
REPO = Path(__file__).resolve().parent
ANALYSIS = REPO / "multiview_analysis"           # multi-view analysis: scripts and outputs, one folder per step
DATA = REPO / "data"                            # QASMBench reference circuits and stored study results
ORIG = REPO / "study_results"                   # result files produced by study_code (read-only inputs)
SRC_ORIG = REPO / "study_code"                  # code of the primary experiment (generator, metrics, baselines)
EXTERNAL = REPO / "external"                    # third-party repositories fetched by external/fetch_external.sh
