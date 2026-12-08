"""Template. Connect ONLY the original paper's scorer implementation.

Do not replace the official metrics with newly written approximations.
Once connected, score_pair must return exactly:
{"SIS":..., "CISS":..., "GSS":..., "EJS":..., "GES":..., "GED":...}
where each value is a float in [0,1].
"""


def score_pair(reference_circuit, candidate_circuit):
    raise NotImplementedError(
        "Connect and validate the published implementations of SIS, CISS, GSS, EJS, GES, and GED "
        "from the manuscript's actual replication repository."
    )
