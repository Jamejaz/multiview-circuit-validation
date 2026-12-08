# Session S1: hardware results

References: 26; alpha = 0.01

## RQ5.1 Missed changes (mutants)

| Operator | n | ideal changed | detected if changed | detected if identical |
|---|---|---|---|---|
| gate_deletion_1q | 95 | 78 | 75/78 | 3/14 |
| gate_deletion_2q | 97 | 70 | 66/70 | 14/22 |
| gate_insertion | 130 | 83 | 82/83 | 9/47 |
| gate_reorder | 116 | 85 | 83/85 | 14/29 |
| gate_substitution | 111 | 99 | 96/99 | 1/11 |
| qubit_swap | 96 | 44 | 44/44 | 46/48 |
| trojan_H | 130 | 129 | 126/129 | 1/1 |
| trojan_NOT | 130 | 91 | 91/91 | 16/38 |

Missed by SIS and CISS, ideal output changed: detected 133/138, CI [0.8916666666666667, 1.0]

## Device and noise floor per reference

| Reference | native CZ | tau | max LOO | hardware vs ideal JSD |
|---|---|---|---|---|
| adder_n4 | 10 | 0.0402 | 0.0329 | 0.377 |
| basis_change_n3 | 10 | 0.0309 | 0.0294 | 0.393 |
| basis_test_n4 | 46 | 0.0393 | 0.0336 | 0.590 |
| bell_n4 | 7 | 0.0394 | 0.0319 | 0.136 |
| cat_state_n4 | 3 | 0.0399 | 0.0313 | 0.311 |
| deutsch_n2 | 1 | 0.0252 | 0.0252 | 0.180 |
| dnn_n2 | 42 | 0.0226 | 0.0222 | 0.239 |
| error_correctiond3_n5 | 55 | 0.0544 | 0.0544 | 0.584 |
| fredkin_n3 | 14 | 0.0315 | 0.0244 | 0.634 |
| grover_n2 | 2 | 0.0237 | 0.0196 | 0.240 |
| hs4_n4 | 4 | 0.0397 | 0.0322 | 0.378 |
| iswap_n2 | 2 | 0.0243 | 0.0145 | 0.235 |
| linearsolver_n3 | 4 | 0.0357 | 0.0357 | 0.261 |
| lpn_n5 | 2 | 0.0500 | 0.0470 | 0.261 |
| pea_n5 | 57 | 0.0518 | 0.0479 | 0.934 |
| qaoa_n3 | 9 | 0.0316 | 0.0316 | 0.152 |
| qec_en_n5 | 10 | 0.0519 | 0.0475 | 0.444 |
| qft_n4 | 21 | 0.0398 | 0.0308 | 0.085 |
| qrng_n4 | 0 | 0.0391 | 0.0328 | 0.061 |
| quantumwalks_n2 | 3 | 0.0247 | 0.0182 | 0.236 |
| simon_n6 | 23 | 0.0713 | 0.0670 | 0.527 |
| teleportation_n3 | 2 | 0.0308 | 0.0227 | 0.062 |
| toffoli_n3 | 9 | 0.0307 | 0.0243 | 0.592 |
| variational_n4 | 16 | 0.0392 | 0.0307 | 0.518 |
| vqe_n4 | 9 | 0.0401 | 0.0325 | 0.204 |
| wstate_n3 | 15 | 0.0313 | 0.0235 | 0.616 |

## RQ5.2 Exactly equivalent circuits

| Control | n | detected | 95% CI | mean extra native 2q | mean extra native 1q |
|---|---|---|---|---|---|
| CX_CX_identity | 78 | 56/78 | [0.59, 0.821] | 3.8 | 11.5 |
| HH_identity | 78 | 11/78 | [0.077, 0.218] | 0.0 | 4.0 |
| SWAP_SWAP_identity | 78 | 69/78 | [0.782, 0.962] | 7.4 | 14.8 |
| S_Sdg_identity | 78 | 12/78 | [0.077, 0.231] | 0.0 | 6.0 |
| XX_identity | 78 | 5/78 | [0.013, 0.141] | 0.0 | 2.0 |

Mutants with identical ideal output: detected 104/210

## RQ5.3 Association with hardware deviation (JSD)

| Predictor | n | Spearman | within-ref mean | partial (given ideal dev.) | AUC among ideal-identical |
|---|---|---|---|---|---|
| ideal_dev | 1295 | 0.825 | 0.840 | nan | 0.500 |
| d2q | 1295 | -0.105 | -0.073 | 0.274 | 0.782 |
| d1q | 1295 | -0.344 | -0.319 | 0.116 | 0.736 |
| SIS | 1295 | -0.214 | -0.318 | 0.073 | 0.578 |
| CISS | 1295 | -0.219 | -0.250 | -0.018 | 0.513 |
| GSS | 1295 | -0.203 | -0.309 | 0.083 | 0.589 |
| EJS | 1295 | 0.053 | 0.096 | 0.296 | 0.620 |
| GES | 1295 | -0.156 | -0.405 | 0.036 | 0.484 |
| GED | 905 | 0.120 | -0.033 | 0.096 | 0.513 |
