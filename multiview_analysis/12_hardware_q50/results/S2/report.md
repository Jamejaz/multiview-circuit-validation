# Session S2: hardware results

References: 26; alpha = 0.01

## RQ5.1 Missed changes (mutants)

| Operator | n | ideal changed | detected if changed | detected if identical |
|---|---|---|---|---|
| gate_deletion_1q | 95 | 78 | 74/78 | 4/14 |
| gate_deletion_2q | 97 | 70 | 66/70 | 13/22 |
| gate_insertion | 130 | 83 | 82/83 | 5/47 |
| gate_reorder | 116 | 85 | 83/85 | 16/29 |
| gate_substitution | 111 | 99 | 98/99 | 1/11 |
| qubit_swap | 96 | 44 | 43/44 | 47/48 |
| trojan_H | 130 | 129 | 126/129 | 1/1 |
| trojan_NOT | 130 | 91 | 91/91 | 14/38 |

Missed by SIS and CISS, ideal output changed: detected 134/138, CI [0.9173381542699725, 1.0]

## Device and noise floor per reference

| Reference | native CZ | tau | max LOO | hardware vs ideal JSD |
|---|---|---|---|---|
| adder_n4 | 10 | 0.0400 | 0.0375 | 0.401 |
| basis_change_n3 | 10 | 0.0300 | 0.0280 | 0.442 |
| basis_test_n4 | 46 | 0.0391 | 0.0303 | 0.553 |
| bell_n4 | 7 | 0.0399 | 0.0342 | 0.133 |
| cat_state_n4 | 3 | 0.0411 | 0.0374 | 0.318 |
| deutsch_n2 | 1 | 0.0239 | 0.0174 | 0.184 |
| dnn_n2 | 42 | 0.0244 | 0.0181 | 0.244 |
| error_correctiond3_n5 | 55 | 0.0517 | 0.0446 | 0.582 |
| fredkin_n3 | 14 | 0.0302 | 0.0250 | 0.618 |
| grover_n2 | 2 | 0.0233 | 0.0229 | 0.242 |
| hs4_n4 | 4 | 0.0409 | 0.0340 | 0.375 |
| iswap_n2 | 2 | 0.0245 | 0.0130 | 0.233 |
| linearsolver_n3 | 4 | 0.0300 | 0.0234 | 0.279 |
| lpn_n5 | 2 | 0.0491 | 0.0459 | 0.273 |
| pea_n5 | 57 | 0.0508 | 0.0474 | 0.895 |
| qaoa_n3 | 9 | 0.0310 | 0.0232 | 0.171 |
| qec_en_n5 | 10 | 0.0513 | 0.0478 | 0.466 |
| qft_n4 | 21 | 0.0386 | 0.0317 | 0.162 |
| qrng_n4 | 0 | 0.0404 | 0.0389 | 0.057 |
| quantumwalks_n2 | 3 | 0.0251 | 0.0161 | 0.236 |
| simon_n6 | 23 | 0.0722 | 0.0629 | 0.500 |
| teleportation_n3 | 2 | 0.0308 | 0.0288 | 0.073 |
| toffoli_n3 | 9 | 0.0311 | 0.0238 | 0.566 |
| variational_n4 | 16 | 0.0398 | 0.0336 | 0.545 |
| vqe_n4 | 9 | 0.0402 | 0.0340 | 0.213 |
| wstate_n3 | 15 | 0.0302 | 0.0248 | 0.598 |

## RQ5.2 Exactly equivalent circuits

| Control | n | detected | 95% CI | mean extra native 2q | mean extra native 1q |
|---|---|---|---|---|---|
| CX_CX_identity | 78 | 64/78 | [0.705, 0.923] | 3.8 | 11.7 |
| HH_identity | 78 | 7/78 | [0.038, 0.154] | 0.0 | 4.0 |
| SWAP_SWAP_identity | 78 | 70/78 | [0.821, 0.962] | 7.6 | 15.2 |
| S_Sdg_identity | 78 | 11/78 | [0.064, 0.218] | 0.0 | 6.0 |
| XX_identity | 78 | 10/78 | [0.064, 0.205] | 0.0 | 2.0 |

Mutants with identical ideal output: detected 101/210

## RQ5.3 Association with hardware deviation (JSD)

| Predictor | n | Spearman | within-ref mean | partial (given ideal dev.) | AUC among ideal-identical |
|---|---|---|---|---|---|
| ideal_dev | 1295 | 0.831 | 0.834 | nan | 0.500 |
| d2q | 1295 | -0.095 | -0.060 | 0.299 | 0.800 |
| d1q | 1295 | -0.338 | -0.317 | 0.130 | 0.748 |
| SIS | 1295 | -0.200 | -0.310 | 0.103 | 0.612 |
| CISS | 1295 | -0.207 | -0.237 | 0.006 | 0.548 |
| GSS | 1295 | -0.191 | -0.300 | 0.112 | 0.623 |
| EJS | 1295 | 0.055 | 0.108 | 0.306 | 0.637 |
| GES | 1295 | -0.130 | -0.398 | 0.087 | 0.526 |
| GED | 905 | 0.123 | -0.033 | 0.103 | 0.476 |
