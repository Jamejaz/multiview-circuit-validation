# Session PILOT: hardware results

References: 1; alpha = 0.01

## RQ5.1 Missed changes (mutants)

| Operator | n | ideal changed | detected if changed | detected if identical |
|---|---|---|---|---|
| gate_deletion_2q | 2 | 0 | 0/0 | 1/2 |
| gate_insertion | 1 | 1 | 0/1 | 0/0 |
| gate_reorder | 1 | 0 | 0/0 | 1/1 |
| qubit_swap | 2 | 0 | 0/0 | 1/2 |
| trojan_H | 2 | 2 | 2/2 | 0/0 |
| trojan_NOT | 2 | 0 | 0/0 | 2/2 |

Missed by SIS and CISS, ideal output changed: detected 0/0, CI [nan, nan]

## RQ5.2 Exactly equivalent circuits

| Control | n | detected | 95% CI | mean extra native 2q | mean extra native 1q |
|---|---|---|---|---|---|
| CX_CX_identity | 1 | 0/1 | [nan, nan] | 2.0 | 8.0 |
| HH_identity | 1 | 0/1 | [nan, nan] | 0.0 | 4.0 |
| SWAP_SWAP_identity | 1 | 1/1 | [nan, nan] | 6.0 | 12.0 |
| S_Sdg_identity | 1 | 0/1 | [nan, nan] | 0.0 | 6.0 |
| XX_identity | 1 | 0/1 | [nan, nan] | 0.0 | 2.0 |

Mutants with identical ideal output: detected 5/7

## RQ5.3 Association with hardware deviation (JSD)

| Predictor | n | Spearman | within-ref mean | partial (given ideal dev.) | AUC among ideal-identical |
|---|---|---|---|---|---|
| ideal_dev | 15 | 0.357 | 0.357 | nan | 0.500 |
| d2q | 15 | 0.228 | 0.228 | 0.297 | 0.542 |
| d1q | 15 | -0.038 | -0.038 | -0.018 | 0.375 |
| SIS | 15 | -0.099 | -0.099 | -0.093 | 0.403 |
| CISS | 15 | 0.393 | 0.393 | 0.275 | 0.611 |
| GSS | 15 | -0.163 | -0.163 | -0.111 | 0.361 |
| EJS | 15 | -0.272 | -0.272 | -0.221 | 0.500 |
| GES | 15 | -0.554 | -0.554 | -0.464 | 0.361 |
| GED | 10 | 0.224 | 0.224 | 0.166 | 0.900 |
