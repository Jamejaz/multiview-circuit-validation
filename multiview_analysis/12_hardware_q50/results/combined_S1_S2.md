# Combined S1 and S2

Circuits in both sessions: 1295
Agreement of detection decisions: 0.919 (Cohen's kappa 0.799)
Spearman correlation of hardware distances between sessions: 0.977

## Mutants with changed ideal output

| Operator | S1 | S2 | both | either |
|---|---|---|---|---|
| gate_deletion_1q | 75/78 | 74/78 | 74/78 | 75/78 |
| gate_deletion_2q | 66/70 | 66/70 | 66/70 | 66/70 |
| gate_insertion | 82/83 | 82/83 | 82/83 | 82/83 |
| gate_reorder | 83/85 | 83/85 | 83/85 | 83/85 |
| gate_substitution | 96/99 | 98/99 | 96/99 | 98/99 |
| qubit_swap | 44/44 | 43/44 | 43/44 | 44/44 |
| trojan_H | 126/129 | 126/129 | 124/129 | 128/129 |
| trojan_NOT | 91/91 | 91/91 | 91/91 | 91/91 |
| missed by SIS and CISS | 133/138 | 134/138 | 132/138 | 135/138 |

## Mutants with identical ideal output

| Operator | S1 | S2 | both | either |
|---|---|---|---|---|
| gate_deletion_1q | 3/14 | 4/14 | 3/14 | 4/14 |
| gate_deletion_2q | 14/22 | 13/22 | 9/22 | 18/22 |
| gate_insertion | 9/47 | 5/47 | 4/47 | 10/47 |
| gate_reorder | 14/29 | 16/29 | 13/29 | 17/29 |
| gate_substitution | 1/11 | 1/11 | 1/11 | 1/11 |
| qubit_swap | 46/48 | 47/48 | 45/48 | 48/48 |
| trojan_H | 1/1 | 1/1 | 1/1 | 1/1 |
| trojan_NOT | 16/38 | 14/38 | 11/38 | 19/38 |

## Cancelling-pair controls

| Control | S1 | S2 | both | either |
|---|---|---|---|---|
| CX_CX_identity | 56/78 | 64/78 | 51/78 | 69/78 |
| HH_identity | 11/78 | 7/78 | 3/78 | 15/78 |
| SWAP_SWAP_identity | 69/78 | 70/78 | 65/78 | 74/78 |
| S_Sdg_identity | 12/78 | 11/78 | 5/78 | 18/78 |
| XX_identity | 5/78 | 10/78 | 1/78 | 14/78 |
| all | 153/390 | 162/390 | 125/390 | 190/390 |
