# Full-corpus seed-robustness report

## Experimental design

- Mutation seeds: **42, 2727543821, 2207150826, 508070823, 1505698380, 1703033196, 1600338967, 1277837829, 1857762792, 3160045732**
- Simulator/transpiler seed: **2026**
- Shots: **1,024**
- Similarity threshold: **0.95**
- Severity levels: **0.1, 0.3, 0.6**
- Full SIS/CISS rows: **31,920**
- Full circuits: **133**
- OIS rows: **20,640**
- OIS-compatible circuits: **86**

## Overall detection rates by seed

### Full corpus

|   mutation_seed | metric   |    n |   detection_rate_pct |
|----------------:|:---------|-----:|---------------------:|
|              42 | SIS      | 3192 |              71.8985 |
|              42 | CISS     | 3192 |              91.5414 |
|      2727543821 | SIS      | 3192 |              71.3346 |
|      2727543821 | CISS     | 3192 |              91.6667 |
|      2207150826 | SIS      | 3192 |              71.9612 |
|      2207150826 | CISS     | 3192 |              91.5727 |
|       508070823 | SIS      | 3192 |              72.2431 |
|       508070823 | CISS     | 3192 |              91.6353 |
|      1505698380 | SIS      | 3192 |              71.5852 |
|      1505698380 | CISS     | 3192 |              91.5100 |
|      1703033196 | SIS      | 3192 |              71.7105 |
|      1703033196 | CISS     | 3192 |              91.6353 |
|      1600338967 | SIS      | 3192 |              72.2744 |
|      1600338967 | CISS     | 3192 |              91.6040 |
|      1277837829 | SIS      | 3192 |              71.6479 |
|      1277837829 | CISS     | 3192 |              91.6353 |
|      1857762792 | SIS      | 3192 |              71.9925 |
|      1857762792 | CISS     | 3192 |              91.5100 |
|      3160045732 | SIS      | 3192 |              71.3972 |
|      3160045732 | CISS     | 3192 |              91.5727 |

### OIS-compatible subset

|   mutation_seed | metric   |    n |   detection_rate_pct |
|----------------:|:---------|-----:|---------------------:|
|              42 | SIS      | 2064 |              72.5775 |
|              42 | CISS     | 2064 |              92.4903 |
|              42 | OIS      | 2064 |              93.3624 |
|      2727543821 | SIS      | 2064 |              71.8023 |
|      2727543821 | CISS     | 2064 |              92.6357 |
|      2727543821 | OIS      | 2064 |              93.5562 |
|      2207150826 | SIS      | 2064 |              72.0930 |
|      2207150826 | CISS     | 2064 |              92.4903 |
|      2207150826 | OIS      | 2064 |              92.9748 |
|       508070823 | SIS      | 2064 |              72.6260 |
|       508070823 | CISS     | 2064 |              92.5388 |
|       508070823 | OIS      | 2064 |              93.7016 |
|      1505698380 | SIS      | 2064 |              71.9961 |
|      1505698380 | CISS     | 2064 |              92.4903 |
|      1505698380 | OIS      | 2064 |              93.3140 |
|      1703033196 | SIS      | 2064 |              72.1415 |
|      1703033196 | CISS     | 2064 |              92.5872 |
|      1703033196 | OIS      | 2064 |              92.8779 |
|      1600338967 | SIS      | 2064 |              72.8198 |
|      1600338967 | CISS     | 2064 |              92.5388 |
|      1600338967 | OIS      | 2064 |              92.7326 |
|      1277837829 | SIS      | 2064 |              71.8508 |
|      1277837829 | CISS     | 2064 |              92.5872 |
|      1277837829 | OIS      | 2064 |              92.9264 |
|      1857762792 | SIS      | 2064 |              72.6260 |
|      1857762792 | CISS     | 2064 |              92.3450 |
|      1857762792 | OIS      | 2064 |              93.5078 |
|      3160045732 | SIS      | 2064 |              72.0930 |
|      3160045732 | CISS     | 2064 |              92.5872 |
|      3160045732 | OIS      | 2064 |              93.4593 |

## Detection-rate stability

| scope                 | metric   |   mean_detection_rate_pct |   std_detection_rate_pct |   range_percentage_points |
|:----------------------|:---------|--------------------------:|-------------------------:|--------------------------:|
| Full corpus           | CISS     |                   91.5883 |                   0.0557 |                    0.1566 |
| Full corpus           | SIS      |                   71.8045 |                   0.3249 |                    0.9398 |
| OIS-compatible subset | CISS     |                   92.5291 |                   0.0817 |                    0.2907 |
| OIS-compatible subset | OIS      |                   93.2413 |                   0.3351 |                    0.9690 |
| OIS-compatible subset | SIS      |                   72.2626 |                   0.3649 |                    1.0174 |

## Paired Friedman tests

| scope                 | aggregation   | anomaly   | metric   |   n_cases |   n_seeds |   friedman_chi2 |   friedman_p |   kendall_W |
|:----------------------|:--------------|:----------|:---------|----------:|----------:|----------------:|-------------:|------------:|
| Full corpus           | overall       | All       | SIS      |      3192 |        10 |        2.101783 |     0.989754 |    0.000073 |
| Full corpus           | overall       | All       | CISS     |      3192 |        10 |       13.657157 |     0.135054 |    0.000475 |
| OIS-compatible subset | overall       | All       | SIS      |      2064 |        10 |        1.722068 |     0.995140 |    0.000093 |
| OIS-compatible subset | overall       | All       | CISS     |      2064 |        10 |       10.789371 |     0.290423 |    0.000581 |
| OIS-compatible subset | overall       | All       | OIS      |      2064 |        10 |       22.531837 |     0.007338 |    0.001213 |

## Pairwise seed-rank stability

| scope                 | metric   |   minimum_spearman |   maximum_spearman |   median_spearman |
|:----------------------|:---------|-------------------:|-------------------:|------------------:|
| Full corpus           | CISS     |             0.9415 |             0.9532 |            0.9466 |
| Full corpus           | SIS      |             0.9799 |             0.9839 |            0.9812 |
| OIS-compatible subset | CISS     |             0.9212 |             0.9368 |            0.9293 |
| OIS-compatible subset | OIS      |             0.5719 |             0.6541 |            0.6230 |
| OIS-compatible subset | SIS      |             0.9768 |             0.9822 |            0.9792 |

## Case-level variability

| scope                 | metric   |   cases |   median_score_range |   q1_score_range |   q3_score_range |   mean_score_range |   always_detected_pct |   never_detected_pct |   seed_sensitive_decision_pct |   median_unique_mutants |   pct_cases_multiple_mutants |
|:----------------------|:---------|--------:|---------------------:|-----------------:|-----------------:|-------------------:|----------------------:|---------------------:|------------------------------:|------------------------:|-----------------------------:|
| Full corpus           | CISS     |    3192 |               0.0448 |           0.0162 |           0.1131 |             0.0838 |               90.9774 |               8.1767 |                        0.8459 |                 10.0000 |                      97.3058 |
| Full corpus           | SIS      |    3192 |               0.0245 |           0.0079 |           0.0517 |             0.0352 |               65.2256 |              20.9586 |                       13.8158 |                 10.0000 |                      97.3058 |
| OIS-compatible subset | CISS     |    2064 |               0.0604 |           0.0188 |           0.1432 |             0.0993 |               91.7636 |               7.2190 |                        1.0174 |                 10.0000 |                      96.9961 |
| OIS-compatible subset | OIS      |    2064 |               0.2587 |           0.0492 |           0.4666 |             0.3351 |               83.8663 |               4.2636 |                       11.8702 |                 10.0000 |                      96.9961 |
| OIS-compatible subset | SIS      |    2064 |               0.0285 |           0.0077 |           0.0584 |             0.0382 |               65.0678 |              20.5911 |                       14.3411 |                 10.0000 |                      96.9961 |

## Mutant diversity

| anomaly           |   cases |   median_unique_mutants |   mean_unique_mutants |   min_unique_mutants |   max_unique_mutants |   cases_with_multiple_mutants |   pct_cases_with_multiple_mutants |   pct_cases_all_seeds_unique |
|:------------------|--------:|------------------------:|----------------------:|---------------------:|---------------------:|------------------------------:|----------------------------------:|-----------------------------:|
| All               |    3192 |                 10.0000 |                9.4442 |                    1 |                   10 |                          3106 |                           97.3058 |                      89.2231 |
| gate_deletion_1q  |     399 |                 10.0000 |                9.7519 |                    5 |                   10 |                           399 |                          100.0000 |                      90.2256 |
| gate_deletion_2q  |     399 |                 10.0000 |                7.4812 |                    1 |                   10 |                           341 |                           85.4637 |                      59.8997 |
| gate_insertion    |     399 |                 10.0000 |                9.9950 |                    8 |                   10 |                           399 |                          100.0000 |                      99.7494 |
| gate_reorder      |     399 |                 10.0000 |                9.9799 |                    8 |                   10 |                           399 |                          100.0000 |                      98.2456 |
| gate_substitution |     399 |                 10.0000 |                8.6115 |                    1 |                   10 |                           371 |                           92.9825 |                      74.9373 |
| qubit_swap        |     399 |                 10.0000 |                9.7820 |                    2 |                   10 |                           399 |                          100.0000 |                      92.9825 |
| trojan_H          |     399 |                 10.0000 |                9.9875 |                    8 |                   10 |                           399 |                          100.0000 |                      99.2481 |
| trojan_NOT        |     399 |                 10.0000 |                9.9649 |                    6 |                   10 |                           399 |                          100.0000 |                      98.4962 |

## Interpretation safeguards

- The experiment varies mutation-generation seeds while keeping simulator and transpiler seeds fixed.
- Full-corpus statistics use SIS and CISS on every eligible circuit.
- OIS statistics use only circuits with at most the configured OIS qubit limit.
- Detection stability at 0.95 is descriptive and does not establish a universal correctness threshold.
- Seed robustness demonstrates stability under the tested mutation seeds, not invariance to every possible mutant selection.

## Figure settings

- Serif font: **Times New Roman**
- PDF and SVG vector output
- PNG output at 600 dpi
