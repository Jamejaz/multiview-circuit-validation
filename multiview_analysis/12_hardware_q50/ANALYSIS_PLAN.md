# RQ5 analysis plan (fixed before the full sessions)

Written before sessions S1 and S2. The scripts and the circuit manifest are hashed at the start of
every run (`provenance` line in `run_log.jsonl`), so the stored runs can be checked against these files.

## Question

On NISQ hardware (VTT Q50), do the two blind spots of pre-execution comparison (missed changes and
false alarms) persist, and does pre-execution similarity track ideal behavior or hardware-observed
deviation?

## Data

- 26 references, 905 effective single-change mutants and 390 cancelling-pair controls
  (`data/selection_summary.json`), selected by fixed rules before any hardware run.
- Each reference is run 8 times per session as its noise floor. 4,000 shots per circuit.
- Two sessions (S1, S2) on different calibration sets, with identical circuits.

## Decision rule

A circuit is *detected on hardware* when JSD(circuit counts, pooled reference repeats) > tau, where
tau is the larger of the 99% quantile of the simulated finite-shot null and the largest leave-one-out
distance among the reference repeats (self-baseline oracle after Yousuf and Sofi, arXiv:2611.20613).
alpha = 0.01 per circuit. The primary outcome is *detected in both sessions*.

## Hypotheses and outcomes (each can come out either way)

- **H1 (RQ5.1):** mutants whose ideal output changes, including those missed by both SIS and CISS,
  are detected on hardware. Outcome: detection rate per operator and for the missed set.
- **H2 (RQ5.2):** exactly equivalent circuits are detected on hardware, more often when they add native
  two-qubit gates. Outcome: detection rate per control type and for mutants with identical ideal
  output, against the added native CZ count.
- **H3 (RQ5.3):** after accounting for the ideal deviation, structural measures and the added native
  gate count are associated with the hardware distance. Outcome: Spearman correlations (pooled and
  within reference), partial Spearman given the ideal deviation, and AUC for detection among the
  ideal-identical circuits.

## Uncertainty and robustness

- 95% intervals by resampling reference circuits (2,000 resamples).
- Session agreement: share of identical decisions, Cohen's kappa, Spearman correlation of distances.
- Reported per reference: native CZ count, tau, largest leave-one-out distance, and the distance of the
  device output from the ideal output.

## Fixed in advance and not tuned

alpha, the number of repeats and shots, the qubit-layout rule (connectivity-based, since Q50 does not
expose per-qubit error rates to Qiskit), optimization level 0, no error mitigation, no dynamical decoupling.
