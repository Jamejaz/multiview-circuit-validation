# Changelog

## 1.0.0 (December 2026)

First public release, accompanying the paper "Multi-View Validation of Quantum Circuits Under Controlled Mutations: Structural, Interaction, and Behavioral Blind Spots" (ACM TOSEM).

- Primary experiment: reference circuits, mutation generator, 3,192 regenerated and fingerprint-verified mutants, implementations of SIS, CISS, OIS and the baselines GSS, EJS, GES and GED, and the stored results.
- Multi-view analysis (steps 01 to 10): exact output distributions with a validated engine, frozen populations, 1,140 cancelling-pair controls, compiler-derived controls, matched operating points, circuit-level resampling, finite-shot analysis, the Muskit re-analysis, and the result ledger.
- Additional checks (step 11): Muskit oracle on the unmodified programs, canonicalized comparison, single-change corpus, MQT QCEC equivalence labels, shot-noise check on effective mutants, and a correction of the measurement-deferral rule in `03_exact_behavior/exact_engine.py` that affects no circuit of the study.
- Hardware experiment (step 12): 26 references, 905 single-change mutants and 390 cancelling-pair controls run on VTT Q50 (LUMI) in a pilot and two sessions, with raw counts, logs, combined decisions, the noiseless counterpart, Table 17 and Figure 8.
- `docs/DEFINITIONS.md` and `docs/PAPER_MAP.md` define every criterion and map every table and figure to its script.
