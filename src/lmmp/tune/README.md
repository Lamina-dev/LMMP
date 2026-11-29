# Tune program style and complexity rules

This directory contains the shared tune layer. Every tune program must keep the
threshold-specific measurement model, while the common layer owns the command line,
output, progress, result calculation, and lifecycle.

## Required file shape

1. LGPL header and includes.
2. A fixed model block at the top of the file:
   - `Tune target:`
   - `Dispatch:`
   - `Forced paths:`
   - `Equivalence:`
   - `Scoring:`
   - `Oracle:`
3. Candidate and input bounds as named constants.
4. A state structure for buffers, saved threshold values, accumulators, and metadata.
5. Small path callbacks: `bind`, `reset`, `call`.
6. Focused helpers named by responsibility, for example `measure_point_at`,
   `score_point`, `finish_tuning`.
7. `prepare_tuning` and `cleanup_tuning` for all resources and parameter restoration.
8. `run_tuning` containing the measurement loop and no CLI or file output.
9. `main` that only builds metadata and calls `lmmp_tune_main`.

## Hard rules

- `main` must not contain a measurement loop, action dispatch, `lmmp_global_init`, or
  parameter parsing. Use `lmmp_tune_main`.
- Do not write directly to stdout from a tune program. Use `lmmp_tune_print_result_1d`,
  `lmmp_tune_print_result_pair`, or another common report function.
- `--verbose FILE` is the only verbose path. Programs must not call `fopen`, `fwrite`, or
  write files directly. Raw diagnostics use `lmmp_tune_verbosef`.
- Do not duplicate `print_info`, `print_current`, help text, or run headers. Put metadata
  in `lmmp_tune_run_spec`; `--info`, `--current`, the run header, and progress share it.
- Keep `main` at 40 lines or fewer. A measurement helper should stay below about
  80 lines; split any larger function by responsibility.
- One program owns one measurement loop. Candidate-row preparation, scoring, and result
  reporting must be separate helpers when they no longer fit in one screen.
- Use the common stable-point policy and common result calculation. Do not print a
  second recommendation from a program-specific helper.
- Reuse before copying: if two programs need the same measurement recipe or scoring
  step, move it to the common layer or a module-level tune header.
- All console text is English. Source comments are Chinese and describe only the
  current contract, implementation, or non-obvious tradeoff. Do not record session
  history, dates, failed experiments, or user-decision provenance in source comments.
- Use LMMP notation in comments, full threshold names, and standard mathematical
  notation for formulas.

## Required checks

```bash
python3 scripts/lmmp/check_tune_style.py
python3 scripts/lmmp/format_sources.py <changed files>
git diff --check
```

`check_tune_style.py --require-migrated` is the final gate. It fails if any tune
program still bypasses the runner or violates the migrated-program rules.
