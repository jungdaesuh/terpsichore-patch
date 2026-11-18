Run `tests/profile_outputs/run_profile_regressions.sh` from any directory. It
builds the current solver and embedding library in a disposable directory, runs
all four production models, then removes its build and outputs. Set `TMPDIR` to
choose the scratch filesystem. `F90` and `FFLAGS` override the default gfortran
compiler and shipped precision/bounds-checking flags.

The standalone checks read binary parallel-displacement output and require finite
values for ordinary and flat pressure in models 0/1/2. Model 3 must reject its
undefined zero-gradient reconstruction. Negative and literal zero plasma volumes
must fail before publishing growth. The embedded host runs valid, negative-volume,
valid, zero-volume, valid cases in one process with hardware traps enabled for
invalid arithmetic, division by zero and overflow. Both rejections must preserve
all result sentinels, and both retries must reproduce the initial energy, eigenvalue and growth results.

For a historical compatibility comparison, invoke `test_profiles.py` directly
with `--executable`, `--scratch`, optional `--model` and `--baseline` paths.
The pre-fix executable fails the flat-pressure finiteness check. The correction
uses FOURIN's actual `A7 = PP*BJAC*BJACS` factorization for models 0/2, retaining
the finite `C7/PP` integral and restoring PP only when assembling C9.
