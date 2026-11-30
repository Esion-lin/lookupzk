# Compressed Openings in Coefficient-Packed Lattice Folding

This is the experimental artifact for the paper of the same title. The Python reference and the four-prime CRT-NTT C implementation open a public root containing both an ordinary commitment and an evaluation claim. A separate transcript experiment checks extraction from a chosen input. All workloads and public examples are synthetic.

## Requirements and quick checks

Use Python 3.9 or later and a 64-bit POSIX system. The native code needs Clang or GCC with unsigned 128-bit integers, a monotonic clock and OS randomness. The Python programs use the standard library. Run commands from the directory containing this README.

~~~sh
python3 -B selfcheck.py
python3 -B wide_checks.py
python3 -B source_checks.py
python3 -B public_rows_check.py
python3 -B public_rows_check.py --profile synchronized
python3 -B security_estimator.py
python3 -B depth.py --profile synchronized --blocks 4096
python3 -B verifier_cost.py
python3 -B native_bench.py --quick
~~~

The last command builds the native executable, generates a four-block binary-dot fixture for each of the three profiles, and verifies Python and C proofs in both directions at depths zero and one. Set the environment variable CC to gcc to select GCC. Benchmark seeds reproduce test fixtures. The native prover draws OS randomness when invoked without the optional --test-seed argument.

## Verify the archived proof files

~~~sh
python3 -B terminal.py verify examples/reference.root examples/reference.proof --rounds 1
python3 -B wide_terminal.py verify examples/wide.root examples/wide.proof --rounds 1
clang -O3 -march=native -o native_terminal native_terminal.c
./native_terminal verify examples/reference.root examples/reference.proof 1
./native_terminal verify examples/wide.root examples/wide.proof 1
~~~

The proof lengths are 16,901 bytes for the reference example and 1,105,925 bytes for the wide example. Verifiers take the expected depth as a public input.

## Reproduce the measurements

~~~sh
python3 -B evaluate.py --repeats 5 --csv reference_rerun.csv
python3 -B wide_bench.py --workload projection --blocks 4096 --seed 8641 --csv wide_rerun.csv
python3 -B wide_bench.py --workload binary-dot --blocks 4096 --seed 8642 --csv dot_rerun.csv
python3 -B native_bench.py --output-dir rerun
python3 -B verifier_cost.py rerun/native_scaling.csv
python3 -B source_bench.py --csv source_rerun.csv
~~~

| Archived data | Experiment |
| --- | --- |
| measurements.csv | Python reference at four widths and three depths, with five paired roots per width |
| wide_measurements.csv, dot_measurements.csv | Wide-profile Python runs for two workloads |
| native_scaling.csv | Five-run native timing summaries, encoded sizes, and single Python verification timings for selected roots |
| sync_measurements.csv | The two synchronized-profile rows at 4,096 blocks from native_scaling.csv |
| source_measurements.csv | Exact-source control at four and 64 blocks using the reference profile |

At 4,096 blocks on the degree-256 profile, the archived direct and one-fold proof lengths are 6,257,413 and 5,327,621 bytes. Native prover medians are 10.68 and 14.59 seconds. Verifier medians are 5.95 and 4.62 seconds. The sizes are determined by the wire format. Wall times depend on the machine. The break-even script applies a serial transfer model to the recorded medians.

## What the checks establish

- **Interactive extraction.** evaluate.py and source_checks.py check six-response root trees, synchronized subtraction across two roots, and a separate exact-source control. public_rows_check.py exercises an extra public audit on synthetic post-Step-1 statements shaped like LatticeFold+ Construction 5.2. Two public matrices are evaluated at two ring points by interpolation and by explicit rows. The native LatticeFold+ prover and its preceding reductions are outside this experiment.
- **Parameters.** security_estimator.py checks the two comparison primes and the multiplicative order condition, runs the stated MSIS and primal/dual MLWE models, and prices the masked interface for cached and uncached input pairs. Known-root binding and known-input binding have different norm budgets. The 134-bit control is a modeled profile. The executable profiles are ZSS1 (degree 16), ZSW1 (degree 128), and ZSY1 (degree 256).
- **File replay.** The public terminal verifier starts from a root and serialized proof. The stronger single-input extraction result assumes a classical interactive prover and fresh outer challenges. The executable uses a 256-bit transcript digest for file replay.
