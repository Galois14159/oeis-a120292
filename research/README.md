# A120292 research notes and computations

**A120292 project contributors** · December 3, 2026 · v1.1 · MIT

Start with the [Chinese research overview](overview.zh.md). It describes the results, their hypotheses, the evidence for the computations, and where the approaches stop. The all-indices semiprime conjecture remains open.

| Research note | Topics |
| --- | --- |
| [Structural arguments](structural.md) | An unconditional density-one bound of four prime factors counted with multiplicity, constraints on adjacent terms, and bounds for hypothetical counterexamples. |
| [Small-prime exclusion and computations](small-prime-exclusion.md) | A necessary condition forcing at least 889,201 initial composite terms in a progression, square-free terms, additional verified indices beyond the continuous prefix, distant exact samples, and conditional bounds. |
| [Analytic arguments](analytic.md) | Asymptotic bounds, divisibility of actual prime prefix sums, results with zero hypotheses, and a reference model for ordinary numerators. |
| [Explicit witness bounds](explicit-witness-bound.md) | Bounds for denominator witnesses in prime moduli, including an explicit-formula argument and a class-number approach. |
| [Square-pair density](square-pair-density.md) | Density results for square pairs and related repeated-factor configurations. |

The notes record working arguments, conditional results, computational observations, and incomplete approaches. They have not undergone independent peer review. The [four-page finite-verification note](../A120292-note.pdf) and its [reproduction records](../supplement/evidence/README.md) cover the main contiguous range. The project was initiated by a human user. OpenAI Codex developed the arguments, wrote and ran the verification code, and prepared the notes.

## Supporting computation files

- [Historical witness data](medium-prime-witnesses.csv) gives the first seven and the 1,120th prime witnesses from the original scan of prime moduli in \(100{,}000 < q \le 1{,}000{,}000\).
- [Go witness verifier](verify_medium_primes.go) regenerates that scan and can write its witness data to a new CSV file. The [Go finite verifier](search_a120292.go) is included here as well so the commands in the notes run from this directory.
- [Python verifier](verify_small_primes.py) contains earlier checks of finite ranges and square-free terms. The segmented square-free mode invokes the Go executable, and some modes use SymPy for factorization. The notes state the parameters for the larger runs.

From this directory, use a 64-bit Go installation to reproduce the witness data. This example writes a separate file so the published evidence can be compared with the rerun.

~~~sh
go run verify_medium_primes.go -lower 100000 -upper 1000000 -count 1120 -csv reproduced-witnesses.csv
python verify_small_primes.py --help
~~~
