# A finite verification of the semiprime conjecture for OEIS A120292

**A120292 project contributors** · December 3, 2026 · v1.1

For each of the first **1,005,804,901,158,490** terms of [OEIS A120292](https://oeis.org/A120292), the reduced numerator has at most two prime factors, counted with multiplicity. The verification covers every prime endpoint through **37,346,000,000,000,000**. The conjecture for all indices remains open.

[Read the four-page note (PDF)](A120292-note.pdf) · [LaTeX source](supplement/A120292-note.tex) · [Verification outputs](supplement/evidence/)

## Additional research results

The [research notes and computations](research/README.md) include the unconditional density-one bound of four prime factors, the long initial run of composites required by a hypothetical counterexample, conditional bounds, additional computations, and the corresponding source and witness data. The [Chinese overview](research/overview.zh.md) connects each result to its argument and states the scope of the checks.

## How the verification works

For the first $n$ primes, set $N=\sum_{i=1}^n(p_i+1)-1$ and $D=\prod_{i=1}^n(p_i+1)$. The matrix determinant lemma gives $a(n)=N/\gcd(N,D)$. If the reduced numerator has three or more prime factors and its least prime factor is an odd prime $q$, then $N\ge 2q^{3+v_q(D)}$ for $n\ge2$. A prime $p_i\equiv-1\bmod q$ increases the denominator valuation $v_q(D)$.

We sieve the possible moduli $q$, certify sufficiently early prime witnesses, and replay a small set of remaining intervals using exact prime prefix sums. Up to the first cutoff the stronger test has one exceptional pair, $(n,q)=(13,5)$, with $a(13)=5$. The explicit sum-of-primes bound in the note extends the verification to the final endpoint. Two algorithms in **primecount 9.1** give the same value for its index.

## Reproduce the result

Run these commands from the repository root. The quick check uses only the Python 3.8+ standard library. It checks the finite inequalities, selected prime witnesses by trial division, and the first 282 reduced numerators against a digest of the OEIS table.

~~~sh
python supplement/quick_check.py
~~~

A second trial-division check selects 448 distinct moduli by a fixed rule across seven ranges and tests their denominator valuations. Run **python -B supplement/stratified_check.py** to reproduce the sample. The complete logs from the four Go runs and their original terminal summaries are in [supplement/evidence](supplement/evidence/).

The exhaustive verifier uses the Go standard library and requires **Go 1.21+ on a 64-bit system**. The commands below use a POSIX shell. In Windows PowerShell, build with `-o search_a120292.exe` and invoke `.\search_a120292.exe` with the same arguments. Together the four runs enumerate all **924,324,489** prime moduli through 21,000,000,000. The proof in the note turns this enumeration into a statement about every index in the claimed range.

~~~sh
go build -o search_a120292 supplement/search_a120292.go
./search_a120292 --strong 1000000000000000
./search_a120292 --two-witnesses 2822210958 4500000000 1000000000000000
./search_a120292 --two-witnesses 4500000000 7500000000 1000000000000000
./search_a120292 --two-witnesses 7500000000 21000000000 1000000000000000
~~~

The first command after compilation should report **136,291,567 moduli, 20 intervals and one matching pair**. The following three commands should report respectively **76,222,756**, **133,312,289** and **578,497,877** moduli with two distinct witnesses apiece. Compare the final counts, the exceptional pair and the extremal witnesses. Parallel progress messages and elapsed times can vary.

For the independent count of indices, install [primecount 9.1](https://github.com/kimwalisch/primecount/releases/tag/v9.1) and run both algorithms. Each prints **1005804901158490**.

~~~sh
primecount 37346000000000000 --gourdon --threads=1
primecount 37346000000000000 --deleglise-rivat --threads=1
~~~

To rebuild the note with TeX Live, change to the supplement directory and run **pdflatex A120292-note.tex** twice. The published PDF is supplied for readers who only want the result and proof.

The [SHA-256 manifest](SHA256SUMS) lists the files in the release. On a system with GNU Coreutils, extract the release attachment and run `sha256sum -c SHA256SUMS` from its root.

## Public baseline and provenance

Alexander Adamchuk's OEIS entry contains the scalar formula. A November 2026 contribution by **masmt555** reports an exact scan of the first million terms and a formal reduction of the determinant. Related notes already discuss prime witnesses and the least-prime problem. We cite those contributions as prior work. This repository supplies the finite extension, source and evidence. [OEIS entry and program](https://oeis.org/A120292) · [Public computation report](https://lefttosolve.com/p/oeis-a120292/agent.txt) · [Reduction PR](https://github.com/lefttosolve2/open-math-agents/pull/113999)

The project was initiated by a human user. OpenAI Codex developed the mathematical argument, wrote and ran the verification code, and drafted the note. The four full reruns use the same Go verifier as the original calculation. The separate Python checks cover the stated sample, selected extrema, small terms and arithmetic bounds. Third-party reproduction of the full enumeration and peer review remain open.

The project's original code and documentation are available under the [MIT License](LICENSE). External references and tools retain their own terms.

**Suggested citation**

A120292 project contributors (2026). *A finite verification of the semiprime conjecture for OEIS A120292*. Version 1.0.
