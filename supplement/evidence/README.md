# Verification outputs

The four rows pair the original terminal excerpts with the full output from rebuilding and running the [published Go verifier](../search_a120292.go). The lower modulus bound is exclusive and the upper bound is inclusive.

The reruns used Go 1.26.1 on Windows/amd64 on December 3, 2026. All four processes exited with status 0. The reported counts, intervals, matching pair and extremal witnesses agree with the original outputs.

| Prime moduli | Original output, final portion | Full rerun |
| --- | --- | --- |
| 2 through 2,822,210,958 | [Strong scan](original-00-strong.txt) | [Strong scan](strong-scan.txt) |
| (2,822,210,958, 4,500,000,000] | [Two witnesses](original-01-two.txt) | [Two witnesses](two-witnesses-2822210958-4500000000.txt) |
| (4,500,000,000, 7,500,000,000] | [Two witnesses](original-02-two.txt) | [Two witnesses](two-witnesses-4500000000-7500000000.txt) |
| (7,500,000,000, 21,000,000,000] | [Two witnesses](original-03-two.txt) | [Two witnesses](two-witnesses-7500000000-21000000000.txt) |

The strong scan lists all 20 intervals that required an exact replay and the single pair that survived the stronger test. The three two-witness scans report how many prime moduli passed and give the moduli attaining the largest second witness and largest second multiplier. The [aggregate table](../historical-aggregate.csv) transcribes those final records. Each second witness is of the form `p2 = 2 * second_k * q - 1`. Progress lines depend on parallel scheduling.

| Separate calculation | What it checks |
| --- | --- |
| [Python arithmetic and small terms](quick-check.txt) | Exact inequalities in the proof, witnesses for small moduli, the first 282 reduced numerators against the OEIS table, trial division at the listed extremal moduli, and the Miller–Rabin skipped-base cases. |
| [Python stratified sample](stratified-check.txt) | Denominator valuations for 448 distinct moduli. The script selects the first prime at or above the midpoint of each of 64 equal-width strata in each of seven ranges. It tests candidate witnesses by trial division. |
| [Endpoint prime count](primecount.txt) | Gourdon and Deleglise–Rivat in primecount 9.1 both give the stated number of indices. |

The [repository README](../../README.md) gives the commands for all of these calculations.
