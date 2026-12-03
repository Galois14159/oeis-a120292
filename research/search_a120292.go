// Finite verification of OEIS A120292 via primes in progressions.
// Build: go build -o search_a120292.exe search_a120292.go
// Run:   .\search_a120292.exe 100000000000
// List pairs q | a_n with q^3 <= N_n: .\search_a120292.exe --strong 100000000000
// Verify two prime witnesses per modulus: .\search_a120292.exe --two-witnesses 1000000 300000000
package main

import (
	"flag"
	"fmt"
	"math/bits"
	"os"
	"runtime"
	"sort"
	"strconv"
	"time"
)

const maxCutoff = 1_000_000_000_000_000
const maxWitnessModulus = 21_000_000_000
const segmentSize = 8_000_000

func primeSieve(limit int) []bool {
	composite := make([]bool, limit+1)
	composite[0] = true
	if limit >= 1 {
		composite[1] = true
	}
	for p := 2; p <= limit/p; p++ {
		if !composite[p] {
			for k := p * p; k <= limit; k += p {
				composite[k] = true
			}
		}
	}
	return composite
}

// Montgomery multiplication for R=2^64. The intermediate is <2*modulus,
// so its high-limb addition fits in uint64 for modulus at most maxCutoff.
func montgomeryMul(a, b, modulus, negInverse uint64) uint64 {
	high, low := bits.Mul64(a, b)
	factor := low * negInverse
	correction, _ := bits.Mul64(factor, modulus)
	// The two low limbs add to zero and carry exactly when low != 0.
	high += correction
	if low != 0 {
		high++
	}
	if high >= modulus {
		high -= modulus
	}
	return high
}

func montgomeryPow(base, exponent, modulus, negInverse, one uint64) uint64 {
	result := one
	for exponent > 0 {
		if exponent&1 != 0 {
			result = montgomeryMul(result, base, modulus, negInverse)
		}
		exponent >>= 1
		if exponent != 0 {
			base = montgomeryMul(base, base, modulus, negInverse)
		}
	}
	return result
}

func isPrime(n uint64) bool {
	for _, p := range [12]uint64{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37} {
		if n%p == 0 {
			return n == p
		}
	}
	if n <= 37 {
		return false
	}
	// Deterministic Miller-Rabin base sets and thresholds:
	// https://miller-rabin.appspot.com/
	bases := []uint64{2, 7, 61}
	if n >= 55_245_642_489_451 {
		bases = []uint64{2, 325, 9375, 28178, 450775, 9780504, 1795265022}
	} else if n >= 350_269_456_337 {
		bases = []uint64{2, 141889084524735, 1199124725622454117, 11096072698276303650}
	} else if n >= 4_759_123_141 {
		bases = []uint64{4230279247111683200, 14694767155120705706, 16641139526367750375}
	}
	// Odd n is its own inverse mod 8. Each Newton step doubles the
	// number of correct low bits. Overflow is intentional modulo 2^64.
	inverse := n
	for i := 0; i < 5; i++ {
		inverse *= 2 - n*inverse
	}
	negInverse := -inverse
	_, one := bits.Div64(1, 0, n)
	minusOne := n - one
	twos := bits.TrailingZeros64(n - 1)
	oddPart := (n - 1) >> twos
base:
	for _, b := range bases {
		b %= n
		if b == 0 {
			continue
		}
		_, encoded := bits.Div64(b, 0, n)
		x := montgomeryPow(encoded, oddPart, n, negInverse, one)
		if x == one || x == minusOne {
			continue
		}
		for k := 1; k < twos; k++ {
			x = montgomeryMul(x, x, n, negInverse)
			if x == minusOne {
				continue base
			}
		}
		return false
	}
	return true
}

type wide struct{ high, low uint64 }

func product(a, b uint64) wide {
	high, low := bits.Mul64(a, b)
	return wide{high, low}
}

func (a wide) times(b uint64) wide {
	high, low := bits.Mul64(a.low, b)
	overflow, upper := bits.Mul64(a.high, b)
	upper, carry := bits.Add64(upper, high, 0)
	if overflow != 0 || carry != 0 {
		return wide{^uint64(0), ^uint64(0)}
	}
	return wide{upper, low}
}

func (a wide) plus(b wide) wide {
	low, carry := bits.Add64(a.low, b.low, 0)
	return wide{a.high + b.high + carry, low}
}

func (a wide) less(b wide) bool {
	return a.high < b.high || (a.high == b.high && a.low < b.low)
}

func (a wide) ceilDivide(b uint64) wide {
	high := a.high / b
	low, rem := bits.Div64(a.high%b, a.low, b)
	quotient := wide{high, low}
	if rem != 0 {
		quotient = quotient.plus(wide{0, 1})
	}
	return quotient
}

// Sum m+1 over all possible primes <= x, including 2,3,5 and numbers
// > 1 coprime to 30, minus one.
func numeratorUpper(x uint64) wide {
	if x < 2 {
		return wide{}
	}
	total := uint64(2)
	if x >= 3 {
		total += 4
	}
	if x >= 5 {
		total += 6
	}
	sum := wide{0, total}
	for _, first := range [8]uint64{31, 7, 11, 13, 17, 19, 23, 29} {
		if x >= first {
			count := (x-first)/30 + 1
			sum = sum.plus(wide{0, count * (first + 1)})
			sum = sum.plus(product(15*count, count-1))
		}
	}
	return sum
}

func globalNumeratorUpper(x uint64) wide {
	wheel := numeratorUpper(x)
	if x < 17 {
		return wheel
	}
	// Rosser-Schoenfeld (1962): t/log(t) < pi(t) <=
	// 1.25506*t/log(t) for t >= 17.
	// N(x)=(x+1)*pi(x)-1-integral_2^x pi(t)dt. Bound pi(x) above
	// by 1.26*x/log(x) and integrate t/log(x) from 17 to x below.
	// Finally log(x) >= floor(log2(x))*log(2) > floor(log2(x))*0.69.
	analytic := product(x, x).times(76).
		plus(wide{0, 126*x + 14450}).
		ceilDivide(69 * uint64(bits.Len64(x)-1))
	if analytic.less(wheel) {
		return analytic
	}
	return wheel
}

func cubeRoot(n wide) uint64 {
	lo, hi := uint64(0), uint64(1)
	for !n.less(product(hi, hi).times(hi)) {
		hi *= 2
	}
	for hi-lo > 1 {
		mid := (lo + hi) / 2
		if n.less(product(mid, mid).times(mid)) {
			hi = mid
		} else {
			lo = mid
		}
	}
	return lo
}

func valuation(n, q uint64) int {
	v := 0
	for n%q == 0 {
		n /= q
		v++
	}
	return v
}

type gap struct {
	q, end    uint64
	precision int
}

func witnessGaps(q, cutoff uint64, upper wide, strong bool) []gap {
	next, step := 2*q-1, 2*q
	if q == 2 {
		step = 2
	}
	if q == 3 {
		next = 2
	}
	advance := func() {
		if next == 2 {
			next = 5
		} else {
			next += step
		}
	}

	// A counterexample with least residual factor q forces
	// N >= q^(3+v_q(D)). When the t-th denominator unit is missing,
	// the required threshold is q^(t+2) if v_q(D)=t-1.
	// For the strong search, q^3 <= N and v_q(N) >= t give the
	// threshold q^max(t,3). In either case t is the first missing unit.
	power := product(q, q).times(q)
	have := 0
	var gaps []gap
	for t := 1; !upper.less(power); t++ {
		for have < t && next <= cutoff {
			if isPrime(next) {
				have += valuation(next+1, q)
				if have >= t {
					break
				}
			}
			advance()
		}
		end := cutoff
		if have >= t {
			end = next - 1
		}
		if !numeratorUpper(end).less(power) {
			gaps = append(gaps, gap{q, end, t})
		}
		if have < t {
			// The remaining thresholds are greater and their witness is
			// missing over the same interval, which this gap already covers.
			break
		}
		if have == t {
			advance()
		}
		if !strong || t >= 3 {
			power = power.times(q)
		}
	}
	return gaps
}

type primePower struct {
	divisor  uint64
	exponent int
}

func factor(n uint64) []primePower {
	var result []primePower
	for d := uint64(2); d <= n/d; {
		e := 0
		for n%d == 0 {
			n /= d
			e++
		}
		if e > 0 {
			result = append(result, primePower{d, e})
		}
		if d == 2 {
			d = 3
		} else {
			d += 2
		}
	}
	if n > 1 {
		result = append(result, primePower{n, 1})
	}
	return result
}

func reducedFactors(numerator uint64, primes []uint64) []primePower {
	var result []primePower
	for _, f := range factor(numerator) {
		for _, p := range primes {
			f.exponent -= valuation(p+1, f.divisor)
			if f.exponent <= 0 {
				break
			}
		}
		if f.exponent > 0 {
			result = append(result, f)
		}
	}
	return result
}

func replay(gaps []gap, strong bool) (int, error) {
	if len(gaps) == 0 {
		return 0, nil
	}
	end := uint64(0)
	exponents := make(map[uint64]int)
	for _, row := range gaps {
		end = max(end, row.end)
		exponents[row.q] = 0
	}
	if end > 25_000_000 {
		return 0, fmt.Errorf("exception replay exceeds its implementation limit, end=%d", end)
	}
	var divisors []uint64
	for q := range exponents {
		divisors = append(divisors, q)
	}
	sort.Slice(divisors, func(i, j int) bool { return divisors[i] < divisors[j] })

	count := 0
	var primes []uint64
	numerator := uint64(0)
	for i, composite := range primeSieve(int(end)) {
		if composite {
			continue
		}
		p := uint64(i)
		numerator += p + 1
		if len(primes) == 0 {
			numerator--
		}
		primes = append(primes, p)
		candidate := false
		for _, q := range divisors {
			exponents[q] += valuation(p+1, q)
			vNumerator := valuation(numerator, q)
			if vNumerator > exponents[q] {
				qCube := product(q, q).times(q)
				if !(wide{0, numerator}).less(qCube) {
					if strong {
						fmt.Printf("Pair n=%d q=%d p_n=%d N=%d v_q(N)=%d v_q(D)=%d\n",
							len(primes), q, p, numerator, vNumerator, exponents[q])
						count++
					} else {
						candidate = true
					}
				}
			}
		}
		if candidate {
			count++
			factors := reducedFactors(numerator, primes)
			omega := 0
			for _, f := range factors {
				omega += f.exponent
			}
			if omega > 2 {
				return count, fmt.Errorf("counterexample n=%d p_n=%d N=%d reduced factors=%v", len(primes), p, numerator, factors)
			}
		}
	}
	return count, nil
}

type primeSegment struct{ first, last uint64 }

type segmentResult struct {
	last  uint64
	count int
	gaps  []gap
}

func oddBasePrimes(limit uint64) []uint64 {
	root := uint64(1)
	for root*root <= limit {
		root *= 2
	}
	var primes []uint64
	for p, composite := range primeSieve(int(root)) {
		if p > 2 && !composite {
			primes = append(primes, uint64(p))
		}
	}
	return primes
}

func sieveOddSegment(segment primeSegment, basePrimes []uint64, composite []bool) []bool {
	composite = composite[:(segment.last-segment.first)/2+1]
	clear(composite)
	for _, p := range basePrimes {
		if p*p > segment.last {
			break
		}
		first := max(p*p, (segment.first+p-1)/p*p)
		if first&1 == 0 {
			first += p
		}
		for k := first; k <= segment.last; k += 2 * p {
			composite[(k-segment.first)/2] = true
		}
	}
	return composite
}

func checkSegment(segment primeSegment, basePrimes []uint64, composite []bool, cutoff uint64, upper wide, strong bool) segmentResult {
	composite = sieveOddSegment(segment, basePrimes, composite)
	result := segmentResult{last: segment.last}
	for i, marked := range composite {
		if !marked {
			result.count++
			q := segment.first + 2*uint64(i)
			result.gaps = append(result.gaps, witnessGaps(q, cutoff, upper, strong)...)
		}
	}
	return result
}

type primeWitnesses struct {
	q, first, second, secondK uint64
}

func findTwoWitnesses(q, cutoff uint64) primeWitnesses {
	witnesses := primeWitnesses{q: q}
	// For odd q >= 3, q-1 is even. When q=3 it is also the prime 2.
	if q == 3 && cutoff > 2 {
		witnesses.first = 2
	}
	step := 2 * q
	for p := step - 1; p < cutoff; p += step {
		if !isPrime(p) {
			continue
		}
		if witnesses.first == 0 {
			witnesses.first = p
			continue
		}
		witnesses.second = p
		witnesses.secondK = (p + 1) / step
		break
	}
	return witnesses
}

type witnessSummary struct {
	count, missing int
	firstMissing   uint64
	maxSecond      primeWitnesses
	maxK           primeWitnesses
}

func (summary *witnessSummary) merge(other witnessSummary) {
	summary.count += other.count
	summary.missing += other.missing
	if other.firstMissing != 0 && (summary.firstMissing == 0 || other.firstMissing < summary.firstMissing) {
		summary.firstMissing = other.firstMissing
	}
	if other.maxSecond.second > summary.maxSecond.second ||
		(other.maxSecond.second == summary.maxSecond.second && other.maxSecond.q < summary.maxSecond.q) {
		summary.maxSecond = other.maxSecond
	}
	if other.maxK.secondK > summary.maxK.secondK ||
		(other.maxK.secondK == summary.maxK.secondK && other.maxK.q < summary.maxK.q) {
		summary.maxK = other.maxK
	}
}

func verifyTwoWitnesses(lower, upper, cutoff uint64) error {
	start := time.Now()
	basePrimes := oddBasePrimes(upper)
	firstOdd := (lower + 1) | 1
	segments := make(chan primeSegment, int((upper-lower)/segmentSize+1))
	for first := firstOdd; first <= upper; first += segmentSize {
		segments <- primeSegment{first, min(upper, first+segmentSize-2)}
	}
	segmentCount := len(segments)
	close(segments)

	workers := min(4, runtime.GOMAXPROCS(0), segmentCount)
	results := make(chan witnessSummary, workers)
	for i := 0; i < workers; i++ {
		go func() {
			composite := make([]bool, segmentSize/2)
			for segment := range segments {
				var summary witnessSummary
				for j, marked := range sieveOddSegment(segment, basePrimes, composite) {
					if !marked {
						q := segment.first + 2*uint64(j)
						w := findTwoWitnesses(q, cutoff)
						if w.second == 0 {
							summary.merge(witnessSummary{count: 1, missing: 1, firstMissing: q})
						} else {
							summary.merge(witnessSummary{count: 1, maxSecond: w, maxK: w})
						}
					}
				}
				results <- summary
			}
		}()
	}
	var total witnessSummary
	for i := 0; i < segmentCount; i++ {
		total.merge(<-results)
		if (i+1)%16 == 0 {
			fmt.Printf("Completed %d/%d modulus segments, %d primes, elapsed %s.\n",
				i+1, segmentCount, total.count, time.Since(start).Round(time.Second))
		}
	}
	if total.missing != 0 {
		return fmt.Errorf("%d of %d primes in (%d, %d] lack two witnesses p < %d (smallest q=%d)",
			total.missing, total.count, lower, upper, cutoff, total.firstMissing)
	}
	fmt.Printf("Verified two distinct primes p < %d congruent to -1 modulo each of %d primes q in (%d, %d].\n",
		cutoff, total.count, lower, upper)
	if total.count > 0 {
		for _, row := range []struct {
			label string
			w     primeWitnesses
		}{{"Largest second witness", total.maxSecond}, {"Largest second multiplier", total.maxK}} {
			fmt.Printf("%s: q=%d p1=%d p2=%d k=%d.\n", row.label, row.w.q, row.w.first, row.w.second, row.w.secondK)
		}
	}
	fmt.Printf("Elapsed: %s.\n", time.Since(start))
	return nil
}

func verify(cutoff uint64, strong bool) error {
	start := time.Now()
	upper := globalNumeratorUpper(cutoff)
	qLimit := cubeRoot(upper)
	divisorCount := 0
	var gaps []gap
	if qLimit >= 2 {
		divisorCount++
		gaps = append(gaps, witnessGaps(2, cutoff, upper, strong)...)
	}
	basePrimes := oddBasePrimes(qLimit)
	segments := make(chan primeSegment, int(qLimit/segmentSize+1))
	for first := uint64(3); first <= qLimit; first += segmentSize {
		last := min(qLimit, first+segmentSize-2)
		segments <- primeSegment{first, last}
	}
	segmentCount := len(segments)
	close(segments)
	workers := min(2, runtime.GOMAXPROCS(0))
	results := make(chan segmentResult, workers)
	for i := 0; i < workers; i++ {
		go func() {
			composite := make([]bool, segmentSize/2)
			for segment := range segments {
				results <- checkSegment(segment, basePrimes, composite, cutoff, upper, strong)
			}
		}()
	}
	for i := 0; i < segmentCount; i++ {
		result := <-results
		divisorCount += result.count
		gaps = append(gaps, result.gaps...)
		if qLimit >= 1_000_000_000 && (i+1)%32 == 0 {
			fmt.Printf("Completed %d/%d divisor segments, %d primes, elapsed %s.\n",
				i+1, segmentCount, divisorCount, time.Since(start).Round(time.Second))
		}
	}
	sort.Slice(gaps, func(i, j int) bool {
		if gaps[i].q == gaps[j].q {
			return gaps[i].precision < gaps[j].precision
		}
		return gaps[i].q < gaps[j].q
	})
	for _, row := range gaps {
		fmt.Printf("gap q=%d t=%d end=%d\n", row.q, row.precision, row.end)
	}
	count, err := replay(gaps, strong)
	if err != nil {
		return err
	}
	if strong {
		fmt.Printf("Enumerated all pairs (n,q) with p_n <= %d, q | a_n and q^3 <= N_n.\n", cutoff)
		fmt.Printf("Prime divisors checked: %d up to %d. Witness gaps: %d. Matching pairs: %d.\n", divisorCount, qLimit, len(gaps), count)
	} else {
		fmt.Printf("Verified A120292 for every n with p_n <= %d.\n", cutoff)
		fmt.Printf("Prime divisors checked: %d up to %d. Witness gaps: %d. Exact numerator checks: %d.\n", divisorCount, qLimit, len(gaps), count)
	}
	fmt.Printf("Elapsed: %s.\n", time.Since(start))
	return nil
}

func main() {
	strong := flag.Bool("strong", false, "list pairs (n,q) with q | a_n and q^3 <= N_n")
	twoWitnesses := flag.Bool("two-witnesses", false, "verify two witnesses for each prime q in (lower q, upper q]")
	flag.Parse()
	if *twoWitnesses {
		if *strong || flag.NArg() < 2 || flag.NArg() > 3 {
			fmt.Fprintln(os.Stderr, "usage: search_a120292 --two-witnesses <lower q> <upper q> [exclusive prime cutoff]")
			os.Exit(2)
		}
		lower, lowerErr := strconv.ParseUint(flag.Arg(0), 10, 64)
		upper, upperErr := strconv.ParseUint(flag.Arg(1), 10, 64)
		if lowerErr != nil || upperErr != nil || lower < 2 || upper < lower || upper > maxWitnessModulus {
			fmt.Fprintf(os.Stderr, "modulus bounds must satisfy 2 <= lower q <= upper q <= %d\n", maxWitnessModulus)
			os.Exit(2)
		}
		cutoff := uint64(maxCutoff)
		if flag.NArg() == 3 {
			var err error
			cutoff, err = strconv.ParseUint(flag.Arg(2), 10, 64)
			if err != nil || cutoff < 2 || cutoff > maxCutoff {
				fmt.Fprintf(os.Stderr, "exclusive prime cutoff must be an integer from 2 through %d\n", maxCutoff)
				os.Exit(2)
			}
		}
		if err := verifyTwoWitnesses(lower, upper, cutoff); err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(1)
		}
		return
	}
	runtime.GOMAXPROCS(min(2, runtime.GOMAXPROCS(0)))
	if flag.NArg() != 1 {
		fmt.Fprintf(os.Stderr, "usage: search_a120292 [--strong] <prime cutoff 2..%d>\n", maxCutoff)
		os.Exit(2)
	}
	cutoff, err := strconv.ParseUint(flag.Arg(0), 10, 64)
	if err != nil || cutoff < 2 || cutoff > maxCutoff {
		fmt.Fprintf(os.Stderr, "prime cutoff must be an integer from 2 through %d\n", maxCutoff)
		os.Exit(2)
	}
	if err := verify(cutoff, *strong); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}
