// Finite progression witnesses for the small-divisor exclusion in A120292.
// Build: go build -o verify_medium_primes.exe verify_medium_primes.go
// Run:   .\verify_medium_primes.exe -lower 100000 -upper 1000000 -csv medium-prime-witnesses.csv
package main

import (
	"bufio"
	"flag"
	"fmt"
	"math/bits"
	"os"
	"runtime"
	"sort"
	"time"
)

const primeCutoff uint64 = 1_000_000_000_000_000

func sieve(limit uint64) []bool {
	composite := make([]bool, limit+1)
	composite[0], composite[1] = true, true
	for p := uint64(2); p*p <= limit; p++ {
		if !composite[p] {
			for i := p * p; i <= limit; i += p {
				composite[i] = true
			}
		}
	}
	return composite
}

type division struct {
	divisor, reciprocal uint64
}

func newDivision(divisor uint64) division {
	reciprocal, _ := bits.Div64(1, 0, divisor)
	return division{divisor, reciprocal}
}

func (d division) quotient(numerator uint64) uint64 {
	q, _ := bits.Mul64(numerator, d.reciprocal)
	if numerator-q*d.divisor >= d.divisor {
		q++
	}
	return q
}

func (d division) remainder(numerator uint64) uint64 {
	return numerator - d.quotient(numerator)*d.divisor
}

type sievePrime struct{ value, square uint64 }

type progressions struct {
	prefixProducts []uint64
	marked         []bool
	base           []sievePrime
}

func inverseModQ(a uint64, div division) uint64 {
	if a == 1 {
		return 1
	}
	// For prime q and 1<a<q, a^-1 = -(q/a)*(q%a)^-1 mod q.
	quotient := div.divisor / a
	r := div.divisor - quotient*a
	return div.divisor - div.remainder(quotient*inverseModQ(r, div))
}

type witness struct {
	q, k, p uint64
	first   [7]uint64
}

func (s *progressions) findWitness(q, required uint64) witness {
	blockSize := min(uint64(len(s.marked)), max(4096, 15*required))
	stride := 2 * q
	qDiv := newDivision(q)
	strideDiv := newDivision(stride)
	have := uint64(0)
	found := witness{q: q}
	lastPossible := (primeCutoff + 1) / stride
	for lower := uint64(1); lower <= lastPossible; lower += blockSize {
		upper := min(lower+blockSize-1, lastPossible)
		maxP := stride*upper - 1
		if s.base[len(s.base)-1].square <= maxP {
			// The supplied base-prime sieve is smaller than the required root.
			return witness{q: q}
		}
		marked := s.marked[:upper-lower+1]
		clear(marked)
		baseCount := sort.Search(len(s.base), func(i int) bool { return s.base[i].square > maxP })
		// Invert the product of the base primes once. Walking backward uses
		// its inverse and the saved prefix products to recover each inverse.
		product := uint64(1)
		for i, prime := range s.base[:baseCount] {
			s.prefixProducts[i] = product
			if prime.value != q {
				product = qDiv.remainder(product * prime.value)
			}
		}
		inverseProduct := inverseModQ(product, qDiv)
		for i := baseCount - 1; i >= 0; i-- {
			prime := s.base[i]
			r := prime.value
			if r == q {
				continue
			}
			t := q - qDiv.remainder(inverseProduct*s.prefixProducts[i])
			inverseProduct = qDiv.remainder(inverseProduct * r)
			if t&1 == 0 {
				t += q
			}
			// t is odd and t*r == -1 mod q, so 1+t*r is divisible
			// by 2*q. Its quotient is k=(2*q)^-1 mod r, with 0<k<r.
			first := strideDiv.quotient(1 + t*r)
			// Only mark 2*k*q-1 >= r^2. In particular, retain p=r.
			minimum := max(lower, strideDiv.quotient(prime.square+stride-1))
			if first < minimum {
				first += r
				if first < minimum {
					first += ((minimum - first + r - 1) / r) * r
				}
			}
			for k := first; k <= upper; k += r {
				marked[k-lower] = true
			}
		}
		for i, composite := range marked {
			if !composite {
				have++
				k := lower + uint64(i)
				p := stride*k - 1
				if have <= uint64(len(found.first)) {
					found.first[have-1] = p
				}
				if have == required {
					found.k, found.p = k, p
					return found
				}
			}
		}
	}
	return witness{q: q}
}

type batch struct{ lower, upper uint64 }
type result struct {
	batch
	witnesses []witness
	elapsed   time.Duration
}

func verify(lower, upper, required uint64, csvPath string) error {
	const batchSize = 100_000
	// The built-in range leaves room to expand the k-sieve beyond the
	// standard 200,000 positions while keeping initialization small.
	// A larger actual k is reported as a failed verification.
	base := []sievePrime{}
	for i, composite := range sieve(3_000_000) {
		if i > 2 && !composite {
			r := uint64(i)
			base = append(base, sievePrime{r, r * r})
		}
	}
	composite := sieve(upper)
	jobs := make(chan batch, int((upper-lower)/batchSize)+1)
	for a := lower; a < upper; a += batchSize {
		jobs <- batch{a, min(a+batchSize, upper)}
	}
	jobCount := len(jobs)
	close(jobs)
	workers := min(jobCount, runtime.GOMAXPROCS(0), 8)
	results := make(chan result, workers)
	for i := 0; i < workers; i++ {
		go func() {
			s := progressions{
				prefixProducts: make([]uint64, len(base)),
				marked:         make([]bool, 200_000),
				base:           base,
			}
			for job := range jobs {
				start := time.Now()
				found := []witness{}
				for q := job.lower + 1; q <= job.upper; q++ {
					if !composite[q] {
						found = append(found, s.findWitness(q, required))
					}
				}
				results <- result{job, found, time.Since(start)}
			}
		}()
	}
	var all []witness
	for i := 0; i < jobCount; i++ {
		r := <-results
		var largest witness
		failures := 0
		for _, w := range r.witnesses {
			if w.p == 0 {
				failures++
			}
			if w.p > largest.p {
				largest = w
			}
		}
		fmt.Printf("q in (%d,%d], count=%d, failures=%d, max p=%d at q=%d k=%d, elapsed %s\n",
			r.lower, r.upper, len(r.witnesses), failures, largest.p, largest.q, largest.k, r.elapsed.Round(time.Millisecond))
		all = append(all, r.witnesses...)
	}
	sort.Slice(all, func(i, j int) bool { return all[i].q < all[j].q })
	var largest witness
	var largestK witness
	var largestEarly [7]witness
	for _, w := range all {
		if w.p == 0 {
			return fmt.Errorf("missing verified witness for q=%d", w.q)
		}
		if w.p > largest.p {
			largest = w
		}
		if w.k > largestK.k {
			largestK = w
		}
		for i, p := range w.first {
			if p > largestEarly[i].first[i] {
				largestEarly[i] = w
			}
		}
	}
	if csvPath != "" {
		f, err := os.Create(csvPath)
		if err != nil {
			return err
		}
		buf := bufio.NewWriter(f)
		fmt.Fprintf(buf, "q,k_of_witness_%d,p_of_witness_%d", required, required)
		for i := range largestEarly {
			fmt.Fprintf(buf, ",p_of_witness_%d", i+1)
		}
		fmt.Fprintln(buf)
		for _, w := range all {
			fmt.Fprintf(buf, "%d,%d,%d", w.q, w.k, w.p)
			for _, p := range w.first {
				fmt.Fprintf(buf, ",%d", p)
			}
			fmt.Fprintln(buf)
		}
		if err := buf.Flush(); err != nil {
			f.Close()
			return err
		}
		if err := f.Close(); err != nil {
			return err
		}
	}
	fmt.Printf("Verified q in (%d,%d], primes=%d, required=%d, p cutoff=%d\n",
		lower, upper, len(all), required, primeCutoff)
	fmt.Printf("Largest p=%d at q=%d k=%d. Largest k=%d at q=%d p=%d.\n",
		largest.p, largest.q, largest.k, largestK.k, largestK.q, largestK.p)
	for i, w := range largestEarly {
		fmt.Printf("Largest witness %d has p=%d at q=%d.\n", i+1, w.first[i], w.q)
	}
	return nil
}

func main() {
	lower := flag.Uint64("lower", 100_000, "exclusive lower q endpoint")
	upper := flag.Uint64("upper", 1_000_000, "inclusive upper q endpoint")
	required := flag.Uint64("count", 1_120, "number of progression primes to verify per q")
	csvPath := flag.String("csv", "", "optional CSV output with the witness endpoint of each q")
	flag.Parse()
	if flag.NArg() != 0 || *lower < 100_000 || *upper > 10_000_000 || *lower >= *upper || *required < 8 || *required > 14_473 {
		fmt.Fprintln(os.Stderr, "use 100000 <= lower < upper <= 10000000 and 8 <= count <= 14473")
		os.Exit(2)
	}
	start := time.Now()
	if err := verify(*lower, *upper, *required, *csvPath); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
	fmt.Printf("Total elapsed %s\n", time.Since(start))
}
