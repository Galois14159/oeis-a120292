"""Independent checks for the reduced determinant numerator of OEIS A120292.

Run with Python 3.8+. The sieve and all inequalities are exact. The bridge
to unbounded x also uses Theorems 1.2 and 1.9 of arXiv:1802.00085.
Use --million-tail to check the sharp endpoint using NumPy and the Go witness CSV.
Use --two-million-tail to check the next sharp endpoint directly with NumPy.
Use --ten-million-tail to check the sharp endpoint for q <= 10^7 with NumPy.
Use --square-free [cutoff] to certify squarefreeness with NumPy and the Go verifier.
Use --square-free-segmented start cutoff to check p_n in (start, cutoff].
"""

from fractions import Fraction
from math import gcd, isqrt


def prime_table(limit):
    table = bytearray(b"\x01") * (limit + 1)
    table[:2] = b"\x00\x00"
    for d in range(2, isqrt(limit) + 1):
        if table[d]:
            table[d * d :: d] = bytes((limit - d * d) // d + 1)
    return table


def omega(m):
    count = 0
    d = 2
    while d * d <= m:
        while m % d == 0:
            count += 1
            m //= d
        d += 1
    return count + (m > 1)


def direct_determinant(primes):
    size = len(primes)
    matrix = [[Fraction(p, p + 1) if i == j else Fraction(1)
               for j, p in enumerate(primes)] for i in range(size)]
    result = Fraction(1)
    for i in range(size):
        pivot = matrix[i][i]
        if pivot == 0:
            raise ArithmeticError("Unexpected zero leading minor")
        result *= pivot
        for j in range(i + 1, size):
            ratio = matrix[j][i] / pivot
            for k in range(i + 1, size):
                matrix[j][k] -= ratio * matrix[i][k]
    return result


def verify_small(upper, table):
    primes = []
    numerator, denominator = -1, 1
    for p in range(2, upper + 1):
        if not table[p]:
            continue
        primes.append(p)
        numerator += p + 1
        denominator *= p + 1
        reduced = numerator // gcd(numerator, denominator)
        if omega(reduced) > 2:
            raise ArithmeticError((len(primes), p, reduced))
        if len(primes) <= 15:
            actual = direct_determinant(primes)
            expected = Fraction((-1) ** (len(primes) + 1) * numerator, denominator)
            if actual != expected:
                raise ArithmeticError((len(primes), actual, expected))
    return len(primes)


def certified_through(cutoff, table):
    # For L <= p_n < 2L, use all denominator factors from primes <= L.
    # For x >= 2, N(x) <= sum_{k=2}^x (k+1) - 1 <= x^2.
    # If q is the least surviving prime and Omega >= 3, then
    # q^(3+v_q(D)) <= N. The loop eliminates that inequality for each q.
    start = 32768
    direct_count = verify_small(min(start, cutoff), table)
    if cutoff < start:
        return direct_count, 0
    block_count = 0
    while start <= cutoff:
        stop = min(2 * start - 1, cutoff)
        # All odd numbers through stop contribute at most
        # 2+4+...+2h. Omitting 1, adding 2, and subtracting 1 net to zero.
        h = (stop + 1) // 2
        upper = h * (h + 1)
        q = 2
        while q ** 3 <= upper:
            if table[q]:
                lower = q ** 3
                # For a short initial segment try p=-1 mod q exactly.
                for p in range(q - 1, min(start, len(table) - 1) + 1, q):
                    if table[p]:
                        shifted = p + 1
                        while shifted % q == 0:
                            shifted //= q
                            lower *= q
                        if lower > upper:
                            break
                if lower <= upper:
                    # Beyond the table this only arises for large q, where
                    # a few exact trial divisions suffice.
                    first = ((len(table) + q) // q) * q - 1
                    for p in range(first, start + 1, q):
                        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
                            continue
                        shifted = p + 1
                        while shifted % q == 0:
                            shifted //= q
                            lower *= q
                        if lower > upper:
                            break
                if lower <= upper:
                    raise ArithmeticError(("insufficient witnesses", start, stop, q))
            q += 1
        block_count += 1
        start *= 2
    return direct_count, block_count


def bridge_to_analytic_bound(table):
    # Find when the denominator first has enough powers of each q<=100000
    # to cancel v_q(N) for every possible N <= (10^11)^2.
    upper = 10 ** 22
    last_witness = (0, 0)
    count = 0
    for q in range(2, 100001):
        if not table[q]:
            continue
        count += 1
        power = q
        for p in range(q - 1, len(table), q):
            if not table[p]:
                continue
            shifted = p + 1
            while shifted % q == 0:
                shifted //= q
                power *= q
            if power > upper:
                last_witness = max(last_witness, (p, q))
                break
        else:
            raise ArithmeticError(("sieve too short", q))
    return count, last_witness


def verify_million_tail():
    import csv
    from pathlib import Path
    import numpy as np

    with Path(__file__).with_name("medium-prime-witnesses.csv").open() as src:
        rows = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(src)]
    table = prime_table(1_000_000)
    primes_q = [q for q in range(100_001, len(table)) if table[q]]
    assert [r["q"] for r in rows] == primes_q and len(rows) == 68_906
    end = max(r["p_of_witness_2"] for r in rows)
    for r in rows:
        q = r["q"]
        assert r["p_of_witness_3"] ** 2 < q ** 3
        assert r["p_of_witness_1120"] ** 2 < q ** 4

    # The odd sieve includes every odd number up to end, which is prime.
    odd = np.ones((end + 1) // 2, dtype=np.bool_)
    odd[0] = False
    for d in range(3, isqrt(end) + 1, 2):
        if odd[d // 2]:
            odd[d * d // 2 :: d] = False
    primes = np.r_[np.int32(2), (2 * np.flatnonzero(odd) + 1).astype(np.int32)]
    del odd
    # The sum of end terms of size <= end+1 fits in a signed 64-bit integer.
    assert end * (end + 1) < 2 ** 63
    numerators = np.cumsum(primes + 1, dtype=np.int64) - 1
    assert int(numerators[-1]) < primes_q[0] ** 3
    start = 100_000_000
    hits = []
    for row in rows:
        q = row["q"]
        first, second = row["p_of_witness_1"], row["p_of_witness_2"]
        if second <= start:
            continue
        # With two witnesses N < q^3 precludes survival. Before the second
        # witness p+1 <= end+1 < q^2, so the first contributes exactly once.
        assert first + 1 < q * q
        for low, high, divisor in [(start, first, q), (max(start, first), second, q * q)]:
            if low >= high:
                continue
            left, right = np.searchsorted(primes, [low, high])
            for offset in np.flatnonzero(numerators[left:right] % divisor == 0):
                i = left + offset
                hits.append((int(primes[i]), int(i + 1), q, int(numerators[i]), int(primes[i + 1])))
    latest = max(hits)
    assert latest == (147861143, 8330830, 919447, 597419766869678, 147861151)
    print(f"{len(hits)} surviving (n,q) pairs between {start} and {end}.")
    print("Last (p_n, n, q, N_n, p_(n+1)) =", latest)


def verify_two_million_tail():
    import numpy as np

    # The complete progression sieve places the second witness of every
    # prime in (10^6, 2*10^6] at or before this prime.
    end = 506_013_973
    start = 356_013_973
    odd = np.ones((end + 1) // 2, dtype=np.bool_)
    odd[0] = False
    for p in range(3, isqrt(end) + 1, 2):
        if odd[p // 2]:
            odd[p * p // 2 :: p] = False
    moduli = 2 * np.flatnonzero(odd[500_000:1_000_000]) + 1_000_001
    assert len(moduli) == 70_435
    first = np.zeros_like(moduli)
    second = np.zeros_like(moduli)
    for k in range(1, (end + 1) // (2 * int(moduli[0])) + 1):
        pending = np.flatnonzero((second == 0) & (2 * k * moduli - 1 <= end))
        witnesses = 2 * k * moduli[pending] - 1
        found = pending[odd[witnesses // 2]]
        repeats = first[found] != 0
        second[found[repeats]] = 2 * k * moduli[found[repeats]] - 1
        first[found[~repeats]] = 2 * k * moduli[found[~repeats]] - 1
    assert np.all(second > first) and int(second.max()) == end
    # p+1<q^2, so both first and second witnesses contribute exactly one unit.
    assert end + 1 < int(moduli[0]) ** 2
    intervals = []
    for i in np.flatnonzero(second > start):
        q = int(moduli[i])
        split, stop = int(first[i]), int(second[i])
        if start < split:
            intervals.append((start, split, q, q))
        intervals.append((max(start, split), stop, q*q, q))

    # Work in blocks to avoid materializing all 26 million prefix sums.
    # The odd-prime table starts at 1. The prime 2 accounts for N=2, n=1.
    count, total = 1, 2
    hits = []
    for offset in range(0, len(odd), 4_000_000):
        primes = 2 * (offset + np.flatnonzero(odd[offset:offset + 4_000_000])) + 1
        numerators = total + np.cumsum(primes + 1, dtype=np.int64)
        for lower, upper, divisor, q in intervals:
            if primes[-1] < lower or primes[0] >= upper:
                continue
            left, right = np.searchsorted(primes, [lower, upper])
            for j in (left + np.flatnonzero(numerators[left:right] % divisor == 0)):
                hits.append((int(primes[j]), count + int(j) + 1, q, int(numerators[j])))
        total = int(numerators[-1])
        count += len(primes)
    assert (count, total) == (26_655_523, 6_555_503_700_193_586)
    assert total < int(moduli[0]) ** 3
    assert len(hits) == 2
    latest = max(hits)
    assert latest == (358_898_513, 19_255_414, 1_992_181, 3_356_874_614_213_072)
    first_odd_index = latest[0] // 2 + 1
    next_offset = int(np.flatnonzero(odd[first_odd_index:first_odd_index + 100])[0])
    after = 2 * (first_odd_index + next_offset) + 1
    assert after == 358_898_537
    print("Last (p_n, n, q, N_n) =", latest, "Next prime =", after)


def prime_count_and_sum(limit):
    # The distinct quotients floor(limit / j) are closed under division
    # by a positive integer, with flooring. Store only these endpoints.
    root = isqrt(limit)
    endpoints = [limit // j for j in range(1, limit // (root + 1) + 1)]
    endpoints.extend(range(root, 0, -1))
    counts = {v: v - 1 for v in endpoints}
    sums = {v: v * (v + 1) // 2 - 1 for v in endpoints}
    for p in range(2, root + 1):
        if counts[p] == counts[p - 1]:
            continue
        count_before = counts[p - 1]
        sum_before = sums[p - 1]
        square = p * p
        for v in endpoints:
            if v < square:
                break
            quotient = v // p
            counts[v] -= counts[quotient] - count_before
            sums[v] -= p * (sums[quotient] - sum_before)
    return counts[limit], sums[limit]


def progression_prime_indices(values, np):
    # Miller–Rabin bases 2, 7, 61 suffice below 4,759,123,141. Here all
    # inputs are odd and below 3*10^9 so modular products fit in int64.
    active = np.arange(len(values))
    for base in (2, 7, 61):
        if not len(active):
            break
        moduli = values[active]
        exponent = moduli - 1
        odd_part = exponent.copy()
        while np.any(even := (odd_part % 2 == 0)):
            odd_part[even] //= 2
        powers = np.full(len(moduli), base, dtype=np.int64)
        result = np.ones(len(moduli), dtype=np.int64)
        bits = odd_part.copy()
        for _ in range(int(bits.max()).bit_length()):
            result = np.where(bits & 1, (result * powers) % moduli, result)
            powers = (powers * powers) % moduli
            bits >>= 1
        passed = (result == 1) | (result == exponent)
        unfinished = np.flatnonzero(~passed)
        while len(unfinished):
            odd_part[unfinished] *= 2
            unfinished = unfinished[odd_part[unfinished] < exponent[unfinished]]
            squared = result[unfinished] ** 2 % moduli[unfinished]
            result[unfinished] = squared
            hits = squared == exponent[unfinished]
            passed[unfinished[hits]] = True
            unfinished = unfinished[~hits]
        active = active[passed]
    return active


def odd_primes_in_segment(low, high, base_primes, np):
    first_odd = max(3, low | 1)
    odd = np.ones((high - first_odd + 2) // 2, dtype=np.bool_)
    for p in base_primes:
        if p == 2:
            continue
        if p * p > high:
            break
        first_multiple = max(p * p, ((first_odd + p - 1) // p) * p)
        if first_multiple % 2 == 0:
            first_multiple += p
        odd[(first_multiple - first_odd) // 2::p] = False
    return first_odd + 2 * np.flatnonzero(odd).astype(np.int64, copy=False)


def is_prime_by_trial_division(number, base_primes):
    if number < 2:
        return False
    for p in base_primes:
        if p * p > number:
            break
        if number % p == 0:
            return False
    return True


def reduced_with_known_factor(numerator, endpoint, q, base_primes):
    # Strip the certified surviving q first to keep trial factorization small.
    factors = {}
    remaining = numerator
    factors[q] = 0
    while remaining % q == 0:
        remaining //= q
        factors[q] += 1
    table = prime_table(isqrt(remaining))
    for r in range(2, len(table)):
        if r * r > remaining:
            break
        if table[r] and remaining % r == 0:
            factors[r] = 0
            while remaining % r == 0:
                remaining //= r
                factors[r] += 1
    if remaining > 1:
        factors[remaining] = 1
    reduced = numerator
    for r, exponent in factors.items():
        for p in range(r - 1, endpoint + 1, r):
            if not is_prime_by_trial_division(p, base_primes):
                continue
            shifted = p + 1
            while exponent and shifted % r == 0:
                shifted //= r
                reduced //= r
                exponent -= 1
            if exponent == 0:
                break
    return reduced


def verify_ten_million_tail():
    import numpy as np

    # The 761-witness certificate and the analytic tail bound cover all later
    # primes once every modulus has its first two witnesses. The bound below
    # also exceeds the sharp endpoint already certified for q <= 2*10^6.
    end = 2_366_594_173
    start = 358_898_514
    table = prime_table(10_000_000)
    prime_offsets = np.flatnonzero(np.frombuffer(table, dtype=np.uint8)[2_000_001:])
    moduli = 2_000_001 + prime_offsets.astype(np.int64, copy=False)
    del prime_offsets
    del table
    if len(moduli) != 515_646:
        raise ArithmeticError(("wrong prime modulus count", len(moduli)))
    first = np.zeros_like(moduli)
    second = np.zeros_like(moduli)
    pending = np.arange(len(moduli))
    for k in range(1, (end + 1) // (2 * int(moduli[0])) + 1):
        pending = pending[2 * k * moduli[pending] - 1 <= end]
        if not len(pending):
            break
        candidates = 2 * k * moduli[pending] - 1
        prime_indices = progression_prime_indices(candidates, np)
        found = pending[prime_indices]
        is_second = first[found] != 0
        first[found[~is_second]] = candidates[prime_indices[~is_second]]
        second[found[is_second]] = candidates[prime_indices[is_second]]
        pending = pending[second[pending] == 0]
    if not np.all((first > 0) & (second > first)) or int(second.max()) != end:
        raise ArithmeticError("Missing first or second progression witnesses")
    if end + 1 >= int(moduli[0]) ** 2:
        raise ArithmeticError("An early progression witness could have valuation above one")
    count, sum_primes = prime_count_and_sum(end)
    total = sum_primes + count - 1
    if total >= int(moduli[0]) ** 3:
        raise ArithmeticError("Two witnesses do not suffice at the tail endpoint")
    print(f"Checked {len(moduli)} moduli. At p <= {end}, n={count}, N={total}.", flush=True)
    base_table = prime_table(isqrt(2 * end))
    base_primes = [p for p, prime in enumerate(base_table) if prime]

    block_size = 16_000_000
    for high in range(end, start - 1, -block_size):
        low = max(start, high - block_size + 1)
        primes = odd_primes_in_segment(low, high, base_primes, np)
        if not len(primes):
            continue
        prefixes = np.cumsum(primes + 1, dtype=np.int64)
        earlier_count = count - len(primes)
        earlier_total = total - int(prefixes[-1])
        prefixes += earlier_total
        latest = None
        for i in np.flatnonzero(second > low):
            q = int(moduli[i])
            split, stop = int(first[i]), int(second[i])
            left, right = np.searchsorted(primes, [split, stop])
            for begin, end_index, divisor in [(0, left, q), (left, right, q*q)]:
                matches = np.flatnonzero(prefixes[begin:end_index] % divisor == 0)
                if len(matches):
                    j = begin + int(matches[-1])
                    endpoint = int(primes[j])
                    hit = (endpoint, earlier_count + j + 1, q, int(prefixes[j]))
                    if latest is None or hit > latest:
                        latest = hit
        if latest:
            endpoint, n, q, numerator = latest
            # Bertrand's postulate gives a finite upper bound for the next prime.
            next_prime = next(
                p for p in range(endpoint + 2, 2 * endpoint, 2)
                if is_prime_by_trial_division(p, base_primes)
            )
            reduced = reduced_with_known_factor(numerator, endpoint, q, base_primes)
            print(f"Checked every prime endpoint in [{low}, {end}].")
            print(f"Last (p_n, n, q, N_n, a(n), p_(n+1)) = "
                  f"{latest + (reduced, next_prime)}")
            return
        count, total = earlier_count, earlier_total
    raise ArithmeticError("No match above the previously certified two-million endpoint")


def verify_strong_square_cases(cutoff):
    import re
    import subprocess
    from pathlib import Path

    executable = Path(__file__).with_name("search_a120292.exe")
    result = subprocess.run(
        [str(executable.resolve()), "--strong", str(cutoff)],
        capture_output=True, check=True, text=True,
    ).stdout
    summary = re.search(r"Matching pairs: (\d+)\.", result)
    supplied_pairs = [line for line in result.splitlines() if line.startswith("Pair ")]
    expected_pairs = []
    if cutoff >= 41:
        expected_pairs.append("Pair n=13 q=5 p_n=41 N=250 v_q(N)=3 v_q(D)=2")
    if (f"p_n <= {cutoff}, q | a_n and q^3 <= N_n." not in result
            or summary is None or int(summary[1]) != len(expected_pairs)
            or supplied_pairs != expected_pairs):
        raise ArithmeticError(f"Unexpected --strong certificate:\n{result}")
    # For the only pair in the certificate, the surviving q-exponent is one.
    # Any q with q^2 | a(n) must therefore have N_n < q^3.
    # Its exponent in N_n must be two and q cannot occur in D_n.
    print(f"Checked the Go certificate for p_n <= {cutoff}.", flush=True)


def verify_square_free(cutoff):
    import numpy as np

    verify_strong_square_cases(cutoff)
    odd = np.ones((cutoff + 1) // 2, dtype=np.bool_)
    odd[0] = False
    for q in range(3, isqrt(cutoff) + 1, 2):
        if odd[q // 2]:
            odd[q * q // 2 :: q] = False
    count = int(np.count_nonzero(odd)) + 1
    primes = np.empty(count, dtype=np.int32)
    primes[0] = 2
    cursor = 1
    block_size = 4_000_000
    for offset in range(0, len(odd), block_size):
        block = np.flatnonzero(odd[offset:offset + block_size])
        primes[cursor:cursor + len(block)] = 2 * (offset + block) + 1
        cursor += len(block)
    half_numerators = np.cumsum(primes, dtype=np.int64)
    for offset in range(0, count, block_size):
        block = half_numerators[offset:offset + block_size]
        block += np.arange(offset, offset + len(block), dtype=np.int64)
        if np.any(block % 2):
            raise ArithmeticError("Unexpected odd numerator")
        block //= 2

    max_half = int(half_numerators[-1])
    modulus_limit = isqrt(max_half)
    modulus_count = int(np.searchsorted(primes, modulus_limit, side="right"))
    # For q=2 no positive k satisfies 2k<q. For q=3 the first witness is p=2.
    moduli = primes[2:modulus_count].astype(np.int64)
    first = np.full(len(moduli), cutoff + 1, dtype=np.int32)
    multiplier = 1
    while True:
        eligible = np.searchsorted(moduli, (cutoff + 1) // (2 * multiplier), side="right")
        pending = np.flatnonzero(first[:eligible] == cutoff + 1)
        if not len(pending):
            break
        witnesses = 2 * multiplier * moduli[pending] - 1
        hits = odd[witnesses // 2]
        first[pending[hits]] = witnesses[hits]
        multiplier += 1

    # With no witness, use the last prefix. Otherwise use the prefix ending
    # strictly before the first p congruent to -1 modulo q.
    squares = moduli ** 2
    preceding = np.searchsorted(primes, first) - 1
    k_limits = np.minimum(half_numerators[preceding] // squares, (moduli - 1) // 2)
    active_count = int(np.count_nonzero(k_limits))
    expected_count = int(np.sum(k_limits))
    max_k = int(k_limits.max()) if active_count else 0
    print(f"Prime endpoints: {count}. Last prime: {primes[-1]}. Last N: {2 * max_half}.", flush=True)
    print(f"Moduli checked: {modulus_count} through {modulus_limit}. "
          f"Moduli with candidates: {active_count}.", flush=True)
    if max_k:
        index = int(np.argmax(k_limits))
        print(f"Largest k: {max_k} at q={moduli[index]}.", flush=True)
    found_candidates = 0
    square_divisors = []
    candidate_block_size = 500_000
    for k in range(1, max_k + 1):
        possible = np.flatnonzero(k <= k_limits)
        found_candidates += len(possible)
        for offset in range(0, len(possible), candidate_block_size):
            q_indices = possible[offset:offset + candidate_block_size]
            products = k * squares[q_indices]
            n_indices = np.searchsorted(half_numerators, products)
            for hit in np.flatnonzero(half_numerators[n_indices] == products):
                q_index = int(q_indices[hit])
                n_index = int(n_indices[hit])
                q = int(moduli[q_index])
                p = int(primes[n_index])
                numerator = 2 * int(half_numerators[n_index])
                # Independently confirm the absence of a denominator witness.
                if (numerator != 2 * k * q * q or numerator >= q ** 3
                        or np.any(odd[q - 1:(p + 1) // 2:q])):
                    raise ArithmeticError(("inconsistent square-divisor hit", n_index + 1, q))
                square_divisors.append((n_index + 1, p, q, numerator))
    if found_candidates != expected_count:
        raise ArithmeticError((found_candidates, expected_count))
    print(f"Candidates checked: {found_candidates}. Exact matches: {len(square_divisors)}.")
    if square_divisors:
        raise ArithmeticError(("square divisors (n, p_n, q, N_n)", square_divisors))
    print(f"All {count} terms with p_n <= {cutoff} are squarefree.")


def verify_square_free_segmented(start, cutoff):
    import numpy as np

    verify_strong_square_cases(cutoff)
    base_primes = [p for p, prime in enumerate(prime_table(isqrt(cutoff))) if prime]
    odd_count = (cutoff + 1) // 2
    start_index = (start + 1) // 2
    block_size = 1 << 21
    packed = np.empty((odd_count + 7) // 8, dtype=np.uint8)
    count = 0
    for offset in range(0, odd_count, block_size):
        stop = min(offset + block_size, odd_count)
        low = 2 * offset + 1
        high = 2 * stop - 1
        primes_in_block = odd_primes_in_segment(low, high, base_primes, np)
        flags = np.zeros(stop - offset, dtype=np.uint8)
        flags[primes_in_block // 2 - offset] = 1
        packed[offset // 8 : (stop + 7) // 8] = np.packbits(flags, bitorder="little")
        count += len(primes_in_block) - int(np.searchsorted(primes_in_block, start, side="right"))

    if not count:
        print(f"No prime endpoints in ({start}, {cutoff}].")
        return
    # The prefix values use 8 bytes per later endpoint and their prime labels use 4.
    # Leave room for the block arrays, interpreter, and verification subprocess.
    if packed.nbytes + 12 * count > 1_340_000_000:
        raise MemoryError("The packed sieve and endpoint arrays exceed the storage limit")
    endpoints = np.empty(count, dtype=np.uint32)
    halves = np.empty(count, dtype=np.int64)
    before_count, before_half, cursor, half = 1, 1, 0, 1
    for offset in range(0, odd_count, block_size):
        stop = min(offset + block_size, odd_count)
        flags = np.unpackbits(packed[offset // 8 : (stop + 7) // 8],
                              count=stop - offset, bitorder="little")
        prime_indices = offset + np.flatnonzero(flags)
        early = int(np.searchsorted(prime_indices, start_index))
        before_count += early
        before_half += int(np.sum(prime_indices[:early] + 1, dtype=np.int64))
        if early == len(prime_indices):
            half = before_half
            continue
        if cursor == 0:
            half = before_half
        later = prime_indices[early:]
        end = cursor + len(later)
        endpoints[cursor:end] = 2 * later + 1
        np.cumsum(later + 1, dtype=np.int64, out=halves[cursor:end])
        halves[cursor:end] += half
        half = int(halves[end - 1])
        cursor = end
    if cursor != count:
        raise ArithmeticError(("inconsistent endpoint count", count, cursor))

    smallest = before_half + 1
    largest = int(halves[-1])
    last_modulus = isqrt(largest)
    print(f"Prime endpoints in ({start}, {cutoff}]: {count}; first index: {before_count + 1}; "
          f"last index and prime: {before_count + count}, {endpoints[-1]}; last N: {2 * largest}.",
          flush=True)
    num_moduli = 0
    num_candidates = 0
    checked_candidates = 0
    num_hits = 0
    for offset in range(0, (last_modulus + 1) // 2, block_size):
        stop = min(offset + block_size, (last_modulus + 1) // 2)
        flags = np.unpackbits(packed[offset // 8 : (stop + 7) // 8],
                              count=stop - offset, bitorder="little")
        moduli = 2 * (offset + np.flatnonzero(flags)) + 1
        moduli = moduli[moduli >= 5]
        num_moduli += len(moduli)
        squares = moduli ** 2
        lower = (smallest + squares - 1) // squares
        upper = np.minimum(largest // squares, (moduli - 1) // 2)
        eligible = lower <= upper
        moduli, squares, lower, upper = (arr[eligible] for arr in (moduli, squares, lower, upper))
        if not len(moduli):
            continue

        first = np.full(len(moduli), cutoff + 1, dtype=np.uint32)
        pending = np.arange(len(moduli))
        multiplier = 1
        while len(pending):
            candidates = 2 * multiplier * moduli[pending] - 1
            within = candidates <= cutoff
            pending, candidates = pending[within], candidates[within]
            bit_indices = candidates // 2
            is_prime = ((packed[bit_indices // 8] >> (bit_indices % 8)) & 1) != 0
            first[pending[is_prime]] = candidates[is_prime]
            pending = pending[~is_prime]
            multiplier += 1

        preceding = np.searchsorted(endpoints, first) - 1
        # If the witness precedes the window, no value above before_half can occur before it.
        before_first = np.where(preceding >= 0, halves[preceding], before_half)
        upper = np.minimum(upper, before_first // squares)
        active = lower <= upper
        moduli, squares, lower, upper = (arr[active] for arr in (moduli, squares, lower, upper))
        if not len(moduli):
            continue
        num_candidates += int(np.sum(upper - lower + 1))
        for k in range(int(lower.min()), int(upper.max()) + 1):
            indices = np.flatnonzero((lower <= k) & (k <= upper))
            checked_candidates += len(indices)
            products = k * squares[indices]
            positions = np.searchsorted(halves, products)
            for hit in np.flatnonzero(halves[positions] == products):
                q = int(moduli[indices[hit]])
                position = int(positions[hit])
                endpoint = int(endpoints[position])
                numerator = 2 * int(halves[position])
                number_of_primes, sum_of_primes = prime_count_and_sum(endpoint)
                if (number_of_primes != before_count + position + 1
                        or sum_of_primes + number_of_primes - 1 != numerator):
                    raise ArithmeticError(("inconsistent prefix at square hit", endpoint, q))
                reduced = reduced_with_known_factor(numerator, endpoint, q, base_primes)
                if reduced % (q * q):
                    raise ArithmeticError(("inconsistent denominator at square hit", endpoint, q))
                from sympy import factorint

                factors = factorint(reduced)
                print(f"Square hit n={number_of_primes} p_n={endpoint} q={q} "
                      f"N={numerator} a(n)={reduced} factors={factors}.", flush=True)
                num_hits += 1

    if checked_candidates != num_candidates:
        raise ArithmeticError(("inconsistent candidate count", num_candidates, checked_candidates))
    print(f"Odd prime moduli q>=5 checked: {num_moduli} through {last_modulus}. "
          f"Candidates checked: {checked_candidates}. Exact matches: {num_hits}.", flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--million-tail", action="store_true")
    modes.add_argument("--two-million-tail", action="store_true")
    modes.add_argument("--ten-million-tail", action="store_true")
    modes.add_argument("--square-free", nargs="?", const=510_000_000, type=int, metavar="CUTOFF")
    modes.add_argument("--square-free-segmented", nargs=2, type=int, metavar=("START", "CUTOFF"))
    args = parser.parse_args()
    if args.square_free_segmented is not None:
        start, cutoff = args.square_free_segmented
        if not 2 <= start < cutoff <= 4_000_000_000:
            parser.error("--square-free-segmented requires 2 <= START < CUTOFF <= 4000000000")
        verify_square_free_segmented(start, cutoff)
        raise SystemExit(0)
    if args.square_free is not None:
        if not 2 <= args.square_free <= 510_000_000:
            parser.error("--square-free cutoff must be between 2 and 510000000")
        verify_square_free(args.square_free)
        raise SystemExit(0)
    if args.two_million_tail:
        verify_two_million_tail()
        raise SystemExit(0)
    if args.ten_million_tail:
        verify_ten_million_tail()
        raise SystemExit(0)
    if args.million_tail:
        verify_million_tail()
        raise SystemExit(0)
    table = prime_table(64_000_000)
    n, blocks = certified_through(1_000_000_000, table)
    print(f"Directly verified {n} terms, with 15 rational determinants.")
    print(f"Certified p_n <= 10^9 using {blocks} dyadic blocks.")
    count, (p, q) = bridge_to_analytic_bound(table)
    print(f"All {count} primes <= 100000 covered at p_n >= {p}.")
    print(f"The last required witness is p={p} for q={q}.")
