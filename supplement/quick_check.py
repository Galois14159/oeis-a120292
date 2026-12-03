"""Offline reproducibility checks for the finite verification of OEIS A120292."""

import csv
import hashlib
import sys
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path


Q = 21_000_000_000
R = 2_822_210_958
X0 = 10**15
ENDPOINT = 37_346_000_000_000_000
OEIS_DIGEST = "7ff07d2e704102711ab544deca7dbe762fefb23fda46d5d950f5443c7db3c715"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def primes_up_to(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p * p :: p] = bytes((limit - p * p) // p + 1)
    return [n for n, flag in enumerate(flags) if flag]


def prime_by_division(n, primes):
    """The supplied list contains every prime through floor(sqrt(n))."""
    if n < 2:
        return False
    for p in primes:
        if p * p > n:
            break
        if n % p == 0:
            return n == p
    return True


def log_lower(ratio):
    """Truncate log(ratio)=2*(t+t^3/3+...), t=(ratio-1)/(ratio+1)."""
    t = (ratio - 1) / (ratio + 1)
    require(0 <= t <= Fraction(1, 3), "logarithm range reduction")
    return 2 * sum(t**degree / degree for degree in range(1, 32, 2))


def arithmetic_checks():
    divisor = 69 * (X0.bit_length() - 1)
    u = (76 * X0**2 + 126 * X0 + 14450 + divisor - 1) // divisor
    require(u == 22_478_556_640_047_360_544_217_687_080, "value of U")
    require(R**3 <= u < (R + 1)**3, "integer cube root of U")
    # Equation (2) in the note uses C(X0) >= U. Sum each residue class
    # coprime to 30 starting at its first member greater than 1.
    wheel_bound = (2 + 1) + (3 + 1) + (5 + 1) - 1
    for first in range(2, 32):
        if gcd(first, 30) == 1:
            count = (X0 - first) // 30 + 1
            wheel_bound += count * (first + 1) + 15 * count * (count - 1)
    require(wheel_bound >= u, "strong-scan endpoint bound")
    require(23**2 * u > Q**3 and R**5 > Q**3, "two size comparisons")
    s = Fraction(38_159_002, 1_000_000)
    exponent = ENDPOINT.bit_length() - 1
    reduced = Fraction(ENDPOINT, 2**exponent)
    log_bound = exponent * log_lower(Fraction(2)) + log_lower(reduced)
    require(s < log_bound, "s < log(endpoint)")
    coefficient = 1 / (2*s) + 1 / (4*s**2) + 1 / (4*s**3) + 53 / (80*s**4)
    axler_bound = ENDPOINT + coefficient * ENDPOINT**2
    require(axler_bound < 2 * Q**3, "Axler upper bound < 2Q^3")
    print(f"U = {u}; floor(cube_root(U)) = {R}")
    print(f"C({X0}) = {wheel_bound} >= U")
    print(f"s = {s}; proven s < log({ENDPOINT}) by rational series")
    print(f"floor(B(endpoint,s)) = {axler_bound.numerator // axler_bound.denominator}")
    print(f"2 Q^3 = {2 * Q**3}; both size comparisons passed")


def direct_checks():
    primes = primes_up_to(10_000)
    for q in primes:
        if q > 19:
            break
        count = sum((p + 1) % q == 0 for p in primes)
        require(q**count > 2 * Q**3, f"too few small witnesses for {q}")
        print(f"q={q}, witnesses through 10000={count}, q^count > 2 Q^3")
    numerator, denominator = -1, 1
    digest = hashlib.sha256()
    for index, p in enumerate(primes[:282], 1):
        numerator += p + 1
        denominator *= p + 1
        a = numerator // gcd(numerator, denominator)
        digest.update(f"{index} {a}\n".encode("ascii"))
        if index == 13:
            require((p, numerator, a) == (41, 250, 5), "exceptional pair")
    # OEIS b120292.txt, retrieved 2026-12-03. Canonical form is "n a(n)\n".
    require(digest.hexdigest() == OEIS_DIGEST, "OEIS b-file digest mismatch")
    print(f"282 terms by exact gcd agree with the OEIS digest {OEIS_DIGEST}")


def extrema_checks():
    # Includes the first 300 candidates even for the largest tabulated modulus.
    trial_primes = primes_up_to(isqrt(600 * Q))
    table = Path(__file__).with_name("historical-aggregate.csv")
    with table.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["scan"] != "two-witnesses":
                continue
            q = int(row["q"])
            require(prime_by_division(q, trial_primes), f"tabulated modulus {q}")
            hits = []
            for k in range(1, 301):
                p = 2 * k * q - 1
                if prime_by_division(p, trial_primes):
                    hits.append(p)
                    if len(hits) == 2:
                        break
            require(len(hits) == 2, f"missing second witness for {q}")
            for key, actual in zip(("p1", "p2", "second_k"), (*hits, k)):
                if row[key]:
                    require(actual == int(row[key]), f"{key} mismatch for {q}")
            print(f"exemplar q={q}, p1={hits[0]}, p2={hits[1]}, k2={k}")


def strong_base_two(n):
    odd_part = n - 1
    twos = 0
    while odd_part % 2 == 0:
        odd_part //= 2
        twos += 1
    value = pow(2, odd_part, n)
    if value == 1 or value == n - 1:
        return True
    for _ in range(1, twos):
        value = value * value % n
        if value == n - 1:
            return True
    return False


def miller_rabin_corner():
    # The Go program skips a base when n divides that base. This lists every
    # such n surviving its trial divisions and lying in the base's active range.
    rows = [
        (38, 4_759_123_141, [
            (2, [2]), (7, [7]), (61, [61])]),
        (4_759_123_141, 350_269_456_337, [
            (4230279247111683200, [2]*7 + [5, 5, 19, 19, 991, 991, 1931, 1931]),
            (14694767155120705706, [2, 29, 277, 246557, 3709689913]),
            (16641139526367750375, [3, 5, 5, 5, 14347, 14347, 14683, 14683])]),
        (350_269_456_337, 55_245_642_489_451, [
            (2, [2]), (141889084524735, [3, 5, 3075593, 3075593]),
            (1199124725622454117, [322232233, 3721305949]),
            (11096072698276303650, [2] + [3]*7 + [5, 5, 11, 23, 127, 56197, 56197])]),
        (55_245_642_489_451, X0 + 1, [
            (2, [2]), (325, [5, 5, 13]), (9375, [3] + [5]*5),
            (28178, [2, 73, 193]), (450775, [5, 5, 13, 19, 73]),
            (9780504, [2, 2, 2, 3, 407521]), (1795265022, [2, 3, 299210837])]),
    ]
    trials = primes_up_to(isqrt(3_721_305_949))
    small_product = prod(primes_up_to(37))
    exceptional = set()
    for low, high, bases in rows:
        for base, factors in bases:
            require(prod(factors) == base, f"factorization of base {base}")
            divisors = {1}
            for factor in factors:
                require(prime_by_division(factor, trials), f"base factor {factor}")
                divisors |= {factor * d for d in divisors}
            exceptional.update(d for d in divisors if low <= d < high and gcd(d, small_product) == 1)
    require(exceptional == {61, 401079056743, 9459272301649}, "skipped-base candidates")
    require(prime_by_division(61, trials), "prime corner")
    for n in sorted(exceptional - {61}):
        require(not strong_base_two(n), f"strong base-2 test must reject {n}")
    print("skipped-base cases: 61 is prime; base 2 rejects 401079056743 and 9459272301649")


if __name__ == "__main__":
    print(f"Python {sys.version.split()[0]}; offline checks")
    arithmetic_checks()
    direct_checks()
    extrema_checks()
    miller_rabin_corner()
    print("PASS. Large scans, global extrema and the endpoint prime count require separate runs.")
