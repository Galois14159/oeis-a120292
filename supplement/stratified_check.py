"""Check a fixed stratified sample of denominator claims by ordinary trial division.

Run with Python 3.8+ and -B. No external data, packages, or Go code are used.
The checked intervals are open at the left endpoint and closed at the right.
"""

from math import isqrt

from quick_check import Q, R, X0, prime_by_division, primes_up_to, require


def sample_moduli(lower, upper, trial_primes, strata=64):
    for i in range(strata):
        left = lower + (upper - lower) * i // strata
        right = lower + (upper - lower) * (i + 1) // strata
        # The same rule in every stratum: first prime at or above its midpoint.
        start = max(left + 1, (left + right + 1) // 2)
        q = next((n for n in range(start, right + 1) if prime_by_division(n, trial_primes)), None)
        require(q is not None, f"empty top half of stratum ({left},{right}]")
        yield q


def check_modulus(q, target, trial_primes, max_k):
    witnesses = []
    exponent = 0
    for k in range(1, max_k + 1):
        p = 2 * k * q - 1
        if prime_by_division(p, trial_primes):
            witnesses.append(p)
            multiple = p + 1
            while multiple % q == 0:
                exponent += 1
                multiple //= q
            if len(witnesses) >= 2 and exponent >= target:
                require(p < X0, "cutoff")
                return witnesses, exponent
    raise ValueError(f"insufficient witnesses at q={q} in first {max_k} candidates")


if __name__ == "__main__":
    max_k = 1024
    trials = primes_up_to(isqrt(2 * max_k * Q))
    upper_bound = 22_478_556_640_047_360_544_217_687_080
    boundaries = [23, 10**4, 10**6, 10**8, R, 4_500_000_000, 7_500_000_000, Q]
    print("lower,upper,q,required_valuation,verified_valuation,witnesses,p1,p2,last_p")
    checked = 0
    for lower, upper in zip(boundaries, boundaries[1:]):
        for q in sample_moduli(lower, upper, trials):
            target = 2
            if upper <= R:
                target = 0
                power = 1
                while power * q <= upper_bound:
                    power *= q
                    target += 1
            hits, observed = check_modulus(q, target, trials, max_k)
            print(f"{lower},{upper},{q},{target},{observed},{len(hits)},{hits[0]},{hits[1]},{hits[-1]}")
            checked += 1
    print(f"PASS. {checked} distinct sampled prime moduli in 7 ranges, 64 fixed strata each.")
