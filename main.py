"""Fast exact divisor sums sigma(X) for 2 <= X < 2**62.

Reads one case from MAKEFUN_INPUT_DIR (or /input): a single <id>.in file
holding N then N integers. Writes the answers to MAKEFUN_OUTPUT_DIR (or
/output)/<id>.out, one sigma(X) per line.

Method: primorial-gcd strip of prime factors below 1000, deterministic
Miller-Rabin for < 2**64, perfect-square shortcut, Pollard rho with
Brent's cycle search and batched gcds, sigma from the factorisation.
Everything is deterministic, so repeated runs write identical bytes.
"""

import os
from math import gcd, isqrt

# All primes below 1000.
_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Product of the primes below 1000. One gcd against it finds every small
# factor at once, so primes and large semiprimes skip trial division.
_PRIMORIAL = 1
for _p in _SMALL_PRIMES:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2**64 (Jaeschke / Sinclair).
_MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for 0 < n < 2**64. Caller strips factors < 1000."""
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = _MR_BASES_64
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
        s += 1
    nm1 = n - 1
    for a in bases:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):
    """One non-trivial factor of odd composite n (no factor < 1000).

    Pollard rho, Brent's cycle search, gcds batched 128 at a time. Each
    round first advances y unchecked, then replays the round with the
    batched gcd: the unchecked advance is a plain square-and-mod, far
    cheaper per step than the gcd batch's multiply-and-mod, so checking
    there too would cost more than the earlier detection saves. Tries
    several (start, constant) pairs; the sequence is deterministic.
    """
    gcd_local = gcd
    for y, c in ((2, 1), (3, 1), (2, 3), (5, 7), (3, 5), (7, 11),
                 (11, 13), (13, 17), (17, 19), (19, 23)):
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y if x >= y else y - x) % n
                g = gcd_local(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch swallowed the factor; walk back one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd_local(x - ys if x >= ys else ys - x, n)
            if g == n:
                continue
        return g
    # Unreachable for the inputs in range; kept so a failure is loud, not silent.
    raise ValueError("rho failed on %d" % n)


def _fermat(n, r):
    """A factor of n if its two prime factors are close (Fermat's method).

    r is isqrt(n). Probes at most 512 steps past the root: a pair of
    primes a few hundred apart is found almost for free, which Pollard
    rho would take tens of thousands of steps to split. Returns 0 if the
    probe misses.
    """
    a = r
    for _ in range(512):
        a += 1
        t = a * a - n
        s = isqrt(t)
        if s * s == t:
            return a - s
    return 0


def _factor(n, out):
    """Add n's prime factors (with multiplicity) into dict out."""
    while True:
        if n == 1:
            return
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            for p in _SMALL_PRIMES:
                if g == 1:
                    break
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    out[p] = out.get(p, 0) + e
                    while g % p == 0:
                        g //= p
            if n == 1:
                return
        if n < 1000000:
            # No factor below 1000 left, so a remainder under 1000**2 is prime.
            out[n] = out.get(n, 0) + 1
            return
        if _is_prime(n):
            out[n] = out.get(n, 0) + 1
            return
        r = isqrt(n)
        if r * r == n:
            # n is a square: factor the root, exponents double.
            sub = {}
            _factor(r, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + e + e
            return
        d = _fermat(n, r)
        if d <= 1:
            d = _rho(n)
        _factor(d, out)
        n //= d


def _sigma(n):
    fac = {}
    _factor(n, fac)
    s = 1
    for p, e in fac.items():
        s *= (pow(p, e + 1) - 1) // (p - 1)
    return s


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    case = None
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            case = name
            break
    if case is None:
        raise FileNotFoundError("no .in file in %s" % in_dir)
    with open(os.path.join(in_dir, case), "rb") as f:
        data = f.read().split()
    xs = [int(t) for t in data[1:]]
    cache = {}
    out = []
    for x in xs:
        s = cache.get(x)
        if s is None:
            s = _sigma(x)
            cache[x] = s
        out.append(str(s))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, case[:-3] + ".out"), "w") as f:
        f.write("\n".join(out))
        f.write("\n")


main()
