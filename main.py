"""Factor up to 128 integers below 2^62, fastest CPU time wins.

Strategy, cheapest test first:
  1. One gcd against the primorial of the primes up to 47 strips every
     small factor (and finishes smooth numbers outright).
  2. Deterministic Miller-Rabin for 64-bit integers (the seven-base set
     2, 325, 9375, 28178, 450775, 9780504, 1795265022 is proven exact for
     every n < 2^64) recognises primes with no search at all.
  3. Pollard's rho with Brent's cycle search and batched gcd splits what
     is left; a perfect-square check shortcuts prime squares.
Whole inputs are memoised, so a repeated number costs one dict lookup.
"""

import os
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
PRIMORIAL = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64 (n odd, no factor <= 47)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    """Return a proper factor of composite n (Brent's variant)."""
    attempt = 0
    while True:
        attempt += 1
        # Deterministic pseudo-random start derived from n and the attempt,
        # so runs are reproducible but a bad polynomial is never retried.
        y = (n * 2654435761 + attempt * 40503) % n
        c = attempt
        m = 256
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
                lim = m if m < r - k else r - k
                # Reduce q only every fourth factor: the product of four
                # residues is still small, and three of four modular
                # reductions are saved in the hot loop.
                cnt = 0
                for _ in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                    cnt += 1
                    if cnt == 4:
                        q %= n
                        cnt = 0
                g = gcd(q % n, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Polynomial collapsed onto n itself; try the next one.


def factor_into(n, out):
    """Append the prime factors of n to out (unsorted)."""
    while n > 1:
        if gcd(n, PRIMORIAL) > 1:
            for p in SMALL:
                while n % p == 0:
                    out.append(p)
                    n //= p
                if n == 1:
                    return
            continue
        if is_prime(n):
            out.append(n)
            return
        a = isqrt(n)
        if a * a == n:
            factor_into(a, out)
            factor_into(a, out)
            return
        d = rho(n)
        factor_into(d, out)
        n //= d


def solve(numbers):
    cache = {}
    lines = []
    for x in numbers:
        line = cache.get(x)
        if line is None:
            factors = []
            factor_into(x, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[x] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        values = list(map(int, data.split()))
        answer = solve(values[1:1 + values[0]])
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(answer)
    else:
        # No input directory: behave as a plain stdin/stdout filter.
        import sys
        values = list(map(int, sys.stdin.buffer.read().split()))
        if values:
            sys.stdout.write(solve(values[1:1 + values[0]]))


if __name__ == "__main__":
    main()
