"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Factor each X (trial division by the primes below 1000, a deterministic
Miller-Rabin test for < 2^64, Pollard-Brent rho for the rest), then
sigma = prod((p**(e+1) - 1) // (p - 1)) over the prime powers.
Reads the sole /input/<id>.in, writes /output/<id>.out; the directories
can be overridden with MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR, and with
no input file it falls back to stdin/stdout for local testing.
"""
import os
import sys
from math import gcd, isqrt


def small_primes():
    sieve = bytearray(b"\x01") * 1000
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i:1000:i] = b"\x00" * len(range(i * i, 1000, i))
    return [i for i, v in enumerate(sieve) if v]


PRIMES = small_primes()
# Sinclair's bases: deterministic Miller-Rabin for every n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
    d >>= s
    for a in BASES:
        a %= n
        if not a:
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
    """A nontrivial factor of composite n, by Pollard-Brent.

    Deterministic: start 2, polynomial x^2 + c for c = 1, 2, ...; if a
    cycle closes without splitting n (g == n even after backtracking),
    retry with the next c.
    """
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
            if r > 1 << 21:  # far past any expected cycle: restart
                g = n
        if g == n and r <= 1 << 21:
            g = 1
            while g == 1:  # backtrack one step at a time
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def add_factors(n, mult, fac):
    """Add the prime factorisation of n, exponents scaled by mult."""
    if n == 1:
        return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + mult
        return
    root = isqrt(n)
    if root * root == n:  # exact square: factor the root, double exponents
        add_factors(root, mult * 2, fac)
        return
    d = rho(n)
    add_factors(d, mult, fac)
    add_factors(n // d, mult, fac)


def sigma(x):
    fac = {}
    m = x
    for p in PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            fac[p] = e
    add_factors(m, 1, fac)
    result = 1
    for p, e in fac.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    names = [f for f in names if f.endswith(".in")] or names
    if names:
        with open(os.path.join(in_dir, names[0])) as f:
            data = f.read()
    else:
        data = sys.stdin.read()
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    text = "\n".join(lines) + "\n"
    if names:
        os.makedirs(out_dir, exist_ok=True)
        out_name = names[0].rsplit(".", 1)[0] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
