"""Factor up to 128 integers below 2^62 into primes, as fast as possible.

Strategy:
  * strip prime factors <= 1000 with one primorial gcd (the gcd's own
    prime factors are then read off by trial division up to its square
    root, which is short because the gcd is usually small),
  * perfect-square and perfect-cube shortcuts,
  * deterministic Miller-Rabin for < 2^64 (seven known bases, with smaller
    proven base sets for smaller inputs),
  * Pollard-Brent rho with an unrolled inner loop and batched gcd.
"""
from os import environ, listdir
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return tuple(i for i in range(2, limit + 1) if sieve[i])


_SMALL = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64.

    The caller strips prime factors <= 1000 first, so n > 10^6 here and
    odd; the base sets below are proven for the ranges stated (the
    seven-base set decides every n < 2^64, {2, 7, 61} every n < 2^32,
    and the first five / six prime bases decide n below the smallest
    strong pseudoprime to those bases)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        if a >= n:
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
    """Pollard-Brent: return a nontrivial factor of composite n."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                i = 0
                while i + 8 <= lim:
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    d8 = x - y
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * d8 % n
                    i += 8
                while i < lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i += 1
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Backtrack one step at a time inside the last batch.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1  # unlucky polynomial; retry with the next one


def factor(n, out):
    """Append the prime factors of n to out (unsorted)."""
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # g is the product of the distinct prime factors of n that are
        # <= 1000.  Trial-divide g only up to its square root; whatever
        # is left of g afterwards is prime.
        for p in _SMALL:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if n == 1:
                    return
        if g > 1:
            while n % g == 0:
                out.append(g)
                n //= g
            if n == 1:
                return
    # n now has no prime factor <= 1000, and neither does any divisor
    # of it, so a residual <= 10^6 is necessarily prime.
    stack = [n]
    while stack:
        m = stack.pop()
        if m <= 1000000:
            if m > 1:
                out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if m > 1000000000:
            c = round(m ** (1 / 3))
            while (c + 1) ** 3 <= m:
                c += 1
            while c ** 3 > m:
                c -= 1
            if c * c * c == m:
                stack.append(c)
                stack.append(c)
                stack.append(c)
                continue
        if is_prime(m):
            out.append(m)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data[1:]))
    cache = {}
    lines = []
    for x in nums:
        line = cache.get(x)
        if line is None:
            out = []
            factor(x, out)
            out.sort()
            line = " ".join(map(str, out))
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
