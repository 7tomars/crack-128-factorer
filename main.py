import os
from math import gcd, isqrt

e = os.environ
i = e.get('MAKEFUN_INPUT_DIR', '/input')
n = [f for f in os.listdir(i) if f.endswith('.in')][0]
a = list(map(int, open(i + '/' + n, 'rb').read().split()))

# small primes by sieve, grouped into chunks whose product fits in 62 bits
# so trial division is one C-level gcd per chunk instead of a mod per prime
lim = 1000
sieve = bytearray(b'\x01') * (lim + 1)
primes = []
for k in range(2, lim + 1):
    if sieve[k]:
        primes.append(k)
        sieve[k * k::k] = b'\x00' * len(sieve[k * k::k])
chunks = []
prod = 1
group = []
for p in primes:
    if prod * p > (1 << 62):
        chunks.append((prod, group))
        prod = 1
        group = []
    prod *= p
    group.append(p)
chunks.append((prod, group))


def is_prime(x):
    if x < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if x % p == 0:
            return x == p
    d = x - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    # deterministic for 64-bit integers
    for base in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if base % x == 0:
            continue
        y = pow(base, d, x)
        if y == 1 or y == x - 1:
            continue
        for _ in range(r - 1):
            y = y * y % x
            if y == x - 1:
                break
        else:
            return False
    return True


def pollard(x):
    if x % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 256
        while g == 1:
            xx = y
            for _ in range(r):
                y = (y * y + c) % x
            k = 0
            while k < r and g == 1:
                yy = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % x
                    q = q * abs(xx - y) % x
                g = gcd(q, x)
                k += m
            r <<= 1
        if g == x:
            g = 1
            while g == 1:
                yy = (yy * yy + c) % x
                g = gcd(abs(xx - yy), x)
        if g != x:
            return g
        c += 1


def factor(x, out):
    if x == 1:
        return
    if is_prime(x):
        out.append(x)
        return
    s = isqrt(x)
    if s * s == x:
        factor(s, out)
        factor(s, out)
        return
    d = pollard(x)
    factor(d, out)
    factor(x // d, out)


lines = []
cache = {}
for x0 in a[1:1 + a[0]]:
    if x0 in cache:
        lines.append(cache[x0])
        continue
    x = x0
    out = []
    for prod, group in chunks:
        if x == 1:
            break
        if gcd(x, prod) > 1:
            for p in group:
                while x % p == 0:
                    out.append(p)
                    x //= p
    if x > 1:
        factor(x, out)
    out.sort()
    cache[x0] = ' '.join(map(str, out))
    lines.append(cache[x0])

open(e.get('MAKEFUN_OUTPUT_DIR', '/output') + '/' + n[:-2] + 'out', 'w').write('\n'.join(lines))
