import os, math, random
from math import gcd, isqrt

B = 100000
_s = bytearray(b'\x01') * (B + 1)
_s[0:2] = b'\x00\x00'
for i in range(2, 318):
    if _s[i]:
        _s[i * i :: i] = b'\x00' * (((B - i * i) // i) + 1)
PRIMES = [i for i in range(2, B + 1) if _s[i]]
P = math.prod(PRIMES)

_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
# deterministic Miller-Rabin base sets, each bound is the largest n it proves
_MR_TIERS = (
    (3215031751, (2, 3, 5, 7)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
    (3825123056546413051, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)),
)
# beyond 2^63 the 7-base set is the standard BPSW-grade composite catcher
_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = _MR_BIG
    for bound, bs in _MR_TIERS:
        if n < bound:
            bases = bs
            break
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        m = s - 1
        while m:
            x = x * x % n
            if x == n - 1:
                break
            m -= 1
        else:
            return False
    return True

def pollard(n):
    if n % 2 == 0:
        return 2
    g = gcd
    c = 1
    while True:
        y = 2
        r = 1
        gv = 1
        while gv == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            ys = y
            while k < r and gv == 1:
                ys = y
                e = r - k
                if e > 128:
                    e = 128
                for _ in range(e):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                gv = g(q, n)
                k += 128
            r <<= 1
        if gv == n:
            gv = 1
            while gv == 1:
                ys = (ys * ys + c) % n
                gv = g(x - ys, n)
        if gv < n:
            return gv
        c += 1

def rec(m, out):
    stack = [m]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if is_prime(v):
            out.append(v)
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        d = pollard(v)
        stack.append(d)
        stack.append(v // d)

def factor_main(x):
    out = []
    while not x & 1:
        out.append(2)
        x >>= 1
    while True:
        d = gcd(x, P)
        if d == 1:
            break
        m = d
        for p in PRIMES:
            if p * p > m:
                break
            while m % p == 0:
                out.append(p)
                m //= p
        if m > 1:
            out.append(m)
        x //= d
    if x > 1:
        rec(x, out)
    out.sort()
    return out

def build(items, fn, outdir):
    return [fn(t) for t in items]

def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outp, exist_ok=True)
    fn = os.listdir(inp)[0]
    data = open(os.path.join(inp, fn)).read().split()
    n = int(data[0])
    toks = data[1:1 + n]
    def one(tok):
        return " ".join(map(str, factor_main(int(tok))))
    lines = build(toks, one, outp)
    with open(os.path.join(outp, os.path.basename(fn)[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

main()
