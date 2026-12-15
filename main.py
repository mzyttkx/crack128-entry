import os
from math import gcd, isqrt

# Primes below 1000, sieved once at start.
def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if bs[i]]

SMALL = _sieve(1000)
# Primorial chunks for batched-gcd trial division: one gcd per chunk
# tells us whether any prime in the chunk divides n.
CHUNKS = []
_cur = 1
_grp = []
for _p in SMALL:
    if _cur.bit_length() > 512:
        CHUNKS.append((_cur, _grp))
        _cur, _grp = 1, []
    _cur *= _p
    _grp.append(_p)
CHUNKS.append((_cur, _grp))

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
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

def pollard_brent(n):
    if n % 2 == 0:
        return 2
    # Deterministic start/polynomial derived from n: same bytes every run.
    # A degenerate polynomial (g == n even after backtracking) retries with
    # the next constant instead of recursing.
    for attempt in range(64):
        d = _brent_attempt(n, n % 999983 + 1 + attempt, n % 1000003 + 2 + attempt)
        if d is not None:
            return d
    raise ArithmeticError("pollard-brent failed")

def _brent_attempt(n, c, y):
    m = 128
    g = r = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            for _ in range(min(m, r - k)):
                y = (y * y + c) % n
                q = q * abs(x - y) % n
            g = gcd(q, n)
            k += m
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
    return None if g == n else g

def _split(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _split(r, out)
        _split(r, out)
        return
    d = pollard_brent(n)
    _split(d, out)
    _split(n // d, out)

def factor(x):
    out = []
    n = x
    for primorial, primes in CHUNKS:
        if n == 1:
            break
        if gcd(n, primorial) == 1:
            continue
        for p in primes:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n > 1:
        rest = []
        _split(n, rest)
        out.extend(rest)
    out.sort()
    return out

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    cache = {}
    lines = []
    for x in nums[1:]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()
