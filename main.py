"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Method, per distinct X:
  1. strip prime factors below 1000 with one gcd against their product;
  2. exact square / cube checks (prime squares and cubes are common);
  3. deterministic Miller-Rabin for 64-bit integers (Sinclair's bases,
     fewer bases below the published strong-pseudoprime thresholds);
  4. for a remaining composite, a capped Pollard-Brent search (catches
     medium factors), then Pollard p-1 in chunks up to B = 20000 using
     the C implementation of pow() (catches factors p with p-1 smooth),
     then full Pollard-Brent with fresh constants until it splits.
Sigma is the product over prime powers of (p^(e+1)-1)/(p-1), exact.

Input:  /input/<id>.in  (the only file there), else standard input.
Output: /output/<id>.out, else standard output.  One answer per line.
"""
import os
import sys
from math import gcd, isqrt

# Primes below 1000 (sieve) and their product, for batch trial division.
def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = sieve[i * i::i]
            sieve[i * i::i] = b"\x00" * len(step)
    return [i for i in range(limit) if sieve[i]]

_SMALL = _primes_below(1000)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin bases.  Below each threshold the listed
# first primes are known to decide primality (smallest strong
# pseudoprime to the first k primes); above them Sinclair's seven
# bases decide every integer below 2^64.
_MR_TABLE = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
)
_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64 (n odd, no factor below 1000)."""
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n-1
    d >>= s
    bases = _MR_BIG
    for limit, small_bases in _MR_TABLE:
        if n < limit:
            bases = small_bases
            break
    for a in bases:
        if a % n == 0:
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


def _brent(n, c, max_r=None):
    """Pollard rho with Brent cycle search; a nontrivial factor of n.

    With max_r set, gives up (returns None) once the search radius
    passes it, so the caller can try a cheaper method first.
    Returns None also if this polynomial cycles without splitting n.
    """
    y = 2
    g = 1
    r = 1
    q = 1
    x = ys = y
    while g == 1:
        if max_r is not None and r > max_r:
            return None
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
    if g == n:
        # The batch product hit every factor at once; walk the last
        # batch one step at a time to isolate one of them.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return None
    return g


# Pollard p-1 chunk exponents: ratios lcm(1..B2)/lcm(1..B1) for
# B = 2000, 6000, 20000, built lazily on first use.  Raising a to each
# ratio in turn and taking gcd(a-1, n) finds a factor p whenever p-1
# divides lcm(1..B); pow() does the exponentiation in C.
_P_MINUS_1_CHUNKS = None


def _p_minus_1_chunks():
    global _P_MINUS_1_CHUNKS
    if _P_MINUS_1_CHUNKS is None:
        bounds = (2000, 6000, 20000)
        primes = _primes_below(bounds[-1] + 1)
        chunks = []
        previous = 1
        for bound in bounds:
            exponent = 1
            for p in primes:
                if p > bound:
                    break
                q = p
                while q * p <= bound:
                    q *= p
                exponent *= q
            chunks.append(exponent // previous)
            previous = exponent
        _P_MINUS_1_CHUNKS = chunks
    return _P_MINUS_1_CHUNKS


def _p_minus_1(n):
    a = 2
    for ratio in _p_minus_1_chunks():
        a = pow(a, ratio, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            return None  # both factors smooth; let rho split it
    return None


def find_factor(n):
    """A nontrivial factor of composite n (no factor below 1000)."""
    if n.bit_length() > 40:
        # Cheap passes first: capped rho catches medium factors,
        # p-1 catches smooth p-1; hard semiprimes fall through.
        g = _brent(n, 1, max_r=512)
        if g is not None:
            return g
        g = _p_minus_1(n)
        if g is not None:
            return g
    c = 1
    while True:
        g = _brent(n, c)
        if g is not None:
            return g
        c += 1  # this polynomial cycled whole; try another constant


def _factor_remainder(n, factors):
    """Factor n (coprime to every prime below 1000) into `factors`.

    Stack entries are (value, multiplicity): a square pushes its root
    with doubled multiplicity, a cube with tripled, so prime powers
    never reach rho.
    """
    stack = [(n, 1)]
    while stack:
        n, mult = stack.pop()
        if n == 1:
            continue
        root = isqrt(n)
        if root * root == n:
            stack.append((root, mult * 2))
            continue
        # Cube check via float seed, verified exactly.
        approx = round(n ** (1.0 / 3.0))
        for cand in (approx - 1, approx, approx + 1):
            if cand > 1 and cand * cand * cand == n:
                stack.append((cand, mult * 3))
                break
        else:
            if is_prime(n):
                factors[n] = factors.get(n, 0) + mult
            else:
                d = find_factor(n)
                stack.append((d, mult))
                stack.append((n // d, mult))


def sigma(x):
    """Sum of all positive divisors of x."""
    factors = {}
    n = x
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g % p == 0:
                exponent = 0
                while n % p == 0:
                    n //= p
                    exponent += 1
                factors[p] = exponent
                g //= p
                if g == 1 or n == 1:
                    break
    if n > 1:
        _factor_remainder(n, factors)
    result = 1
    for p, exponent in factors.items():
        result *= (pow(p, exponent + 1) - 1) // (p - 1)
    return result


def solve(data):
    numbers = data.split()
    if not numbers:
        return b""
    count = int(numbers[0])
    cache = {}
    answers = []
    for token in numbers[1:1 + count]:
        x = int(token)
        answer = cache.get(x)
        if answer is None:
            answer = sigma(x)
            cache[x] = answer
        answers.append(str(answer))
    return ("\n".join(answers) + "\n").encode()


def main():
    in_dir = "/input"
    if os.path.isdir(in_dir):
        names = [name for name in os.listdir(in_dir)
                 if name.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join(in_dir, name), "rb") as handle:
                data = handle.read()
            output = solve(data)
            os.makedirs("/output", exist_ok=True)
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "wb") as handle:
                handle.write(output)
            return
    sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
