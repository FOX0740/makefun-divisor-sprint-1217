import os
from math import gcd, isqrt, cbrt

# Product of the primes up to 1000.  One C-level gcd against this primorial
# reveals every distinct prime factor <= 1000, which is far cheaper than
# trial-dividing by all 168 primes in Python.
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
# Deterministic Miller-Rabin bases for n < 2**64.
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES_SMALL = (2, 7, 61)          # deterministic below 4,759,123,141
BASES_MID = (2, 3, 5, 7, 11)      # deterministic below 2,152,302,898,747


def is_prime(n):
    """Deterministic primality for n < 2**64 (n has no factor <= 1000)."""
    if n < 4759123141:
        bases = BASES_SMALL
    elif n < 2152302898747:
        bases = BASES_MID
    else:
        bases = BASES_64
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    for a in bases:
        # Reduce the base once: several bases exceed small n, and pow()
        # would otherwise redo this reduction internally on every call.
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
    """A nontrivial factor of composite n, via Brent's Pollard rho.

    The polynomial constant is derived from n (so the well-known bad case
    x**2 + 1 from 2 is avoided), and a failed cycle retries with the next
    constant.  Differences are batched 64 at a time between gcds.
    """
    c = (((n >> 33) ^ n) % 1009) + 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1 and r <= 2097152:
            x = y
            for _ in range(r):
                y = y * y % n + c
            k = 0
            while k < r:
                ys = y
                lim = r - k
                if lim > 64:
                    lim = 64
                for _ in range(lim):
                    y = y * y % n + c
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g > 1:
                    break
                k += 64
            r <<= 1
        if g == n:
            # The batch caught both factors at once: replay its last block
            # one step at a time to isolate a single factor.
            g = 1
            while g == 1:
                ys = ys * ys % n + c
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def sigma(n):
    """Sum of all positive divisors of n, from its prime factorisation."""
    if n == 1:
        return 1
    factors = {}
    # Stack items: (value, exponent multiplier, small factors already removed)
    stack = [(n, 1, False)]
    while stack:
        m, mult, small_done = stack.pop()
        if m == 1:
            continue
        if not small_done:
            g = gcd(m, PRIMORIAL)
            if g > 1:
                gg = g
                for p in PRIMES:
                    if p * p > gg:
                        break
                    if gg % p == 0:
                        e = 0
                        while m % p == 0:
                            m //= p
                            e += 1
                        factors[p] = factors.get(p, 0) + e * mult
                        gg //= p
                        if gg == 1:
                            break
                if gg > 1:
                    # The leftover of g is a single prime <= 1000.
                    e = 0
                    while m % gg == 0:
                        m //= gg
                        e += 1
                    factors[gg] = factors.get(gg, 0) + e * mult
                if m == 1:
                    continue
        if m < 994009:  # 997**2: no factor <= 1000 left, so m is prime
            factors[m] = factors.get(m, 0) + mult
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append((r, mult * 2, True))
            continue
        if m > 1000000000:
            r = round(cbrt(m))
            if r * r * r == m:
                stack.append((r, mult * 3, True))
                continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        d = rho(m)
        stack.append((d, mult, True))
        stack.append((m // d, mult, True))
    result = 1
    for p, e in factors.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    data = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
    else:
        import sys
        data = sys.stdin.buffer.read()
    tokens = data.split()
    if not tokens:
        return
    count = int(tokens[0])
    cache = {}
    lines = []
    for token in tokens[1:1 + count]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    text = "\n".join(lines) + "\n"
    if name is None:
        import sys
        sys.stdout.write(text)
    else:
        out_name = name[:-3] + ".out"
        try:
            f = open(os.path.join(out_dir, out_name), "w")
        except OSError:
            os.makedirs(out_dir, exist_ok=True)
            f = open(os.path.join(out_dir, out_name), "w")
        with f:
            f.write(text)


if __name__ == "__main__":
    main()
