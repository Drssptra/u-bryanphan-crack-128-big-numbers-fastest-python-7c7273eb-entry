"""Crack 128 Big Numbers: fastest Python factorer.

Reads /input/<id>.in (line 1 is N, then N integers X with
2 <= X <= 2^62 - 1) and writes /output/<id>.out with the prime
factors of each X in non-decreasing order, space separated.
With no /input directory it falls back to stdin/stdout, which is
how the public sample in the brief is checked locally.

Method, in the order it is applied to a batch:

1. Small factors up to 1000 are stripped with one gcd against the
   primorial of the primes up to 1000 (computed at startup).
2. Each remaining cofactor is classified: 1 is done, a cofactor
   of at most 1000**2 with no prime factor up to 1000 must itself
   be prime, and anything larger gets a deterministic Miller-Rabin
   test (bases 2, 7, 61 below 4,759,123,141; the seven-base set
   2, 325, 9375, 28178, 450775, 9780504, 1795265022, which is
   exact for every integer below 2^64, above that).  This settles
   prime-heavy batches without any further work.
3. If at least a dozen composites remain, their prime factors up
   to 10000 are stripped in batch: a remainder tree computes
   primorial(10000) mod each cofactor (one big division at the
   root, then small ones down the product tree), and one gcd per
   cofactor then reveals every distinct prime factor up to 10000.
   The primorial is embedded below as a hex constant, so no
   product tree is paid for at startup.  A cofactor left at most
   10000**2 after this phase must be prime.
4. Anything still composite is split with Pollard's rho using
   Brent's cycle search and batched gcd (batch 32), after a
   perfect-square check (isqrt) and a perfect-cube check, so
   prime powers never send rho hunting for a large prime root.
   Rho is fully deterministic (fixed starting value and polynomial
   sequence), so repeated runs write identical bytes.

Only the standard library is used and everything lives in this
one file, as the harness runs `python3 -P -s main.py`.
"""

import os
import sys
from math import gcd, isqrt, prod

# Product of every prime up to 10000 (14277 bits), as a hex literal.
_PRIMORIAL_10000 = 0x1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f5a74c244cbbd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b4353d3f9cd3f69d5039256a9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f67093fe0d07594b978c0a3feb900816da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777e2dd1999fda0e9963a42a43566e4e51988673942a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee773d30645958644cc509ba78c6f3ecc4214e6871728f26ba5f9815d57acac2ea80c90ddcb85a7623dcfb9de3f86f52a254fcc35bc590b60d7b7c042fc18d706124b19e9ce36350140758df8781b499fa96fb415fa9bb07d3bb3f9f403bf615a9b872b25648d19cdea9fc929d9f4a56914496d5c8629c969b468e8ac6d196fcfe1286f8877afd579d6aa3a4f8cf056a8158753578a21a49a4af92df820233831b6fe2b14e765c863c0de31f7f9343bc80c8c4a2f0b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8c81a90e26f8c02fd62e97cb6d6aee8368a0160cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29fd7f66c09518def64216d08aa9233495148ec6aa35d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870d0892f3307a1ebd0bf5203f1408327e7ac7ef60e9eafb6b06c4049f76028af618d0996c27d24bff070059ea2601751ef26219e6692754d23f8a2689bfc16b49ac73b5cdbc3a7e5b75f0b035b187541f960b0362196b2d4087b8d2dad1210b042abdc00c098274ef91e3061c78af54081c6d619515c68e0f1db37ecdaba44b6a8381014f7b9dd2215c907a2428e85fe558f8a88a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e439e1e160e8138326d57608edae1d3625d80a4f66848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f96cf30343e46cd0e98f561d17981117223dd110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301415c650c53d7d897488d5364dfdae96a73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368da9bca70b27d1b94ede3971c446950bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba954623ecdab08ddf5e9950544514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d54729393824355f2b44193ff173ebd181ebae4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887008a4d4b04890079044cb932dce5b079845f2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a72f29b8dd9d34b0c0cee332ac9115831264b59dbbd32a087df61f085f4cfad765341410e11d5bce76a4430a6a789facc1bfb46dc5412e1fad589c491e0ba4be2f295685af2afcd6d8d49f804aa8bb585dc3d34da2f9d5857134567438d0ab4e62f254c40eab21274931344e6d31c608a4060ef2b6da6e0966ff163b5d26f1f69bea023ac2c1607879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e688070c78178fdb719774d00287afb693ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5132fc10a42a75c799499c9590503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b777053578f392b02d4f8bea970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958fff4e35df3590fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf571484d7e9c28c472c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480f07b430574813a8cab73d8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d2991f6b7db8c6029f07bb62728391310bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637a96c465c1d32951cf44349a794f66395ebcbc46ec40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7f4105abb2906342d3fbb7b3a68fa4d6db0ff83efac965af7720b7949c3eb52dd2654165f1430955a0f540dc7b79d3dc2112af74004a7a856ee3d854446f3a4d594ec22486745cd1fbc9f4e36827b491bd9452971d780dc37a8590f2efb03619f7df79497aeb8ef8d1d7af0f576758004d9aa573a5d6571a57097741d4e552c46dec2a4ef0660b7471957fc4da8a780ab3e401eeac9e79a4ef2f72098f16129affdd72db08e38af3a2ee0fcca56242b11d5cf8a76bc1b9ac4c518dde57fb8c53680e0099eb459196197104a4d2649ecf35166


def _sieve(limit):
    """bytearray of length limit+1 with 1 at prime positions."""
    s = bytearray(b"\x01") * (limit + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if s[i]:
            s[i * i::i] = bytes((limit - i * i) // i + 1)
    return s


def _is_prime(n):
    """Deterministic Miller-Rabin, exact for n < 2^64."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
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


def _rho(n):
    """One nontrivial factor of composite n, Brent's rho, batch 32."""
    if n % 2 == 0:
        return 2
    c = 1
    y = 2
    while True:
        g = 1
        r = 1
        q = 1
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(32 if r - k > 32 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 32
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1
        y += 1


def _factor_into(m, out):
    """Append every prime factor of m (with multiplicity) to out."""
    stack = [m]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        # Perfect cube: a float cube root is within a few units of
        # the true root at this size, so check the neighbours.
        cr = round(m ** (1 / 3))
        for cand in (cr - 2, cr - 1, cr, cr + 1, cr + 2):
            if cand > 1 and cand * cand * cand == m:
                stack.extend((cand, cand, cand))
                break
        else:
            d = _rho(m)
            stack.append(d)
            stack.append(m // d)


def _strip(m, g, out, primes, sieve, bound, trial_cap):
    """Remove from m every prime factor dividing g; return the rest.

    g is squarefree, g divides m, and every prime factor of g is
    at most bound.  Multiplicity in m is counted by repeated
    division.  Trial division of g itself only goes up to
    trial_cap (0 skips it, when smaller factors are already gone);
    a leftover piece of g is prime, small enough to trial-divide,
    or split by the generic factorer, whose rho then only has to
    find a factor of at most bound.
    """
    if g <= bound and sieve[g]:
        while m % g == 0:
            m //= g
            out.append(g)
        return m
    rg = g
    if trial_cap:
        for p in primes:
            if p > trial_cap or p * p > rg:
                break
            if rg % p == 0:
                rg //= p
                while m % p == 0:
                    m //= p
                    out.append(p)
    if rg == 1:
        return m
    if rg <= bound and sieve[rg]:
        while m % rg == 0:
            m //= rg
            out.append(rg)
        return m
    if rg <= bound:
        for p in primes:
            if p * p > rg:
                break
            if rg % p == 0:
                rg //= p
                while m % p == 0:
                    m //= p
                    out.append(p)
        if rg > 1:
            while m % rg == 0:
                m //= rg
                out.append(rg)
        return m
    fac = []
    _factor_into(rg, fac)
    for p in fac:
        while m % p == 0:
            m //= p
            out.append(p)
    return m


def _solve(xs):
    results = [[] for _ in xs]
    cofactors = list(xs)

    # Phase 1: strip prime factors up to 1000, one gcd per number.
    sieve1000 = _sieve(1000)
    primes1000 = [i for i in range(2, 1001) if sieve1000[i]]
    primorial1000 = prod(primes1000)
    for i, x in enumerate(xs):
        g = gcd(x, primorial1000)
        if g > 1:
            cofactors[i] = _strip(
                x, g, results[i], primes1000, sieve1000, 1000, 100)

    # Phase 2: classify.  A cofactor above 1 with no prime factor
    # up to 1000 and value at most 1000**2 must be prime itself.
    composites = []
    for i, m in enumerate(cofactors):
        if m == 1:
            continue
        if m <= 1000000 or _is_prime(m):
            results[i].append(m)
            cofactors[i] = 1
        else:
            composites.append(i)

    # Phase 3: with enough composites left, strip prime factors up
    # to 10000 from all of them at once with a remainder tree.
    # Their prime factors up to 1000 are already gone, so a piece
    # of the gcd at most 10000 can only be a single prime; the
    # primes1000 list passed to _strip is never actually scanned
    # in this phase (trial_cap is 0 and that piece is prime).
    if len(composites) >= 12:
        sieve = _sieve(10000)
        values = [cofactors[i] for i in composites]
        levels = [values]
        while len(levels[-1]) > 1:
            a = levels[-1]
            levels.append(
                [a[j] * a[j + 1] for j in range(0, len(a) - 1, 2)]
                + (a[-1:] if len(a) % 2 else []))
        rems = [_PRIMORIAL_10000 % levels[-1][0]]
        for lvl in range(len(levels) - 1, 0, -1):
            child = levels[lvl - 1]
            new = []
            for i, r in enumerate(rems):
                for j in (2 * i, 2 * i + 1):
                    if j < len(child):
                        new.append(r % child[j])
            rems = new
        for i, rem in zip(composites, rems):
            m = cofactors[i]
            g = gcd(m, rem)
            if g > 1:
                m = _strip(m, g, results[i], primes1000, sieve,
                           10000, 0)
                cofactors[i] = m
            if m == 1:
                continue
            if m <= 100000000:
                # No prime factor up to 10000 and at most 10000**2:
                # m itself is prime.
                results[i].append(m)
            else:
                _factor_into(m, results[i])
    else:
        for i in composites:
            _factor_into(cofactors[i], results[i])

    lines = []
    for fac in results:
        fac.sort()
        lines.append(" ".join(map(str, fac)))
    return lines


def _run(data):
    ints = list(map(int, data.split()))
    if not ints:
        return b""
    xs = ints[1:1 + ints[0]]
    return ("\n".join(_solve(xs)) + "\n").encode()


def main():
    if os.path.isdir("/input"):
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
        if names:
            os.makedirs("/output", exist_ok=True)
            for name in names:
                with open("/input/" + name, "rb") as f:
                    data = f.read()
                with open("/output/" + name[:-3] + ".out", "wb") as f:
                    f.write(_run(data))
            return
    data = sys.stdin.buffer.read()
    if data:
        sys.stdout.buffer.write(_run(data))


if __name__ == "__main__":
    main()
