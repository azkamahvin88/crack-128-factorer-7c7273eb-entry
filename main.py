"""Fastest-Python factorer for up to 128 integers below 2**62.

Strategy (chosen by local benchmarks, see STUDY.md):

1. Batch small-factor strip.  PRIMORIAL is the product of every prime
   <= 20000, embedded as a hex literal (parsing it costs ~10 us, far
   less than sieving and multiplying it out at startup).  One C-level
   gcd(PRIMORIAL, product of all inputs) finds every small prime that
   divides at least one input; a second gcd per input then isolates
   that input's small factors.  This replaces thousands of Python-level
   trial divisions with a handful of big-int gcds implemented in C.
2. Deterministic Miller-Rabin.  Base sets are the published proven
   sets for each size range, ending with the seven Sinclair bases
   {2, 325, 9375, 28178, 450775, 9780504, 1795265022}, which are exact
   for every n < 2**64.  pow(a, d, n) runs in C, so a prime costs a
   few modular exponentiations and most composites die on base 2.
   A cofactor <= 20000**2 with no factor <= 20000 is prime for free.
3. Perfect powers.  isqrt catches prime squares before Miller-Rabin;
   a float cube-root candidate (verified by cubing) catches prime
   cubes after Miller-Rabin says composite.  Both are far cheaper
   than Pollard rho on p**2 or p**3.
4. One Pollard p-1 stage for large composites (n > 2**46), before
   rho: gcd(2**E - 1, n) with E = lcm(1..1000) embedded as a hex
   literal.  pow() runs the 1438-bit exponentiation in C (~0.2 ms),
   and whenever a prime factor p of n has p - 1 dividing E (about
   one hard semiprime in seven locally) that gcd hands back a proper
   factor, skipping a Brent search that costs milliseconds.  When it
   finds nothing (gcd 1 or n) Brent runs as before, so the stage can
   only waste its own ~0.2 ms, never correctness.
5. Pollard-Brent rho for what is left: Brent cycle search, gcd
   batched every 128 steps (32 for small n, where overshoot matters),
   polynomial x*x + c with c = 1, 2, ... as deterministic fallback,
   backtracking when a batch gcd collapses to n itself.  No randomness
   anywhere, so repeated runs are byte-identical.

Two bookkeeping details: the squarefree small-factor part isolated
by the strip is factored by trial division with the primes <= 37
first (its factors are all <= 20000, so this usually finishes it
without any Miller-Rabin or rho call; a stripped cofactor has no
factor <= 20000 and skips trial division entirely), and factor
results are cached per solve() call, so a square's root, a repeated
small-factor part, or a cofactor shared between inputs is factored
once.

I/O contract (from the competition rules): the grader puts one file
/input/<id>.in in place and expects /output/<id>.out; stdin is closed
there.  The kit's local grader instead hands those directories over
as MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR, so both variables are read
with /input and /output as defaults.  The public sample instead pipes
stdin to stdout, so when no input file exists this program falls back
to stdin -> stdout.
"""

import os
import sys
from math import gcd, isqrt

# Product of all primes <= 20000 (2262 primes, ~28800 bits), hex.
# Generated once by a sieve + product tree; see STUDY.md.
PRIMORIAL = int(
    "207dc0f5ff86fd1be4eab851b9a588e0aad9c7b10b490a4b875a347241366dd05e3b7d719472ad173acdf01346915023"
    "a83f5da517634366f698fc302722db142fd7219e4dfd93d0e57cdd31414baf080f440da983fa56b87b72747d565eff54"
    "eff89905340d3d23591c5542dd467f5adf863e36ef77f8c40801fc6151bb19176ff69c523dff909df50e55d88767d290"
    "255d798b656068589f303b7c5cc39b40baeb2d1f2d208740ea9211d2d19e293abda344a24a146fdadba62f998ae678b9"
    "c1839a3402991faa27565521dddf7e6fc2a683933d41e2bb12d18902d3b62215f1fadc1f02f9e3a82ddebd15a0a09873"
    "30633a9839f8e05d99c36e08e0034e0af4ea484b961ac1f5379867d24ad7f596ab4cdb5f5a717814cf365db32072c5e9"
    "9f70741fe42331b03b9869dc9ea6d5d0bec3ed1512bbde6317df6ba8e1f74f36311987bf1ba65d2bdf60679840dded7f"
    "1ad403149df616c79faed9f66974568c00884e4a9cf122b648627bfc3a93f6ee09fa356efe3a52dcb802738fe641c3b4"
    "8698719f6182d091a2d840a0572d8c2b33ecb7d1a0c24ec90127cc38627f50d971375b374bcbfaf411fe988ec78cef5c"
    "7ffd398cfd6dc505af43b6507057bcdd39af00768d46f4dfa702899773ecfc819dbac3725f829be4cf09435c2a19bd04"
    "f9f4bad2803e7a3886ad9b78ebf8002a666f7588ce366aaea3863b3347548f440435e0173f61396e0aaf14fc895d5e12"
    "98df8c5588f6dcd9fbd0e6aa641de4058c2e8f5c10361ff7e2523b5b109cd8500d2657c9de230f013b6ffdf54a8112d0"
    "913f2996d13690375a94e8c52fec3b8ad6813aa6e5ca2ac42f69aa602f79fd4fba60e0e4258ca7bf8fedeb244f95c309"
    "f20c37b3d58d1850e38e32222c2995a6b42437206eeed9b495acec4e60554f7f3aa9d2a5d9c1dcb510bd5e3ffc098cd7"
    "41d23115c4aacef20896b34b026133d4102fea14295bc4467c10a63688a29fe3dc8bb8c60ab09fecb0730ffdb5b0c379"
    "b34518b7b2fd2d5553ebaab2abeb9e68cdc3280cc41f4b344fe7204cdc8c5787f9ee2d521589673c5cbbcf2d9292f792"
    "5069556a54618a11971b8db55aad01d6791e6ba6bef20cb5d7efc338b1d3f2ea2992db65fc84e79f5afe3af01684cc14"
    "8c944ed5ec1ee57a61668f114260a3128a967ff0cc01613dd3cb654867c5697887cbed2859f3be68edc013c5537ff50a"
    "00619a6091a5548463f83413b65a0a09f0d98dfdfc735cecd2b51b6c774c778a0604c7cb59725517f543201055d7928b"
    "862f69c122e90ca2fd05b016977a951e26eadf8a681f161915620d779856ffc0d45fe0fdd3963cb4197e2e54307b66ed"
    "d773f68d15687f3fc51f1f06a10c373b36fc6715429603ffca4efac4e4d05391c0f031df03a4caa4edf06a4c49630c4b"
    "cdba39c5ca19be448fbfb3629bcae7e91a162c8c13fb4174613b421914e323e74952060367691acbf4a0c36eb47d8b5e"
    "a7b70654d38414a3c11f8705a8b11140875e17da1cb27bff3238de2e31740e8152c32ba7775475793db3ebd2d8799006"
    "351f69cb256f92bfaa31a296acbefbc0c98cad109d89ef35d79ed0fad381669fa74cff480d4f953cfc1816fab0746ae9"
    "1dfc592683ba9bd2a30ca3120892ac0278e2855392fb0575dce3dad3badc1edf2e962c299ea5b8bebebc1b2ac8ec65d2"
    "5f44f2250b51bc1706e35428fed5e7646cddd7887d3254f311decbb2737cfbbface64fcd8edc161b4071686c954d923c"
    "80dd8fae123deae9840074aec9e6dde3e69737eee5eb77ceab237672efb0d79d2b7efbecde40b110c8c67db273f40c88"
    "83fe778506c209117c0154f019fea9d73ac46a01f72908b2b72fe0cf7500b66189ed277cd5051f39844760d404b8d574"
    "d427540ffb6ec16582a9752587033e2605b5ae4a23d402758c65b6a6912ce85c4f6730023163f9586956f27e77ba8633"
    "1640d08064e4d3d04b2c158eea7dea032b8bec39644f9a65e707b7a5feafbce756857d19ea19a8b8da68945ca504acaa"
    "9d2e8750b255128d92dcf17f75bd6e25fff979ea002a0a5f35f1c5f084af73093f1b841b448c60b308056b175d846c5e"
    "1dc5ed4980a571073f12835a426f74ec60480d3b46d7b292867e2196ce0037670070722b276d247873dac6e64c3e3234"
    "b3544815228b9bf8a550b8c3a281bd5e23d2995f3115292fe53586e5ed4a227f26011aefd5bb780e2544de2b0e97fa23"
    "14324f81e508adfbdf76c897e1b11b40ff362fdb2e90ed1e087f83f5d9019ce5d8e1d1a7c8704f7ead1eb12e3b943218"
    "26c41ff066e2eb2e4ecc76c6fce2cdf7f92d134412947fc183364aaafa12a034017dadb5fcf738f5786f4a71e71d20ae"
    "a17926e7dfbfd450d0ce3c40762e1b4cc082874d6bfa91bbe065e6e4840a63bc0939a6f2900c2d34cd68973c97234957"
    "9f0de44af35a4e4524d16df6806b79b5132c467a4ed8e1578b1f7eef3894a78b3ceef575701b3099390aa38db8ec369b"
    "a98943c3652766fc56186eb0a8faff5125f129cdd4e0055342f7f46113f63373d9c79b671a2528ff69e3e65d2d3998c6"
    "bff33905826a7f52a850ebdaddc7935b7d3502a84ad044bdc238c3b5c1541ca3c535957d0e5f7a9902b64845dcdd5e5d"
    "03f150b1118b151ecea753a77ea477192cf40d4dc13e91b2c311261c61bb8ef327bdf017ae5bc18e417d0cc4dff58fd7"
    "6786efab5083946e15671194eea5de395e697b79ff6d871d387db0f1e7b239078480714adf28ecfdd03492a36bdd912a"
    "2123a0d6529c5e9905a03ee3392de008e676d0a560dbcad873fa2eca690522d03aeb7f0bc2a310ed9e4157bac7b1faf2"
    "0eb4a76ab9c386ed4c7bc29f901c4cca3b1ced047581ff8e5ad7c14ba399f5895e75fd82606b8284bd32c2d67d5bd048"
    "f70c91b4567b5ce48b0a369e552ee9ee9eca654e7bd8cc7b9ce14f30e3cd2703a2b48a0210e313c7b836d008fdf4d193"
    "2313368db895bcc4f5ac57376701c603fb0c2f891f0e6dd17a9ca24fd9d603816a845cf48691ed6a3774f2af0d73c1d8"
    "9c3565716798fe3e92cf48c3be31038c750b843fb10737b38a96cc935c9f68ba7f8e8a7aa8d20083f6f6e04e37f6354c"
    "9b17aeba085ad314018f0fa908020cf3ffe7e4345d4b0cb326fdbe827be02b6ba15d1baac35f8a537814454cd02568c9"
    "c0667bd52b889e961e8fb3245c69a0213b975e700c91d335494baf6900f09fb6af650a277ab371aba423cea2a1453736"
    "8a8c04319ba28df082ae5e8d0a9d4b6f930f42379a4a239ff3c69a2422ff403bcb240766ed1a9d007b58a377cb9d103d"
    "17119a03e49d9fcf2febc29bb3149401f478282a57aa0ec94b114d4894c5ddc42d45a9b13602665326ad1e0e4dd29f43"
    "2b3a76546348b5b6862caaa2fd4b90e68d7cf58d419f9f1e5662673c02ed8e57c01516cf5ac0114c4e488803170e8913"
    "6c5cd6e4908a680e18858494fc5b438bc93f876bdaaf20e21b8f4d3d83de83ec1579edcf6d8709b160e6655f5a9930cf"
    "345f673abe6b09c4acb49e91f889104331b537a6bdf8acf8ab66794bd11bf0de1c5c129dd367ea3b45c812457fcc7ed4"
    "07011ea6b89eef5117ca212c7fcc2f595515de577db08ae5d6189031c3fe5a6876a49677d7a93e408110fd5c607ef0de"
    "b24948211e6b0808c14ce18a75797f28de317a70797f19f47aca8912fca56fa2e84dcb4ef87a61c75f78205316111776"
    "54bde0533b86caf007891be3b415073e106f0be55ff69866e787996584717cb57c282a4d3f1fc352821eeebedec70392"
    "e7e034d583def8f4b1ddbd56d7de78908be36e77ff23faccc4971cb982746b6aaefbd7988de1fbc1d1fd1800bc37c30b"
    "95a64d5953daf8dd21f2b01379aa016c095e752a9c6856c75b6e0f4513ce0e62fccbd61362548bb336108271f33a443b"
    "b4877e184e4881010ab5bf2ca936705903e961d79403cea4b685401fb6cfa7a55cb56472478f400d59c53794fd59a87d"
    "f5e90adf9915a57c14dd209170abf27276deb8d3a4b5deddc1f95f79bfcac9e8a5fc4826a757c5fb3b173baaf7fda40f"
    "ae344540dfd137a32f24a22e9d93e9478f145f0bde0c90acc962fb1d2a3eee71daa05b546e2e4c7d5bb07d0db48e6cb5"
    "2faa4836a73a62f74a50e4473e9d684ba83e32ce2fc66cc778579a775999dab76a00bb3d96c9360f67138653bde134e3"
    "df4abaf613678afb95da20837030a626f3ad4267ee55fadafd1e04bf4e3ae2183be5583d65697d52d2a066e01f92bd39"
    "d68ff50bb72a45e22258fe20de77b979cc060c4d321dcfcb6fe12d590750b4eb0ceb3214fe702be56c2c4d336c25658d"
    "845816d3522292526c44ffdd04abd05b773ff707fa69d94f29a2a5525eff1c6865e404db483fad160f8e15b0af713004"
    "0df19e93e6fbf06bfb6063d87d469ae732deeba24e1040a7841e5b10405d680e3a52d958c9043d44ad187dc5704ce5f3"
    "96fef9c0eaaf893a24d71ff8b38693ce62f4386fde6e99cb550ee2b0e25368f0764397a50f35ae37cb73f7d65d2c75c5"
    "5e62468fe022047e10b1b39dce9283fe4b08199da3880e23fd7dd8fa60ea535b832340e5173b711b22d4ed66b810a9bc"
    "877c4cb353622a544e806a42d3b30cefbe9c28cb9d027cd6636273f3a7d16b2746ab6bdac6420b65b53a5b6b6bbb4faf"
    "3e33dcc571c528f5cfa96ad3c25ab255fce10f524ea00e74510f77c73f9419c3e37368a823faaffdaa0432cd6a69b0d4"
    "4b51543a14cd0ac88d443894dc4ddaebb607ade54a312aa24dd9344e1010eec9b858f11322b1eeb75338879453ddd2ed"
    "38e6008c3478c8c47ab71421c3152448301d375bcacd4364241cca6450166b2b53abab0fdf87acfbd430e3e0c94e456a"
    "4a84241ef01ed2d1f217153c05a1359a4b3c76383edac29a0d52a00010d9cf99b5233bde385aae76d60d384594b8300f"
    "ecdb8537c202b28bef0049f980811ba8d02a5d1332e28c684675aeeaa805c836d5174eac1993ecc856bb7f63bfa3bb96"
    "af53f6f9f8daaea5f04f2e4e41216156f61f8ff2"
    , 16)
STRIP_LIMIT = 20000
STRIP_LIMIT_SQ = STRIP_LIMIT * STRIP_LIMIT

# Primes <= 37, for trial-dividing the small-factor part (see above).
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

# lcm(1..1000) (1438 bits), hex, for the Pollard p-1 stage.  Generated
# once by a sieve script (product of the largest prime powers <= 1000);
# see STUDY.md.
P1_EXPONENT = int(
    "3bfd01c99d32f9bf2d7478a137ab39c4e570e9600c1a386143cf5bee514292077e2ca340a92232423c5b7b0e2427b351"
    "6a021b0ab4a017e1e72506c07f1cff615d0c48c8de5c25f386cbe1e2813d21eafe9f512ebb987a0b6b33bcfb7c0eb473"
    "afd46cebed88592f41b76b8621cacb3f191e5f4c38a974fb911d791d690befc93f8efa7bfbffe5f01a2df53aedb7c4e1"
    "5e8ae3dcd429d22eb375917a5fe24244405b0a514d0da596270aa98ec86085e894c17a00"
    , 16)

# Per-solve() cache: n -> tuple of its prime factors.  Cleared at the
# start of every solve(), so it never carries between test cases.
_FACTOR_CACHE = {}


def is_prime(n):
    """Exact primality for n < 2**64 (deterministic Miller-Rabin)."""
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Proven base sets by size (Jaeschke / Sorenson-Webster tables,
    # then Sinclair's seven bases, exact below 2**64).
    if n < 4759123141:
        if n >= 3215031751:
            bases = (2, 7, 61)
        elif n >= 25326001:
            bases = (2, 3, 5, 7)
        elif n >= 9080191:
            bases = (2, 3, 5)
        elif n >= 1373653:
            bases = (31, 73)
        elif n >= 2047:
            bases = (2, 3)
        else:
            bases = (2,)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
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


def brent(n):
    """Return a proper factor of composite n (Pollard-Brent rho)."""
    if n % 2 == 0:
        return 2
    # Batch size: large batches amortise gcd calls on hard numbers;
    # small n finish in few hundred steps, so overshoot matters more.
    m = 128 if n > 1 << 40 else 32
    c = 1
    while True:
        y = 2
        g = 1
        r = 1
        q = 1
        x = ys = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > 1 << 23:
                # Pathological polynomial for this n; try the next c.
                g = n
                break
        if g == n and r <= 1 << 23:
            # The batch product collapsed mod n: replay its steps one
            # by one to isolate a single proper factor.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
        c += 1


def factor_into(n, out, small=False):
    """Append the prime factors of n (with multiplicity) to out.

    small=True means every prime factor of n is <= STRIP_LIMIT (the
    squarefree small-factor part isolated by the strip, or a divisor
    of it): trial division by the primes <= 37 then usually finishes
    the job, and a remainder below 37**2 is prime.  A stripped
    cofactor has no factor <= STRIP_LIMIT, so it takes small=False
    and skips trial division; every divisor of it inherits that.
    """
    if n == 1:
        return
    hit = _FACTOR_CACHE.get(n)
    if hit is not None:
        out.extend(hit)
        return
    start = len(out)
    if small:
        for p in SMALL_PRIMES:
            if p * p > n:
                out.append(n)
                _FACTOR_CACHE[n] = tuple(out[start:])
                return
            if n % p == 0:
                out.append(p)
                factor_into(n // p, out, True)
                _FACTOR_CACHE[n] = tuple(out[start:])
                return
    r = isqrt(n)
    if r * r == n:
        factor_into(r, out, small)
        factor_into(r, out, small)
    elif is_prime(n):
        out.append(n)
    else:
        # Prime cubes: float cube root is within a couple of units at
        # this size; verify by cubing before trusting it.
        cr = round(n ** (1 / 3))
        for cand in (cr - 2, cr - 1, cr, cr + 1, cr + 2):
            if cand > 1 and cand * cand * cand == n:
                factor_into(cand, out, small)
                factor_into(cand, out, small)
                factor_into(cand, out, small)
                break
        else:
            d = None
            if not small and n > 1 << 46:
                # Pollard p-1 stage: if some prime factor p of n has
                # p - 1 dividing lcm(1..1000), then 2**P1_EXPONENT
                # is 1 mod p and this gcd is a proper factor.  The
                # gate keeps the ~0.2 ms pow() away from composites
                # Brent would finish faster than that anyway.
                g = gcd(pow(2, P1_EXPONENT, n) - 1, n)
                if 1 < g < n:
                    d = g
            if d is None:
                d = brent(n)
            factor_into(d, out, small)
            factor_into(n // d, out, small)
    _FACTOR_CACHE[n] = tuple(out[start:])


def solve(xs):
    """Return one output line (prime factors, space separated) per x."""
    _FACTOR_CACHE.clear()
    uniq = list(dict.fromkeys(xs))
    # One batch gcd finds every prime <= STRIP_LIMIT dividing any input.
    prod = 1
    for x in uniq:
        prod *= x
    common = gcd(PRIMORIAL, prod)
    lines = {}
    for x0 in uniq:
        x = x0
        out = []
        if common > 1:
            g = gcd(x, common)
            if g > 1:
                # g is squarefree; its prime factors are exactly the
                # small primes dividing x.  Divide out every power.
                small = []
                factor_into(g, small, True)
                for p in small:
                    while x % p == 0:
                        out.append(p)
                        x //= p
        if x > 1:
            if x <= STRIP_LIMIT_SQ:
                # No factor <= STRIP_LIMIT, and any composite would
                # have one <= sqrt(x) <= STRIP_LIMIT: x is prime.
                out.append(x)
            else:
                factor_into(x, out)
        out.sort()
        lines[x0] = " ".join(map(str, out))
    return [lines[x] for x in xs]


def main():
    # The server mounts the case at /input and /output (and sets these
    # variables to those paths); grade-local's process driver points
    # them at plain directories instead.  Sorted so the choice is
    # deterministic even if a directory ever held more than one file.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    in_name = None
    try:
        for name in sorted(os.listdir(in_dir)):
            if name.endswith(".in"):
                in_name = name
                break
    except OSError:
        pass
    if in_name is not None:
        with open(os.path.join(in_dir, in_name), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    xs = nums[1:1 + nums[0]]
    text = "\n".join(solve(xs)) + "\n"
    if in_name is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, in_name[:-3] + ".out"), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
