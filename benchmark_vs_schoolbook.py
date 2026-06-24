"""
Benchmark: NTT polynomial multiplication vs schoolbook in Z_257[X]/(X^8+1).

Compares:
    schoolbook_poly_mul  -- naive O(N^2) with 64 scalar multiplications
    poly_mul             -- NTT-based with 8 pointwise scalar multiplications
                           (all NTT/INTT twiddles are 2^k or -(2^k): bit-shifts)

Runs 10 000 random polynomial pairs through each method, measures wall
time with timeit, and prints a comparison table.

Multiplication counting:
    "real muls" counts multiplications between two input-derived data values.
    Multiplications by known twiddle constants (powers of 2 and their negatives
    mod Q) are excluded because they are equivalent to bit-shifts on any hardware
    that has a shift instruction.
"""

import timeit
import random
import sys
import os

# ---------------------------------------------------------------------------
# Import from ntt_poly_mul
# ---------------------------------------------------------------------------
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ntt_poly_mul import schoolbook_poly_mul, poly_mul, Q, N, PSI as W

# ---------------------------------------------------------------------------
# Multiplication counter
# ---------------------------------------------------------------------------

# Known twiddle constants: powers of 2 and their negatives mod Q.
# Multiplications by these values are bit-shifts in hardware.
_TWIDDLES = frozenset([
    1, 2, 4, 8, 16, 32, 64, 128,          # 2^j for j=0..7
    129, 193, 225, 241, 249, 253, 255,     # 129^j = (2^{-1})^j mod 257
])


def _count_real_muls(func, a, b):
    """
    Run func(a, b) and count scalar multiplications whose BOTH operands
    are data values (not twiddle constants).

    Returns (plain_result, real_mul_count).
    """
    real_count = [0]
    orig_mul   = int.__mul__
    twiddles   = _TWIDDLES

    class T(int):
        def __new__(cls, v):
            return super().__new__(cls, int(v) % Q)

        def __mul__(self, other):
            if int(self) not in twiddles and int(other) not in twiddles:
                real_count[0] += 1
            raw = orig_mul(int(self), int(other))
            return T(raw % Q)

        def __rmul__(self, other):
            if int(self) not in twiddles and int(other) not in twiddles:
                real_count[0] += 1
            raw = orig_mul(int(other), int(self))
            return T(raw % Q)

        def __mod__(self, m):
            return T(int.__mod__(int(self), int(m)))

        def __add__(self, other):
            return T((int(self) + int(other)) % Q)

        def __radd__(self, other):
            return T((int(other) + int(self)) % Q)

        def __sub__(self, other):
            return T((int(self) - int(other)) % Q)

        def __rsub__(self, other):
            return T((int(other) - int(self)) % Q)

        def __neg__(self):
            return T((-int(self)) % Q)

        def __lshift__(self, k):
            return T((int(self) << int(k)) % Q)

    ta = [T(x) for x in a]
    tb = [T(x) for x in b]
    result = [int(x) % Q for x in func(ta, tb)]
    return result, real_count[0]


# ---------------------------------------------------------------------------
# Generate random test data
# ---------------------------------------------------------------------------

NUM_PAIRS = 10_000
random.seed(0)

pairs = [
    ([random.randrange(Q) for _ in range(N)],
     [random.randrange(Q) for _ in range(N)])
    for _ in range(NUM_PAIRS)
]

a_list = [p[0] for p in pairs]
b_list = [p[1] for p in pairs]


# ---------------------------------------------------------------------------
# Count real multiplications on a representative sample
# ---------------------------------------------------------------------------

SAMPLE = 500
sb_real_total  = 0
ntt_real_total = 0

for i in range(SAMPLE):
    a, b = pairs[i]
    _, m = _count_real_muls(schoolbook_poly_mul, a, b)
    sb_real_total  += m
    _, m = _count_real_muls(poly_mul, a, b)
    ntt_real_total += m

avg_sb_real  = sb_real_total  / SAMPLE
avg_ntt_real = ntt_real_total / SAMPLE


# ---------------------------------------------------------------------------
# Timing with timeit
# ---------------------------------------------------------------------------

REPEAT = 5

def _run_schoolbook():
    for a, b in zip(a_list, b_list):
        schoolbook_poly_mul(a, b)

def _run_ntt():
    for a, b in zip(a_list, b_list):
        poly_mul(a, b)

print("Timing schoolbook_poly_mul ...")
sb_times  = timeit.repeat(_run_schoolbook, number=1, repeat=REPEAT, globals=globals())
sb_us_per_call  = min(sb_times) / NUM_PAIRS * 1e6   # microseconds

print("Timing poly_mul (NTT) ...")
ntt_times = timeit.repeat(_run_ntt, number=1, repeat=REPEAT, globals=globals())
ntt_us_per_call = min(ntt_times) / NUM_PAIRS * 1e6


# ---------------------------------------------------------------------------
# Results table
# ---------------------------------------------------------------------------

speedup     = sb_us_per_call / ntt_us_per_call if ntt_us_per_call else float("inf")
mul_speedup = avg_sb_real / avg_ntt_real        if avg_ntt_real    else float("inf")

print()
print("=" * 65)
print("Benchmark: polynomial multiplication in Z_257[X]/(X^8+1)")
print("=" * 65)
print(f"  Pairs tested  : {NUM_PAIRS:,}")
print(f"  timeit rounds : {REPEAT}  (best of {REPEAT} reported)")
print()
print(f"  Real muls = multiplications between two data values.")
print(f"  Twiddle muls (by 2^k or -(2^k)) are bit-shifts, counted separately.")
print()

col1, col2, col3, col4 = 24, 12, 16, 9
header  = f"  {'Method':<{col1}}  {'Real muls':>{col2}}  {'Time/call (us)':>{col3}}  {'Speedup':>{col4}}"
divider = f"  {'-'*col1}  {'-'*col2}  {'-'*col3}  {'-'*col4}"
row_sb  = f"  {'schoolbook_poly_mul':<{col1}}  {avg_sb_real:>{col2}.1f}  {sb_us_per_call:>{col3}.2f}  {'1.0x':>{col4}}"
row_ntt = f"  {'poly_mul (NTT)':<{col1}}  {avg_ntt_real:>{col2}.1f}  {ntt_us_per_call:>{col3}.2f}  {speedup:>{col4-1}.1f}x"

print(header)
print(divider)
print(row_sb)
print(row_ntt)
print()
print(f"  Real-mul reduction : {mul_speedup:.1f}x  ({int(round(avg_sb_real))} -> {avg_ntt_real:.1f})")
print(f"  Wall-time speedup  : {speedup:.1f}x  (Python overhead limits; in native code NTT is faster)")
print()

# ---------------------------------------------------------------------------
# Key mathematical background
# ---------------------------------------------------------------------------

print("=" * 65)
print("Key mathematical fact: why w=2 enables shift-only NTT")
print("=" * 65)
print()
print(f"  Prime modulus Q = {Q} = 1 + 2^8 = 1 + {2**8}")
print()
print(f"  Because Q = 1 + 2^N (N={N}), we have:")
print(f"    2^8  = {2**8} = {2**8 % Q}  (mod {Q})  i.e. 2^N = -1 (mod Q)")
print(f"    2^16 = {2**16} = {2**16 % Q}  (mod {Q})  i.e. 2^(2N) = 1 (mod Q)")
print()
print(f"  Therefore psi = 2 is a primitive 16th (= 2N-th) root of unity")
print(f"  modulo {Q}.  omega = psi^2 = 4 is a primitive 8th (= N-th) root")
print(f"  of unity modulo {Q}.")
print()
print(f"  Every NTT forward twiddle factor omega^k = 4^k is a power of 2:")
for k in range(N // 2):
    v = pow(4, k, Q)
    shift = (2*k)
    print(f"    omega^{k} = 4^{k} = {v:>3}  (= 2^{shift}, left-shift by {shift})")
print()
print(f"  Every NTT inverse twiddle factor (omega^-1)^k is -(2^k):")
inv_omega = pow(4, -1, Q)
for k in range(N // 2):
    v = pow(inv_omega, k, Q)
    neg = Q - v
    is_pow2 = neg > 0 and (neg & (neg - 1)) == 0
    shift_str = f"-(2^{neg.bit_length()-1})" if is_pow2 else f"-{neg}"
    print(f"    (omega^-1)^{k} = {v:>3}  = {shift_str} (negate, shift)")
print()
print(f"  Schoolbook : ~{int(round(avg_sb_real))} real scalar multiplications  (N^2 = {N}^2 = {N*N})")
print(f"  NTT        : ~{avg_ntt_real:.0f} real scalar multiplications  ({mul_speedup:.0f}x fewer)")
print()
print("  In real hardware or low-level code, multiplications by 2^k are")
print("  replaced by left bit-shift instructions (zero multiplier cost).")
print("  Only the N=8 pointwise products in the NTT domain require a")
print("  hardware multiplier.")
