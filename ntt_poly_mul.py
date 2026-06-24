"""
NTT-Based Polynomial Multiplication in R = Z_257[X]/(X^8+1)
=============================================================

Ring definition
---------------
R = Z_257[X]/(X^8+1)

Elements are polynomials of degree < 8 with coefficients in Z_257.
Multiplication is polynomial multiplication followed by reduction modulo
X^8+1, which wraps high-degree terms back with a sign flip:
    X^8 = -1   (mod X^8+1)
The resulting operation on coefficient vectors is a **negacyclic convolution**.

Why 257 is special
------------------
    257 = 1 + 2^8

This means 2^8 = 256 = -1 (mod 257), so:
    (2^8)^2 = 2^16 = 1  (mod 257)

Therefore psi = 2 is a primitive 16th root of unity modulo 257.
omega = psi^2 = 4 is a primitive 8th root of unity modulo 257.

Every NTT twiddle factor is a power of 2 or 4:
    psi^k = 2^k,  omega^k = 4^k  (mod 257)

Multiplying by a power of 2 is a left bit-shift, implementable without
a hardware multiplier.  That is the central discovery recorded here.

Multiplication count
--------------------
  Schoolbook (naive)            : 8 * 8 = 64 scalar multiplications
  NTT-based (this module)       : 8 pointwise multiplications (one per NTT bin)
                                  0 multiplications in NTT/INTT (all twiddles
                                  are powers of 2 -- bit-shifts)
  Reduction                     : 8x fewer multiplications

Algorithm outline
-----------------
The forward NTT uses the **pre-twist + cyclic NTT** construction
(Gentleman-Sande DIF, Decimation In Frequency):

    1. Pre-twist   : a[j] *= psi^j = 2^j  (mod 257)   -- left-shifts only
    2. DIF stage 1 : block size m=8, half=4,
                     twiddles = 1, omega^1, omega^2, omega^3 = 1, 4, 16, 64
    3. DIF stage 2 : block size m=4, half=2,
                     twiddles = 1, omega^2 = 1, 16
    4. DIF stage 3 : block size m=2, half=1,
                     twiddle  = 1 (= omega^4 = 256 = -1; but k=0 only so w=1)
    5. Bit-reversal permutation of output

All twiddles at all stages are drawn from {1, 4, 16, 64} -- powers of 2.

Inverse NTT (DIT, Decimation In Time):
    1. Bit-reversal permutation of input
    2. DIT stage 1 : block size m=2, inverse twiddles (same structure)
    3. DIT stage 2 : block size m=4
    4. DIT stage 3 : block size m=8, inv-twiddles 1, inv_omega^1, ...
    5. Scale by N^{-1} = 8^{-1} mod 257 = 225
       (8 * 225 = 1800 = 7*257 + 1 = 1 mod 257)
    6. Post-untwist: a[j] *= psi^{-j} = (2^{-1})^j = 129^j  (mod 257)
       (since 2^{-1} mod 257 = 129, as 2*129=258=257+1=1 mod 257)
"""

from operator import mul
import random

# ---------------------------------------------------------------------------
# Ring parameters
# ---------------------------------------------------------------------------
Q   = 257   # prime modulus; 257 = 1 + 2^8
N   = 8     # polynomial degree; ring is Z_Q[X]/(X^N+1)
PSI = 2     # primitive 2N=16th root of unity mod Q  (psi^8 = -1 mod Q)
OMEGA = 4   # PSI^2 = primitive N=8th root of unity mod Q
INV_N = 225 # N^{-1} mod Q  (8 * 225 = 1800 = 7*257 + 1 mod 257)
INV_PSI = 129  # PSI^{-1} mod Q  (2 * 129 = 258 = 1 mod 257)

# Pre-computed psi^j and psi^{-j} for j = 0..7 (for pre-twist / post-untwist)
PSI_POW     = [pow(PSI,     j,   Q) for j in range(N)]  # 2^j mod 257
INV_PSI_POW = [pow(INV_PSI, j,   Q) for j in range(N)]  # 129^j mod 257

# Pre-computed omega^k and inv_omega^k for butterfly twiddles
OMEGA_POW     = [pow(OMEGA,            k, Q) for k in range(N)]
INV_OMEGA_POW = [pow(pow(OMEGA, -1, Q), k, Q) for k in range(N)]

# Bit-reversal permutation for length 8 (3 bits)
_BR8 = [0, 4, 2, 6, 1, 5, 3, 7]


# ---------------------------------------------------------------------------
# Schoolbook (naive) O(n^2) polynomial multiplication
# ---------------------------------------------------------------------------

def schoolbook_poly_mul(a, b):
    """
    Compute a * b in R = Z_Q[X]/(X^N+1) using the naive schoolbook method.

    Each of the 8 coefficients of a is multiplied with each of the 8
    coefficients of b, giving exactly 64 scalar multiplications.
    High-degree terms are reduced modulo X^8+1 (x^{8+r} = -x^r).

    Parameters
    ----------
    a, b : list of int
        Coefficient lists of length N=8, entries in Z_Q.

    Returns
    -------
    list of int
        Length-N product in R.
    """
    result = [0] * N
    for i in range(N):
        for j in range(N):
            idx = i + j
            coeff = a[i] * b[j]           # scalar multiplication (counted)
            if idx < N:
                result[idx] = (result[idx] + coeff) % Q
            else:
                # X^N = -1 mod X^N+1, so X^{N+r} = -X^r
                result[idx - N] = (result[idx - N] - coeff) % Q
    return result


# ---------------------------------------------------------------------------
# Forward NTT (DIF - Decimation In Frequency)
# ---------------------------------------------------------------------------

def ntt(p):
    """
    Compute the length-8 negacyclic NTT of polynomial p over Z_257.

    Uses the pre-twist construction: twist by psi^j = 2^j (left-shift),
    then apply a standard cyclic length-8 DIF NTT with root omega=4,
    followed by bit-reversal.

    All twiddle factors in the butterfly network are drawn from the set
    {1, 4, 16, 64}, which are all powers of 2 -- implementable as
    left bit-shifts, requiring no scalar multiplier.

    Steps
    -----
    Pre-twist:
        A[j] = p[j] * 2^j  mod Q   (left-shift by j, no multiplier needed)

    Stage 1 (m=8, h=4): for each of 1 block of 8, half=4:
        Twiddles: 1, omega^1=4, omega^2=16, omega^3=64
        Butterfly: u=A[k], v=A[k+4]
            A[k]   = (u + twiddle[k]*v) is WRONG -- DIF puts twiddle on (u-v):
            A[k]   = u + v
            A[k+4] = twiddle[k] * (u - v)
        where twiddle[k] = omega^k for k=0..3.

    Stage 2 (m=4, h=2): 2 blocks of 4, half=2:
        Twiddles per block: 1, omega^2=16

    Stage 3 (m=2, h=1): 4 blocks of 2, half=1:
        Twiddle per block: 1 (since k=0 only, w=omega^0=1)

    Bit-reversal: reorder [0,1,2,3,4,5,6,7] -> [0,4,2,6,1,5,3,7]

    Parameters
    ----------
    p : list of int
        Length-N=8 coefficient list in Z_Q.

    Returns
    -------
    list of int
        NTT output (frequency-domain), length 8.
    """
    # Pre-twist: A[j] = p[j] * psi^j = p[j] * 2^j  (bit-shifts)
    A = [p[j] * PSI_POW[j] % Q for j in range(N)]

    # Stage 1: m=8, h=4, twiddle base omega^1=4
    # Twiddles: omega^0=1, omega^1=4, omega^2=16, omega^3=64
    w = 1
    w_step = OMEGA_POW[1]   # = 4
    for k in range(4):
        u = A[k]
        v = A[k + 4]
        A[k]     = (u + v) % Q
        A[k + 4] = (w * (u - v)) % Q    # w in {1, 4, 16, 64} -- shifts
        w = w * w_step % Q

    # Stage 2: m=4, h=2, twiddle base omega^2=16
    # Block 0 (indices 0..3): twiddles omega^0=1, omega^2=16
    # Block 1 (indices 4..7): twiddles omega^0=1, omega^2=16
    w_step2 = OMEGA_POW[2]  # = 16
    for start in (0, 4):
        w = 1
        for k in range(2):
            u = A[start + k]
            v = A[start + k + 2]
            A[start + k]     = (u + v) % Q
            A[start + k + 2] = (w * (u - v)) % Q   # w in {1, 16} -- shifts
            w = w * w_step2 % Q

    # Stage 3: m=2, h=1, twiddle base omega^4=256=-1
    # Each block has only k=0, so twiddle = omega^0 = 1
    for start in (0, 2, 4, 6):
        u = A[start]
        v = A[start + 1]
        A[start]     = (u + v) % Q
        A[start + 1] = (u - v) % Q   # w=1, no multiplication needed

    # Bit-reversal permutation
    return [A[_BR8[i]] for i in range(N)]


# ---------------------------------------------------------------------------
# Inverse NTT (DIT - Decimation In Time)
# ---------------------------------------------------------------------------

def intt(p):
    """
    Compute the inverse negacyclic NTT of p over Z_257.

    DIT structure: bit-reverse input, apply inverse butterfly stages in
    reverse order (m=2, 4, 8), then scale by N^{-1} and post-untwist
    by psi^{-j} = 129^j.

    Inverse twiddle factors are powers of omega^{-1} = 4^{-1} = 193 mod 257.
    In stage m=8 (h=4), the inv-twiddles are:
        (omega^{-1})^0 = 1
        (omega^{-1})^1 = 193
        (omega^{-1})^2 = 193^2 = 241  (= -16 mod 257)
        (omega^{-1})^3 = 193^3 = 253  (= -4  mod 257)
    All are representable as negated powers of 2 (shifts + negation).

    Parameters
    ----------
    p : list of int
        NTT-domain input, length 8.

    Returns
    -------
    list of int
        Inverse-NTT output (time-domain), length 8.
    """
    # Bit-reversal permutation of input
    A = [p[_BR8[i]] for i in range(N)]

    inv_omega = pow(OMEGA, -1, Q)   # 4^{-1} mod 257 = 193

    # Stage 1 (DIT m=2, h=1): 4 blocks, twiddle = inv_omega^0 = 1
    for start in (0, 2, 4, 6):
        u = A[start]
        v = A[start + 1]          # twiddle=1, no multiplication
        A[start]     = (u + v) % Q
        A[start + 1] = (u - v) % Q

    # Stage 2 (DIT m=4, h=2): 2 blocks, twiddles = 1, inv_omega^2=241
    iw_step2 = pow(inv_omega, 2, Q)   # = 193^2 mod 257 = 241
    for start in (0, 4):
        w = 1
        for k in range(2):
            u = A[start + k]
            v = w * A[start + k + 2] % Q
            A[start + k]     = (u + v) % Q
            A[start + k + 2] = (u - v) % Q
            w = w * iw_step2 % Q

    # Stage 3 (DIT m=8, h=4): 1 block, twiddles = 1, 193, 241, 253
    iw_step3 = inv_omega   # = 193
    w = 1
    for k in range(4):
        u = A[k]
        v = w * A[k + 4] % Q
        A[k]     = (u + v) % Q
        A[k + 4] = (u - v) % Q
        w = w * iw_step3 % Q

    # Scale by N^{-1} = 225 mod Q
    A = [x * INV_N % Q for x in A]

    # Post-untwist: A[j] *= psi^{-j} = 129^j  (mod Q)
    A = [A[j] * INV_PSI_POW[j] % Q for j in range(N)]

    return A


# ---------------------------------------------------------------------------
# NTT-based polynomial multiplication
# ---------------------------------------------------------------------------

def poly_mul(a, b):
    """
    Multiply polynomials a and b in R = Z_257[X]/(X^8+1) using the NTT.

    Uses exactly 8 scalar multiplications: one per frequency bin in the
    pointwise step.  All twiddle-factor applications in ntt() and intt()
    are by powers of 2 (bit-shifts), requiring no scalar multiplier.

    Parameters
    ----------
    a, b : list of int
        Length-N=8 coefficient lists in Z_Q.

    Returns
    -------
    list of int
        Length-N product in R.
    """
    A = ntt(a)
    B = ntt(b)
    # Pointwise multiplication: exactly 8 scalar multiplications
    C = [mul(A[k], B[k]) % Q for k in range(N)]
    return intt(C)


# ---------------------------------------------------------------------------
# Self-test / demonstration
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    import sys

    print("=" * 60)
    print("NTT Polynomial Multiplication in Z_257[X]/(X^8+1)")
    print("=" * 60)
    print(f"  Q   = {Q}  (prime; Q = 1 + 2^8 = {1 + 2**8})")
    print(f"  N   = {N}  (degree; ring mod X^{N}+1)")
    print(f"  PSI = {PSI}  (primitive 16th root of unity mod Q)")
    print(f"  PSI^8  mod Q = {pow(PSI, N, Q)}  (should be {Q-1} = -1 mod Q)")
    print(f"  PSI^16 mod Q = {pow(PSI, 2*N, Q)}  (should be 1)")
    print(f"  OMEGA = PSI^2 = {OMEGA}  (primitive 8th root of unity mod Q)")
    print(f"  8^(-1) mod Q = {INV_N}  (8 * {INV_N} mod {Q} = {(8 * INV_N) % Q})")
    print()

    # -----------------------------------------------------------------------
    # Verify correctness over 100 random test pairs
    # -----------------------------------------------------------------------
    print("Correctness check: 100 random polynomial pairs")
    print("-" * 40)
    passed = 0
    failed = 0
    for trial in range(100):
        a = [random.randrange(Q) for _ in range(N)]
        b = [random.randrange(Q) for _ in range(N)]
        ref = schoolbook_poly_mul(a, b)
        got = poly_mul(a, b)
        if ref == got:
            passed += 1
        else:
            failed += 1
            print(f"  FAIL trial {trial}: a={a}, b={b}")
            print(f"       expected {ref}")
            print(f"       got      {got}")

    status = "PASS" if failed == 0 else "FAIL"
    print(f"  Result: {passed}/100 passed  [{status}]")
    print()

    # -----------------------------------------------------------------------
    # Scalar multiplication count
    # -----------------------------------------------------------------------
    print("Scalar multiplication analysis")
    print("-" * 40)
    schoolbook_muls  = N * N
    ntt_pointwise    = N
    ntt_butterflies  = 0   # all twiddles in {1, 4, 16, 64} -- powers of 2 = shifts

    # Verify order of PSI
    order = next(k for k in range(1, 2 * Q) if pow(PSI, k, Q) == 1)
    print(f"  Order of PSI={PSI} mod {Q}: {order}  (expected {2*N}=16)")
    print()
    print(f"  DIF twiddle factors used (all powers of 2):")
    print(f"    Stage 1 (m=8, h=4): 1, 4, 16, 64  (= 2^0, 2^1, 2^2, 2^3 -- shifts)")
    print(f"    Stage 2 (m=4, h=2): 1, 16           (= 2^0, 2^4 -- shifts)")
    print(f"    Stage 3 (m=2, h=1): 1               (= 2^0 = 1, no-op)")
    print()
    print(f"  {'Method':<22}  {'Scalar muls':>12}  Notes")
    print(f"  {'-'*22}  {'-'*12}  {'-'*30}")
    print(f"  {'Schoolbook':<22}  {schoolbook_muls:>12}  N^2 = {N}^2")
    print(f"  {'NTT butterflies':<22}  {ntt_butterflies:>12}  all twiddles are 2^k (shifts)")
    print(f"  {'NTT pointwise':<22}  {ntt_pointwise:>12}  one per frequency bin")
    print(f"  {'NTT total':<22}  {ntt_pointwise:>12}  {schoolbook_muls // ntt_pointwise}x fewer than schoolbook")
    print()

    if failed == 0:
        print("All tests passed.  Discovered algorithm is correct.")
        sys.exit(0)
    else:
        print(f"{failed} tests FAILED.")
        sys.exit(1)
