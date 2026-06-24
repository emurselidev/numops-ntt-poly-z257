"""
Verifier for NTT polynomial multiplication in R = Z_257[X]/(X^8+1).

Usage
-----
    # Verify the built-in ntt_poly_mul.py implementation:
    python verify.py

    # Verify a custom poly_mul function provided on stdin:
    python verify.py < custom_implementation.py

The script accepts an optional function definition on stdin.  The source
must define a callable named poly_mul(a, b) that takes two length-8
lists of integers in Z_257 and returns their product in R.

Multiplication counting methodology
-------------------------------------
A "scalar multiplication" is counted as any Python int.__mul__ call between
two values that are NOT both drawn from a fixed set of known twiddle constants.
In ntt() and intt(), all multiplications are by:
    Forward twiddles : 1, 4, 16, 64          (= 2^0, 2^2, 2^4, 2^6)
    Inverse twiddles : 1, 193, 241, 253       (= -2^6, -2^4, -2^2, i.e. -(shift))
    Scale factor     : 225                    (= -2^5)
    Post-untwist     : 1,129,193,225,241,249,253,255  (all -(2^k))
These are all implementable as (negate +) bit-shift on any hardware.
The only genuine scalar multiplications are the N=8 pointwise products
in the NTT domain.

Exit codes
----------
    0  All 500 test cases passed for both implementations.
    1  One or more failures detected.
"""

import sys
import random
import time

# ---------------------------------------------------------------------------
# Ring parameters
# ---------------------------------------------------------------------------
Q = 257
N = 8

# Set of all twiddle constants used in ntt() and intt() (powers-of-2 and their
# negatives mod Q).  Multiplications by these are bit-shifts, not real muls.
_ALL_TWIDDLES = frozenset([
    # Forward twiddles (powers of 4 = omega^k for k=0..3)
    1, 4, 16, 64,
    # Pre-twist factors (psi^j = 2^j for j=0..7)
    2, 8, 32, 128,
    # Post-untwist factors (psi^{-j} = 129^j for j=0..7)
    # 1 (already), 129, 193, 225, 241, 249, 253, 255
    129, 193, 225, 241, 249, 253, 255,
    # Inverse twiddles: inv_omega^k for k=0..3
    # 1 (already), 193 (already), 241 (already), 253 (already)
    # Scale: INV_N = 225 (already)
])


# ---------------------------------------------------------------------------
# Reference: schoolbook multiplication (always correct by construction)
# ---------------------------------------------------------------------------

def _reference_mul(a, b):
    """Schoolbook O(N^2) multiplication in Z_Q[X]/(X^N+1)."""
    result = [0] * N
    for i in range(N):
        for j in range(N):
            idx = i + j
            coeff = a[i] * b[j]
            if idx < N:
                result[idx] = (result[idx] + coeff) % Q
            else:
                result[idx - N] = (result[idx - N] - coeff) % Q
    return result


# ---------------------------------------------------------------------------
# Multiplication counter
# ---------------------------------------------------------------------------

def _count_multiplications(func, a, b):
    """
    Count scalar multiplications performed by func(a, b), excluding
    multiplications by known twiddle constants (powers of 2 and their
    negatives mod Q -- implementable as bit-shifts).

    Returns (result, total_count, twiddle_count, real_count).
    """
    total_mul   = [0]
    twiddle_mul = [0]
    orig_mul    = int.__mul__
    twiddles    = _ALL_TWIDDLES

    class T(int):
        """int subclass that intercepts * and counts calls."""
        def __new__(cls, v):
            return super().__new__(cls, int(v) % Q)

        def _is_twiddle(self, other):
            return int(self) in twiddles or int(other) in twiddles

        def __mul__(self, other):
            total_mul[0] += 1
            if self._is_twiddle(other):
                twiddle_mul[0] += 1
            raw = orig_mul(int(self), int(other))
            return T(raw % Q)

        def __rmul__(self, other):
            total_mul[0] += 1
            if self._is_twiddle(other):
                twiddle_mul[0] += 1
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

        def __rshift__(self, k):
            return T(int.__rshift__(int(self), int(k)))

    ta = [T(x) for x in a]
    tb = [T(x) for x in b]
    result = func(ta, tb)
    plain_result = [int(x) % Q for x in result]
    real_muls = total_mul[0] - twiddle_mul[0]
    return plain_result, total_mul[0], twiddle_mul[0], real_muls


# ---------------------------------------------------------------------------
# Load implementations
# ---------------------------------------------------------------------------

def _load_builtin():
    """Import poly_mul and schoolbook_poly_mul from ntt_poly_mul.py."""
    import importlib.util, os
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location(
        "ntt_poly_mul", os.path.join(here, "ntt_poly_mul.py")
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.poly_mul, mod.schoolbook_poly_mul


def _load_from_stdin(source):
    """Exec source string and extract poly_mul callable."""
    ns = {}
    try:
        exec(compile(source, "<stdin>", "exec"), ns)
    except Exception as exc:
        print(f"ERROR: Failed to compile/exec stdin source: {exc}")
        sys.exit(1)
    if "poly_mul" not in ns or not callable(ns["poly_mul"]):
        print("ERROR: stdin source does not define a callable 'poly_mul(a, b)'.")
        sys.exit(1)
    return ns["poly_mul"]


# ---------------------------------------------------------------------------
# Core verification routine
# ---------------------------------------------------------------------------

def verify(func, label, test_cases, show_mul_breakdown=False):
    """
    Verify func against the schoolbook reference for each (a, b) in test_cases.

    Returns (passed, failed, avg_real_muls, avg_twiddle_muls, elapsed_ms).
    """
    passed = 0
    failed = 0
    total_real    = 0
    total_twiddle = 0
    failures = []

    t0 = time.perf_counter()
    for a, b in test_cases:
        expected = _reference_mul(a, b)
        try:
            got, total, tw, real = _count_multiplications(func, a, b)
        except Exception as exc:
            failed += 1
            failures.append((a, b, expected, None, str(exc)))
            continue

        total_real    += real
        total_twiddle += tw
        if got == expected:
            passed += 1
        else:
            failed += 1
            failures.append((a, b, expected, got, None))

    elapsed_ms = (time.perf_counter() - t0) * 1000
    n = len(test_cases)
    avg_real    = total_real    / n if n else 0.0
    avg_twiddle = total_twiddle / n if n else 0.0

    print(f"\n--- {label} ---")
    print(f"  Test cases    : {n}")
    print(f"  Passed        : {passed}")
    print(f"  Failed        : {failed}")
    if show_mul_breakdown:
        print(f"  Avg real muls (data * data)      : {avg_real:.1f}")
        print(f"  Avg twiddle muls (data * 2^k)    : {avg_twiddle:.1f}  (bit-shifts in hardware)")
    else:
        print(f"  Avg scalar muls per call : {avg_real:.1f}")
    print(f"  Total time    : {elapsed_ms:.1f} ms")

    if failures:
        print(f"\n  First up to 5 failures:")
        for i, item in enumerate(failures[:5]):
            a, b, exp, got, exc = item
            print(f"    [{i+1}] a={a}")
            print(f"         b={b}")
            print(f"         expected={exp}")
            if exc:
                print(f"         exception: {exc}")
            else:
                print(f"         got     ={got}")

    status = "PASS" if failed == 0 else "FAIL"
    print(f"  Result: [{status}]")
    return passed, failed, avg_real, avg_twiddle, elapsed_ms


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    random.seed(42)
    NUM_CASES = 500

    # Shared test cases
    test_cases = [
        ([random.randrange(Q) for _ in range(N)],
         [random.randrange(Q) for _ in range(N)])
        for _ in range(NUM_CASES)
    ]

    print("=" * 60)
    print("Verifier: poly_mul in Z_257[X]/(X^8+1)")
    print("=" * 60)
    print(f"Ring      : Z_{Q}[X]/(X^{N}+1)")
    print(f"Cases     : {NUM_CASES}")
    print(f"Reference : schoolbook O(N^2) with {N*N} data multiplications")
    print()
    print("Multiplication counting:")
    print("  'real muls'    = multiplications between two data values")
    print("  'twiddle muls' = multiplications by 2^k or -(2^k)  [= bit-shifts]")

    overall_failed = 0

    # Load the built-in implementations
    try:
        builtin_poly_mul, builtin_schoolbook = _load_builtin()
    except Exception as exc:
        print(f"\nERROR: Could not load ntt_poly_mul.py: {exc}")
        sys.exit(1)

    _, f1, avg_real_ntt, avg_tw_ntt, _ = verify(
        builtin_poly_mul, "ntt_poly_mul.py :: poly_mul",
        test_cases, show_mul_breakdown=True
    )
    overall_failed += f1

    _, f2, avg_real_sb, avg_tw_sb, _ = verify(
        builtin_schoolbook, "ntt_poly_mul.py :: schoolbook_poly_mul",
        test_cases, show_mul_breakdown=True
    )
    overall_failed += f2

    # Optional stdin implementation
    stdin_source = None
    if not sys.stdin.isatty():
        stdin_source = sys.stdin.read().strip()

    if stdin_source:
        custom_func = _load_from_stdin(stdin_source)
        _, f3, avg_real_custom, _, _ = verify(
            custom_func, "stdin :: poly_mul",
            test_cases, show_mul_breakdown=True
        )
        overall_failed += f3

    # Summary
    print("\n" + "=" * 60)
    print("Summary")
    print("=" * 60)
    print(f"  Schoolbook real muls (N^2)   : {int(avg_real_sb)}")
    print(f"  NTT poly_mul real muls       : {avg_real_ntt:.1f}")
    print(f"  NTT twiddle muls (shifts)    : {avg_tw_ntt:.1f}")
    if avg_real_ntt > 0:
        reduction = avg_real_sb / avg_real_ntt
        print(f"  Reduction in real muls       : {reduction:.1f}x")
    if stdin_source:
        print(f"  Custom stdin implementation  : {'verified' if overall_failed == 0 else 'has failures'}")

    if overall_failed == 0:
        print("\nAll verifications PASSED.")
        sys.exit(0)
    else:
        print(f"\n{overall_failed} failure(s) detected.")
        sys.exit(1)


if __name__ == "__main__":
    main()
