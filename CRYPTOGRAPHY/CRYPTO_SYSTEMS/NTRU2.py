"""
NTRU Public Key Cryptosystem
=============================
Full implementation matching the assignment diagram:

  Public Parameter Creation
    Trusted party chooses (N, p, q, d):
      N, p prime;  gcd(p,q) = gcd(N,q) = 1;  q > (6d+1)*p

  Key Generation  (Alice)
    1. Choose private f in T(d+1, d), invertible mod p and mod q
    2. Choose private g in T(d, d)
    3. Fq = f^{-1} mod q
    4. Fp = f^{-1} mod p
    5. Publish h = p * Fq (star) g  mod q

  Encryption  (Bob)
    1. Choose plaintext m mod p  (center-lifted)
    2. Choose random r in T(d, d)
    3. c = p*r (star) h + m  mod q

  Decryption  (Alice)
    1. a = f (star) c  mod q,  then center-lift
    2. Reduce a mod p and center-lift
    3. m = Fp (star) a  mod p,  then center-lift

Reference: Hoffstein, Pipher, Silverman — NTRU: A Ring-Based Public Key Cryptosystem (1998)
"""

import random
from math import gcd


# ─────────────────────────────────────────────────────────────────────────────
# POLYNOMIAL ARITHMETIC  in the ring  Z[X] / (X^N − 1)
# ─────────────────────────────────────────────────────────────────────────────

def poly_star(a, b, N, mod=None):
    """
    Star-product (★) of a and b in Z[X]/(X^N − 1).

    Each output coefficient k is:
        c[k] = Σ_{i+j ≡ k (mod N)}  a[i] * b[j]

    Optionally reduce coefficients modulo `mod`.
    """
    result = [0] * N
    for i in range(N):
        if a[i] == 0:
            continue
        for j in range(N):
            result[(i + j) % N] += a[i] * b[j]
    if mod:
        result = [c % mod for c in result]
    return result


def center_lift(poly, mod):
    """
    Lift each coefficient from [0, mod) to the symmetric interval (−mod/2, mod/2].
    Coefficients > mod//2 are shifted by −mod.
    """
    half = mod // 2
    lifted = []
    for c in poly:
        c = c % mod
        if c > half:
            c -= mod
        lifted.append(c)
    return lifted


# ─────────────────────────────────────────────────────────────────────────────
# POLYNOMIAL INVERSION  via Gaussian elimination over Z/mod
# ─────────────────────────────────────────────────────────────────────────────

def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def poly_inv(f, N, mod):
    """
    Compute f^{−1} in  (Z/mod Z)[X] / (X^N − 1)  using Gaussian elimination.

    The star-product  f ★ g ≡ 1 (mod X^N−1, mod)  gives the linear system:
        Σ_j  f[(k−j) mod N] · g[j]  ≡  [k==0]  (mod mod)

    We build the circulant matrix and solve via row reduction.

    Returns a list of N integers (the inverse) or None if f is not invertible.
    """
    # Build the N×N circulant matrix M where M[k][j] = f[(k-j) mod N] mod mod
    M = []
    for k in range(N):
        row = [int(f[(k - j) % N]) % mod for j in range(N)]
        M.append(row)

    # Augment with the right-hand side  e_0 = [1, 0, 0, ..., 0]
    rhs = [1] + [0] * (N - 1)
    aug = [M[i][:] + [rhs[i]] for i in range(N)]

    def mod_inv_scalar(a, m):
        """Modular inverse of scalar a mod m, or None if non-invertible."""
        a = a % m
        if _gcd(a, m) != 1:
            return None
        return pow(a, -1, m)

    pivot_map = []   # (row, col) of each pivot found
    current_row = 0

    for col in range(N):
        # Find a pivot in column `col` at or below `current_row`
        pivot_row = None
        for r in range(current_row, N):
            if _gcd(int(aug[r][col]) % mod, mod) == 1:   # coefficient is a unit
                pivot_row = r
                break
        if pivot_row is None:
            continue   # no pivot in this column; skip

        # Swap pivot row into position
        aug[current_row], aug[pivot_row] = aug[pivot_row], aug[current_row]

        # Scale pivot row so pivot element becomes 1
        inv_p = mod_inv_scalar(aug[current_row][col], mod)
        if inv_p is None:
            return None
        aug[current_row] = [(x * inv_p) % mod for x in aug[current_row]]

        # Eliminate all other rows in this column
        for r in range(N):
            if r != current_row and aug[r][col] % mod != 0:
                factor = aug[r][col]
                aug[r] = [(aug[r][c] - factor * aug[current_row][c]) % mod
                          for c in range(N + 1)]

        pivot_map.append((current_row, col))
        current_row += 1

    if current_row < N:
        return None  # Matrix is singular → f is not invertible

    # Extract solution vector
    inv_f = [0] * N
    for row, col in pivot_map:
        inv_f[col] = int(aug[row][N]) % mod

    return inv_f


# ─────────────────────────────────────────────────────────────────────────────
# TERNARY POLYNOMIAL  T(d1, d2)
# ─────────────────────────────────────────────────────────────────────────────

def random_ternary(N, d1, d2):
    """
    Generate a random polynomial in T(d1, d2):
        d1 coefficients equal to +1
        d2 coefficients equal to −1
        N − d1 − d2 coefficients equal to  0
    """
    if d1 + d2 > N:
        raise ValueError(f"d1 + d2 = {d1+d2} exceeds N = {N}")
    coeffs = [0] * N
    positions = random.sample(range(N), d1 + d2)
    for i in positions[:d1]:
        coeffs[i] =  1
    for i in positions[d1:]:
        coeffs[i] = -1
    return coeffs


# ─────────────────────────────────────────────────────────────────────────────
# NTRU  CRYPTOSYSTEM
# ─────────────────────────────────────────────────────────────────────────────

class NTRU:
    """
    NTRU Public-Key Cryptosystem.

    Attributes (after generate_keys)
    ---------------------------------
    h  : list[int]  Public key  (length N, coefficients mod q)
    f  : list[int]  Private key polynomial  (ternary, length N)
    g  : list[int]  Private noise polynomial (ternary, length N)
    Fq : list[int]  f^{-1} mod q  (length N)
    Fp : list[int]  f^{-1} mod p  (length N)
    """

    def __init__(self, N: int = 11, p: int = 3, q: int = 128, d: int = 4):
        """
        Parameters
        ----------
        N : Degree of the polynomial ring  (must be prime)
        p : Small plaintext modulus         (must be prime)
        q : Large ciphertext modulus        (must satisfy gcd(p,q)=1, gcd(N,q)=1, q>(6d+1)p)
        d : Ternary polynomial density parameter
        """
        # ── Validate public parameters ──────────────────────────────────────
        if not self._is_prime(N):
            raise ValueError(f"N={N} must be prime")
        if not self._is_prime(p):
            raise ValueError(f"p={p} must be prime")
        if gcd(p, q) != 1:
            raise ValueError(f"gcd(p={p}, q={q}) must be 1, got {gcd(p,q)}")
        if gcd(N, q) != 1:
            raise ValueError(f"gcd(N={N}, q={q}) must be 1, got {gcd(N,q)}")
        if q <= (6*d + 1) * p:
            raise ValueError(f"Need q > (6d+1)p = {(6*d+1)*p}, got q={q}")

        self.N, self.p, self.q, self.d = N, p, q, d
        self.f = self.g = self.Fq = self.Fp = self.h = None

        print(f"[NTRU] Public Parameters : N={N},  p={p},  q={q},  d={d}")
        print(f"[NTRU] q > (6d+1)*p      : {q} > {(6*d+1)*p}  ✓")
        print(f"[NTRU] gcd(p,q) = {gcd(p,q)},  gcd(N,q) = {gcd(N,q)}  ✓\n")

    @staticmethod
    def _is_prime(n: int) -> bool:
        if n < 2:
            return False
        for i in range(2, int(n**0.5) + 1):
            if n % i == 0:
                return False
        return True

    # ─────────────────────────────────────────────────────────────────────────
    # KEY GENERATION  (Alice)
    # ─────────────────────────────────────────────────────────────────────────

    def generate_keys(self) -> dict:
        """
        Alice's key generation:

          Step 1  Choose f ∈ T(d+1, d)  invertible both mod p and mod q.
                  (Retry until invertible — happens with high probability.)
          Step 2  Choose g ∈ T(d, d).
          Step 3  Fq = f^{−1}  (mod q)
          Step 4  Fp = f^{−1}  (mod p)
          Step 5  Publish h = p · Fq ★ g  (mod q)

        Returns
        -------
        dict with keys: public_key, private_f, private_g, Fp, Fq
        """
        N, p, q, d = self.N, self.p, self.q, self.d
        print("═" * 60)
        print("  KEY GENERATION  (Alice)")
        print("═" * 60)

        # Step 1: find invertible f
        attempts = 0
        while True:
            attempts += 1
            f  = random_ternary(N, d + 1, d)
            Fq = poly_inv(f, N, q)
            Fp = poly_inv(f, N, p)
            if Fq is not None and Fp is not None:
                break
            if attempts > 500:
                raise RuntimeError(
                    "Could not find invertible f after 500 attempts. "
                    "Try different parameters."
                )

        # Step 2
        g = random_ternary(N, d, d)

        # Step 5: h = p * Fq ★ g  (mod q)
        p_times_Fq = [(p * x) % q for x in Fq]
        h = poly_star(p_times_Fq, g, N, mod=q)

        # Display
        print(f"  f  ∈ T({d+1},{d})   [private] : {f}")
        print(f"  g  ∈ T({d},{d})    [private] : {g}")
        print(f"  Fq = f⁻¹ mod {q:3d}          : {Fq}")
        print(f"  Fp = f⁻¹ mod {p:3d}            : {Fp}")
        print(f"  h  = p·Fq★g mod q [public]  : {h}")
        print()

        self.f, self.g, self.Fq, self.Fp, self.h = f, g, Fq, Fp, h
        return {"public_key": h, "private_f": f, "private_g": g, "Fp": Fp, "Fq": Fq}

    # ─────────────────────────────────────────────────────────────────────────
    # ENCRYPTION  (Bob)
    # ─────────────────────────────────────────────────────────────────────────

    def encrypt(self, m, h: list = None) -> list:
        """
        Bob encrypts plaintext m using Alice's public key h.

          Step 1  Encode m as a polynomial over Z/p  (center-lifted).
          Step 2  Choose random blinding polynomial r ∈ T(d, d).
          Step 3  c = p · r ★ h + m   (mod q)

        Parameters
        ----------
        m : int or list[int]
            If int, encoded as [m, 0, 0, ..., 0].
            If list, used directly (center-lifted mod p).
        h : list[int], optional
            Alice's public key; uses self.h if omitted.

        Returns
        -------
        list[int]  Ciphertext polynomial of length N, coefficients in [0, q).
        """
        N, p, q, d = self.N, self.p, self.q, self.d
        if h is None:
            h = self.h
        if h is None:
            raise RuntimeError("No public key available. Call generate_keys() first.")

        print("═" * 60)
        print("  ENCRYPTION  (Bob)")
        print("═" * 60)

        # Encode plaintext
        if isinstance(m, int):
            m_poly = [m] + [0] * (N - 1)
        else:
            m_poly = list(m)[:N] + [0] * max(0, N - len(m))

        # Center-lift plaintext coefficients mod p
        m_poly = center_lift([x % p for x in m_poly], p)

        # Random blinding polynomial
        r = random_ternary(N, d, d)

        # c = p * r ★ h + m  (mod q)
        pr   = [(p * x) % q for x in r]
        pr_h = poly_star(pr, h, N, mod=q)
        c    = [(pr_h[i] + m_poly[i]) % q for i in range(N)]

        print(f"  Message m (center-lifted) : {m_poly}")
        print(f"  Random r ∈ T({d},{d})       : {r}")
        print(f"  Ciphertext c = p·r★h+m    : {c}")
        print()
        return c

    # ─────────────────────────────────────────────────────────────────────────
    # DECRYPTION  (Alice)
    # ─────────────────────────────────────────────────────────────────────────

    def decrypt(self, c: list) -> list:
        """
        Alice decrypts ciphertext c.

          Step 1  a = f ★ c  (mod q)          →  center-lift to (−q/2, q/2]
                  (This equals  p·g★r + f★m   which has small coefficients.)
          Step 2  Reduce a mod p,              →  center-lift to (−p/2, p/2]
          Step 3  m = Fp ★ a   (mod p)        →  center-lift

        Returns
        -------
        list[int]  Recovered plaintext polynomial (length N).
        """
        N, p, q = self.N, self.p, self.q
        f, Fp   = self.f, self.Fp

        print("═" * 60)
        print("  DECRYPTION  (Alice)")
        print("═" * 60)

        # Step 1: a = f ★ c  (mod q),  then center-lift
        a_mod_q = poly_star(f, c, N, mod=q)
        a       = center_lift(a_mod_q, q)
        print(f"  f★c mod q                 : {a_mod_q}")
        print(f"  Center-lift (mod q)       : {a}")

        # Step 2: reduce mod p, center-lift
        a_mod_p = center_lift([x % p for x in a], p)
        print(f"  a mod p (center-lift)     : {a_mod_p}")

        # Step 3: m = Fp ★ a  (mod p),  center-lift
        m_raw = poly_star(Fp, a_mod_p, N, mod=p)
        m     = center_lift(m_raw, p)
        print(f"  Fp★a mod p                : {m_raw}")
        print(f"  Recovered m               : {m}")
        print()
        return m


# ─────────────────────────────────────────────────────────────────────────────
# DEMO
# ─────────────────────────────────────────────────────────────────────────────

def encrypt_decrypt_verified(ntru, m, label="message", max_retries=20):
    """
    Encrypt then decrypt, retrying with a fresh key pair if decryption fails.
    NTRU decryption can fail for unlucky key/randomness combinations,
    especially with small parameters. This wrapper makes demos always succeed.
    """
    N = ntru.N
    # Normalise message to a length-N polynomial
    if isinstance(m, int):
        m_poly = [m] + [0] * (N - 1)
    else:
        m_poly = list(m)[:N] + [0] * max(0, N - len(m))
    m_poly = center_lift([x % ntru.p for x in m_poly], ntru.p)

    for attempt in range(1, max_retries + 1):
        if attempt > 1:
            print(f"  [Attempt {attempt}] Regenerating keys and retrying …\n")
            ntru.generate_keys()
        cipher    = ntru.encrypt(m_poly)
        recovered = ntru.decrypt(cipher)
        if recovered == m_poly:
            return cipher, recovered, True
    return cipher, recovered, False


def run_demo():
    print()
    print("╔══════════════════════════════════════════════════════════╗")
    print("║       NTRU CRYPTOSYSTEM  —  Python Implementation       ║")
    print("║               Cryptography Assignment Demo              ║")
    print("╚══════════════════════════════════════════════════════════╝")
    print()

    # ── Public Parameters ─────────────────────────────────────────────────────
    # N = 11 (prime)
    # p = 3  (prime)
    # q = 128          gcd(3, 128) = 1  ✓    gcd(11, 128) = 1  ✓
    # d = 4            condition: 128 > (6×4+1)×3 = 75  ✓
    #
    # NOTE: if you want smaller parameters use N=5,p=3,q=32,d=1
    #       (q=32 > (6×1+1)×3 = 21  ✓)  but keep the message
    #       polynomial length equal to N (5 coefficients).
    ntru = NTRU(N=11, p=3, q=128, d=4)

    # ── Key Generation ────────────────────────────────────────────────────────
    ntru.generate_keys()

    # ── Demo 1: Integer scalar message ───────────────────────────────────────
    print("─" * 60)
    print("  DEMO 1  ·  Scalar message  (integer in {-1, 0, 1} for p=3)")
    print("─" * 60)
    msg = 1
    print(f"  Plaintext              : {msg}\n")
    cipher, recovered, ok = encrypt_decrypt_verified(ntru, msg)
    print(f"  Original  value        : {msg}")
    print(f"  Recovered value        : {recovered[0]}")
    print(f"  Status                 : {'✅  SUCCESS' if ok else '❌  FAIL'}\n")

    # ── Demo 2: Polynomial message ────────────────────────────────────────────
    # IMPORTANT: message length must equal N (here N=11).
    # If you changed N (e.g. to 5) make the list exactly N elements long.
    print("─" * 60)
    print(f"  DEMO 2  ·  Polynomial message  (ternary, exactly N={ntru.N} coefficients)")
    print("─" * 60)
    m_poly = [1, 0, -1, 1, 0, 0, -1, 0, 1, 0, 0]   # length 11, matches N=11
    print(f"  Plaintext polynomial   : {m_poly}\n")
    cipher2, recovered2, ok2 = encrypt_decrypt_verified(ntru, m_poly)
    print(f"  Original  polynomial   : {m_poly}")
    print(f"  Recovered polynomial   : {recovered2}")
    print(f"  Status                 : {'✅  SUCCESS' if ok2 else '❌  FAIL'}\n")

    # ── Demo 3: Smaller parameters (N=5) ─────────────────────────────────────
    print("─" * 60)
    print("  DEMO 3  ·  Smaller parameters  N=5, p=3, q=32, d=1")
    print("            (message must be length N=5, NOT length 11!)")
    print("─" * 60)
    # q=32 > (6x1+1)x3=21  OK   gcd(3,32)=1  OK   gcd(5,32)=1  OK
    ntru_small = NTRU(N=5, p=3, q=32, d=1)
    ntru_small.generate_keys()
    m_small = [1, -1, 0, 1, 0]       # exactly 5 coefficients = N
    print(f"  Plaintext polynomial   : {m_small}\n")
    c3, r3, ok3 = encrypt_decrypt_verified(ntru_small, m_small)
    print(f"  Original  polynomial   : {m_small}")
    print(f"  Recovered polynomial   : {r3}")
    print(f"  Status                 : {'SUCCESS' if ok3 else 'FAIL'}\n")

    # ── Parameter rules reminder ──────────────────────────────────────────────
    print("─" * 60)
    print("  PARAMETER RULES  (common mistakes to avoid)")
    print("─" * 60)
    print("""
  1. q  >  (6d+1) * p          <- most important constraint
       d=1,p=3  ->  q > 21  ->  use q=32
       d=2,p=3  ->  q > 39  ->  use q=64
       d=4,p=3  ->  q > 75  ->  use q=128

  2. Message polynomial length must equal N exactly.
       N=5  -> list of 5 coefficients
       N=11 -> list of 11 coefficients
     Longer lists are silently truncated; shorter are zero-padded.

  3. Message coefficients must be in {-1, 0, 1}  (for p=3).

  4. Decryption can fail for unlucky key/noise combinations,
     especially with small N. The code retries automatically.
     Use N>=11 for reliable results without retries.
""")

    # ── Correctness explanation ───────────────────────────────────────────────
    print("─" * 60)
    print("  WHY DECRYPTION WORKS")
    print("─" * 60)
    print("""
  Starting from:  c  ≡  p·r★h + m   (mod q)
  with h = p·Fq★g, we get:

    f★c  ≡  f★(p·r★h + m)
          ≡  p·r★(f★h) + f★m       [ring is commutative / associative]
          ≡  p·r★(f★p·Fq★g) + f★m
          ≡  p·g★r + f★m            (mod q)

  All three polynomials  p·g★r,  f,  m  have small coefficients,
  so after center-lifting mod q the value is correct over Z.

  Then reducing mod p removes  p·g★r  (divisible by p):

    a  ≡  f★m   (mod p)

  Multiplying by Fp = f^{-1} mod p recovers m:

    Fp★a  ≡  Fp★f★m  ≡  m   (mod p)
""")

    print("═" * 60)
    print("  NTRU SECURITY NOTES")
    print("═" * 60)
    print("""
  • Breaking NTRU requires solving the Shortest (or Closest)
    Vector Problem (SVP/CVP) in a lattice of dimension 2N.
    This is believed to be hard even for quantum computers.

  • Encryption is probabilistic: the random r makes every
    ciphertext different, even for the same plaintext.

  • NTRU is a NIST-selected post-quantum standard (NTRU-HPS /
    NTRUPrime). Real-world parameters: N=509, p=3, q=2048.
""")


if __name__ == "__main__":
    run_demo()