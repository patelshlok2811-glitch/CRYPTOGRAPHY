from flask import Flask, render_template, request
import sys, io, random, math
import numpy as np

app = Flask(__name__)

# ── ALGORITHMS ──────────────────────────────────────────────────────────────

def run_babai(data):
    out = []
    try:
        B = np.array(eval(data.get("basis", "[[137,312],[215,-187]]")), dtype=float)
        t = np.array(eval(data.get("target", "[53172,81743]")), dtype=float)
        out.append(f"Basis B:\n{B}")
        out.append(f"Target vector t: {t}")
        n = B.shape[0]
        B_star = np.zeros_like(B)
        mu = np.zeros((n, n))
        for i in range(n):
            B_star[i] = B[i]
            for j in range(i):
                mu[i][j] = np.dot(B[i], B_star[j]) / np.dot(B_star[j], B_star[j])
                B_star[i] -= mu[i][j] * B_star[j]
        out.append("Step 1: Gram-Schmidt orthogonalization done.")
        y = t.copy()
        coeffs = np.zeros(n)
        for i in reversed(range(n)):
            coeff = np.dot(y, B_star[i]) / np.dot(B_star[i], B_star[i])
            coeffs[i] = round(coeff)
            y -= coeffs[i] * B[i]
        closest = sum(coeffs[i] * B[i] for i in range(n))
        out.append(f"Step 2: Coefficients: {coeffs}")
        out.append(f"Closest lattice vector: {closest}")
        out.append(f"Distance: {np.linalg.norm(t - closest):.4f}")
    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


def run_bb84(data):
    out = []
    try:
        n = int(data.get("n", "8"))
        raw_a = data.get("alice_bits", "").strip()
        raw_b = data.get("alice_bases", "").strip()
        raw_bp = data.get("bob_bases", "").strip()
        a = [random.randint(0,1) for _ in range(n)] if not raw_a else list(map(int, raw_a.split()))
        b = [random.randint(0,1) for _ in range(n)] if not raw_b else list(map(int, raw_b.split()))
        b_prime = [random.randint(0,1) for _ in range(n)] if not raw_bp else list(map(int, raw_bp.split()))
        a = a[:n]; b = b[:n]; b_prime = b_prime[:n]
        out.append(f"Number of qubits: {n}")
        out.append(f"Alice bits   : {a}")
        out.append(f"Alice bases  : {b}  (0=Z, 1=X)")
        out.append(f"Bob bases    : {b_prime}")
        a_prime = [a[i] if b[i]==b_prime[i] else random.randint(0,1) for i in range(n)]
        out.append(f"\nStep 1 – Bob measures:")
        out.append(f"Bob measured : {a_prime}")
        shared = [i for i in range(n) if b[i]==b_prime[i]]
        alice_s = [a[i] for i in shared]
        bob_s   = [a_prime[i] for i in shared]
        out.append(f"\nStep 2 – Sifting:")
        out.append(f"Shared indices : {shared}")
        out.append(f"Alice key bits : {alice_s}")
        out.append(f"Bob key bits   : {bob_s}")
        if not shared:
            out.append("No matching bases – abort."); return "\n".join(out)
        test_size = max(1, len(shared)//2)
        test_idx = random.sample(range(len(shared)), test_size)
        errors = sum(1 for i in test_idx if alice_s[i] != bob_s[i])
        rate = errors / test_size
        out.append(f"\nStep 3 – Error check (sample size {test_size}):")
        out.append(f"Error rate: {rate:.2f}")
        if rate > 0.2:
            out.append("⚠ Eavesdropping suspected – ABORT!")
        else:
            remaining = [i for i in range(len(shared)) if i not in test_idx]
            out.append(f"✓ Channel secure.")
            out.append(f"Final key (Alice): {[alice_s[i] for i in remaining]}")
            out.append(f"Final key (Bob)  : {[bob_s[i] for i in remaining]}")
    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


def run_ecdh(data):
    out = []
    p = 8831; a = 3; b_c = 45; G = (4, 11)
    def modinv(k, mod): return pow(k, -1, mod)
    def pt_add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1=P; x2,y2=Q
        if x1==x2 and (y1+y2)%p==0: return None
        m = ((y2-y1)*modinv(x2-x1,p))%p if P!=Q else ((3*x1**2+a)*modinv(2*y1,p))%p
        x3=(m**2-x1-x2)%p; y3=(m*(x1-x3)-y1)%p
        return (x3,y3)
    def sc_mult(k, P):
        res=None; tmp=P
        while k:
            if k&1: res=pt_add(res,tmp)
            tmp=pt_add(tmp,tmp); k>>=1
        return res
    try:
        ap = int(data.get("alice_private", "11"))
        bp = int(data.get("bob_private", "29"))
        out.append(f"Curve: y² = x³ + {a}x + {b_c}  (mod {p})")
        out.append(f"Base point G = {G}")
        out.append(f"\nAlice private key: {ap}")
        out.append(f"Bob private key  : {bp}")
        A_pub = sc_mult(ap, G)
        B_pub = sc_mult(bp, G)
        out.append(f"\nStep 1 – Public keys:")
        out.append(f"Alice public key: {A_pub}")
        out.append(f"Bob public key  : {B_pub}")
        A_shared = sc_mult(ap, B_pub)
        B_shared = sc_mult(bp, A_pub)
        out.append(f"\nStep 2 – Shared secrets:")
        out.append(f"Alice shared: {A_shared}")
        out.append(f"Bob shared  : {B_shared}")
        out.append(f"\n{'✓ Key Exchange SUCCESSFUL!' if A_shared==B_shared else '✗ Key Exchange FAILED!'}")
    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


def run_elgamal(data):
    out = []
    p = 8831; a = 3; G = (4, 11)
    def modinv(x, mod): return pow(x, -1, mod)
    def pt_add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1=P; x2,y2=Q
        if x1==x2 and (y1+y2)%p==0: return None
        m = (3*x1*x1+a)*modinv(2*y1,p)%p if P==Q else (y2-y1)*modinv((x2-x1)%p,p)%p
        x3=(m*m-x1-x2)%p; y3=(m*(x1-x3)-y1)%p
        return (x3,y3)
    def sc_mult(k, P):
        R=None
        for _ in range(k): R=pt_add(R,P)
        return R
    try:
        d = int(data.get("private_key", str(random.randint(2,50))))
        k = int(data.get("random_k", str(random.randint(2,50))))
        out.append(f"Curve: y² = x³ + {a}x + 45  (mod {p}), G={G}")
        Q = sc_mult(d, G)
        out.append(f"\nKey Generation:")
        out.append(f"Private key d = {d}")
        out.append(f"Public key  Q = {Q}")
        M = G  # message = base point for demo
        C1 = sc_mult(k, G)
        kQ = sc_mult(k, Q)
        C2 = pt_add(M, kQ)
        out.append(f"\nEncryption (message = G = {M}, random k = {k}):")
        out.append(f"C1 = k*G = {C1}")
        out.append(f"C2 = M + k*Q = {C2}")
        dC1 = sc_mult(d, C1)
        x, y = dC1
        neg_dC1 = (x, (-y) % p)
        M_dec = pt_add(C2, neg_dC1)
        out.append(f"\nDecryption:")
        out.append(f"d*C1 = {dC1}")
        out.append(f"M' = C2 - d*C1 = {M_dec}")
        out.append(f"\n{'✓ Decryption SUCCESSFUL!' if M_dec==M else '✗ Decryption FAILED!'}")
    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


def run_ecm(data):
    out = []
    def egcd(a, b):
        if b == 0: return a, 1, 0
        g, x1, y1 = egcd(b, a % b)
        return g, y1, x1 - (a // b) * y1
    def modinv(a, n):
        g, x, _ = egcd(a, n)
        return (None, g) if g != 1 else (x % n, None)
    def pt_add(P, Q, a, n):
        if P is None: return Q, None
        if Q is None: return P, None
        x1,y1=P; x2,y2=Q
        if x1==x2 and (y1+y2)%n==0: return None, None
        num=(3*x1*x1+a)%n if P==Q else (y2-y1)%n
        den=(2*y1)%n if P==Q else (x2-x1)%n
        inv, factor = modinv(den, n)
        if inv is None: return None, factor
        lam=(num*inv)%n
        x3=(lam*lam-x1-x2)%n; y3=(lam*(x1-x3)-y1)%n
        return (x3,y3), None
    def sc_mult(k, P, a, n):
        R=None
        for _ in range(k):
            R, factor = pt_add(R, P, a, n)
            if factor: return None, factor
        return R, None
    def ecm(n, max_iter=500):
        for _ in range(50):
            x=random.randint(1,n-1); y=random.randint(1,n-1); a=random.randint(1,n-1)
            P=(x,y)
            for k in range(2, max_iter):
                P, factor = sc_mult(k, P, a, n)
                if factor and factor != n: return factor
        return None
    try:
        n = int(data.get("ecm_n", data.get("n", "2773")))
        out.append(f"Factoring n = {n} using Elliptic Curve Method (ECM)")
        out.append("Trying random elliptic curves...")
        f = ecm(n)
        if f:
            out.append(f"\n✓ Factor found: {f}")
            out.append(f"Other factor  : {n // f}")
            out.append(f"Verification  : {f} × {n//f} = {f*(n//f)} {'✓' if f*(n//f)==n else '✗'}")
        else:
            out.append("Could not find factor within iterations.")
    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


def run_ggh(data):
    out = []
    try:
        B = np.array(eval(data.get("ggh_basis", "[[17,0],[0,19]]")), dtype=float)
        U = np.array(eval(data.get("unimodular", "[[2,3],[3,5]]")), dtype=float)
        m = np.array(eval(data.get("ggh_message", "[2,-5]")), dtype=float)
        r = np.array(eval(data.get("ggh_error", "[1,-1]")), dtype=float)
        out.append(f"Private basis B:\n{B}")
        out.append(f"Unimodular U:\n{U}")
        out.append(f"Message m: {m}")
        out.append(f"Error r  : {r}")
        W = np.dot(U, B)
        out.append(f"\nStep 1 – Public key W = U*B:\n{W}")
        c = np.dot(m, W) + r
        out.append(f"\nStep 2 – Ciphertext c = m*W + r:\n{c}")
        def gram_schmidt(B):
            n = B.shape[0]; Bs = np.zeros_like(B, dtype=float)
            for i in range(n):
                Bs[i] = B[i]
                for j in range(i):
                    Bs[i] -= np.dot(B[i],Bs[j])/np.dot(Bs[j],Bs[j])*Bs[j]
            return Bs
        def babai(B, y):
            Bs = gram_schmidt(B); n=len(B); x=np.zeros(n); yt=y.copy()
            for i in reversed(range(n)):
                mu=np.dot(yt,Bs[i])/np.dot(Bs[i],Bs[i]); x[i]=round(mu); yt-=x[i]*B[i]
            return np.dot(x, B)
        v = babai(B, c)
        out.append(f"\nStep 3 – Babai decoding (closest vector):\n{v}")
        W_inv = np.linalg.inv(W)
        m_rec = np.round(np.dot(v, W_inv)).astype(int)
        out.append(f"\nStep 4 – Recovered message m = v * W⁻¹:\n{m_rec}")
        out.append(f"\n{'✓ SUCCESS!' if np.array_equal(m_rec, m.astype(int)) else '✗ Decryption mismatch'}")
    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


def run_linear(data):
    out = []
    try:
        m_str = data.get("lin_message", "1011").strip()
        e_str = data.get("lin_error", "0001000").strip()
        m = np.array(list(map(int, m_str)))
        e = np.array(list(map(int, e_str)))
        G = np.array([[1,0,0,0,1,1,0],[0,1,0,0,1,0,1],[0,0,1,0,0,1,1],[0,0,0,1,1,1,1]])
        H = np.array([[1,1,0,1,1,0,0],[1,0,1,1,0,1,0],[0,1,1,1,0,0,1]])
        def mod2(x): return np.mod(x, 2)
        out.append(f"Message m : {''.join(map(str, m))}")
        out.append(f"Error e   : {''.join(map(str, e))}")
        c = mod2(np.dot(m, G))
        out.append(f"\nStep 1 – Encoding c = m*G:")
        out.append(f"Codeword  : {''.join(map(str, c.astype(int)))}")
        c_prime = mod2(c + e)
        out.append(f"\nStep 2 – Transmission with error:")
        out.append(f"Received  : {''.join(map(str, c_prime.astype(int)))}")
        s = mod2(np.dot(H, c_prime.T))
        out.append(f"\nStep 3 – Syndrome s = H*c'ᵀ:")
        out.append(f"Syndrome  : {''.join(map(str, s.astype(int)))}")
        if np.all(s == 0):
            corrected = c_prime; status = "No error detected."
        else:
            corrected = c_prime.copy(); status = "Error detected but not correctable."
            for i in range(H.shape[1]):
                if np.array_equal(H[:, i], s):
                    corrected[i] ^= 1; status = f"Error corrected at position {i}."
                    break
        out.append(f"\nStep 4 – Error correction:")
        out.append(status)
        out.append(f"Corrected : {''.join(map(str, corrected.astype(int)))}")
        decoded = corrected[:4]
        out.append(f"Decoded m : {''.join(map(str, decoded.astype(int)))}")
        out.append(f"\n{'✓ Match!' if np.array_equal(decoded, m) else '✗ Mismatch'}")
    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


def run_mceliece(data):
    out = []
    try:
        # ── Parse inputs ─────────────────────────────────────────────────────
        m_str = data.get("mc_message", "1011").strip()
        m = np.array(list(map(int, m_str)), dtype=int)
        k = len(m)
        n = int(data.get("mc_n", "7"))
        t = 1  # error-correction capacity

        if n <= k:
            out.append(f"Error: n ({n}) must be greater than k ({k})."); return "\n".join(out)

        # ── Helper functions (exact copy from McEliece.py) ───────────────────
        def mod2(x):
            return np.mod(x, 2)

        def invert_matrix_mod2(M):
            """Gauss-Jordan inverse in GF(2) — exact copy from McEliece.py"""
            sz = M.shape[0]
            A = np.concatenate((M.copy(), np.eye(sz, dtype=int)), axis=1)
            for i in range(sz):
                if A[i][i] == 0:                      # pivot swap
                    for j in range(i + 1, sz):
                        if A[j][i] == 1:
                            A[[i, j]] = A[[j, i]]
                            break
                for j in range(sz):                   # eliminate column
                    if i != j and A[j][i] == 1:
                        A[j] ^= A[i]
            return A[:, sz:]

        def rand_inv(k):
            while True:
                M = np.random.randint(0, 2, (k, k))
                if np.linalg.matrix_rank(M) == k:
                    return M

        def decode_bruteforce(u, G, t):
            """Exact copy from McEliece.py"""
            k = G.shape[0]
            best_v = None; min_dist = float('inf')
            for i in range(2 ** k):
                mg = np.array(list(map(int, format(i, f'0{k}b'))))
                cw = mod2(mg @ G)
                dist = np.sum(cw ^ u)
                if dist < min_dist and dist <= t:
                    min_dist = dist; best_v = cw
            return best_v

        # ── Key Generation ───────────────────────────────────────────────────
        I  = np.eye(k, dtype=int)
        Ap = np.random.randint(0, 2, (k, n - k))
        G  = np.concatenate((I, Ap), axis=1)          # systematic G = [I | A]
        S  = rand_inv(k)                               # random invertible k×k
        perm = np.random.permutation(n)
        P  = np.zeros((n, n), dtype=int)
        for i in range(n): P[i][perm[i]] = 1          # permutation matrix
        Gb = mod2(S @ G @ P)                           # public key

        out.append(f"Step 1 – Key Generation (k={k}, n={n}, t={t}):")
        out.append(f"Generator G (systematic [I|A]):\n{G}")
        out.append(f"Scrambling matrix S:\n{S}")
        out.append(f"Permutation P (column perm):\n{perm.tolist()}")
        out.append(f"Public key Gb = S·G·P (mod 2):\n{Gb}")

        # ── Encryption ───────────────────────────────────────────────────────
        e = np.zeros(n, dtype=int)
        pos = random.sample(range(n), t)
        for p in pos: e[p] = 1
        c = mod2(m @ Gb + e)

        out.append(f"\nStep 2 – Encryption:")
        out.append(f"Message m      : {m.tolist()}")
        out.append(f"Error vector e : {e.tolist()}  (positions: {pos})")
        out.append(f"Ciphertext c   : {c.tolist()}")

        # ── Decryption (exact steps from McEliece.py decrypt()) ─────────────
        S_inv = invert_matrix_mod2(S)
        P_inv = P.T                                    # P⁻¹ = Pᵀ for permutation

        u = mod2(c @ P_inv)                            # Step 1: remove permutation
        out.append(f"\nStep 3 – Decryption:")
        out.append(f"After P⁻¹ (u)  : {u.astype(int).tolist()}")

        v = decode_bruteforce(u, G, t)                 # Step 2: brute-force decode

        if v is None:
            out.append("✗ Decoding failed — no codeword within distance t found.")
            return "\n".join(out)

        out.append(f"Nearest codeword v : {v.astype(int).tolist()}")

        mS    = v[:k]                                  # Step 3: extract mS
        m_rec = mod2(mS @ S_inv)                       # Step 4: remove scrambling

        out.append(f"mS = v[:k]         : {mS.astype(int).tolist()}")
        out.append(f"Recovered m = mS·S⁻¹: {m_rec.astype(int).tolist()}")

        if np.array_equal(m_rec, m):
            out.append(f"\n✓ SUCCESS! Decryption matches original message.")
        else:
            out.append(f"\n✗ Mismatch — original: {m.tolist()}, recovered: {m_rec.astype(int).tolist()}")

    except Exception as e:
        out.append(f"✗ Error: {e}")
    return "\n".join(out)



def run_ntru(data):
    out = []
    from math import gcd

    def poly_star(a, b, N, mod=None):
        result = [0] * N
        for i in range(N):
            if a[i] == 0: continue
            for j in range(N): result[(i + j) % N] += a[i] * b[j]
        if mod: result = [c % mod for c in result]
        return result

    def center_lift(poly, mod):
        half = mod // 2
        return [c % mod - mod if c % mod > half else c % mod for c in poly]

    def _gcd(a, b):
        while b: a, b = b, a % b
        return a

    def poly_inv(f, N, mod):
        M = [[int(f[(k - j) % N]) % mod for j in range(N)] for k in range(N)]
        rhs = [1] + [0] * (N - 1)
        aug = [M[i][:] + [rhs[i]] for i in range(N)]
        def mi(a, m):
            a = a % m
            return pow(a, -1, m) if _gcd(a, m) == 1 else None
        pivot_map = []; cr = 0
        for col in range(N):
            pr = None
            for r in range(cr, N):
                if _gcd(int(aug[r][col]) % mod, mod) == 1: pr = r; break
            if pr is None: continue
            aug[cr], aug[pr] = aug[pr], aug[cr]
            inv_p = mi(aug[cr][col], mod)
            if inv_p is None: return None
            aug[cr] = [(x * inv_p) % mod for x in aug[cr]]
            for r in range(N):
                if r != cr and aug[r][col] % mod != 0:
                    fac = aug[r][col]
                    aug[r] = [(aug[r][c] - fac * aug[cr][c]) % mod for c in range(N + 1)]
            pivot_map.append((cr, col)); cr += 1
        if cr < N: return None
        inv_f = [0] * N
        for row, col in pivot_map: inv_f[col] = int(aug[row][N]) % mod
        return inv_f

    def rand_ternary(N, d1, d2):
        coeffs = [0] * N; pos = random.sample(range(N), d1 + d2)
        for i in pos[:d1]: coeffs[i] = 1
        for i in pos[d1:]: coeffs[i] = -1
        return coeffs

    def do_keygen(N, p, q, d):
        for _ in range(500):
            f = rand_ternary(N, d + 1, d)
            Fq = poly_inv(f, N, q)
            Fp = poly_inv(f, N, p)
            if Fq and Fp:
                g = rand_ternary(N, d, d)
                h = poly_star([(p * x) % q for x in Fq], g, N, mod=q)
                return f, g, Fq, Fp, h
        raise RuntimeError("Could not find invertible f after 500 attempts.")

    try:
        # ── Select demo preset (matches NTRU2.py demos exactly) ─────────────
        demo = data.get("ntru_demo", "demo2")
        if demo == "demo1":
            N, p, q, d = 11, 3, 128, 4
            default_msg = "1 0 0 0 0 0 0 0 0 0 0"
        elif demo == "demo3":
            N, p, q, d = 5, 3, 32, 1
            default_msg = "1 -1 0 1 0"
        else:  # demo2
            N, p, q, d = 11, 3, 128, 4
            default_msg = "1 0 -1 1 0 0 -1 0 1 0 0"

        # Allow manual overrides from form fields
        N = int(data.get("N", str(N)))
        p = int(data.get("p", str(p)))
        q = int(data.get("q", str(q)))
        d = int(data.get("d", str(d)))

        # ── Validate parameters ──────────────────────────────────────────────
        if gcd(p, q) != 1:
            out.append(f"Error: gcd(p={p}, q={q}) must be 1"); return "\n".join(out)
        if gcd(N, q) != 1:
            out.append(f"Error: gcd(N={N}, q={q}) must be 1"); return "\n".join(out)
        if q <= (6 * d + 1) * p:
            out.append(f"Error: Need q > (6d+1)p = {(6*d+1)*p}, got q={q}"); return "\n".join(out)

        out.append(f"Parameters: N={N}, p={p}, q={q}, d={d}")
        out.append(f"Condition q > (6d+1)p: {q} > {(6*d+1)*p}  OK")
        out.append(f"Demo preset: {demo.upper()}")

        # ── Parse message ────────────────────────────────────────────────────
        m_str = data.get("ntru_message", default_msg).strip()
        m_poly = [int(x) for x in m_str.split()]
        m_poly = m_poly[:N] + [0] * max(0, N - len(m_poly))
        m_poly = center_lift([x % p for x in m_poly], p)
        out.append(f"\nMessage polynomial (N={N}): {m_poly}")

        # ── Key generation ───────────────────────────────────────────────────
        f, g, Fq, Fp, h = do_keygen(N, p, q, d)
        out.append(f"\nStep 1 - Key Generation (Alice):")
        out.append(f"f [private] in T({d+1},{d}) : {f}")
        out.append(f"g [private] in T({d},{d})  : {g}")
        out.append(f"Fq = f^-1 mod {q}          : {Fq}")
        out.append(f"Fp = f^-1 mod {p}            : {Fp}")
        out.append(f"h  [public] = p*Fq*g       : {h}")

        # ── Encrypt + Decrypt with retry (matching NTRU2.py) ─────────────────
        MAX_RETRIES = 20
        success = False
        c = r = a_mq = a = a_mp = m_rec = None

        for attempt in range(1, MAX_RETRIES + 1):
            if attempt > 1:
                out.append(f"\n  [Attempt {attempt}] Regenerating keys and retrying...")
                f, g, Fq, Fp, h = do_keygen(N, p, q, d)

            r = rand_ternary(N, d, d)
            pr = [(p * x) % q for x in r]
            pr_h = poly_star(pr, h, N, mod=q)
            c = [(pr_h[i] + m_poly[i]) % q for i in range(N)]

            a_mq = poly_star(f, c, N, mod=q)
            a = center_lift(a_mq, q)
            a_mp = center_lift([x % p for x in a], p)
            m_raw = poly_star(Fp, a_mp, N, mod=p)
            m_rec = center_lift(m_raw, p)

            if m_rec == m_poly:
                success = True
                break

        # ── Display results ──────────────────────────────────────────────────
        out.append(f"\nStep 2 - Encryption (Bob):")
        out.append(f"Message m       : {m_poly}")
        out.append(f"Random r        : {r}")
        out.append(f"Ciphertext c    : {c}")

        out.append(f"\nStep 3 - Decryption (Alice):")
        out.append(f"f*c mod q       : {a_mq}")
        out.append(f"Center-lift (q) : {a}")
        out.append(f"a mod p         : {a_mp}")
        out.append(f"Recovered m     : {m_rec}")

        if success:
            out.append(f"\n✓ SUCCESS! Decryption correct (attempt {attempt}/{MAX_RETRIES}).")
            out.append(f"Original  : {m_poly}")
            out.append(f"Recovered : {m_rec}")
        else:
            out.append(f"\n✗ FAIL after {MAX_RETRIES} retries.")
            out.append(f"Tip: Use N>=11 for reliable results without many retries.")

    except Exception as e:
        out.append(f"Error: {e}")
    return "\n".join(out)


ALGORITHMS = {
    "babai": {
        "name": "Babai's Nearest Plane",
        "fn": run_babai,
        "icon": "⊞",
        "category": "lattice",
        "category_label": "Lattice-Based",
        "desc": "Solves the Closest Vector Problem (CVP) using Gram-Schmidt orthogonalization and iterative rounding. A core algorithm in lattice cryptanalysis.",
        "tips": [
            "Basis B: enter as a 2D Python list, e.g. [[137,312],[215,-187]]",
            "Target t: the point you want to find the nearest lattice vector for.",
            "Default values reproduce the classic textbook example.",
        ],
    },
    "bb84": {
        "name": "BB84 Quantum Key Distribution",
        "fn": run_bb84,
        "icon": "⟨ψ⟩",
        "category": "quantum",
        "category_label": "Quantum",
        "desc": "The Bennett-Brassard 1984 quantum key distribution protocol. Establishes a secure key using quantum superposition and the no-cloning theorem.",
        "tips": [
            "Leave Alice/Bob bit & base fields blank for random generation.",
            "Bases: 0 = rectilinear (Z), 1 = diagonal (X).",
            "Sifted key = bits where Alice and Bob chose the same basis.",
        ],
    },
    "ecdh": {
        "name": "ECDH Key Exchange",
        "fn": run_ecdh,
        "icon": "◎",
        "category": "ecc",
        "category_label": "Elliptic Curve",
        "desc": "Elliptic Curve Diffie-Hellman key agreement on curve y²=x³+3x+45 mod 8831. Both parties derive the same shared secret without transmitting it.",
        "tips": [
            "Private keys should be integers in range [2, order-1].",
            "Curve fixed to y²=x³+3x+45 mod 8831 for this demo.",
        ],
    },
    "elgamal": {
        "name": "ElGamal Elliptic Curve",
        "fn": run_elgamal,
        "icon": "◇",
        "category": "ecc",
        "category_label": "Elliptic Curve",
        "desc": "Elliptic curve variant of ElGamal encryption. Security relies on the hardness of the Elliptic Curve Discrete Logarithm Problem (ECDLP).",
        "tips": [
            "Private key d and random k should be small integers (2–50) for this demo.",
            "The plaintext is a fixed curve point; output shows ciphertext pair (C1, C2).",
        ],
    },
    "ecm": {
        "name": "ECM Factorization",
        "fn": run_ecm,
        "icon": "÷",
        "category": "ecc",
        "category_label": "Elliptic Curve",
        "desc": "Lenstra's Elliptic Curve Method for integer factorization. Uses random elliptic curves over Zₙ to probabilistically find a non-trivial factor.",
        "tips": [
            "Enter a composite (non-prime) number, e.g. 2773, 9797, 15.",
            "ECM works best on numbers with small prime factors.",
            "If it fails, re-run — the algorithm is probabilistic.",
        ],
    },
    "ggh": {
        "name": "GGH Lattice Cryptosystem",
        "fn": run_ggh,
        "icon": "⬡",
        "category": "lattice",
        "category_label": "Lattice-Based",
        "desc": "Goldreich-Goldwasser-Halevi lattice-based encryption using a private good basis and a scrambled public basis. Classic trapdoor construction.",
        "tips": [
            "Private Basis B: diagonal matrices work well, e.g. [[17,0],[0,19]].",
            "Unimodular U: matrix with det=±1, e.g. [[2,3],[3,5]].",
            "Error r should be small relative to the basis entries.",
        ],
    },
    "linear": {
        "name": "Linear Code (Hamming 7,4)",
        "fn": run_linear,
        "icon": "▦",
        "category": "code",
        "category_label": "Code-Based",
        "desc": "Classic Hamming(7,4) error-correcting code — encodes 4 bits into 7-bit codewords, detects and corrects single-bit errors via syndrome decoding.",
        "tips": [
            "Message: exactly 4 binary digits, e.g. 1011.",
            "Error vector: exactly 7 binary digits, e.g. 0001000 (1-bit error).",
            "Hamming(7,4) can correct any single-bit error.",
        ],
    },
    "mceliece": {
        "name": "McEliece Cryptosystem",
        "fn": run_mceliece,
        "icon": "⊕",
        "category": "code",
        "category_label": "Code-Based",
        "desc": "Code-based post-quantum public-key encryption. A random linear code is disguised with a scrambling matrix S and permutation P. Security relies on decoding hardness.",
        "tips": [
            "Message: binary string of k bits (length determines k automatically).",
            "n must be strictly greater than k (message length). n=7 with k=4 is default.",
            "t=1 error is introduced during encryption and corrected during decryption.",
        ],
    },
    "ntru": {
        "name": "NTRU Cryptosystem",
        "fn": run_ntru,
        "icon": "∞",
        "category": "lattice",
        "category_label": "Lattice-Based",
        "desc": "NIST-selected post-quantum standard based on ring lattices. Polynomial arithmetic in Z[x]/(xⁿ−1). Resistant to quantum attacks (SVP/CVP hardness).",
        "tips": [
            "Use Demo 2 preset (N=11, recommended) for reliable decryption.",
            "q must satisfy q > (6d+1)·p — the preset values guarantee this.",
            "Message coefficients must be in {-1, 0, 1} and length must equal N.",
            "Demo 3 (N=5) may require retries — this is expected for small parameters.",
        ],
    },
}

@app.route("/", methods=["GET"])
def dashboard():
    return render_template("dashboard.html")

@app.route("/algo/<algo_key>", methods=["GET"])
def algo_page(algo_key):
    algo = ALGORITHMS.get(algo_key)
    if not algo:
        return render_template("dashboard.html"), 404
    return render_template("algo.html", algo=algo, algo_key=algo_key)

@app.route("/run", methods=["POST"])
def run_algo():
    algo_key = request.form.get("algorithm", "")
    algo = ALGORITHMS.get(algo_key)
    if not algo:
        return render_template("result.html", algo_name="Unknown",
                               output="Algorithm not found.")
    output = algo["fn"](request.form)
    return render_template("result.html", algo_name=algo["name"],
                           algo_key=algo_key, output=output)

if __name__ == "__main__":
    app.run(debug=True)

