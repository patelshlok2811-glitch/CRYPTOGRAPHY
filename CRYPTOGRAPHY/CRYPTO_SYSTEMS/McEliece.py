import numpy as np
import random

# -----------------------------
# Helper functions (mod 2 math)
# -----------------------------
def mod2(x):
    return np.mod(x, 2)

def invert_matrix_mod2(M):
    """Inverse of matrix in GF(2) using Gauss-Jordan"""
    n = M.shape[0]
    A = np.concatenate((M.copy(), np.eye(n, dtype=int)), axis=1)

    for i in range(n):
        if A[i][i] == 0:
            for j in range(i+1, n):
                if A[j][i] == 1:
                    A[[i, j]] = A[[j, i]]
                    break

        for j in range(n):
            if i != j and A[j][i] == 1:
                A[j] ^= A[i]

    return A[:, n:]

def random_invertible_matrix(k):
    while True:
        M = np.random.randint(0, 2, (k, k))
        if np.linalg.matrix_rank(M) == k:
            return M

def permutation_matrix(n):
    P = np.zeros((n, n), dtype=int)
    perm = np.random.permutation(n)
    for i in range(n):
        P[i][perm[i]] = 1
    return P

# -----------------------------
# Generator Matrix G = [I | A]
# -----------------------------
def generate_G(k, n):
    I = np.eye(k, dtype=int)
    A = np.random.randint(0, 2, (k, n - k))
    return np.concatenate((I, A), axis=1)

# -----------------------------
# Error vector
# -----------------------------
def random_error(n, t):
    e = np.zeros(n, dtype=int)
    positions = random.sample(range(n), t)
    for pos in positions:
        e[pos] = 1
    return e

# -----------------------------
# Brute-force decoder (fixed)
# -----------------------------
def decode_bruteforce(u, G, t):
    k = G.shape[0]
    best_v = None
    min_dist = float('inf')

    for i in range(2**k):
        m_guess = np.array(list(map(int, format(i, f'0{k}b'))))
        codeword = mod2(m_guess @ G)

        dist = np.sum(codeword ^ u)

        if dist < min_dist and dist <= t:
            min_dist = dist
            best_v = codeword   # IMPORTANT: return codeword (v)

    return best_v

# -----------------------------
# Key Generation
# -----------------------------
def keygen(k=4, n=7, t=1):
    G = generate_G(k, n)
    S = random_invertible_matrix(k)
    P = permutation_matrix(n)

    Gb = mod2(S @ G @ P)

    return (Gb, (S, G, P, t))

# -----------------------------
# Encryption
# -----------------------------
def encrypt(m, Gb, t):
    n = Gb.shape[1]
    e = random_error(n, t)
    c = mod2(m @ Gb + e)
    return c

# -----------------------------
# Decryption
# -----------------------------
def decrypt(c, private_key):
    S, G, P, t = private_key

    # IMPORTANT FIX: inverse of permutation = transpose
    P_inv = P.T

    # Inverse of S
    S_inv = invert_matrix_mod2(S)

    # Step 1: remove permutation
    u = mod2(c @ P_inv)

    # Step 2: decode
    v = decode_bruteforce(u, G, t)

    if v is None:
        return None

    # Step 3: extract mS from systematic G = [I | A]
    mS = v[:S.shape[0]]

    # Step 4: remove scrambling
    m = mod2(mS @ S_inv)

    return m

# -----------------------------
# Example Run
# -----------------------------
if __name__ == "__main__":
    k, n, t = 4, 7, 1

    # Key Generation
    public_key, private_key = keygen(k, n, t)

    print("Public Key (Gb):\n", public_key)

    # Message
    m = np.array([1, 0, 1, 1])
    print("Original Message:", m)

    # Encryption
    c = encrypt(m, public_key, t)
    print("Ciphertext:", c)

    # Decryption
    decrypted = decrypt(c, private_key)
    print("Decrypted Message:", decrypted)