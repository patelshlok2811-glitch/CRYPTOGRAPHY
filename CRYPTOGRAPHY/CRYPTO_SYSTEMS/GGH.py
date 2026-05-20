import numpy as np

# -----------------------------
# Gram-Schmidt(orthogonalization)
# -----------------------------
def gram_schmidt(B):
    n = B.shape[0]
    B_star = np.zeros_like(B, dtype=float)

    for i in range(n):
        B_star[i] = B[i]
        for j in range(i):
            mu = np.dot(B[i], B_star[j]) / np.dot(B_star[j], B_star[j])
            B_star[i] -= mu * B_star[j]
    return B_star


# -----------------------------
# Babai Algorithm
# -----------------------------
def babai(B, y):
    B = np.array(B, dtype=float)
    y = np.array(y, dtype=float)

    B_star = gram_schmidt(B)
    n = len(B)

    x = np.zeros(n)
    y_temp = y.copy()

    for i in reversed(range(n)):
        mu = np.dot(y_temp, B_star[i]) / np.dot(B_star[i], B_star[i])
        x[i] = round(mu)
        y_temp -= x[i] * B[i]

    return np.dot(x, B)


# -----------------------------
# Main GGH Process
# -----------------------------
def ggh(B, U, m, r):
    B = np.array(B)
    U = np.array(U)
    m = np.array(m)
    r = np.array(r)

    # Public key
    W = np.dot(U, B)

    print("\nPublic key W:\n", W)

    # Encryption: c = mW + r
    c = np.dot(m, W) + r
    print("\nCiphertext c:", c)

    # Decryption
    v = babai(B, c)   # closest lattice vector
    print("\nClosest lattice vector v:", v)

    W_inv = np.linalg.inv(W)
    m_recovered = np.dot(v, W_inv)

    return np.round(m_recovered).astype(int)


# -----------------------------
# Example Input (USER GIVEN)
# -----------------------------
if __name__ == "__main__":
    
    # Good basis B (PRIVATE)
    B = [
        [17, 0],
        [0, 19]
    ]

    # Unimodular matrix U (det = ±1)
    U = [
        [2, 3],
        [3, 5]
    ]

    # Message vector
    m = [2, -5]

    # Small error vector
    r = [1, -1]

    print("=== GGH with User Inputs ===")

    decrypted = ggh(B, U, m, r)

    print("\nRecovered message:", decrypted)