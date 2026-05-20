import numpy as np

def gram_schmidt(B):
    """
    Perform Gram-Schmidt orthogonalization on basis B
    B: matrix with basis vectors as rows
    """
    n = B.shape[0]
    m = B.shape[1]
    
    B_star = np.zeros((n, m))
    mu = np.zeros((n, n))
    
    for i in range(n):
        B_star[i] = B[i]
        for j in range(i):
            mu[i][j] = np.dot(B[i], B_star[j]) / np.dot(B_star[j], B_star[j])
            B_star[i] -= mu[i][j] * B_star[j]
    
    return B_star, mu


def babai_closest_vector(B, t):
    """
    Babai's nearest plane algorithm
    B: basis matrix (rows are basis vectors)
    t: target vector
    """
    B = np.array(B, dtype=float)
    t = np.array(t, dtype=float)

    n = B.shape[0]

    # Step 1: Gram-Schmidt
    B_star, mu = gram_schmidt(B)

    # Step 2: Initialize
    y = t.copy()
    coeffs = np.zeros(n)

    # Step 3: Iterate backwards
    for i in reversed(range(n)):
        coeff = np.dot(y, B_star[i]) / np.dot(B_star[i], B_star[i])
        coeffs[i] = round(coeff)
        y -= coeffs[i] * B[i]

    # Step 4: Compute closest vector
    closest = np.zeros_like(t)
    for i in range(n):
        closest += coeffs[i] * B[i]

    return closest, coeffs


# =========================
# Example Usage
# =========================

# Basis (rows = basis vectors)
B = np.array([
    [137, 312],
    [215, -187]
])

# Target vector
t = np.array([53172, 81743])

closest_vector, coefficients = babai_closest_vector(B, t)

print("Basis B:\n", B)
print("Target vector t:", t)
print("Closest lattice vector:", closest_vector)
print("Coefficients:", coefficients)