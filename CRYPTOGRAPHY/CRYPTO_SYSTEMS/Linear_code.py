import numpy as np

# -----------------------------
# Helper functions
# -----------------------------
def mod2(x):
    return np.mod(x, 2)

def print_vector(label, v):
    print(f"{label}: {''.join(map(str, v))}")

# -----------------------------
# Encoding: c = mG
# -----------------------------
def encode(m, G):
    c = mod2(np.dot(m, G))
    return c

# -----------------------------
# Add error: c' = c ⊕ e
# -----------------------------
def add_error(c, e):
    return mod2(c + e)

# -----------------------------
# Syndrome: s = H * (c')^T
# -----------------------------
def compute_syndrome(c_prime, H):
    s = mod2(np.dot(H, c_prime.T))
    return s

# -----------------------------
# Simple single-bit error correction
# -----------------------------
def correct_error(c_prime, H):
    s = compute_syndrome(c_prime, H)

    # If syndrome is zero → no error
    if np.all(s == 0):
        return c_prime, "No error"

    # Try to match syndrome with columns of H
    for i in range(H.shape[1]):
        if np.array_equal(H[:, i], s):
            corrected = c_prime.copy()
            corrected[i] ^= 1  # flip bit
            return corrected, f"Error corrected at position {i}"

    return c_prime, "Error detected but not corrected"

# -----------------------------
# Example Setup
# -----------------------------
# Message length = 4, Codeword length = 7 (Hamming (7,4)-like)

G = np.array([
    [1, 0, 0, 0, 1, 1, 0],
    [0, 1, 0, 0, 1, 0, 1],
    [0, 0, 1, 0, 0, 1, 1],
    [0, 0, 0, 1, 1, 1, 1]
])

H = np.array([
    [1, 1, 0, 1, 1, 0, 0],
    [1, 0, 1, 1, 0, 1, 0],
    [0, 1, 1, 1, 0, 0, 1]
])

# -----------------------------
# User Input
# -----------------------------
m = np.array(list(map(int, input("Enter 4-bit message (e.g., 1011): "))))
e = np.array(list(map(int, input("Enter 7-bit error vector (e.g., 0001000): "))))

# -----------------------------
# Process
# -----------------------------
print("\n--- Encoding ---")
c = encode(m, G)
print_vector("Codeword (c)", c)

print("\n--- Transmission (with error) ---")
c_prime = add_error(c, e)
print_vector("Received (c')", c_prime)

print("\n--- Syndrome ---")
s = compute_syndrome(c_prime, H)
print_vector("Syndrome (s)", s)

print("\n--- Decoding ---")
corrected, status = correct_error(c_prime, H)
print(status)
print_vector("Corrected codeword", corrected)

# Extract original message (first 4 bits in systematic form)
decoded_message = corrected[:4]
print_vector("Decoded message", decoded_message)