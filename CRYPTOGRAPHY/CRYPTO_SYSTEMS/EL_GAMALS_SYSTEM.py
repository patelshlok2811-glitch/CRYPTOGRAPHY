import random

# Curve parameters
p = 8831
a = 3
b = 45
G = (4, 11)

# ---------- Modular inverse ----------
def modinv(x, p):
    return pow(x, -1, p)

# ---------- Check point on curve ----------
def is_on_curve(P):
    if P is None:
        return True
    x, y = P
    return (y*y - (x*x*x + a*x + b)) % p == 0

# ---------- Point addition ----------
def point_add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P

    x1, y1 = P
    x2, y2 = Q

    # P + (-P) = infinity
    if x1 == x2 and (y1 + y2) % p == 0:
        return None

    if P == Q:
        m = (3*x1*x1 + a) * modinv(2*y1, p) % p
    else:
        m = (y2 - y1) * modinv((x2 - x1) % p, p) % p

    x3 = (m*m - x1 - x2) % p
    y3 = (m*(x1 - x3) - y1) % p

    return (x3, y3)

# ---------- Scalar multiplication ----------
def scalar_mult(k, P):
    R = None
    for _ in range(k):
        R = point_add(R, P)
    return R

# ---------- Verify base point ----------
print("Point on curve:", is_on_curve(G))

# ---------- Key Generation ----------
d = random.randint(1, 100)   # private key
Q = scalar_mult(d, G)        # public key

print("\nPrivate key d:", d)
print("Public key Q:", Q)

# ---------- Message (must be a point on curve) ----------
M = G  # for simplicity

# ---------- Encryption ----------
k = random.randint(1, 100)

C1 = scalar_mult(k, G)
kQ = scalar_mult(k, Q)
C2 = point_add(M, kQ)

print("\nCiphertext:")
print("C1 =", C1)
print("C2 =", C2)

# ---------- Decryption ----------
dC1 = scalar_mult(d, C1)

# Compute negative of dC1
x, y = dC1
neg_dC1 = (x, (-y) % p)

M_dec = point_add(C2, neg_dC1)

print("\nDecrypted Message:", M_dec)