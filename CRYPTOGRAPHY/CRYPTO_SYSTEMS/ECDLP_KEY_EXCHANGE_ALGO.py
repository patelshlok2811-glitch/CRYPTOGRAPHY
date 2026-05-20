# Elliptic Curve Diffie-Hellman (ECDH) - Simple Educational Implementation

# Curve parameters (example small curve: y^2 = x^3 + ax + b mod p)
p = 8831   # prime number
a = 3
b = 45

# Base point (Generator)
G = (4, 11)

# Point at infinity
O = None


# Function to find modular inverse
def mod_inverse(k, p):
    return pow(k, -1, p)


# Point addition on elliptic curve
def point_add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P

    x1, y1 = P
    x2, y2 = Q

    if x1 == x2 and (y1 + y2) % p == 0:
        return None

    if P != Q:
        m = ((y2 - y1) * mod_inverse(x2 - x1, p)) % p
    else:
        m = ((3 * x1**2 + a) * mod_inverse(2 * y1, p)) % p

    x3 = (m**2 - x1 - x2) % p
    y3 = (m * (x1 - x3) - y1) % p

    return (x3, y3)


# Scalar multiplication (k * P)
def scalar_mult(k, P):
    result = None
    temp = P

    while k:
        if k & 1:
            result = point_add(result, temp)
        temp = point_add(temp, temp)
        k >>= 1

    return result


# -----------------------------
# Key Exchange Simulation
# -----------------------------

# Alice private key
alice_private = 11
alice_public = scalar_mult(alice_private, G)

# Bob private key
bob_private = 29
bob_public = scalar_mult(bob_private, G)

print("Alice Public Key:", alice_public)
print("Bob Public Key:", bob_public)

# Shared secret
alice_shared = scalar_mult(alice_private, bob_public)
bob_shared = scalar_mult(bob_private, alice_public)

print("Alice Shared Secret:", alice_shared)
print("Bob Shared Secret:", bob_shared)

# Verify
if alice_shared == bob_shared:
    print("Key Exchange Successful!")
else:
    print("Error in Key Exchange!")