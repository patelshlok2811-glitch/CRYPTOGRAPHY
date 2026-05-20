import random
import math

# Extended Euclidean Algorithm
def egcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x1, y1 = egcd(b, a % b)
    return g, y1, x1 - (a // b) * y1

# Modular inverse
def modinv(a, n):
    g, x, _ = egcd(a, n)
    if g != 1:
        return None, g
    return x % n, None

# Point addition
def point_add(P, Q, a, n):
    if P is None:
        return Q, None
    if Q is None:
        return P, None

    x1, y1 = P
    x2, y2 = Q

    # P + (-P) = infinity
    if x1 == x2 and (y1 + y2) % n == 0:
        return None, None

    if P == Q:
        num = (3 * x1 * x1 + a) % n
        den = (2 * y1) % n
    else:
        num = (y2 - y1) % n
        den = (x2 - x1) % n

    inv, factor = modinv(den, n)
    if inv is None:
        return None, factor  # factor found

    lam = (num * inv) % n

    x3 = (lam * lam - x1 - x2) % n
    y3 = (lam * (x1 - x3) - y1) % n

    return (x3, y3), None

# Scalar multiplication
def scalar_mult(k, P, a, n):
    R = None
    for _ in range(k):
        R, factor = point_add(R, P, a, n)
        if factor is not None:
            return None, factor
    return R, None

# ECM
def ecm(n, max_iter=1000):
    while True:
        x = random.randint(1, n - 1)
        y = random.randint(1, n - 1)
        a = random.randint(1, n - 1)

        b = (y*y - x*x*x - a*x) % n
        P = (x, y)

        for k in range(2, max_iter):
            P, factor = scalar_mult(k, P, a, n)

            if factor is not None and factor != n:
                return factor

# Test
n = 2773
factor = ecm(n)

print("Factor:", factor)
print("Other factor:", n // factor)