def get_bit_list(prompt, n):
    while True:
        try:
            values = list(map(int, input(prompt).split()))
            if len(values) != n or any(v not in [0, 1] for v in values):
                raise ValueError
            return values
        except:
            print(f"Enter exactly {n} bits (0 or 1 only).")


# Step (ii): Bob measures
def bob_measure(a, b, b_prime):
    n = len(a)
    a_prime = []

    for i in range(n):
        if b[i] == b_prime[i]:
            a_prime.append(a[i])  # correct
        else:
            import random
            a_prime.append(random.randint(0, 1))  # random

    return a_prime


# Step (iii): Sifting
def sift_key(a, b, b_prime, a_prime):
    shared_indices = [i for i in range(len(b)) if b[i] == b_prime[i]]
    alice_shared = [a[i] for i in shared_indices]
    bob_shared = [a_prime[i] for i in shared_indices]
    return shared_indices, alice_shared, bob_shared


# Step (iv): Error check
def error_check(alice_shared, bob_shared):
    import random

    length = len(alice_shared)
    if length == 0:
        print("No matching bases. Abort.")
        return False, [], []

    test_size = max(1, length // 2)
    test_indices = random.sample(range(length), test_size)

    errors = sum(1 for i in test_indices if alice_shared[i] != bob_shared[i])
    error_rate = errors / test_size

    print(f"Error rate: {error_rate:.2f}")

    if error_rate > 0.2:
        print("Eavesdropping suspected. Abort.")
        return False, [], []
    else:
        remaining = [i for i in range(length) if i not in test_indices]
        raw_alice = [alice_shared[i] for i in remaining]
        raw_bob = [bob_shared[i] for i in remaining]
        return True, raw_alice, raw_bob


# -------- MAIN --------

def bb84_user_input():
    n = int(input("Enter number of qubits (n): "))

    print("\nEnter Alice's bits (a):")
    a = get_bit_list(f"Enter {n} bits: ", n)

    print("\nEnter Alice's bases (b) (0 = Z, 1 = X):")
    b = get_bit_list(f"Enter {n} bases: ", n)

    print("\nEnter Bob's bases (b') (0 = Z, 1 = X):")
    b_prime = get_bit_list(f"Enter {n} bases: ", n)

    # Step (ii)
    a_prime = bob_measure(a, b, b_prime)

    print("\nBob's measured bits (a'):", a_prime)

    # Step (iii)
    shared_indices, alice_shared, bob_shared = sift_key(a, b, b_prime, a_prime)

    print("\nShared indices:", shared_indices)
    print("Alice shared bits:", alice_shared)
    print("Bob shared bits:  ", bob_shared)

    # Step (iv)
    secure, raw_alice, raw_bob = error_check(alice_shared, bob_shared)

    if not secure:
        return

    print("\nFinal Raw Key (Alice):", raw_alice)
    print("Final Raw Key (Bob):  ", raw_bob)


# Run
bb84_user_input()