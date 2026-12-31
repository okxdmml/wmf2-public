"""Exact finite diagnostics for the divisor–residue / same-source CRT note.

No private data, network, random labels, or third-party dependencies.
These checks are not an asymptotic test or a proof of WMF2.
"""
from collections import Counter, defaultdict
from math import isqrt


def smallest_factors(limit):
    f = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if f[p] == p:
            for n in range(p * p, limit + 1, p):
                if f[n] == n:
                    f[n] = p
    return f


def factor(n, f):
    out = []
    while n > 1:
        p = f[n]
        out.append(p)
        n //= p
    return out


def exact_table(items, cutoff, q):
    return Counter((d, n % q) for n in items
                   for d in range(1, cutoff + 1) if n % d == 0)


def separation_check(M):
    H = 2 ** M
    X = 4 * H
    cutoff = isqrt(X)
    f = smallest_factors(X)
    rough = {n: factor(n, f) for n in range(X // 2 + 1, X, 2)
             if f[n] ** 4 > X}
    primes = [n for n, fac in rough.items() if len(fac) == 1]
    visible = {n: sorted(set(p for p in fac if p <= cutoff))
               for n, fac in rough.items()}
    # All product labels are absent at this cutoff; all remaining
    # non-unit divisor labels are exactly the visible single primes.
    assert all(p * r > cutoff for fac in rough.values()
               for p in fac for r in fac)
    # Small fixed band |log_X p - 1/3| <= 1/30, compared without logs.
    def in_band(p):
        return X ** 3 <= p ** 10 and p ** 30 <= X ** 11

    partners = defaultdict(list)
    candidates = []
    for n, fac in rough.items():
        if len(fac) == 2 and in_band(fac[0]) and fac[1] > cutoff:
            partners[fac[0]].append(n)
        if len(fac) == 3 and len(set(fac)) == 3 and all(map(in_band, fac)):
            candidates.append(n)
    positive, negative = set(), set()
    groups = 0
    for triple in candidates:
        if groups >= len(primes) // 4:
            break
        if not all(partners[p] for p in rough[triple]):
            continue
        a, b = primes[2 * groups:2 * groups + 2]
        positive.update([triple, a, b])
        negative.update(partners[p].pop() for p in rough[triple])
        groups += 1
    assert positive.isdisjoint(negative)
    assert len(positive) == len(negative) == 3 * groups
    assert sum(len(rough[n]) == 1 for n in positive) == 2 * groups
    assert all(len(rough[n]) != 1 for n in negative)

    def marginal(q):
        table = Counter()
        for sign, items in ((1, positive), (-1, negative)):
            for n in items:
                for d in [1] + visible[n]:
                    table[d, n % q] += sign
        return sum(abs(value) for value in table.values())

    assert marginal(1) == 0
    q1, q2 = [q for q in range(3, X)
              if f[q] == q and X ** 2 <= q ** 5 <= 32 * X ** 2][:2]
    Q = q1 * q2
    correction = {}
    # Readout: coefficient of the unit label is 1; all visible
    # prime labels start at -1; add a correction at a singleton.
    for n, fac in rough.items():
        J = len(visible[n])
        if len(fac) == 1 or J == 1:
            continue
        ps = [p for p in visible[n] if Q % p != 0 and p * Q >= H]
        assert ps
        p = max(ps)
        key = (p, n % Q)
        assert key not in correction
        correction[key] = J - 1
    assert all(abs(-1 + v) <= 1 for v in correction.values())
    readout = {}
    for n, fac in rough.items():
        readout[n] = 1 + sum(-1 + correction.get((p, n % Q), 0)
                             for p in visible[n])
        assert readout[n] == int(len(fac) == 1), (M, n)
    assert (sum(readout[n] for n in positive)
            - sum(readout[n] for n in negative)) == 2 * groups
    print(f"M={M} R={len(rough)} P={len(primes)} groups={groups} "
          f"prime_gap={2 * groups} q1={q1} q2={q2} "
          f"separate_L1=({marginal(q1)},{marginal(q2)}) "
          f"joint_modulus={Q} corrections={len(correction)} "
          "entire_true_pool_exact=PASS")


def main():
    X = 1024
    f = smallest_factors(X)
    left = [521, 541, 1001]
    right = [581, 671, 611]
    assert all(X // 2 < n < X and n % 5 == 1 and f[n] ** 4 > X
               for n in left + right)
    assert exact_table(left, 32, 5) == exact_table(right, 32, 5)
    assert sum(f[n] == n for n in left) == 2
    assert sum(f[n] == n for n in right) == 0
    print("X=1024, D=32, q=5: exact same table; prime gap=2 PASS")
    for M in (12, 14, 16, 18):
        separation_check(M)
    print("All finite diagnostics passed; no asymptotic estimate inferred.")


if __name__ == "__main__":
    main()
