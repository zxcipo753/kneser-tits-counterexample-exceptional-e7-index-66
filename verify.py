#!/usr/bin/env python3
"""Finite checks for the Kneser-Tits counterexample of index E7,1^66.

Standard library, Python 3.8 or later.

This is NOT a proof assistant or a test of generation in E7. In particular the
finite-field computations test polynomial matrix formulas on examples only.
All checks run even with python -O. A failed check raises an exception.
"""
from math import comb
from functools import reduce
from operator import xor


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def root_data():
    # Bourbaki E7. Generate the actual root system by simple reflections.
    edges = [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7)]
    cartan = [[2 * int(i == j) - int((i, j) in edges or (j, i) in edges)
               for j in range(1, 8)] for i in range(1, 8)]
    roots = set()
    pending = [(1, 0, 0, 0, 0, 0, 0)]
    while pending:
        r = pending.pop()
        if r in roots:
            continue
        roots.add(r)
        for i, row in enumerate(cartan):
            v = list(r)
            v[i] -= sum(x*y for x, y in zip(r, row))
            pending.append(tuple(v))
    check(len(roots) == 126, "E7 root count")
    high = max(roots, key=sum)
    check(high == (2, 2, 3, 4, 3, 2, 1), "highest coroot")
    check([sum(a*b for a, b in zip(row, high)) for row in cartan]
          == [1, 0, 0, 0, 0, 0, 0], "central cocharacter")
    check([(-1)**high[i-1] for i in (2, 3, 7)] == [1, -1, -1],
          "fork and vector signs")
    grading = [sum(r[0] == i for r in roots) for i in range(-2, 3)]
    check(grading == [1, 32, 60, 32, 1] and grading[2]+6 == 66, "D6 Levi")
    print("E7 root grading", grading, "and central involution OK")


def valuations():
    labels = [1, 2, 3, 4, 8, 12]
    stable = [m for m in range(16) if {m ^ i for i in labels} == set(labels)]
    check(stable == [0], "six square classes have a translation symmetry")
    full = labels + [l ^ 16 for l in labels]
    check(len(set(full)) == 12, "valuation parities for q")
    # Every nonzero difference gives disjoint pairs of coordinates.
    check({i ^ j for i in labels for j in labels} == set(range(16)),
          "the six labels do not add up to all four-bit classes")
    multiplicities = []
    for v in range(1, 32):
        pairs = [(i, j) for i in full for j in full if i < j and i ^ j == v]
        check(len({i for pair in pairs for i in pair}) == 2*len(pairs),
              "pairs in a fixed direction must be disjoint")
        multiplicities.append(len(pairs))
    check(multiplicities == [2]*15 + [6] + [2]*15, "difference counts")
    print("31 nonzero differences: 30 with two disjoint pairs, one with six")
    # With -1 a square the second Witt invariant is the sum of wedges.
    for i in range(5):
        for j in range(i):
            cij = sum(((x >> i) & 1)*((y >> j) & 1)
                      + ((x >> j) & 1)*((y >> i) & 1)
                      for pos, x in enumerate(full) for y in full[pos+1:])
            check(cij % 2 == 0, "Clifford invariant")
    def boundary(mask):
        return reduce(xor, (l for i, l in enumerate(labels) if (mask >> i) & 1), 0)
    kernel = [m for m in range(64) if bin(m).count("1") % 2 == 0 and not boundary(m)]
    check(kernel == [0, 63], "determinant and spinor-norm kernel")
    # Square of the product of normalized orthogonal Clifford generators.
    check((-1)**comb(6, 2) == -1 and (-1)**comb(12, 2) == 1, "volume squares")
    # Enumerate signed diagonal isometries of the two-block form. Check
    # the projected sign of every determinant-one, spinor-trivial one.
    def spin_q(m):
        return reduce(xor, (l for i, l in enumerate(full) if (m >> i) & 1), 0)
    def delta(m):
        return (m & 63) ^ (m >> 6)
    lifted = [m for m in range(4096) if bin(m).count("1") % 2 == 0 and not spin_q(m)]
    check(sorted(set(map(delta, lifted))) == kernel, "liftable block signs")
    check(63 in lifted and delta(63) != delta(0), "distinguished lift")
    check(all(delta(m ^ 4095) == delta(m) for m in lifted), "central signs")
    # Each relative sign occurs equally often in the diagonal spin kernel.
    check(len(lifted) == 64, "size of the diagonal spin kernel")
    check(sum(delta(m) == 63 for m in lifted) == 32, "nonidentity sign fiber")
    print("Valuation classes, Clifford invariant and six-sign kernel OK", kernel)


# Polynomial arithmetic in F_1009[t], low order first. () denotes zero.
P = 1009
ONE, X = (1,), (0, 1)
IOTA = next(i for i in range(P) if i*i % P == P-1)


def poly(coeffs):
    a = [x % P for x in coeffs]
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def add(a, b):
    c = list(a) + [0]*max(0, len(b)-len(a))
    for i, x in enumerate(b):
        c[i] += x
    return poly(c)


def scale(a, c):
    return poly(x*c for x in a)


def sub(a, b):
    return add(a, scale(b, -1))


def mul(a, b):
    if not a or not b:
        return ()
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return poly(c)


def divmod_poly(a, b):
    check(bool(b), "zero polynomial divisor")
    q = [0]*max(0, len(a)-len(b)+1)
    ri = pow(b[-1], -1, P)
    while a and len(a) >= len(b):
        d = len(a)-len(b)
        q[d] = a[-1]*ri % P
        a = sub(a, (0,)*d + scale(b, q[d]))
    return poly(q), a


def mod(a, p):
    return divmod_poly(a, p)[1]


def power(a, n, p):
    x = ONE
    while n:
        if n & 1:
            x = mod(mul(x, a), p)
        a = mod(mul(a, a), p)
        n //= 2
    return x


def irreducible(p):
    n = len(p)-1
    x = mod(X, p)
    y = x
    for i in range(1, n+1):
        y = power(y, P, p)
        if i <= n//2:
            a, b = p, sub(y, x)
            while b:
                a, b = b, mod(a, b)
            if len(a) != 1:
                return False
    return y == x


def at(a, u):
    total = 0
    for c in reversed(a):
        total = (total*u+c) % P
    return total


def coeff(a, i):
    return a[i] if i < len(a) else 0


def transpose(rows):
    return [list(r) for r in zip(*rows)]


def solve(rows, rhs):
    """Return the unique solution to a possibly overdetermined matrix equation."""
    n = len(rows[0])
    a = [list(l)+list(r) for l, r in zip(rows, rhs)]
    for j in range(n):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        check(pivot is not None, "interpolation lost rank")
        a[pivot], a[j] = a[j], a[pivot]
        s = pow(a[j][j], -1, P)
        a[j] = [v*s % P for v in a[j]]
        for i, row in enumerate(a):
            if i != j and row[j]:
                f = row[j]
                a[i] = [(v-f*w) % P for v, w in zip(row, a[j])]
    check(all(not any(row) for row in a[n:]), "inconsistent constraints")
    return [row[n:] for row in a[:n]]


def determinant(a):
    rows = [r[:] for r in a]
    d = 1
    for j in range(len(a)):
        i = next((i for i in range(j, len(a)) if rows[i][j]), None)
        if i is None:
            return 0
        if i != j:
            d = -d
            rows[j], rows[i] = rows[i], rows[j]
        d = d*rows[j][j] % P
        for r in rows[j+1:]:
            c = r[j]*pow(rows[j][j], -1, P) % P
            r[:] = [(v-c*w) % P for v, w in zip(r, rows[j])]
    return d


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def product(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) % P for col in bt] for row in a]


D = [2, 3, 6, 5, 7, 35]
Q = [scale(ONE, d) for d in D]+[scale(X, -d) for d in D]


def pairing(x, y):
    return reduce(add, (mul(c, mul(a, b)) for c, a, b in zip(Q, x, y)), ())


def square_endpoint(n):
    """Take c=1+u for u^n=11. Derive p and c=A/B in the power basis."""
    fac = [comb(n, i) for i in range(n+1)]
    fac[0] -= (-1)**n * 11
    xi = IOTA if n % 2 else 1
    a, b = scale(fac[::2], xi), scale(fac[1::2], xi)
    p = sub(mul(a, a), mul(X, mul(b, b)))
    check(len(p) == n+1 and p[-1] == 1 and p[0] and irreducible(p), "bad endpoint prime")
    c = mod(mul(a, power(b, P**n-2, p)), p)
    check(mod(sub(mul(c, c), X), p) == (), "square endpoint relation")
    return p, c, a, b


def graph_map(p, c, flip, mixed):
    # T is c times an isometry. Mix coordinates by two reflections over E.
    n = len(p)-1
    T = [[c if i == j else () for j in range(6)] for i in range(6)]
    if mixed:
        for v in ([ONE, X, (2,), ONE, (), (3,)], [(2,), (), X, (7,), ONE, ONE]):
            den = mod(pairing(v, v), p)
            check(den, "isotropic reflection vector")
            f = scale(power(den, P**n-2, p), 2)
            cols = []
            for col in transpose(T):
                r = mod(mul(f, pairing(v, col)), p)
                cols.append([mod(sub(x, mul(r, u)), p) for x, u in zip(col, v)])
            T = transpose(cols)
    if flip:
        for row in T:
            row[0] = scale(row[0], -1)
    return T


def interpolate(p, constraints, neighbor):
    # Unknowns are numerator coefficients for a single column.
    n = len(p)-1
    total_degree = 2*n if neighbor else n
    den = p if neighbor else ONE
    def evaluate(j, target):
        slots = [(i, h) for i in range(12)
                 for h in range((total_degree+j-(i >= 6))//2+1)]
        conditions = []
        for i, h in slots:
            u = [()]*12
            u[i] = (0,)*h+ONE
            conditions.append(constraints(u)+[int(i == l and h == 0)
                                               for l in range(6*(1+j))])
        rhs = [[0]*6 for _ in range(len(conditions[0])-6*(1+j))]+target
        result = []
        for values in transpose(solve(transpose(conditions), rhs)):
            w = [[0]*(total_degree+1) for _ in range(12)]
            for (i, h), value in zip(slots, values):
                w[i][h] = value
            result.append([poly(a) for a in w])
        return result
    M = identity(6)
    if not neighbor:
        trial = evaluate(0, M)
        start = 6*(n % 2)
        lead = [[coeff(col[start+i], n//2) for col in trial] for i in range(6)]
        M = solve(lead, identity(6))
        if n % 2:
            M = [[IOTA*x % P for x in r] for r in M]
        if determinant(M) != pow(p[0], 3, P):
            for r in M:
                r[0] = -r[0] % P
        check(determinant(M) == pow(p[0], 3, P), "improper normalization")
    Y = [[den[0]*x % P for x in r] for r in M]
    cols = evaluate(0, Y)+evaluate(1, [[0]*6 for _ in range(6)]+Y)
    for col in cols:
        check(not any(constraints(col)), "lattice membership")
    # A polynomial identity, not a random evaluation.
    factor = mul(den, den) if neighbor else p
    for i in range(12):
        for j in range(i+1):
            check(pairing(cols[i], cols[j]) == (mul(Q[i], factor) if i == j else ()),
                  "Gram matrix of interpolated columns")
    return cols, M


def coords(a, modulus):
    r = mod(a, modulus)
    return list(r)+[0]*(len(modulus)-1-len(r))


def graph_conditions(T, p):
    def constraints(w):
        out = []
        for i in range(6):
            x = reduce(add, (mul(a, b) for a, b in zip(T[i], w[6:])), ())
            out.extend(coords(sub(w[i], x), p))
        return out
    return constraints


def line_conditions(T, p, idx):
    # Generator v=(T y,y) with y a coordinate vector modulo p. Correct it
    # so q(v)=0 modulo p^2. The distinguished lower coordinate stays 1 mod p.
    v = [r[idx] for r in T]+[ONE if i == idx else () for i in range(6)]
    a, r = divmod_poly(pairing(v, v), p)
    check(not r, "isotropic line")
    piv = 6+idx
    correction = mod(mul(a, power(scale(Q[piv], -2), P**(len(p)-1)-2, p)), p)
    v[piv] = add(ONE, mul(p, correction))
    pp = mul(p, p)
    check(not mod(pairing(v, v), pp), "line lift mod p^2")
    def constraints(w):
        out = []
        for j in range(12):
            if j != piv:
                out.extend(coords(sub(w[j], mul(w[piv], v[j])), p))
        return out+coords(pairing(w, v), pp)
    return constraints


def spinor_symbol(matrix, tau=None):
    """Compute the spinor character on phi or on q at a finite point."""
    q = D if tau is None else [at(f, tau) for f in Q]
    cols = transpose(matrix)
    def dot(x, y):
        return sum(di*a*b for di, a, b in zip(q, x, y)) % P
    def reflect(v):
        m = dot(v, v)
        check(m != 0, "bad reflection")
        inv = 2*pow(m, -1, P) % P
        for j, y in enumerate(cols):
            scale_y = dot(y, v)*inv % P
            cols[j] = [(a-scale_y*b) % P for a, b in zip(y, v)]
        return m
    norm = 1
    for i, e in enumerate(identity(len(q))):
        check(dot(cols[i], cols[i]) == q[i], "not an isometry at test point")
        if cols[i] == e:
            continue
        minus = [(u-v) % P for u, v in zip(cols[i], e)]
        if dot(minus, minus):
            norm = norm*reflect(minus) % P
        else:
            plus = [(u+v) % P for u, v in zip(cols[i], e)]
            norm = norm*reflect(plus)*reflect(e) % P
    check(cols == identity(len(q)), "reflection reduction did not terminate at identity")
    return pow(norm, (P-1)//2, P)


def negative_test():
    # The two-reflection example in the manuscript. In the plane (x_i,y_j), the product
    # r_(1,1) r_(1,0) has numerator [[a+tb,2tb],[2a,a+tb]]
    # and denominator a-tb. Check it directly for all 30 ordered pairs.
    count = 0
    for i, a in enumerate(D):
        for j, b in enumerate(D):
            if i == j:
                continue
            den = poly([a, -b])
            diag = poly([a, b])
            zero = diag[0]*pow(den[0], -1, P) % P
            infinity = diag[1]*pow(den[1], -1, P) % P
            check((zero, infinity) == (1, P-1), "two-coordinate jump")
            check(sub(mul(diag, diag), scale(X, 4*a*b)) == mul(den, den),
                  "two-plane determinant")
            tau = next(u for u in range(1, P)
                       if pow(a*at(den, u), (P-1)//2, P) == P-1)
            h = identity(12)
            inv = pow(at(den, tau), -1, P)
            h[i][i] = h[6+j][6+j] = at(diag, tau)*inv % P
            h[i][6+j] = 2*tau*b*inv % P
            h[6+j][i] = 2*a*inv % P
            check(spinor_symbol(h, tau) == P-1, "wrongly accepted a nonliftable example")
            count += 1
    print(f"{count} negative controls: spinor norm detects the two-coordinate jump")


def two_local_lifts():
    """Exact Laurent exponents of the four slopes in Example 4.3."""
    labels = [(1, 0, 0, 0), (0, 1, 0, 0), (1, 1, 0, 0),
              (0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 1, 1)]
    pairs = [(0, 1), (0, 2), (0, 3), (4, 5)]
    slopes = [tuple(y-x for x, y in zip(labels[i], labels[j])) for i, j in pairs]
    check(len(set(slopes)) == 4, "spinor polynomial needs four simple roots")
    check(tuple(map(sum, zip(*slopes))) == (-2, 2, 2, 0), "leading square")
    jump = reduce(xor, ((1 << i) ^ (1 << j) for i, j in pairs), 0)
    check(jump == 63, "four factors must change all six signs")
    print("Four slopes: distinct zeros, leading square and six-sign jump OK")


def specialize(cols, tau, den=ONE):
    inv = pow(at(den, tau), -1, P)
    return transpose([[at(x, tau)*inv % P for x in col] for col in cols])


def compare_endpoint(cols, M, a, b, flip):
    # The explicit square endpoint times the common change of basis.
    inv = pow(a[0], -1, P)
    for j, col in enumerate(cols):
        r = [row[j % 6]*inv % P for row in M]
        ar = [scale(a, x) for x in r]
        br = [scale(b, -x if flip and i == 0 else x) for i, x in enumerate(r)]
        expected = ar+br if j < 6 else [mul(X, f) for f in br]+ar
        check(col == expected, "square endpoint coefficient comparison")


def line_at_infinity(cols, p):
    """Read the two leading diagonal blocks of the line isometry."""
    n = len(p)-1
    rows = transpose(cols)
    # At infinity the second block comes first. Its top right must vanish.
    check(all(len(r[j]) <= n for r in rows[6:] for j in range(6)),
          "upper right at infinity")
    blocks = [[[coeff(r[j], n) for j in range(start, start+6)]
               for r in rows[start:start+6]] for start in (6, 0)]
    for block in blocks:
        check(determinant(block) == pow(P-1, n, P), "orientation at infinity")
    relative = solve(*blocks)
    check(spinor_symbol(relative) == pow(p[0], (P-1)//2, P),
          "relative spinor norm at infinity")


def matrix_examples():
    tests = graphs = lines = 0
    for n in range(1, 5):
        p, c, a, b = square_endpoint(n)
        good = [u for u in range(1, 26) if at(p, u)]
        expected = {u: pow(at(p, u)*pow(p[0], -1, P), (P-1)//2, P) for u in good}
        check(set(expected.values()) == {1, P-1}, "test needs both square classes")
        for mixed in (False, True):
            pair = []
            for flip in (False, True):
                T = graph_map(p, c, flip, mixed)
                cols, M = interpolate(p, graph_conditions(T, p), False)
                graphs += 1
                if not mixed:
                    compare_endpoint(cols, M, a, b, flip)
                pair.append(cols)
            T = graph_map(p, c, False, mixed)
            line, _ = interpolate(p, line_conditions(T, p, int(mixed)), True)
            line_at_infinity(line, p)
            lines += 1
            for tau in good:
                h = specialize(line, tau, p)
                check(determinant(h) == 1, "neighbor determinant")
                check(spinor_symbol(h, tau) == expected[tau], "neighbor spinor norm")
                left, right = [specialize(col, tau) for col in pair]
                check(determinant(left) == determinant(right) == pow(at(p, tau), 6, P),
                      "proper similitude determinant")
                ratio = solve(left, right)
                check(product(left, ratio) == right, "graph ratio")
                check(spinor_symbol(ratio, tau) == expected[tau], "graph orientation change")
                tests += 2
    check((graphs, lines, tests) == (16, 8, 400), "incomplete test set")
    print(f"F_{P}[t], degrees 1..4: {graphs} graph and {lines} line matrices OK")
    print(f"{lines} line reductions at infinity OK")
    print(f"{tests} specialized spinor-norm comparisons OK (both square classes)")


def nonsquare_constant():
    """Distinguish p(1)/p(0) from p(1) in (6.1) and in the graph ratio."""
    p = poly([-11, 1])
    check(pow(p[0], (P-1)//2, P) == P-1, "need nonsquare constant")
    check(pow(at(p, 1), (P-1)//2, P) == 1, "need square numerator")
    expected = pow(at(p, 1)*pow(p[0], -1, P), (P-1)//2, P)
    check(expected == P-1, "need nonsquare normalized value")

    # Three binary similitudes of multiplier 11 on the indicated pairs of D.
    T = [[() for _ in range(6)] for _ in range(6)]
    for i, j, a, b, c in ((0, 3, 1, -5, 2),
                          (1, 2, 3, -2, 1),
                          (4, 5, 43, -30, 6)):
        check((a*a-b*c) % P == 11 and (D[i]*b+D[j]*c) % P == 0,
              "binary similitude at t=11")
        T[i][i] = T[j][j] = poly([a])
        T[i][j], T[j][i] = poly([b]), poly([c])

    line, _ = interpolate(p, line_conditions(T, p, 0), True)
    line_at_infinity(line, p)
    check(spinor_symbol(specialize(line, 1, p), 1) == expected,
          "missing constant factor in line class")

    left, _ = interpolate(p, graph_conditions(T, p), False)
    TR = [row[:] for row in T]
    for row in TR:
        row[0] = scale(row[0], -1)
    right, _ = interpolate(p, graph_conditions(TR, p), False)
    ratio = solve(specialize(left, 1), specialize(right, 1))
    check(spinor_symbol(ratio, 1) == expected, "graph ratio constant factor")
    print("t-11: line and graph ratio at t=1 and relative spinor norm "
          "of the line at infinity all nonsquare OK")


def main():
    root_data()
    valuations()
    matrix_examples()
    nonsquare_constant()
    negative_test()
    two_local_lifts()
    print("PASS. Finite algebra checks only. The field and group arguments require proof review.")


if __name__ == "__main__":
    main()
