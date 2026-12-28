#!/usr/bin/env python3
"""Finite checks for the damped wave pressure bound. Standard library only.

All comparisons use integers or rational numbers on specified examples.
The analytic estimates for Gibbs measures, propagation on the cover,
stationary phase, resolvents and energy decay are outside these tests.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

counts = Counter()


def check(group, condition, case=None):
    if not condition:
        raise AssertionError((group, case))
    counts[group] += 1


# Complex rational arithmetic. No floating point, including in comparisons.
def plus(z, w):
    return (z[0] + w[0], z[1] + w[1])


def minus(z, w):
    return (z[0] - w[0], z[1] - w[1])


def mul(z, w):
    a, b = z
    c, d = w
    return (a*c - b*d, a*d + b*c)


def times(a, z):
    return (a*z[0], a*z[1])


def abs2(z):
    return z[0]**2 + z[1]**2


def comparison_checks():
    # Constant curvature -1 and constant damping c. Both potentials
    # are constant and the geodesic flow has topological entropy 1.
    for c in (Q(1, 8), Q(1, 2), Q(1), Q(7, 3)):
        F = -c-Q(1, 2)
        P, P2 = 1+F, 1+2*F
        a_old = 2*c
        p_old = -(1-1-a_old)
        d2 = -P2/2
        check("pressure normalization", d2 == p_old/2 == c)
        for alpha in (Q(1, 3), Q(1, 11), Q(1, 10**6)):
            b = alpha/2000
            check("threshold comparison", P2 <= 2*P-alpha)
            check("threshold comparison", d2 >= -P+alpha/2 > -P+b)
        for s in (d2/6, d2/2, 99*d2/100):
            lower = 5/(2*(d2-s))
            K = int(lower)+1
            check("strip exponents", K > lower == 5/(p_old-2*s))
            check("strip exponents", -1+K*s > -Q(1, 2))


def pencil_checks():
    for h, g in product((Q(1, 2**j) for j in range(3, 10)),
                        (Q(1, 13), Q(1, 4), Q(1), Q(3, 2))):
        z = (1, -h*g)
        z2 = mul(z, z)
        d = (0, 2*g)
        v = ((1, 0), (0, 1))
        H = ((1-(h*g)**2, -2*h*g), (-2*h*g, 1+3*(h*g)**2))
        check("pencil positivity", H[0][0] > 0 and
              H[0][0]*H[1][1] > H[0][1]**2)
        residual = Q(0)
        for i in range(2):
            Hv = plus(times(H[i][0], v[0]), times(H[i][1], v[1]))
            exact = plus(z2, mul((0, 2*h*d[i]), z))
            check("damped pencil", Hv == mul(exact, v[i]))
            coeff = (1+h*h*(2*g*d[i]-g*g), 2*h*(d[i]-g))
            check("damped pencil", coeff == exact)
            residual += Q(abs2(minus(Hv, v[i])), 2)
        check("free residual", residual ==
              4*h*h*(1+(h*g)**2)*g*g + (h*g)**4)
    for a1, a2, p, h in product(range(4), range(4),
                                (Q(i, 7) for i in range(8)),
                                (Q(1, 7), Q(1, 512))):
        g = p*a1 + (1-p)*a2
        var = p*(a1-g)**2 + (1-p)*(a2-g)**2
        direct = sum(w*abs2((h*h*(2*g*a-g*g), 2*h*(a-g)))
                     for a, w in ((a1, p), (a2, 1-p)))
        check("free residual", direct ==
              4*h*h*(1+(h*g)**2)*var + (h*g)**4)
        check("variance bound", var <= g*(max(a1, a2)-g))


def transport_checks():
    for t, r, jrate, g, a in product([Q(1, 3), Q(5), Q(10**3)],
                                      [Q(1, 2), Q(7), Q(997)],
                                      [Q(1, 3), Q(5, 4)],
                                      [Q(-2), Q(5, 7)], [Q(0), Q(3)]):
        speed = r/t
        S = (r*r/t+t)/2
        St = (1-speed**2)/2
        check("kinetic action", S-r == (t-r)**2/(2*t))
        check("kinetic action", St+(speed**2-1)/2 == 0)
        div = 1/t + speed*jrate
        # Along a ray r/t is fixed. A is the primitive of a.
        A = Q(23, 41)
        Dtr = 1/r - t*speed/r**2
        DlogW = speed/(2*r) - 1/t - speed*jrate/2 + g - Dtr*A - t/r*a*speed
        check("radial transport", Dtr == 0 and DlogW + div/2 == g-a)
    for u, s in product([Q(1, 3), Q(2), Q(17, 4)],
                         [Q(-1, 5), Q(-1), Q(-3)]):
        for K in [Q(-2), Q(-1, 7)]:
            du, ds = -K-u**2, -K-s**2
            check("balanced expansion", (du-ds)/(u-s) == -(u+s))
            check("balanced expansion", (u-s)/2 == u+(du-ds)/(2*(u-s)))


def contact_checks():
    # B_a(x,y) = log(((x-a)^2+y^2)/y) + constant at (0,1).
    def jets(a):
        w = 1+a*a
        return (-2*a/w, 2/w-1, 2*(1-a*a)/w**2, 2*(a*a-1)/w**2)

    for n, d in product(range(-16, 17), range(1, 14)):
        if n == 0 or abs(n) == d:
            continue
        a = Q(n, d)
        b = -1/a
        ax, ay, axx, axa = jets(a)
        bx, by, bxx, bxb = jets(b)
        Hess = axx+bxx
        check("Busemann critical pair", ax*ax+ay*ay == 1)
        check("Busemann critical pair", ax+bx == ay+by == 0)
        check("contact area", Hess > 0 and Hess == 2*ay**2)
        check("contact area", -axa*bxb/Hess == 2/(a-b)**2)
    # General quadratic transverse model. Eliminate u before differencing.
    for k, l, c, d in product((Q(1), Q(5, 3)), (Q(2, 3), Q(7)),
                               (Q(-2), Q(3, 2)), (Q(4), Q(-5, 2))):
        def phase(x, y):
            u = -(c*x+d*y)/(k+l)
            return (k+l)*u*u/2 + u*(c*x+d*y)+x*x-y*y*y
        for x, y in product(range(-3, 4), repeat=2):
            cross = phase(x, y)-phase(0, y)-phase(x, 0)+phase(0, 0)
            check("critical value increment", cross == -c*d*x*y/(k+l))


def tree_checks():
    one = Q(1)
    for m, H, d, p in product((Q(1, 8), Q(1), Q(7, 2)),
                               (Q(1), Q(9), Q(101, 2)),
                               (Q(1, 2), Q(1, 8), Q(1, 29)),
                               (Q(1, 2), Q(1, 3), Q(1, 10**9))):
        if m > H:
            continue
        ell, K, w = m*d*d, 16*(1+H), one/(32*(1+H))
        B = 8
        while B < 1024*K/ell:
            B *= 2
        eps = p/2*(ell*w/(16*B))**2
        delta = 2*eps-eps**2
        check("angular contraction margins", 4*H/K+one/B < Q(1, 2))
        check("angular contraction margins", 4*ell/16+16*K/B <= 17*ell/64 < ell/2)
        check("angular contraction margins", 0 < delta/2 < eps < Q(1, 1000))
        check("angular contraction margins", 16*H*w < 1)
        check("angular contraction margins", 2*eps/p == (ell*w/(16*B))**2)
        check("angular contraction margins", (1-p)+p*(1-eps)**2 == 1-p*delta < 1)
        # On an interval of length 1, even a displacement of 1/16
        # at both ends leaves the outer children well separated.
        check("interval subdivision", 1-2*one/B-Q(1, 8) > d)
        check("interval subdivision", 1+Q(1, 8) < 4)
        for n in (1, 2, 5, 9):  # n = N-1, top length = 1
            h = Q(3, 2*B**n)/w
            omega = one/(h*B**n)
            check("complementary scales", w/B < omega <= w < omega*B)
            check("angular contraction margins", 2*eps/p < (ell*omega/16)**2)
            for i in range(n+1):
                r, s = Q(1, B**i), Q(1, B**(n-i))
                check("complementary scales", r*s/h == omega)
    # Exact one-join contraction for a 2 x 2 unit phase kernel.
    rot = (Q(4, 5), Q(3, 5))
    grid = list(product(range(-1, 2), repeat=2))
    for p, q in product((Q(1, 2), Q(3, 7), Q(1, 31)), repeat=2):
        # det(T*T) in isometric coordinates, trace(T*T) = 1.
        det = p*(1-p)*q*(1-q)*abs2(minus((1, 0), rot))
        for f, g in product(grid, repeat=2):
            y0 = plus(times(q, f), times(1-q, g))
            y1 = plus(times(q, f), times(1-q, mul(rot, g)))
            lhs = p*abs2(y0)+(1-p)*abs2(y1)
            rhs = q*abs2(f)+(1-q)*abs2(g)
            check("weighted four corners", lhs <= (1-det)*rhs)
    # A finite tensor example tests phase cancellation over many scales.
    # The entries are i^<x,reverse(y)> on binary words with biased bits.
    powers = ((1, 0), (0, 1), (-1, 0), (0, -1))
    for n in range(1, 6):
        words = tuple(product((0, 1), repeat=n))
        w = {x: 2**sum(x) for x in words}           # total 3^n
        v = {y: 2**sum(y)*3**(n-sum(y)) for y in words}  # total 5^n
        gram4 = 0
        for x, z in product(words, repeat=2):
            row = (0, 0)
            diff = tuple(a-b for a, b in zip(x, z))
            for y in words:
                phase = sum(a*b for a, b in zip(diff, reversed(y)))
                row = plus(row, times(v[y], powers[phase % 4]))
            gram4 += w[x]*w[z]*abs2(row)
        p, q = Q(2, 3), Q(2, 5)
        check("tensor fourth moment", Q(gram4, 15**(2*n)) ==
              (1-4*p*(1-p)*q*(1-q))**n < 1)
    # Two coincident phase coordinates, one distinct coordinate and
    # residual mass. Each input label is copied onto its own subatoms.
    pieces = [[Q(1, 12), Q(1, 6)], [Q(1, 5)], [Q(1, 4), Q(1, 12)]]
    xs = [0, 0, 1]
    for values in product((-1, 0, 1), repeat=3):
        expanded = [(w, xs[i], values[i]) for i, row in enumerate(pieces)
                    for w in row]
        expanded.append((1-sum(w for w, _, _ in expanded), 2, 0))
        original = [(sum(row), x, y) for row, x, y in zip(pieces, xs, values)]
        check("distinct labels at equal angles",
              sum(w*y*y for w, _, y in expanded) ==
              sum(w*y*y for w, _, y in original))
        for t in range(4):
            def transform(rows):
                z = (Q(0), Q(0))
                for w, x, y in rows:
                    z = plus(z, times(w*y, powers[(x*t) % 4]))
                return z
            check("distinct labels at equal angles",
                  transform(original) == transform(expanded))
    # Two input labels with the first split between two copies.
    weights = [Q(2, 9), Q(1, 9), Q(1, 3), Q(1, 3)]
    labels = [0, 0, 1, 2]
    for a, b in product(grid, repeat=2):
        f = [a, b, (0, 0)]
        norm_in = sum(t*abs2(f[i]) for t, i in zip(weights, labels))
        check("labeled spreading", norm_in == (abs2(a)+abs2(b))*Q(1, 3))
        mean = (0, 0)
        for t, i in zip(weights, labels):
            mean = plus(mean, times(t, f[i]))
        check("labeled spreading", abs2(mean) <= norm_in)


def identity(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def mm(A, B):
    if len(A[0]) != len(B):
        raise ValueError("matrix sizes")
    cols = list(zip(*B))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in A]


def add(A, B, sign=1):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        raise ValueError("matrix sizes")
    return [[x+sign*y for x, y in zip(r, s)] for r, s in zip(A, B)]


def inverse(A):
    n = len(A)
    work = [r+s for r, s in zip(A, identity(n))]
    for j in range(n):
        k = next(i for i in range(j, n) if work[i][j])
        work[k], work[j] = work[j], work[k]
        t = work[j][j]
        work[j] = [x/t for x in work[j]]
        for i in range(n):
            if i != j:
                t = work[i][j]
                work[i] = [x-t*y for x, y in zip(work[i], work[j])]
    return [r[n:] for r in work]


def matrix_checks():
    for shift in range(6):
        for m, n in ((2, 4), (4, 3), (3, 3)):
            A = [[Q((i+3*j+shift) % 7-3, 11) for j in range(m)] for i in range(n)]
            B = [[Q((2*i+j+shift) % 5-2, 7*(j+1)) for j in range(n)] for i in range(m)]
            D = [[Q((-1)**i*(i+1) if i == j else 0, 16) for j in range(n)]
                 for i in range(n)]
            test_inverse(A, B, D)
    # The outer norm can be arbitrarily large with a bounded return norm.
    for scale in (2, 7, 101, 10**6):
        A = [[Q(1), Q(0)]]
        B = [[Q(1, 4*scale)], [Q(1)]]
        D = [[Q(scale)]]
        check("outer cost", mm(mm(D, A), B) == [[Q(1, 4)]])
        check("outer cost", mm(mm(B, D), A)[1][0] == scale)
        test_inverse(A, B, D)


def test_inverse(A, B, D):
    E = mm(D, A)
    J, K = mm(E, B), mm(B, E)
    m, n = len(K), len(J)
    check("return bound", sum(x*x for r in J for x in r) < Q(1, 4))
    R = add(identity(m), mm(B, mm(inverse(add(identity(n), J, -1)), E)))
    M = add(identity(m), K, -1)
    check("rectangular inverse", mm(M, R) == mm(R, M) == identity(m))
    check("rectangular inverse", inverse(M) == R)
    Kpow, Jpow = identity(m), identity(n)
    for _ in range(1, 8):
        Kpow = mm(K, Kpow)
        check("power identity", Kpow == mm(B, mm(Jpow, E)))
        Jpow = mm(J, Jpow)


def exponent_checks():
    one = Q(1)
    for k, b, a in product((Q(1, 11), Q(1), Q(13)),
                           (Q(1, 8), Q(1, 10**25)),
                           (Q(1, 100), Q(1, 3), Q(1), Q(3))):
        slack = min(a, one)/2
        C0 = (1+slack)/k
        kp = (1/C0+k)/2
        PplusG = (1-a)*k*b
        growth = C0*max(0, PplusG)
        check("time budget", 1/k < C0 < 2/k and kp < k and C0*kp > 1)
        check("pressure budget", b-growth == min(1, a-slack+a*slack)*b > 0)
        check("outer remainder", 4-Q(1, 2)-growth > 0)


def eta(q, alpha, growth):
    zeta = min(1/(2*q), 1/(4*(1+growth)))
    return alpha*q*zeta/3


def exterior_checks():
    # q is q_-, alpha is the ball exponent, M bounds positive growth.
    for q, alpha, M, f in product((Q(1, 10), Q(1), Q(31, 3)),
                                   (Q(1, 3), Q(1, 7), Q(1, 2**70)),
                                   (Q(0), Q(1, 2), Q(10**4)),
                                   (Q(1, 8), Q(4, 5), Q(9999, 10000))):
        zeta = min(1/(2*q), 1/(4*(1+M)))
        e = eta(q, alpha, M)
        # Use the upper bound for b_0 to test even the limiting margins.
        cap = alpha/1000
        pg = f*q*cap
        C0 = (1+(1-f)/2)/q
        b1 = C0*pg
        check("outer exponents", 1/q < C0 < 2/q and b1 < cap)
        check("outer exponents", 0 < e <= alpha/6 and M*zeta <= Q(1, 4))
        check("outer exponents", alpha/2-2*b1 > e)
        check("outer exponents", Q(1, 4) > e)
        check("outer exponents", (Q(3, 8)-Q(1, 1000))*alpha*q*zeta > e)
        for t in (zeta, (zeta+C0)/2, C0):
            # At window time t log(1/h), the angular cutoff is of order h^u.
            u = min(3*q*t/4, Q(1))
            check("row exponents", 1+(alpha-1)*u >= alpha*u)
            check("row exponents", (3*alpha*q/8-pg)*t > e)
            check("row exponents", alpha/2-pg*t > e)
        # Match the exponent from the scalar restriction to generator energy.
        sigma = Q(1, 2)-e
        check("wave exponents", 2-Q(3, 2)+e == 1-sigma)
        check("wave exponents", ((1-sigma)+(-1-sigma))/2 == -sigma)
    # Eliminate both components of (z-G) on a finite noncommuting example.
    Delta = [[Q(-3), Q(1)], [Q(1), Q(-2)]]
    a = [[Q(1), Q(0)], [Q(0), Q(2)]]
    for z in [Q(1, 3), Q(-2), Q(11)]:
        zI = [[z*e for e in row] for row in identity(2)]
        R = add(zI, add(a, a))
        wave = add(mm(R, zI), Delta, -1)
        for c, d in product(range(-3, 4), repeat=2):
            u, v = [[Q(c)], [Q(d)]], [[Q(1-d)], [Q(c+d)]]
            f, g = add(mm(zI, u), v, -1), add(mm(R, v), mm(Delta, u), -1)
            check("generator elimination", mm(wave, u) == add(g, mm(R, f)))
            check("generator elimination", mm(wave, v) == add(mm(zI, g), mm(Delta, f)))


def interpolation_checks():
    # Numerical choices of lines only. No spectrum or projection is computed.
    for q, alpha, edge, fraction, slack in product(
            (Q(1, 11), Q(3)), (Q(1, 3), Q(1, 10**6)),
            (Q(1, 10), Q(10)), (Q(1, 5), Q(999, 1000)),
            (Q(1, 100), Q(1, 10**8))):
        d = fraction*edge
        sigma_star = Q(1, 2)-eta(q, alpha, edge)  # min a = 0
        s = sigma_star*d/edge+slack
        for dprime in (d, (d+edge)/2):
            r = (max(dprime, sigma_star*d/s)+edge)/2
            theta = d/r
            check("interpolation", d <= dprime < r < edge)
            check("interpolation", eta(q, alpha, r) >= eta(q, alpha, edge))
            check("interpolation", 0 < theta < 1 and theta*r == d)
            check("interpolation", sigma_star*d/edge < theta*sigma_star < s)


def main():
    for tests in (comparison_checks, pencil_checks, transport_checks, contact_checks,
                  tree_checks, matrix_checks, exponent_checks, exterior_checks,
                  interpolation_checks):
        tests()
    for name, n in sorted(counts.items()):
        print(f"PASS  {n:6d}  {name}")
    print(f"PASS  {sum(counts.values())} exact finite checks in {len(counts)} groups.")
    print("Finite examples only. No analytic estimate or spectral theorem is certified.")


if __name__ == "__main__":
    main()

