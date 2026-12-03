# CC, 2026-12-03. Exact rational check, at one point, of two identities for a product metric a = a1 (+) a2 of
# arbitrary factor dimensions (n1, n2), a symmetric tensor r (NOT infinitesimal), g = a + r, A = nabla^g - nabla^a,
# and vectors x in T(M1), y in T(M2):
#   (I)  R_g(x,y,y,x) = F_a r(x,y) + |A(x,y)|_g^2 - <A(x,x), A(y,y)>_g          (exact, no higher remainder)
#   (II) F_a r(x,y)   = D2r(x,y;x,y) - 1/2 D2r(x,x;y,y) - 1/2 D2r(y,y;x,x)      (definition used in (I))
# Sign convention: R(x,y,y,x) > 0 on round spheres. All arithmetic is in Q; derivatives of polynomials are symbolic.
import sympy as sp, random, itertools, sys
def run(n1, n2, seed):
    random.seed(seed); n = n1 + n2
    X = sp.symbols(f'x1:{n + 1}'); I1 = list(range(n1)); I2 = list(range(n1, n))
    def rpoly(idx, deg, scale):
        vs = [X[i] for i in idx]
        mons = [sp.prod([v**e for v, e in zip(vs, es)]) for es in itertools.product(range(deg + 1), repeat=len(vs)) if sum(es) <= deg]
        return sum(sp.Rational(random.randint(-3, 3), random.randint(1, 4)) * m for m in mons) * scale
    a = sp.zeros(n)
    for I in (I1, I2):
        for i in I:
            for j in I:
                if i <= j:
                    a[i, j] = a[j, i] = (3 if i == j else 0) + rpoly(I, 3, sp.Rational(1, 9))
    r = sp.zeros(n)
    for i in range(n):
        for j in range(i, n):
            r[i, j] = r[j, i] = rpoly(range(n), 2, sp.Rational(1, 11))
    pt = {X[i]: sp.Rational(random.randint(-3, 3), random.randint(5, 9)) for i in range(n)}
    def jets(g):
        G = g.subs(pt)
        d1 = [[[sp.diff(g[i, j], X[k]).subs(pt) for k in range(n)] for j in range(n)] for i in range(n)]
        d2 = [[[[sp.diff(g[i, j], X[k], X[l]).subs(pt) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
        Gi = G.inv()
        Gam = [[[sum(Gi[p, q] * (d1[q][j][k] + d1[q][k][j] - d1[j][k][q]) for q in range(n)) / 2 for k in range(n)] for j in range(n)] for p in range(n)]
        return G, Gi, d1, d2, Gam
    Gg, _, g1, g2, Gamg = jets(a + r)
    Ga, Gai, a1, a2, Gama = jets(a)
    assert all(Gg.extract(list(range(k)), list(range(k))).det() > 0 for k in range(1, n + 1)), "a+r must be positive definite at the point"
    def Rlow(i, j, k, l):       # R_{ijkl} with K = R_{xyxy}/|x^y|^2
        s = (g2[i][l][j][k] + g2[j][k][i][l] - g2[i][k][j][l] - g2[j][l][i][k]) / 2
        return s + sum(Gg[p, q] * (Gamg[p][j][k] * Gamg[q][i][l] - Gamg[p][j][l] * Gamg[q][i][k]) for p in range(n) for q in range(n))
    xv = [sp.Rational(random.randint(-3, 3)) if i in I1 else 0 for i in range(n)]
    yv = [sp.Rational(random.randint(-3, 3)) if i in I2 else 0 for i in range(n)]
    if not any(xv): xv[0] = sp.Integer(1)
    if not any(yv): yv[n1] = sp.Integer(1)
    R = sum(Rlow(i, j, k, l) * xv[i] * yv[j] * xv[k] * yv[l] for i in range(n) for j in range(n) for k in range(n) for l in range(n))
    # derivative of the Christoffel symbols of a at the point
    def dGam(p, k, i, l):
        dinv = lambda p_, q_: -sum(Gai[p_, m] * a1[m][nn][l] * Gai[nn, q_] for m in range(n) for nn in range(n))
        return sum(dinv(p, q) * (a1[q][k][i] + a1[q][i][k] - a1[k][i][q]) + Gai[p, q] * (a2[q][k][i][l] + a2[q][i][k][l] - a2[k][i][q][l]) for q in range(n)) / 2
    R0 = r.subs(pt)
    r1 = [[[sp.diff(r[i, j], X[k]).subs(pt) for k in range(n)] for j in range(n)] for i in range(n)]
    r2 = [[[[sp.diff(r[i, j], X[k], X[l]).subs(pt) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    D1 = [[[r1[i][j][k] - sum(Gama[p][k][i] * R0[p, j] + Gama[p][k][j] * R0[i, p] for p in range(n)) for k in range(n)] for j in range(n)] for i in range(n)]
    def D2(i, j, k, l):         # r_{ij;kl}
        s = r2[i][j][k][l] - sum(dGam(p, k, i, l) * R0[p, j] + Gama[p][k][i] * r1[p][j][l] + dGam(p, k, j, l) * R0[i, p] + Gama[p][k][j] * r1[i][p][l] for p in range(n))
        return s - sum(Gama[p][l][i] * D1[p][j][k] + Gama[p][l][j] * D1[i][p][k] + Gama[p][l][k] * D1[i][j][p] for p in range(n))
    def hess(u, v, w, z):       # nabla^2_{u,v} r (w,z)
        return sum(D2(i, j, k, l) * w[i] * z[j] * v[k] * u[l] for i in range(n) for j in range(n) for k in range(n) for l in range(n))
    F = hess(xv, yv, xv, yv) - hess(xv, xv, yv, yv) / 2 - hess(yv, yv, xv, xv) / 2
    A = lambda u, v: [sum((Gamg[p][i][j] - Gama[p][i][j]) * u[i] * v[j] for i in range(n) for j in range(n)) for p in range(n)]
    ip = lambda u, v: sum(Gg[i, j] * u[i] * v[j] for i in range(n) for j in range(n))
    Axy, Axx, Ayy = A(xv, yv), A(xv, xv), A(yv, yv)
    rhs = F + ip(Axy, Axy) - ip(Axx, Ayy)
    ok = sp.simplify(R - rhs) == 0
    print(f"dims ({n1},{n2}) seed {seed}: R_g(x,y,y,x) = {float(R):+.6e} ; F_a r = {float(F):+.6e} ; quadratic part = {float(rhs - F):+.6e} ; identity exact: {ok}")
    return ok
res = [run(2, 2, 1), run(2, 2, 2), run(2, 3, 3), run(3, 2, 4), run(3, 3, 5)]
assert all(res); print("exact identity (I) confirmed in factor dimensions (2,2), (2,3), (3,2), (3,3)")
