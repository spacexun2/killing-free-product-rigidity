# CC, 2026-12-03. Independent exact check of the mixed-curvature first variation (2.2) of the note / eq. (1) of Burago-Qiu:
#   d/dt sec_{a+tr}(x,y)|_{t=0} = D2r(x,y;x,y) - 1/2 D2r(x,x;y,y) - 1/2 D2r(y,y;x,x)
# for a product metric a = a1 (+) a2 and unit mixed vectors x in T(Sigma1), y in T(Sigma2), with NO zero-order curvature term.
# Exact rational arithmetic at a rational point; a1, a2 general polynomial metrics, r a general polynomial symmetric tensor.
import sympy as sp, random
random.seed(20261203)
X = sp.symbols('x1:5'); t = sp.Symbol('t')
def rpoly(vars_, deg=3):
    mons = [sp.prod([v**e for v, e in zip(vars_, es)]) for es in __import__('itertools').product(range(deg + 1), repeat=len(vars_)) if sum(es) <= deg]
    return sum(sp.Rational(random.randint(-3, 3), random.randint(1, 4)) * m for m in mons)
def run(trial):
    v1, v2 = X[:2], X[2:]
    a = sp.zeros(4)
    a[0, 0] = 2 + rpoly(v1) / 7; a[1, 1] = 3 + rpoly(v1) / 7; a[0, 1] = a[1, 0] = rpoly(v1) / 9
    a[2, 2] = 2 + rpoly(v2) / 7; a[3, 3] = 2 + rpoly(v2) / 7; a[2, 3] = a[3, 2] = rpoly(v2) / 9
    r = sp.zeros(4)
    for i in range(4):
        for j in range(i, 4):
            r[i, j] = r[j, i] = rpoly(X, 3)
    pt = {X[0]: sp.Rational(1, 5), X[1]: sp.Rational(-1, 7), X[2]: sp.Rational(2, 9), X[3]: sp.Rational(1, 11)}
    def riem_lower(g):                      # R_{ijkl} at pt, exact; convention R(e1,e3,e3,e1) > 0 on spheres
        G = g.subs(pt); Gi = G.inv()
        d1 = [[[sp.diff(g[i, j], X[k]).subs(pt) for k in range(4)] for j in range(4)] for i in range(4)]
        d2 = [[[[sp.diff(g[i, j], X[k], X[l]).subs(pt) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
        Gam = [[[sum(Gi[p, q] * (d1[q][j][k] + d1[q][k][j] - d1[j][k][q]) for q in range(4)) / 2 for k in range(4)] for j in range(4)] for p in range(4)]
        def R(i, j, k, l):
            s = (d2[i][l][j][k] + d2[j][k][i][l] - d2[i][k][j][l] - d2[j][l][i][k]) / 2
            s += sum(G[p, q] * (Gam[p][j][k] * Gam[q][i][l] - Gam[p][j][l] * Gam[q][i][k]) for p in range(4) for q in range(4))
            return s
        return G, Gam, R
    # random mixed vectors (not normalised first), then use a-unit normalisation exactly via division by lengths squared
    xv = [sp.Rational(3), sp.Rational(-2), 0, 0]; yv = [0, 0, sp.Rational(1), sp.Rational(4)]
    def sec(g):
        G, _, R = riem_lower(g)
        num = sum(R(i, j, k, l) * xv[i] * yv[j] * xv[k] * yv[l] for i in range(4) for j in range(4) for k in range(4) for l in range(4))  # K = R_{xyxy}/|x^y|^2 in this index convention (checked on the round 2-sphere)
        gxx = sum(G[i, j] * xv[i] * xv[j] for i in range(4) for j in range(4)); gyy = sum(G[i, j] * yv[i] * yv[j] for i in range(4) for j in range(4))
        gxy = sum(G[i, j] * xv[i] * yv[j] for i in range(4) for j in range(4))
        return sp.together(num / (gxx * gyy - gxy**2))
    s_t = sec(a + t * r)
    assert sp.simplify(s_t.subs(t, 0)) == 0, "mixed planes of the product must be flat"
    lhs = sp.simplify(sp.diff(s_t, t).subs(t, 0))
    # right side: second covariant derivative of r with respect to a
    G, Gam, _ = riem_lower(a)
    ai = a.inv()
    GamS = [[[sp.simplify(sum(ai[p, q] * (sp.diff(a[q, j], X[k]) + sp.diff(a[q, k], X[j]) - sp.diff(a[j, k], X[q])) for q in range(4)) / 2) for k in range(4)] for j in range(4)] for p in range(4)]
    def cov1(T):                            # (nabla T)_{ij;k}
        return [[[sp.diff(T[i, j], X[k]) - sum(GamS[p][k][i] * T[p, j] + GamS[p][k][j] * T[i, p] for p in range(4)) for k in range(4)] for j in range(4)] for i in range(4)]
    D1 = cov1(r)
    def D2(i, j, k, l):                     # (nabla^2 r)_{ij;kl} = nabla_l nabla_k r_{ij}: derivative index order (first k, then l)
        s = sp.diff(D1[i][j][k], X[l]) - sum(GamS[p][l][i] * D1[p][j][k] + GamS[p][l][j] * D1[i][p][k] + GamS[p][l][k] * D1[i][j][p] for p in range(4))
        return s.subs(pt)
    def hess(u, v, w, z):                   # nabla^2_{u,v} r(w,z): derivative directions u,v ; arguments w,z
        return sum(D2(i, j, k, l) * w[i] * z[j] * v[k] * u[l] for i in range(4) for j in range(4) for k in range(4) for l in range(4))
    Ga = a.subs(pt)
    nx = sum(Ga[i, j] * xv[i] * xv[j] for i in range(4) for j in range(4)); ny = sum(Ga[i, j] * yv[i] * yv[j] for i in range(4) for j in range(4))
    rhs = (hess(xv, yv, xv, yv) - hess(xv, xv, yv, yv) / 2 - hess(yv, yv, xv, xv) / 2) / (nx * ny)
    ok = sp.simplify(lhs - rhs) == 0
    print(f"trial {trial}: d/dt sec = {sp.nsimplify(lhs)} ; formula = {sp.nsimplify(rhs)} ; equal: {ok}")
    return ok
assert all(run(k) for k in range(3))
print("first-variation formula confirmed exactly on 3 random polynomial product metrics and perturbations")
