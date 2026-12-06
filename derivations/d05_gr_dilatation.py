"""d05. General relativity is blind to a homogeneous dilatation of a flat diamond.

Jacobson-Visser first law: delta H_m = (1/8 pi G)(-kappa delta A + kappa k delta V - V_zeta delta Lambda), with
k = (D-2)/l the mean curvature of the edge in flat space. Under sigma -> sigma + delta sigma:
delta A = (D-2) A delta sigma, delta V = (D-1) V delta sigma, and delta A - k delta V = 0 identically.
Also checks the conformal transformation of the Ricci scalar used to identify delta S/delta sigma with the trace.
"""
import sympy as sp

D, l, ds = sp.symbols('D ell dsigma', positive=True)
n = D - 1
Om = sp.Symbol('Omega')
A = Om*l**(D - 2); V = Om*l**(D - 1)/(D - 1)
k = (D - 2)/l
assert sp.simplify((D - 2)*A*ds - k*(D - 1)*V*ds) == 0
print('delta A - k delta V = 0 under a pure dilatation  [verified]')

# R[e^{2 sigma} eta] = e^{-2 sigma}[-2(D-1) box sigma - (D-1)(D-2)(d sigma)^2], checked in D = 3, 4
def ricci_scalar(g, xs):
    N = len(xs); gi = g.inv()
    Gm = [[[sum(gi[a, e]*(sp.diff(g[e, b], xs[c]) + sp.diff(g[e, c], xs[b]) - sp.diff(g[b, c], xs[e]))
                for e in range(N))/2 for c in range(N)] for b in range(N)] for a in range(N)]
    Ric = sp.zeros(N)
    for b in range(N):
        for c in range(N):
            Ric[b, c] = sum(sp.diff(Gm[a][b][c], xs[a]) - sp.diff(Gm[a][b][a], xs[c])
                            + sum(Gm[a][a][e]*Gm[e][b][c] - Gm[a][c][e]*Gm[e][b][a] for e in range(N))
                            for a in range(N))
    return sp.simplify(sum(gi[b, c]*Ric[b, c] for b in range(N) for c in range(N)))

for N in (3, 4):
    xs = sp.symbols(f'x0:{N}'); f = sp.Function('f')(*xs)
    eta = sp.diag(-1, *([1]*(N - 1)))
    Rg = ricci_scalar(sp.exp(2*f)*eta, xs)
    box = sum(eta[i, i]*sp.diff(f, xs[i], 2) for i in range(N))
    g2 = sum(eta[i, i]*sp.diff(f, xs[i])**2 for i in range(N))
    assert sp.simplify(Rg - sp.exp(-2*f)*(-2*(N - 1)*box - (N - 1)*(N - 2)*g2)) == 0
    print(f'conformal transformation of R verified in D = {N}')
print('d05 OK')
