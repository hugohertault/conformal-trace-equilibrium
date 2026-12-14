"""d02. Stationarity theorem in the flat-ball approximation.

Pure vacuum: Phi(sigma) = K_Lambda - S_ent with K_Lambda = k e^{D sigma} (k > 0) and S_ent = s e^{(D-2) sigma}
(exact area law, constant coefficient). Unique stationary point e^{2 sigma} = (D-2) s/(D k), a strict minimum.
Physical form: (D-2) S_ent = D K_Lambda = (2 pi l V/(D+1)) D rho_Lambda; with S_ent = I A/(4G):
    I = 8 pi G rho_Lambda l^2 * D/((D-2)(D^2-1)),
and along the adiabatic family I = 8 pi G l^2 (-T^mu_mu)/((D-2)(D^2-1)): dust enters, a radiation fluid does not.

Mixture (vacuum + dust + radiation, weights D, 1, 0): at any stationary point
    Phi'' = 2 D K_Lambda - (D-3) K_m,     Phi_* = -2 S_*/D + (D-1) K_m/D + K_r,
so uniqueness does not extend to the mixture: in D = 4 a dust term adds a local maximum at small size.
"""
import sympy as sp

s = sp.symbols('sigma', real=True)
k, sh, G, l, rho, rhom, I = sp.symbols('k s G ell rho_L rho_m I', positive=True)

for Dv in range(3, 8):
    Phi = k*sp.exp(Dv*s) - sh*sp.exp((Dv - 2)*s)
    X = sp.symbols('X', positive=True)                       # X = e^{2 sigma}
    dPhi = sp.expand(sp.diff(Phi, s)*sp.exp(-(Dv - 2)*s))    # = D k e^{2s} - (D-2) s
    dPhiX = sp.simplify(dPhi.subs(sp.exp(2*s), X))
    sol = sp.solve(dPhiX, X)
    assert len(sol) == 1 and sp.simplify(sol[0] - (Dv - 2)*sh/(Dv*k)) == 0
    sig = sp.log(sol[0])/2
    d2 = sp.simplify(sp.diff(Phi, s, 2).subs(s, sig))
    assert sp.simplify(d2 - 2*(Dv - 2)*sh*((Dv - 2)*sh/(Dv*k))**sp.Rational(Dv - 2, 2)) == 0
    print(f'D = {Dv}: e^(2 sigma*) = {sol[0]},  Phi\'\' = {d2} > 0')

Dg = sp.symbols('D', positive=True)
A_over_V = (Dg - 1)/l
mT = sp.symbols('minusT', positive=True)
Igen = sp.solve(sp.Eq((Dg - 2)*I*A_over_V/(4*G), 2*sp.pi*l*mT/(Dg + 1)), I)[0]
assert sp.simplify(Igen - 8*sp.pi*G*l**2*mT/((Dg - 2)*(Dg**2 - 1))) == 0
Ivac = sp.simplify(Igen.subs(mT, Dg*rho))
print('I (general)   =', sp.factor(Igen))
print('I (vacuum)    =', sp.factor(Ivac), '; D = 4:', sp.simplify(Ivac.subs(Dg, 4)))
assert sp.simplify(Ivac.subs(Dg, 4) - sp.Rational(2, 15)*8*sp.pi*G*rho*l**2) == 0
Idust = sp.simplify(Igen.subs(mT, 4*rho + rhom).subs(Dg, 4))
print('I (D=4, vacuum + dust) =', Idust, '  (radiation: traceless, absent)')

# mixture: second derivative and value of Phi at a stationary point
KL, Km, Kr, S = sp.symbols('K_L K_m K_r S', positive=True)
for Dv in range(3, 8):
    Sst = sp.solve(sp.Eq(Dv*KL + Km - (Dv - 2)*S, 0), S)[0]                  # stationarity
    d2 = sp.expand(Dv**2*KL + Km - (Dv - 2)**2*Sst)
    assert sp.expand(d2 - (2*Dv*KL - (Dv - 3)*Km)) == 0
    KLst = sp.solve(sp.Eq(Dv*KL + Km - (Dv - 2)*S, 0), KL)[0]
    assert sp.expand(KLst + Km + Kr - S - (-sp.Rational(2, Dv)*S + sp.Rational(Dv - 1, Dv)*Km + Kr)) == 0
print("mixture: Phi'' = 2 D K_L - (D-3) K_m and Phi_* = -2 S_*/D + (D-1) K_m/D + K_r at a stationary point")

# D = 4 example: Phi = x^4 + m x - x^2 (k = s = 1), m = 1/100
x = sp.symbols('x', positive=True)
m = sp.Rational(1, 100)
dPhi = 4*x**4 + m*x - 2*x**2                                                 # dPhi/dsigma, x = e^sigma
d2Phi = 16*x**4 + m*x - 4*x**2
roots = sorted(float(r) for r in sp.Poly(4*x**3 - 2*x + m, x).nroots(n=30) if r.is_real and r > 0)
assert len(roots) == 2
assert abs(roots[0] - 0.00500025) < 1e-8 and abs(roots[1] - 0.70459340) < 1e-8
c0, c1 = (float(d2Phi.subs(x, r)) for r in roots)
assert c0 < 0 < c1 and abs(c0 + 5.0e-5) < 1e-7 and abs(c1 - 1.96467) < 1e-5
print(f'D = 4, dust m = 0.01: maximum at x = {roots[0]:.8f} (Phi\'\' = {c0:.3e}), minimum at x = {roots[1]:.8f} '
      f'(Phi\'\' = {c1:.5f}); K_m/K_L at the minimum = {float(m/roots[1]**3):.4f}')
# a unique stationary point, a minimum, in the vacuum-dominated range K_L >= K_m  iff  m <= (2/5)^(3/2)
mm = sp.symbols('m', positive=True)
x0 = mm**sp.Rational(1, 3)
assert sp.simplify((4*x**4 + mm*x - 2*x**2).subs(x, x0) - x0**2*(5*x0**2 - 2)) == 0
print('vacuum-dominated range x >= m^(1/3): a single stationary point (a minimum) iff m <= (2/5)^(3/2) =',
      float(sp.Rational(2, 5)**sp.Rational(3, 2)))
print('d02 OK')
