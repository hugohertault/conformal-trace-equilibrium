"""d02. Equilibrium theorem.

Phi(sigma) = <K>(sigma) - S_ent(sigma) with K_Lambda = k e^{D sigma} (vacuum) and S_ent = s e^{(D-2) sigma}
(area law with a physical cutoff). Unique stationary point e^{2 sigma} = (D-2) s/(D k), a minimum.
Physical form: (D-2) S_ent = D K_Lambda = (2 pi l V/(D+1)) D rho_Lambda; with S_ent = I A/(4G):
    I = 8 pi G rho_Lambda l^2 * D/((D-2)(D^2-1)),
and in general I = 8 pi G l^2 (-T^mu_mu)/((D-2)(D^2-1)); dust enters, radiation does not.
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
print('d02 OK')
