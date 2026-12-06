"""d03. Consequences of the equilibrium.

(a) With the trace of Einstein's equation, R = 16 pi G (-T)/(D-2):  I = R l^2/(2(D^2-1))  (D = 4: R l^2/30).
    Same denominator as Jacobson's area deficit at fixed volume, delta A|_V/A = -l^2 R_spatial/(2(D^2-1)).
(b) Saturated equilibrium (I = 1), vacuum only: rho_Lambda = (D-2)(D^2-1)/(8 pi G D l^2); D = 4: 15/(16 pi G l^2),
    i.e. c^2 = 5/2 in Li's convention rho = 3 c^2/(8 pi G l^2). With the uniform Bekenstein weight 2 pi l: c^2 = 1/2.
(c) Equilibrium size versus the de Sitter radius (8 pi G rho L^2 = (D-1)(D-2)/2): l_eq^2/L^2 = 2 + 2/D.
"""
import sympy as sp

D, G, l, R, rho = sp.symbols('D G ell R rho_L', positive=True)
mT = (D - 2)*R/(16*sp.pi*G)
I = 8*sp.pi*G*l**2*mT/((D - 2)*(D**2 - 1))
I = sp.simplify(I)
assert sp.simplify(I - R*l**2/(2*(D**2 - 1))) == 0
print('I = ', I, '; D = 4:', I.subs(D, 4))

rho_eq = sp.solve(sp.Eq(8*sp.pi*G*rho*l**2*D/((D - 2)*(D**2 - 1)), 1), rho)[0]
print('rho_Lambda (I = 1) =', sp.factor(rho_eq), '; D = 4:', sp.simplify(rho_eq.subs(D, 4)))
c2 = sp.simplify(rho_eq.subs(D, 4)*8*sp.pi*G*l**2/3)
assert c2 == sp.Rational(5, 2)
print("Li's c^2 (modular weight) =", c2)
Vb, A = sp.Rational(4, 3)*sp.pi*l**3, 4*sp.pi*l**2
Iu = sp.solve(sp.Eq(4*2*sp.pi*l*rho*Vb, 2*sp.Symbol('Iu')*A/(4*G)), sp.Symbol('Iu'))[0]
c2u = sp.simplify(sp.solve(sp.Eq(Iu, 1), rho)[0]*8*sp.pi*G*l**2/3)
assert c2u == sp.Rational(1, 2)
print("Li's c^2 (uniform weight 2 pi l) =", c2u)

ratio = sp.simplify(((D - 2)*(D**2 - 1)/D)/((D - 1)*(D - 2)/2))
assert sp.simplify(ratio - (2 + 2/D)) == 0
print('l_eq^2/L_dS^2 =', sp.simplify(2 + 2/D), '; D = 4:', ratio.subs(D, 4), '; D -> oo:', sp.limit(ratio, D, sp.oo))
# de Sitter: ratio of spacetime R to spatial R of the vacuum, R/R_spatial with R_spatial = 2 G_00 = 16 pi G rho
Rst = 16*sp.pi*G*D*rho/(D - 2)
print('R / R_spatial (vacuum) =', sp.simplify(Rst/(16*sp.pi*G*rho)))
print('d03 OK')
