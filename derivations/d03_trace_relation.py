"""d03. Consequences of the stationarity condition (flat-ball approximation).

(a) With the trace of Einstein's equation, R = 16 pi G (-T)/(D-2):  I = R l^2/(2(D^2-1))  (D = 4: R l^2/30).
    Same denominator as Jacobson's area deficit at fixed volume, delta A|_V/A = -l^2 R_spatial/(2(D^2-1)).
(b) Saturated equilibrium (I = 1), vacuum only: rho_Lambda = (D-2)(D^2-1)/(8 pi G D l^2); D = 4: 15/(16 pi G l^2),
    i.e. c^2 = 5/2 in Li's convention rho = 3 c^2/(8 pi G l^2). With the uniform Bekenstein weight 2 pi l: c^2 = 1/2.
(c) Stationary size versus the de Sitter radius (8 pi G rho L^2 = (D-1)(D-2)/2): I = D/(2(D+1)) (l/L)^2, i.e.
    I = (2/15) Lambda l^2 = (2/5)(l/L)^2 in D = 4. Only Lambda l^2 is constrained: (Lambda, l) -> (Lambda/b^2, b l)
    leaves I unchanged. l = L gives I = 2/5 for every Lambda > 0; I = 1 gives l^2/L^2 = 2 + 2/D.
(d) Vacuum counted once: with Lambda on the left of Einstein's equation, (D-2) R = 2 D Lambda - 16 pi G T_m.
(e) Flat FLRW, D = 4, l = 1/H: I = R/(30 H^2) = 2/5 + Hdot/(5 H^2) = (1 - 3 w_tot)/10.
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

# (c) only the product Lambda l^2 is constrained
Lam, b, Lr = sp.symbols('Lambda b L', positive=True)
I_vac = D/((D - 2)*(D**2 - 1))*Lam*l**2                 # Lambda = 8 pi G rho_Lambda
assert sp.simplify(I_vac.subs({Lam: Lam/b**2, l: b*l}, simultaneous=True) - I_vac) == 0
I_dS = sp.simplify(I_vac.subs(Lam, (D - 1)*(D - 2)/(2*Lr**2)))
assert sp.simplify(I_dS - D/(2*(D + 1))*l**2/Lr**2) == 0
assert I_vac.subs(D, 4) == sp.Rational(2, 15)*Lam*l**2 and sp.simplify(I_dS.subs({D: 4, l: Lr})) == sp.Rational(2, 5)
print('I = D/(2(D+1)) (l/L)^2; D = 4: (2/15) Lambda l^2 = (2/5)(l/L)^2; invariant under (Lambda, l) -> (Lambda/b^2, b l)')

# (d) the vacuum is counted once
Tm = sp.symbols('T_m', real=True)
Rsol = sp.solve(sp.Eq(R - D*R/2 + D*Lam, 8*sp.pi*G*Tm), R)[0]
assert sp.simplify((D - 2)*Rsol - (2*D*Lam - 16*sp.pi*G*Tm)) == 0
Ttot = Tm - D*Lam/(8*sp.pi*G)                            # trace including the vacuum, T_vac = -D rho_Lambda
assert sp.simplify(Rsol - 16*sp.pi*G*(-Ttot)/(D - 2)) == 0
print('(D-2) R = 2 D Lambda - 16 pi G T_m = 16 pi G (-T_tot)  [verified]')

# (e) flat FLRW identity
H, Hd, wt = sp.symbols('H Hdot w_tot', real=True)
I_cos = 6*(Hd + 2*H**2)/(30*H**2)
assert sp.simplify(I_cos - (sp.Rational(2, 5) + Hd/(5*H**2))) == 0
assert sp.simplify(I_cos.subs(Hd, -sp.Rational(3, 2)*(1 + wt)*H**2) - (1 - 3*wt)/10) == 0
print('flat FLRW, l = 1/H: I = (1 - 3 w_tot)/10 ->', [sp.Rational(1 - 3*v, 10) for v in (sp.Rational(1, 3), 0, -1)],
      'for radiation, dust, de Sitter')
print('d03 OK')
