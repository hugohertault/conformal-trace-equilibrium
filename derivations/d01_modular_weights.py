"""d01. Modular weights under a homogeneous dilatation of a small causal diamond.

(a) Ball moment of the CFT modular Hamiltonian K = 2 pi int (l^2 - r^2)/(2 l) T_00 dV:
    int_B (l^2 - r^2)/(2 l) dV = V l / (D + 1)   (ball of dimension D - 1).
(b) For a perfect fluid of equation of state w rescaled adiabatically, rho ~ e^{-(D-1)(1+w) sigma},
    the modular energy K ~ rho V l scales as e^{(1-(D-1)w) sigma}: vacuum D, dust 1, radiation 0.
(c) Hence dK/dsigma = (2 pi l V/(D+1)) (rho - (D-1) p) = (2 pi l V/(D+1)) (-T^mu_mu)  (dilatation Ward identity).
"""
import sympy as sp

l, r = sp.symbols('ell r', positive=True)
D, w, s, rho = sp.symbols('D w sigma rho', real=True)

for n in range(2, 7):            # spatial dimension n = D - 1
    Om = 2*sp.pi**sp.Rational(n, 2)/sp.gamma(sp.Rational(n, 2))
    num = sp.integrate((l**2 - r**2)/(2*l)*Om*r**(n - 1), (r, 0, l))
    V = Om*l**n/n
    ratio = sp.simplify(num/(V*l))
    assert ratio == sp.Rational(1, n + 2), (n, ratio)
    print(f'D = {n+1}: int (l^2-r^2)/(2l) dV = V l * {ratio}')

expo = sp.simplify((D - 1) - (D - 1)*(1 + w) + 1)
assert sp.simplify(expo - (1 - (D - 1)*w)) == 0
assert sp.simplify(expo.subs(w, -1) - D) == 0
assert expo.subs(w, 0) == 1
assert sp.simplify(expo.subs(w, 1/(D - 1))) == 0
print('weight of K for a fluid w:', expo, '| vacuum: D, dust: 1, radiation: 0')

p = w*rho
trace = -rho + (D - 1)*p
assert sp.simplify(rho*(1 - (D - 1)*w) + trace) == 0
print('sum_i weight_i * rho_i = rho - (D-1) p = -T^mu_mu  [verified]')
print('d01 OK')
