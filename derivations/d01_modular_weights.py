"""d01. Modular weights under a homogeneous dilatation of a small causal diamond.

(a) Ball moment of the CFT modular Hamiltonian K = 2 pi int (l^2 - r^2)/(2 l) T_00 dV:
    int_B (l^2 - r^2)/(2 l) dV = V l / (D + 1)   (ball of dimension D - 1).
(b) The weight of K ~ rho V l depends on the family along which the diamond is dilated.
    Adiabatic transport of a perfect fluid of equation of state w: d rho/d sigma = -(D-1)(rho + p), so
    rho ~ e^{-(D-1)(1+w) sigma} and K ~ e^{(1-(D-1)w) sigma}: vacuum D, dust 1, radiation 0.
    Ball enlarged in the same homogeneous state (rho fixed): K ~ e^{D sigma} for every w.
    The two prescriptions agree for the vacuum only.
(c) Along the adiabatic family, dK/dsigma = (2 pi l V/(D+1)) (rho - (D-1) p) = (2 pi l V/(D+1)) (-T^mu_mu).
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

# the two families: adiabatic transport versus fixed homogeneous state
rho_ad = sp.exp(-(D - 1)*(1 + w)*s)
assert sp.simplify(sp.diff(rho_ad, s) + (D - 1)*(1 + w)*rho_ad) == 0          # d rho/d sigma = -(D-1)(rho + p)
K_ad = rho_ad*sp.exp((D - 1)*s)*sp.exp(s)
K_fix = sp.exp((D - 1)*s)*sp.exp(s)
w_ad = sp.simplify(sp.diff(K_ad, s)/K_ad)
w_fix = sp.simplify(sp.diff(K_fix, s)/K_fix)
assert sp.simplify(w_ad - expo) == 0 and sp.simplify(w_fix - D) == 0
assert sp.simplify((w_ad - w_fix).subs(w, -1)) == 0                            # they agree for the vacuum
assert sp.simplify(w_ad.subs({w: sp.Rational(1, 3), D: 4})) == 0 and w_fix.subs(D, 4) == 4
print('radiation, D = 4: weight 0 (adiabatic transport) versus 4 (fixed homogeneous state)')

p = w*rho
trace = -rho + (D - 1)*p
assert sp.simplify(rho*(1 - (D - 1)*w) + trace) == 0
print('adiabatic family: sum_i weight_i * rho_i = rho - (D-1) p = -T^mu_mu  [verified]')
print('d01 OK')
