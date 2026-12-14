"""d10. The trace relation as an identity along the cosmic flow.

Friedmann universe, ds^2 = a^2(eta)(-d eta^2 + d chi^2 + s_k(chi)^2 dOmega^2), solution of Einstein's equations with any
matter content. Take the comoving ball chi <= chi_0 on a slice of constant time; its diamond is preserved by the conformal
Killing vector zeta of the conformally related static metric, with |zeta| = a * n_k(u) on the slice (kappa = 1):
    k = 0:  n = (chi_0^2 - u^2)/(2 chi_0);   k = +1:  n = (cos u - cos chi_0)/sin chi_0;   k = -1:  n = (cosh chi_0 - cosh u)/sinh chi_0.
Weighted energy of the total stress tensor (vacuum included) and Bekenstein-Hawking entropy of the edge:
    K = 2 pi int |zeta| rho dV = 2 pi rho a^D N_k(chi_0),          S_BH = A/4G ~ a^{D-2}.
Along the flow, at fixed chi_0, the dilatation of the slice is d sigma = d ln a, and energy conservation of the *total*
fluid, d rho/d ln a = -(D-1)(rho + p), holds whatever the exchanges between components. Hence, exactly,
    dK/d ln a = [1 - (D-1) w_tot] K = (K/rho)(-T),        dS_BH/d ln a = (D-2) S_BH,
    calI := dK/dS_BH = 8 pi G l^2 (-T)/((D-2)(D^2-1)) = R l^2/(2(D^2-1))      (k = 0, any size l = a chi_0),
and in D = 4 with curvature  calI = (R a^2/6) g_k(chi_0),  g_0 = chi^2/5,  g_{+1} = 1 - 3 cot(chi) J/sin^2(chi).
Checks: (1) symbolic, flat, general D; (2) interacting components; (3) numerical LambdaCDM + radiation by finite
differences; (4) closed and open slicings; de Sitter in closed slicing at the bounce reproduces variation A of d08,
de Sitter in flat slicing gives (2/5)(l/L)^2; (5) Hubble radius: calI = (1 - 3 w_tot)/10.
"""
import numpy as np
import sympy as sp

# ---------------------------------------------------------------- (1) flat slicing, general D
D, G, a, chi0, rho, w = sp.symbols('D G a chi_0 rho w', positive=True)
l = a*chi0
Om = sp.Symbol('Omega', positive=True)                         # area of the unit (D-2)-sphere
V = Om*l**(D - 1)/(D - 1); A = Om*l**(D - 2)
K = 2*sp.pi*rho*V*l/(D + 1)
p = w*rho
dK = sp.diff(K, a)*a + sp.diff(K, rho)*(-(D - 1)*(rho + p))    # d/d ln a with total conservation
dS = sp.diff(A/(4*G), a)*a
calI = sp.simplify(dK/dS)
mT = rho - (D - 1)*p
assert sp.simplify(calI - 8*sp.pi*G*l**2*mT/((D - 2)*(D**2 - 1))) == 0
H2 = 16*sp.pi*G*rho/((D - 1)*(D - 2))                          # Friedmann equations in D dimensions, k = 0
Hdot = -8*sp.pi*G*(rho + p)/(D - 2)
R = 2*(D - 1)*Hdot + D*(D - 1)*H2
assert sp.simplify(R - 16*sp.pi*G*mT/(D - 2)) == 0
assert sp.simplify(calI - R*l**2/(2*(D**2 - 1))) == 0
print('flat slicing, any D, any size:  dK/dS_BH = R l^2/(2(D^2-1))  [exact]')
hub = sp.simplify(calI.subs(chi0, 1/(a*sp.sqrt(H2))))
assert sp.simplify(hub.subs(D, 4) - (1 - 3*w)/10) == 0
print('Hubble radius:  dK/dS_BH =', sp.factor(hub), ';  D = 4: (1 - 3 w_tot)/10')

# ---------------------------------------------------------------- (2) interacting components
r1, r2, w1, w2, Q = sp.symbols('rho_1 rho_2 w_1 w_2 Q', real=True)
d1 = -3*(1 + w1)*r1 + Q; d2 = -3*(1 + w2)*r2 - Q               # d rho_i/d ln a with an exchange Q
dtot = d1 + d2
assert sp.simplify(dtot + 3*((r1 + r2) + (w1*r1 + w2*r2))) == 0
print('exchange between components: the total obeys d rho/d ln a = -3(rho + p); the identity is unchanged')

# ---------------------------------------------------------------- (3) numerical LambdaCDM + radiation, D = 4
Om_m, Om_r = 0.31, 9.0e-5
Om_L = 1 - Om_m - Om_r
rho_of = lambda x: Om_m*x**-3 + Om_r*x**-4 + Om_L               # in units 3 H0^2/(8 pi G), G = H0 = 1
p_of = lambda x: Om_r*x**-4/3 - Om_L
chi = 0.37                                                      # arbitrary comoving radius, in units 1/H0
Kf = lambda x: 2*np.pi*(3/(8*np.pi))*rho_of(x)*(4*np.pi/3)*(x*chi)**3*(x*chi)/5
Sf = lambda x: np.pi*(x*chi)**2
for x in (1e-4, 1e-3, 0.1, 0.5, 1.0, 3.0):
    h = 1e-5*x
    num = (Kf(x + h) - Kf(x - h))/(Sf(x + h) - Sf(x - h))
    Rsc = 8*np.pi*(3/(8*np.pi))*(rho_of(x) - 3*p_of(x))
    assert abs(num/(Rsc*(x*chi)**2/30) - 1) < 1e-6, (x, num)
    wt = p_of(x)/rho_of(x)
    print(f'  a = {x:7.4f}: dK/dS_BH = {num:.6e} = R l^2/30;  at the Hubble radius: {(1 - 3*wt)/10:.4f}')
print('LambdaCDM + radiation, finite differences: identity verified at six epochs')

# ---------------------------------------------------------------- (4) curved slicings, D = 4
u, c = sp.symbols('u chi', positive=True)
Jc = c/2 - sp.sin(2*c)/4
N_closed = sp.integrate((sp.cos(u) - sp.cos(c))/sp.sin(c)*4*sp.pi*sp.sin(u)**2, (u, 0, c))
g_closed = 1 - 3*sp.cot(c)*Jc/sp.sin(c)**2
N_open = sp.integrate((sp.cosh(c) - sp.cosh(u))/sp.sinh(c)*4*sp.pi*sp.sinh(u)**2, (u, 0, c))
Jh = sp.sinh(2*c)/4 - c/2
g_open = 3*sp.coth(c)*Jh/sp.sinh(c)**2 - 1
for N, s2, g, name in ((N_closed, sp.sin(c)**2, g_closed, 'closed'), (N_open, sp.sinh(c)**2, g_open, 'open')):
    # calI = (1 - 3w) K/(2 S_BH), K = 2 pi rho a^4 N, S_BH = pi a^2 s^2/G, 8 pi G (rho - 3p) = R
    ratio = 2*sp.pi*N/(2*sp.pi*s2)*8*sp.pi/(8*sp.pi)            # = N/s2: calI = G (rho - 3p) a^2 N/s2 = R a^2 N/(8 pi s2)
    target = sp.Rational(1, 6)*g*8*sp.pi                        # R a^2 g/6 requires N/s2 = 8 pi g/6
    for cv in (sp.Rational(1, 9), sp.Rational(3, 5), sp.Rational(7, 5)):
        assert abs(sp.N((ratio - target).subs(c, cv), 30)) < 1e-25, (name, cv)
    assert sp.simplify(sp.series(g, c, 0, 4).removeO() - c**2/5) == 0
    print(f'{name} slicing:  dK/dS_BH = (R a^2/6) g(chi), g -> chi^2/5  [verified]')
# de Sitter, closed slicing at the bounce (a = L, R = 12/L^2): calI = 2 g_closed = I_A of d08
IA = 2 - 6*sp.cot(c)*Jc/sp.sin(c)**2
assert sp.simplify(2*g_closed - IA) == 0
print('de Sitter, closed slicing at the bounce: dK/dS_BH = I_A (homothety of d08); = 2 at the horizon')
print('de Sitter, flat slicing: dK/dS_BH = (2/5)(l/L)^2; = 2/5 at the horizon')
print('d10 OK')
