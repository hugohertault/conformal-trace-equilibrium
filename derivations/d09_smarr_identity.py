"""d09. An exact counterpart of the trace relation: the Smarr (Euler) relation of a causal diamond in de Sitter space.

The first law of causal diamonds, delta H_m = (1/8 pi G)(-kappa delta A + kappa k delta V - V_zeta delta Lambda), and the
scaling A ~ l^{D-2}, V ~ l^{D-1}, Lambda ~ l^{-2} of a family of solutions give the Smarr relation
    (D-2) kappa A = (D-1) kappa k V + 2 V_zeta Lambda.
With kappa = 1, K_Lambda = 2 pi rho_Lambda V_zeta, Lambda = 8 pi G rho_Lambda and S_BH = A/4G it reads
    2 K_Lambda = (D-2) S_BH - (D-1) k V/(4G),
that is  I_geo = 1 - (D-1) k V/((D-2) A) = 2 K_Lambda/((D-2) S_BH)  for every ball, with no assumption on its size.
Checked here by direct integration on the time-symmetric slice (a sphere S^{D-1} of radius L), D = 3..7:
  ball u <= theta: A = Om L^{D-2} sin^{D-2}(theta), V = Om L^{D-1} int_0^theta sin^{D-2}(u) du, k = (D-2) cot(theta)/L,
  |zeta| = L (cos u - cos theta)/sin theta,  Lambda L^2 = (D-1)(D-2)/2.
Consequences:
  small balls:  I_geo -> 2 Lambda l^2/((D-2)(D^2-1)) = R l^2/(D (D^2-1))   (D = 4: Lambda l^2/15 = R l^2/60);
  horizon (theta = pi/2, k = 0):  I_geo = 1 exactly, for every Lambda;
  the stationarity condition of the off-shell homothety (d08, variation A) is I_A = (D/2) I_geo.
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
th = sp.symbols('theta', positive=True)


def pieces(D, t):
    """A/(Om L^{D-2}), V/(Om L^{D-1}), V_zeta/(Om L^D), k L at polar angle t (mpmath)."""
    A = mp.sin(t)**(D - 2)
    V = mp.quad(lambda u: mp.sin(u)**(D - 2), [0, t])
    Vz = mp.quad(lambda u: (mp.cos(u) - mp.cos(t))/mp.sin(t)*mp.sin(u)**(D - 2), [0, t])
    k = (D - 2)*mp.cos(t)/mp.sin(t)
    return A, V, Vz, k


for D in range(3, 8):
    Lam = mp.mpf((D - 1)*(D - 2))/2                       # Lambda L^2
    for t in (mp.mpf('0.05'), mp.mpf('0.6'), mp.mpf('1.2'), mp.pi/2):
        A, V, Vz, k = pieces(D, t)
        smarr = (D - 2)*A - (D - 1)*k*V - 2*Vz*Lam
        assert abs(smarr) < mp.mpf(10)**(-30)*max(1, A), (D, t, smarr)
    A, V, Vz, k = pieces(D, mp.pi/2)
    Igeo_h = 1 - (D - 1)*k*V/((D - 2)*A)
    assert abs(Igeo_h - 1) < mp.mpf(10)**(-30)
    t = mp.mpf('0.01'); A, V, Vz, k = pieces(D, t)
    Igeo = 1 - (D - 1)*k*V/((D - 2)*A)
    lead = 2*Lam*mp.sin(t)**2/((D - 2)*(D**2 - 1))
    assert abs(Igeo/lead - 1) < 1e-3
    print(f'D = {D}: Smarr relation verified on the exact slice; I_geo(horizon) = 1; '
          f'small balls: I_geo = {sp.Rational(2*(D-1)*(D-2), 2*(D-2)*(D**2-1))} (l/L)^2')

# D = 4, closed form, and the link with variation A of d08
J = th/2 - sp.sin(2*th)/4
Igeo4 = 1 - 3*sp.cot(th)*J/sp.sin(th)**2
K_over_S = (sp.sin(th)**2 - 3*sp.cot(th)*J)/sp.sin(th)**2            # K_Lambda/S_BH from d08
assert sp.simplify(Igeo4 - K_over_S) == 0
IA = 2 - 6*sp.cot(th)*J/sp.sin(th)**2
assert sp.simplify(IA - 2*Igeo4) == 0
assert sp.simplify(sp.series(Igeo4, th, 0, 4).removeO() - th**2/5) == 0
assert sp.limit(Igeo4, th, sp.pi/2) == 1
print('D = 4: I_geo = K_Lambda/S_BH = 1 - 3 cot(theta) J/sin^2(theta); (l/L)^2/5 = Lambda l^2/15 = R l^2/60 for small balls')
print('D = 4: I_A = 2 I_geo: the off-shell stationarity condition is D/2 times the exact relation')
f = sp.lambdify(th, Igeo4, 'mpmath')
for x in ('0.1', '0.5', '0.9', '1'):
    t = mp.asin(mp.mpf(x))
    print(f'  l/L = {x}: I_geo = {mp.nstr(f(t) if x != "1" else mp.mpf(1), 6)}   (flat: {mp.nstr(mp.mpf(x)**2/5, 6)})')
print('d09 OK')
