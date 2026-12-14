"""d08. The functional on the exact de Sitter geometry, D = 4.

Time-symmetric slice of de Sitter space of radius L: a three-sphere, dl^2 = L^2 (du^2 + sin^2 u dOmega^2).
A ball u <= theta has areal radius l = L sin(theta), 0 < theta <= pi/2, so l <= L on this slice.
(a) Norm of the conformal Killing vector of the diamond (kappa = 1) on the slice, obtained from the flat one,
    (R^2 - r^2)/(2R), by the stereographic map r = L tan(u/2):  |zeta| = L (cos u - cos theta)/sin theta.
(b) With rho_Lambda = 3/(8 pi G L^2), S_0 = pi L^2/G and J(theta) = theta/2 - sin(2 theta)/4:
        K_Lambda/S_0 = sin^2 theta - 3 cot(theta) J(theta),     S_BH/S_0 = sin^2 theta,
    and K_Lambda/S_0 -> (l/L)^4/5 for small balls (flat-ball value).
(c) Two variations of Phi = K_Lambda - I S_BH, both reducing to I = (2/5)(l/L)^2 for l << L:
    A. homothety of the metric at fixed theta and fixed Lambda (weights 4 and 2):
           I_A = 2 K_Lambda/S_BH = 2 - 6 cot(theta) J/sin^2(theta);
    B. displacement of the edge in the fixed geometry, d/dtheta:
           I_B = -1/2 + 3 J/(2 sin^3(theta) cos(theta)).
    For I = 1:  A: 6 cos(theta) J = sin^3(theta),  l/L = 0.95598;   B: J = sin^3(theta) cos(theta),  l/L = 0.87700.
    The flat extrapolation gives l/L = sqrt(5/2) = 1.58114, outside the slice.  At the edge l = L: I_A = 2, I_B diverges.
(d) A homothety that stays a solution needs Lambda ~ e^{-2 sigma}; both terms then scale as the area: no isolated minimum.
"""
import sympy as sp
import mpmath as mp

u, th, L, G, r, R = sp.symbols('u theta L G r R', positive=True)

def zero(expr):
    """Exact check of a trigonometric identity through the half-angle substitution."""
    return sp.simplify(sp.expand_trig(expr.rewrite(sp.tan)).subs({sp.tan(u/2): a_, sp.tan(th/2): b_})) == 0


a_, b_ = sp.symbols('a b', positive=True)

# (a) conformal map of the flat conformal Killing norm
Omega = 1 + sp.cos(u)                                   # dl^2_sphere = Omega^2 dl^2_flat with r = L tan(u/2)
r_of_u = L*sp.tan(u/2)
assert zero(Omega*sp.diff(r_of_u, u) - L)                         # radial part
assert zero(Omega*r_of_u - L*sp.sin(u))                           # angular part
zeta = Omega*((L*sp.tan(th/2))**2 - r_of_u**2)/(2*L*sp.tan(th/2))
zeta_claim = L*(sp.cos(u) - sp.cos(th))/sp.sin(th)
assert zero(zeta - zeta_claim)
print('|zeta| = L (cos u - cos theta)/sin theta on the time-symmetric slice  [verified]')

# (b) weighted volume and K_Lambda
J = th/2 - sp.sin(2*th)/4
Vz = sp.integrate(zeta_claim*4*sp.pi*L**3*sp.sin(u)**2, (u, 0, th))
rhoL = 3/(8*sp.pi*G*L**2)
S0 = sp.pi*L**2/G
K = sp.simplify(2*sp.pi*rhoL*Vz/S0)
K_claim = sp.sin(th)**2 - 3*sp.cot(th)*J
assert all(abs(sp.N((K - K_claim).subs(th, tv), 40)) < 1e-35
           for tv in (sp.Rational(1, 7), sp.Rational(4, 5), sp.Rational(3, 2)))
assert sp.simplify(sp.diff(Vz, th) - sp.diff(4*sp.pi*L**4*(sp.sin(th)**2/3 - sp.cot(th)*J), th)) == 0
lead = sp.series(K_claim, th, 0, 6).removeO()
assert sp.simplify(lead - th**4/5) == 0
print('K_Lambda/S_0 = sin^2(theta) - 3 cot(theta) J(theta);  small ball: (l/L)^4/5  [verified]')

# (c) the two variations
S = sp.sin(th)**2
I = sp.symbols('I', positive=True)
IA = sp.simplify(2*K_claim/S)
IB = sp.solve(sp.Eq(sp.diff(K_claim - I*S, th), 0), I)[0]
assert sp.simplify(IB - (-sp.Rational(1, 2) + 3*J/(2*sp.sin(th)**3*sp.cos(th)))) == 0
for name, expr in (('A', IA), ('B', IB)):
    ser = sp.series(expr, th, 0, 4).removeO()
    assert sp.simplify(ser - sp.Rational(2, 5)*th**2) == 0, (name, ser)
print('I_A, I_B -> (2/5)(l/L)^2 for l << L  [verified]')
assert sp.limit(IA, th, sp.pi/2) == 2
assert sp.limit(IB, th, sp.pi/2, '-') == sp.oo
print('edge l = L:  I_A = 2,  I_B -> infinity')

mp.mp.dps = 50
Jm = lambda t: t/2 - mp.sin(2*t)/4
tA = mp.findroot(lambda t: 6*mp.cos(t)*Jm(t) - mp.sin(t)**3, 1.2)
tB = mp.findroot(lambda t: Jm(t) - mp.sin(t)**3*mp.cos(t), 1.0)
xA, xB = mp.sin(tA), mp.sin(tB)
assert abs(xA - mp.mpf('0.95598')) < 5e-6 and abs(xB - mp.mpf('0.87700')) < 5e-6
# uniqueness on (0, pi/2): I_A and I_B increase monotonically
IAf = sp.lambdify(th, IA, 'mpmath'); IBf = sp.lambdify(th, IB, 'mpmath')
grid = [mp.mpf(i)/2000*mp.pi/2 for i in range(1, 2000)]
assert all(IAf(a) < IAf(b) for a, b in zip(grid, grid[1:]))
assert all(IBf(a) < IBf(b) for a, b in zip(grid, grid[1:]))
# B is a minimum of Phi(theta) at fixed geometry (I = 1); A is a minimum in sigma (weights 4 > 2)
PhiB = sp.lambdify(th, K_claim - S, 'mpmath')
assert mp.diff(PhiB, tB, 2) > 0
print(f'I = 1:  A (homothety, fixed Lambda)  l/L = {mp.nstr(xA, 8)}   (theta = {mp.nstr(tA, 8)})')
print(f'        B (edge moved, fixed L)      l/L = {mp.nstr(xB, 8)}   (theta = {mp.nstr(tB, 8)})')
print(f'        flat extrapolation           l/L = {mp.nstr(mp.sqrt(mp.mpf(5)/2), 8)}   (outside the slice, l <= L)')
for Iv in ('0.01', '0.1', '0.4'):
    Iv = mp.mpf(Iv)
    a = mp.sin(mp.findroot(lambda t: IAf(t) - Iv, mp.sqrt(5*Iv/2)))
    b = mp.sin(mp.findroot(lambda t: IBf(t) - Iv, mp.sqrt(5*Iv/2)))
    print(f'I = {mp.nstr(Iv, 3)}: l/L = {mp.nstr(mp.sqrt(5*Iv/2), 6)} (flat), {mp.nstr(a, 6)} (A), {mp.nstr(b, 6)} (B)')

# (d) on-shell homothety: Lambda ~ e^{-2 sigma}
s = sp.symbols('sigma', real=True)
k0, s0 = sp.symbols('k0 s0', positive=True)
Phi_on = k0*sp.exp(-2*s)*sp.exp(4*s) - s0*sp.exp(2*s)
assert sp.simplify(Phi_on - (k0 - s0)*sp.exp(2*s)) == 0
print('on-shell homothety (Lambda ~ e^{-2 sigma}): Phi = (K - S) e^{2 sigma}, no isolated stationary point')
print('d08 OK')
