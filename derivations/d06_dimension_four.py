"""d06. Dimension four: the Poisson fluctuation of the number of Planck-volume elements of a diamond,
sqrt(N_vol) ~ (l/l_P)^{D/2}, scales as its area count N_area ~ (l/l_P)^{D-2} only in D = 4.
The powers agree; the coefficients do not. For a flat diamond of radius l and proper duration 2 l in D = 4, with one
element per Planck four-volume (l_P^2 = G): V_4 = 2 pi l^4/3, S_BH = pi l^2/G, sqrt(N_vol)/S_BH = sqrt(2/(3 pi))."""
import sympy as sp
D = sp.symbols('D', positive=True)
sol = sp.solve(sp.Eq(D/2, D - 2), D)
assert sol == [4]
for Dv in range(3, 8):
    print(f'D = {Dv}: sqrt(N_vol) ~ (l/l_P)^{sp.Rational(Dv, 2)},  N_area ~ (l/l_P)^{Dv-2}',
          '<- same power' if sp.Rational(Dv, 2) == Dv - 2 else '')

l, G, t = sp.symbols('ell G t', positive=True)
V4 = 2*sp.integrate(sp.Rational(4, 3)*sp.pi*(l - t)**3, (t, 0, l))      # two cones of height l
assert sp.simplify(V4 - 2*sp.pi*l**4/3) == 0
ratio = sp.simplify(sp.sqrt(V4/G**2)/(sp.pi*l**2/G))
assert sp.simplify(ratio - sp.sqrt(sp.Rational(2, 3)/sp.pi)) == 0
print('D = 4: V_4 = 2 pi l^4/3, sqrt(N_vol)/S_BH = sqrt(2/(3 pi)) =', sp.N(ratio, 4))
print('d06 OK')
