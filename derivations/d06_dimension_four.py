"""d06. Dimension four: the Poisson fluctuation of the number of Planck-volume elements of a diamond,
sqrt(N_vol) ~ (l/l_P)^{D/2}, equals its area count N_area ~ (l/l_P)^{D-2} only in D = 4."""
import sympy as sp
D = sp.symbols('D', positive=True)
sol = sp.solve(sp.Eq(D/2, D - 2), D)
assert sol == [4]
for Dv in range(3, 8):
    print(f'D = {Dv}: sqrt(N_vol) ~ (l/l_P)^{sp.Rational(Dv, 2)},  N_area ~ (l/l_P)^{Dv-2}',
          '<- equal' if sp.Rational(Dv, 2) == Dv - 2 else '')
print('d06 OK')
