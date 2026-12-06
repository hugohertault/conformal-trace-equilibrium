"""d04. Why an energy functional is not the right variational object.

F_E(sigma) = rho V e^{(D-1) sigma} + (S/(2 pi l)) e^{-sigma}  (vacuum energy + Bekenstein-Casini energy of
entropy S of zero conformal weight, measured in physical time) has the stationary point
e^{D sigma} = S/(2 pi l V rho (D-1)), i.e. the relation e^{D sigma} = S/S_* .  But:
 (1) the entropy enters with the sign +TS; with the thermodynamic sign F = E - TS there is no stationary point;
 (2) measured in reference time (lapse e^{sigma}) the functional is e^{sigma} F_E, with exponents (D, 0),
     and has no stationary point: the result depends on the time normalisation;
 (3) in the dimensionless modular form Phi = K - S with S of weight 0, there is no stationary point.
The modular free energy with an area-law entropy (d02) has none of these problems.
"""
import sympy as sp

s = sp.symbols('sigma', real=True)
rho, V, l, S = sp.symbols('rho V ell S', positive=True)
for Dv in (3, 4, 5):
    FE = rho*V*sp.exp((Dv - 1)*s) + S/(2*sp.pi*l)*sp.exp(-s)
    X = sp.symbols('X', positive=True)
    sol = sp.solve(sp.Eq((Dv - 1)*rho*V*X - S/(2*sp.pi*l), 0), X)[0]
    assert sp.simplify(sp.diff(FE, s).subs(s, sp.log(sol)/Dv)) == 0
    print(f'D = {Dv}: E + TS stationary at e^(D sigma) = {sol}')
    Y = sp.symbols('Y', positive=True)            # Y = e^{sigma} > 0: show each derivative is manifestly positive
    Fm = rho*V*sp.exp((Dv - 1)*s) - S/(2*sp.pi*l)*sp.exp(-s)
    assert sp.simplify(sp.diff(Fm, s).subs(s, sp.log(Y))).is_positive
    Fref = sp.exp(s)*FE
    assert sp.simplify(sp.diff(Fref, s).subs(s, sp.log(Y))).is_positive
    k = sp.symbols('k', positive=True)
    assert sp.simplify(sp.diff(k*sp.exp(Dv*s) - S, s).subs(s, sp.log(Y))).is_positive
    print(f'D = {Dv}: E - TS, reference-time energy and modular K - S(weight 0): no stationary point')
print('d04 OK')
