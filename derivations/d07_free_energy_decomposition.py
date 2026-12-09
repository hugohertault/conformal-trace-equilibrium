"""d07. The modular free energy is a free energy, not a relative entropy.

For the vacuum sigma = e^{-K_hat}/Z of a region, with K_hat normal-ordered (<K_hat>_sigma = 0), one has
-ln sigma = K_hat + S(sigma), hence for any state rho and a c-number K_Lambda added by the vacuum energy:
    Phi = <K_hat>_rho + K_Lambda - S(rho) = S(rho||sigma) + K_Lambda - S(sigma).
A c-number in K leaves sigma and S(rho||sigma) unchanged: relative entropy alone cannot see Lambda.
At the equilibrium of Theorem 1 (vacuum only), Phi_* = -2 S_*/D < 0.
Checked on random finite-dimensional states (numpy) and symbolically (sympy).
"""
import numpy as np
import sympy as sp

rng = np.random.default_rng(2026)


def herm_fn(A, f):
    w, U = np.linalg.eigh(A)
    return (U * f(w)) @ U.conj().T


def entropy(r):
    w = np.linalg.eigvalsh(r)
    w = w[w > 1e-15]
    return float(-(w * np.log(w)).sum())


def relent(a, b):
    return float(np.real(np.trace(a @ (herm_fn(a, lambda w: np.log(np.clip(w, 1e-300, None)))
                                       - herm_fn(b, np.log)))))


for trial in range(5):
    n = 6
    H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    K = (H + H.conj().T) / 2
    sigma = herm_fn(K, lambda w: np.exp(-w))
    sigma /= np.trace(sigma).real
    Khat = K - np.trace(sigma @ K).real * np.eye(n)            # normal-ordered: <K_hat>_sigma = 0
    assert abs(np.trace(sigma @ Khat).real) < 1e-12
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    rho = A @ A.conj().T
    rho /= np.trace(rho).real
    KL = rng.uniform(0.5, 5.0)                                 # c-number from the vacuum energy
    Phi = np.trace(rho @ Khat).real + KL - entropy(rho)
    rhs = relent(rho, sigma) + KL - entropy(sigma)
    assert abs(Phi - rhs) < 1e-9, (Phi, rhs)
    # a c-number in K changes neither sigma nor the relative entropy
    sigma2 = herm_fn(K + 3.0 * np.eye(n), lambda w: np.exp(-w))
    sigma2 /= np.trace(sigma2).real
    assert np.allclose(sigma, sigma2)
    assert relent(rho, sigma) >= -1e-12
print('Phi = S(rho||sigma) + K_Lambda - S(sigma): verified on 5 random states')

s = sp.symbols('sigma', real=True)
k, sh = sp.symbols('k s', positive=True)
for Dv in range(3, 8):
    Phi = k * sp.exp(Dv * s) - sh * sp.exp((Dv - 2) * s)
    sig = sp.log((Dv - 2) * sh / (Dv * k)) / 2
    Sstar = sh * sp.exp((Dv - 2) * sig)
    assert sp.simplify(Phi.subs(s, sig) + sp.Rational(2, Dv) * Sstar) == 0
    print(f'D = {Dv}: Phi_* = -2 S_*/{Dv}')
print('d07 OK')
