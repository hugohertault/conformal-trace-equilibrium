"""Figure 1 of the paper: modular free energy of a diamond under a homogeneous dilatation.
Phi/S_eq = ((D-2)/D) x^D - x^(D-2), x = l/l_eq (vacuum + area-law entanglement). Output: figures/fig1_free_energy.{pdf,png}"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(ROOT, 'figures'); os.makedirs(FIG, exist_ok=True)
S = ['#257de0', '#f47230', '#00b894']
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'lines.linewidth': 2,
                     'legend.frameon': False, 'figure.dpi': 150, 'savefig.bbox': 'tight'})
x = np.linspace(0.0, 1.6, 400)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
for c, D in zip(S, (3, 4, 5)):
    ax[0].plot(x, (D - 2)/D*x**D - x**(D - 2), color=c, label=f'D = {D}')
ax[0].axvline(1, color=INK2, lw=0.8, ls=':')
ax[0].axvline(1/np.sqrt(2.5), color=S[1], lw=0.8, ls='--')
ax[0].text(1/np.sqrt(2.5) - 0.03, 0.05, r'$L_{\rm dS}$ (D = 4)', color=S[1], ha='right', fontsize=8)
ax[0].text(1.03, 0.05, r'$\ell_{\rm eq}$', color=INK2, fontsize=8)
ax[0].set_xlabel(r'$\ell/\ell_{\rm eq}$'); ax[0].set_ylabel(r'$\Phi/S_{\rm eq}$')
ax[0].set_ylim(-0.75, 0.3); ax[0].legend(loc='lower left')
ax[0].set_title('(a) modular free energy', fontsize=9, color=INK, loc='left')
Dv = np.arange(3, 21)
ax[1].plot(Dv, 2 + 2/Dv, color=S[0], marker='o', ms=3)
ax[1].axhline(2, color=INK2, lw=0.8, ls=':')
ax[1].set_xlabel('spacetime dimension D'); ax[1].set_ylabel(r'$\ell_{\rm eq}^2/L_{\rm dS}^2$')
ax[1].set_title('(b) equilibrium size vs de Sitter radius', fontsize=9, color=INK, loc='left')
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(FIG, f'fig1_free_energy.{ext}'))
print('figure fig1_free_energy')
