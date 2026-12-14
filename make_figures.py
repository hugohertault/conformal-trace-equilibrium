"""Figure 1 of the paper.
(a) Phi/S_* = ((D-2)/D) x^D - x^(D-2), x = l/l_* (pure vacuum, exact area law, flat ball).
(b) D = 4, time-symmetric slice of de Sitter space: ratio I = S_ent/S_BH required by stationarity as a function of l/L,
    for the flat-ball formula and for the two variations of derivations/d08.
Output: figures/fig1_free_energy.{pdf,png}"""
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
ax[0].text(1.03, 0.05, r'$\ell_*$', color=INK2, fontsize=8)
ax[0].set_xlabel(r'$\ell/\ell_*$'); ax[0].set_ylabel(r'$\Phi/S_*$')
ax[0].set_ylim(-0.75, 0.3); ax[0].legend(loc='lower left')
ax[0].set_title('(a) pure vacuum, flat ball', fontsize=9, color=INK, loc='left')

# (b) D = 4, de Sitter slice: ratio I required by stationarity, as a function of the areal radius l = L sin(theta)
th = np.linspace(1e-3, np.pi/2 - 1e-3, 2000)
J = th/2 - np.sin(2*th)/4
xs = np.sin(th)
IA = 2 - 6*J/(np.tan(th)*np.sin(th)**2)
IB = -0.5 + 3*J/(2*np.sin(th)**3*np.cos(th))
xf = np.linspace(0, 1.7, 200)
ax[1].plot(xf, 0.4*xf**2, color=INK2, ls='--', lw=1.4, label='flat ball')
ax[1].plot(xs, IA, color=S[0], label='A: homothety')
ax[1].plot(xs, IB, color=S[1], label='B: edge moved')
ax[1].axhline(1, color=INK2, lw=0.8, ls=':')
ax[1].axvline(1, color=INK2, lw=0.8, ls=':')
for xv, c in ((0.95598, S[0]), (0.87700, S[1]), (np.sqrt(2.5), INK2)):
    ax[1].plot([xv], [1], marker='o', ms=4, color=c)
ax[1].text(1.02, 0.12, r'$\ell=L$', color=INK2, fontsize=8)
ax[1].text(0.04, 1.06, r'$I=1$', color=INK2, fontsize=8)
ax[1].set_xlim(0, 1.7); ax[1].set_ylim(0, 2.2)
ax[1].set_xlabel(r'$\ell/L$'); ax[1].set_ylabel(r'$I$ at the stationary point')
ax[1].legend(loc='upper left', fontsize=7, bbox_to_anchor=(0.0, 0.92))
ax[1].set_title('(b) de Sitter space, D = 4', fontsize=9, color=INK, loc='left')
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(FIG, f'fig1_free_energy.{ext}'))
print('figure fig1_free_energy')
