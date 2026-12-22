"""Compare the digestive vacuole's composition over time in Dd2 and NF54.

    python examples/dv_volume.py        ->  examples/dv_volume.png

The aqueous lumen is the Garnie pHrodo measurement, which explicitly excludes
haemozoin. The crystal volume is computed from the measured haemozoin iron via
Pagola's beta-haematin cell (models/haemozoin.py, 7.6337e-3 fL per fg Fe, no
free parameter). Their sum is the volume the DV membrane encloses.

Everything plotted is measured or derived from measurement; no model is run.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.models.haemozoin import hz_volume_fl
from haem_kinetics.models.helpers import garnie_vol_dv_fl

OUT = os.path.join('examples', 'dv_volume.png')

# dataviz reference palette, categorical slots in fixed order
C_BLUE, C_ORANGE, C_AQUA, C_VIOLET = '#257de0', '#f47230', '#00b894', '#6a4ce2'
INK, INK_2, GRID = '#191919', '#666666', '#d8d8d8'


def _style(ax, ylabel='DV volume (fL)'):
    ax.set_xlabel('Parasite age (h)', color=INK_2, fontsize=10)
    ax.set_ylabel(ylabel, color=INK_2, fontsize=10)
    ax.grid(True, color=GRID, linewidth=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=INK_2, labelsize=9)


def strain_volumes(strain, loader):
    """Measured ages, aqueous lumen, crystal volume and their sum (fL)."""
    exp = ExperimentalData()
    getattr(exp, loader)()
    ages = exp.data.index.to_numpy(float)
    lumen = np.array([garnie_vol_dv_fl(float(a), strain) for a in ages])
    crystal = np.array([hz_volume_fl(float(v)) for v in exp.data['Hz']])
    return ages, lumen, crystal


def main():
    dd2 = strain_volumes('Dd2', 'no_drug_dd2')
    nf54 = strain_volumes('NF54', 'no_drug_nf54')

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))

    # (a), (b): composition per strain
    for ax, (name, (ages, lumen, crystal)) in zip(
            axes, (('Dd2', dd2), ('NF54', nf54))):
        ax.fill_between(ages, 0, lumen, color=C_BLUE, alpha=0.85,
                        label='aqueous lumen (pHrodo)')
        ax.fill_between(ages, lumen, lumen + crystal, color=C_ORANGE,
                        alpha=0.85, label='haemozoin crystal (from Fe)')
        ax.plot(ages, lumen + crystal, color=INK, lw=2.0,
                label='total, membrane-enclosed')
        # label only the ends, and push them clear of the legend
        for a, l, c, off, ha in ((ages[0], lumen[0], crystal[0], (4, -14), 'left'),
                                 (ages[-1], lumen[-1], crystal[-1], (-4, 8), 'right')):
            ax.annotate(f'{100 * c / (l + c):.0f}% haemozoin', xy=(a, l + c),
                        xytext=off, textcoords='offset points',
                        ha=ha, fontsize=8.5, color=INK)
        ax.set_title(f'{name}: what fills the vacuole', color=INK, fontsize=11)
        ax.set_ylim(0, 4.9)
        ax.legend(frameon=False, fontsize=8.5, loc='upper left')
        _style(ax)

    # (c): the two strains side by side
    for name, (ages, lumen, crystal), colour, ls in (
            ('Dd2', dd2, C_AQUA, '-'), ('NF54', nf54, C_VIOLET, '-')):
        axes[2].plot(ages, lumen + crystal, color=colour, lw=2.4, ls=ls,
                     marker='o', ms=4.5, mfc='white', mew=1.6,
                     label=f'{name} total DV')
        axes[2].plot(ages, lumen, color=colour, lw=1.4, ls='--', alpha=0.75,
                     label=f'{name} lumen only')
    axes[2].set_title('Total DV vs aqueous lumen alone', color=INK,
                      fontsize=11)
    axes[2].set_ylim(0, 4.9)
    axes[2].legend(frameon=False, fontsize=8.5, loc='upper left')
    _style(axes[2])

    fig.suptitle('Digestive vacuole composition: measured aqueous lumen plus '
                 'crystal volume derived from haemozoin iron',
                 color=INK, fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT, dpi=160)
    plt.close(fig)

    print(f'{"strain":6s} {"age":>4s} {"lumen":>7s} {"crystal":>8s} '
          f'{"total":>7s} {"Hz share":>9s}')
    for name, (ages, lumen, crystal) in (('Dd2', dd2), ('NF54', nf54)):
        for a, l, c in zip(ages, lumen, crystal):
            print(f'{name:6s} {a:4.0f} {l:7.3f} {c:8.3f} {l + c:7.3f} '
                  f'{100 * c / (l + c):8.1f} %')
    for name, (ages, lumen, crystal) in (('Dd2', dd2), ('NF54', nf54)):
        total = lumen + crystal
        print(f'\n{name}: lumen falls {lumen.max() / lumen[-1]:.1f}x from its '
              f'peak to 44 h, total DV only {total.max() / total[-1]:.1f}x')
    # how far apart are the two trajectories in time?
    grid = np.arange(20.0, 44.01, 0.25)
    d_tot = np.interp(grid, dd2[0], dd2[1] + dd2[2])
    best = None
    for shift in np.arange(0.0, 12.01, 0.25):
        n_tot = np.interp(grid, nf54[0] - shift, nf54[1] + nf54[2])
        err = float(np.sum((d_tot - n_tot) ** 2))
        if best is None or err < best[0]:
            best = (err, float(shift))
    print(f'\nNF54 total DV matches Dd2 best when shifted '
          f'{best[1]:.2f} h earlier (least squares over 20-44 h)')
    print(f'  Dd2  peaks {dd2[0][np.argmax(dd2[1] + dd2[2])]:.0f} h at '
          f'{(dd2[1] + dd2[2]).max():.2f} fL')
    print(f'  NF54 peaks {nf54[0][np.argmax(nf54[1] + nf54[2])]:.0f} h at '
          f'{(nf54[1] + nf54[2]).max():.2f} fL')
    print(f'\nwritten to {OUT}')


if __name__ == '__main__':
    main()
