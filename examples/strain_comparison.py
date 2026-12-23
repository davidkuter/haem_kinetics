"""Where Dd2 and NF54 actually differ: species, shares and vacuole volume.

    python examples/strain_comparison.py   ->  examples/strain_comparison.png

Measured data only; no model is run. The aqueous lumen is the Garnie pHrodo
measurement, the crystal volume comes from haemozoin iron via the Pagola cell
(models/haemozoin.py), and the fractionation is each strain's own table.

The strains are on different age grids (Dd2 every 3 h, NF54 every 4 h), so
anything compared "at matched ages" is linearly interpolated onto a common
20-44 h grid.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from haem_kinetics.components.constants import Constants
from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.models.haemozoin import hz_volume_fl
from haem_kinetics.models.helpers import garnie_vol_dv_fl

OUT = os.path.join('examples', 'strain_comparison.png')
GRID = np.arange(20.0, 44.01, 1.0)

C_BLUE, C_ORANGE, C_AQUA, C_VIOLET, C_RED = (
    '#257de0', '#f47230', '#00b894', '#6a4ce2', '#ec4647')
INK, INK_2, GRIDC = '#191919', '#666666', '#d8d8d8'
SPECIES = (('Hb', C_BLUE), ('Hm', C_ORANGE), ('Hz', C_AQUA))


def _style(ax, ylabel, xlabel='Parasite age (h)'):
    ax.set_xlabel(xlabel, color=INK_2, fontsize=10)
    ax.set_ylabel(ylabel, color=INK_2, fontsize=10)
    ax.grid(True, color=GRIDC, linewidth=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(GRIDC)
    ax.tick_params(colors=INK_2, labelsize=9)


def load(strain, loader):
    exp = ExperimentalData()
    getattr(exp, loader)()
    d = exp.data
    ages = d.index.to_numpy(float)
    lumen = np.array([garnie_vol_dv_fl(float(a), strain) for a in ages])
    crystal = np.array([hz_volume_fl(float(v)) for v in d['Hz']])
    out = {k: d[k].to_numpy(float) for k in ('Hb', 'Hm', 'Hz')}
    out.update(age=ages, lumen=lumen, total=lumen + crystal)
    out['sum'] = out['Hb'] + out['Hm'] + out['Hz']
    # Quadrature SEM on the inventory, for the absolute-Fe panel.
    out['sum_sem'] = np.sqrt(sum(
        d[f'{k}:SEM'].to_numpy(float) ** 2 for k in ('Hb', 'Hm', 'Hz')))
    return out


def at(series, key):
    return np.interp(GRID, series['age'], series[key])


def main():
    dd2, nf54 = load('Dd2', 'no_drug_dd2'), load('NF54', 'no_drug_nf54')
    fig, axes = plt.subplots(1, 4, figsize=(19.0, 4.5))

    # (a) species share of each strain's own total Fe
    for name, s, ls in (('Dd2', dd2, '-'), ('NF54', nf54, '--')):
        for key, colour in SPECIES:
            axes[0].plot(s['age'], 100 * s[key] / s['sum'], color=colour,
                         ls=ls, lw=2.0, marker='o' if ls == '-' else 's',
                         ms=4, mfc='white', mew=1.4,
                         label=f'{key} {name}')
    axes[0].set_yscale('log')
    axes[0].set_title('Share of each strain\'s own total Fe', color=INK,
                      fontsize=11)
    axes[0].legend(frameon=False, fontsize=7.5, ncol=2, loc='center left')
    _style(axes[0], 'percent of total Fe (log)')

    # (b) percent difference at matched ages, species and volume together
    for key, colour in SPECIES:
        diff = 100 * (at(dd2, key) - at(nf54, key)) / at(nf54, key)
        axes[1].plot(GRID, diff, color=colour, lw=2.2, label=key)
    for key, colour, lab in ((('lumen'), C_VIOLET, 'aqueous lumen'),
                             (('total'), INK_2, 'total DV')):
        diff = 100 * (at(dd2, key) - at(nf54, key)) / at(nf54, key)
        axes[1].plot(GRID, diff, color=colour, lw=1.8, ls=':', label=lab)
    axes[1].axhline(0, color=INK, lw=1.0)
    axes[1].set_title('Dd2 relative to NF54, at matched ages', color=INK,
                      fontsize=11)
    axes[1].legend(frameon=False, fontsize=8.5, loc='upper right')
    _style(axes[1], 'percent difference from NF54')

    # (c) vacuole volume, the thing that differs most
    for name, s, colour in (('Dd2', dd2, C_AQUA), ('NF54', nf54, C_VIOLET)):
        axes[2].plot(s['age'], s['total'], color=colour, lw=2.4, marker='o',
                     ms=4.5, mfc='white', mew=1.6, label=f'{name} total DV')
        axes[2].plot(s['age'], s['lumen'], color=colour, lw=1.4, ls='--',
                     alpha=0.75, label=f'{name} aqueous lumen')
    axes[2].annotate('peaks 8 h apart', xy=(36, 3.6), fontsize=9, color=INK)
    axes[2].set_title('Vacuole volume: the largest strain difference',
                      color=INK, fontsize=11)
    axes[2].set_ylim(0, 4.6)
    axes[2].legend(frameon=False, fontsize=8.5, loc='upper left')
    _style(axes[2], 'volume (fL)')

    # (d) absolute total Fe per cell, with each strain's host budget
    for name, sdat, colour, budget in (
            ('Dd2', dd2, C_AQUA, Constants(strain='Dd2').total_fe_fg_cell),
            ('NF54', nf54, C_VIOLET, Constants(strain='NF54').total_fe_fg_cell)):
        axes[3].errorbar(sdat['age'], sdat['sum'], yerr=sdat['sum_sem'],
                         color=colour, lw=2.4, marker='o', ms=4.5,
                         mfc='white', mew=1.6, capsize=3, elinewidth=1.2,
                         label=f'{name} total Fe')
        axes[3].axhline(budget, color=colour, lw=1.2, ls=':', alpha=0.9)
        axes[3].annotate(f'{name} host budget {budget:.0f} fg',
                         xy=(43.8, budget), ha='right', va='bottom',
                         fontsize=7.5, color=colour)
    # Combrinck 2013 measured 58 +/- 2 fg at 32 h, implying ~97 fg of host haem
    axes[3].errorbar([32.0], [58.0], yerr=[2.0], color=C_RED, marker='D',
                     ms=5, mfc='white', mew=1.6, capsize=3, elinewidth=1.2,
                     linestyle='none', label='Combrinck 2013, 32 h')
    axes[3].set_title('Absolute Fe per cell against the host supply',
                      color=INK, fontsize=11)
    axes[3].legend(frameon=False, fontsize=8.5, loc='lower right')
    axes[3].set_ylim(0, 142)
    _style(axes[3], 'total DV Fe (fg/cell)')

    fig.suptitle('Dd2 against NF54: haemoglobin differs most, haemozoin '
                 'barely at all, and the vacuole most of all',
                 color=INK, fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT, dpi=160)
    plt.close(fig)

    print('Mean share of own total Fe, and the strain ratio')
    print(f'{"species":8s} {"Dd2 %":>8s} {"NF54 %":>8s} {"Dd2/NF54":>9s}')
    for key, _ in SPECIES:
        a = 100 * (dd2[key] / dd2['sum']).mean()
        b = 100 * (nf54[key] / nf54['sum']).mean()
        print(f'{key:8s} {a:8.2f} {b:8.2f} {a / b:9.2f}')

    print('\nTime shift that best aligns NF54 onto Dd2 (shape only)')
    fine = np.arange(22.0, 42.01, 0.5)
    for key in ('Hz', 'Hm', 'Hb', 'lumen', 'total'):
        ref = np.interp(fine, dd2['age'], dd2[key])
        best = None
        for shift in np.arange(0.0, 12.01, 0.25):
            other = np.interp(fine, nf54['age'] - shift, nf54[key])
            err = float(np.sum((ref / ref.mean() - other / other.mean()) ** 2))
            if best is None or err < best[0]:
                best = (err, float(shift))
        print(f'  {key:7s} {best[1]:5.2f} h')
    print(f'\nwritten to {OUT}')


if __name__ == '__main__':
    main()
