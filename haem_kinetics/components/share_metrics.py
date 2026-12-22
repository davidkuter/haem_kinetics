"""Score a model on each fraction's SHARE of DV iron, not on fg/cell.

Why this exists
---------------
`docs/garnie_fractionation.md` records that Garnie's percentages are sound
while the absolute fg/cell over-reads at late timepoints, and
`nf54.as_nf54` notes NF54's measured total reaches 95.8 % of the physical
ceiling. That raised an obvious hypothesis: NF54's residuals are an artefact
of the absolute scale, and would collapse if the ladder were scored on shares,
in which any overall scale factor cancels.

**The hypothesis is false, and this module is the test that refuted it.** On
shares NF54 scores *worse* (322.4 against 108.6 on fg/cell), because the
haemozoin share error becomes significant - the model routes too much iron to
crystal and too little to haemoglobin and free haem. See
`docs/unifying_both_strains.md`.

Method
------
Shares are formed **per replicate** before averaging, not from the pooled
means. The three fractions are measured on the same replicate, so their errors
are correlated; dividing replicate-wise propagates that exactly, where
combining pooled means and SEMs would not. Replicate alignment across the
three series is checked and asserted.
"""
from typing import Dict, Mapping, Tuple

import numpy as np

from haem_kinetics.components.garnie_source import (
    DD2_BLOCKS, DD2_FILE, NF54_BLOCKS, NF54_FILE, _pool_replicates, _workbook,
)

#: Ages that cannot be scored, matching garnie_source.UNSCOREABLE_AGES.
UNSCOREABLE_AGES = (47.0,)

_SOURCES = {
    'Dd2': (DD2_FILE, DD2_BLOCKS),
    'NF54': (NF54_FILE, NF54_BLOCKS),
}

SERIES = ('Hb', 'Hm', 'Hz')


def share_targets(strain: str) -> Dict[float, Dict[str, Tuple[float, float]]]:
    """Per-age share targets as {age: {series: (mean %, SEM %)}}.

    Raises if the three series are not replicate-aligned at some age, since
    the per-replicate division would then pair unrelated measurements.
    """
    filename, blocks = _SOURCES[strain]
    pooled = _pool_replicates(_workbook(filename), blocks)

    targets: Dict[float, Dict[str, Tuple[float, float]]] = {}
    for age in sorted(pooled['Hb']):
        if age in UNSCOREABLE_AGES:
            continue
        cols = {s: np.asarray(pooled[s][age], dtype=float) for s in SERIES}
        counts = {s: len(v) for s, v in cols.items()}
        if len(set(counts.values())) != 1:
            raise ValueError(
                f'{strain} age {age}: series not replicate-aligned {counts}')
        total = sum(cols.values())
        if np.any(total <= 0.0):
            raise ValueError(f'{strain} age {age}: non-positive replicate total')
        entry = {}
        for s in SERIES:
            share = cols[s] / total * 100.0
            n = len(share)
            entry[s] = (float(share.mean()),
                        float(share.std(ddof=1) / np.sqrt(n)))
        targets[float(age)] = entry
    return targets


def model_shares(concentrations, age: float) -> Dict[str, float]:
    """The model's Hb/Hm/Hz shares (%) of its own DV total at `age`."""
    df = concentrations
    idx = int(np.argmin(np.abs(np.asarray(df.index, dtype=float) - age)))
    hb = float(df['conc_hb_assay'].iloc[idx])
    hm = float(df['conc_fe3pp_aq'].iloc[idx] + df['conc_fe3pp_lip'].iloc[idx])
    hz = float(df['conc_hz'].iloc[idx])
    total = hb + hm + hz
    if total <= 0.0:
        raise ValueError(f'model DV total is non-positive at age {age}')
    return {'Hb': hb / total * 100.0, 'Hm': hm / total * 100.0,
            'Hz': hz / total * 100.0}


def share_chi2(concentrations, strain: str,
               targets: Mapping = None) -> Dict[str, object]:
    """chi2 of the model's shares against the measured shares.

    Returns per-series chi2 and chi2_red plus the total and the point count.
    """
    targets = share_targets(strain) if targets is None else targets
    acc = {s: 0.0 for s in SERIES}
    n_ages = 0
    for age, obs in targets.items():
        mod = model_shares(concentrations, age)
        for s in SERIES:
            mean, sem = obs[s]
            if sem <= 0.0:
                continue
            acc[s] += ((mod[s] - mean) / sem) ** 2
        n_ages += 1
    out: Dict[str, object] = {
        s: {'chi2': acc[s], 'chi2_red': acc[s] / n_ages} for s in SERIES}
    out['chi2'] = sum(acc.values())
    out['n_points'] = n_ages * len(SERIES)
    out['n_ages'] = n_ages
    return out
