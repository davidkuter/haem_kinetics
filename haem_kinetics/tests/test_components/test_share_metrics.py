"""Share-based scoring, and the hypothesis it refuted."""
import numpy as np
import pytest

from haem_kinetics.components.share_metrics import (
    SERIES, share_chi2, share_targets,
)
from haem_kinetics.models.model19 import Model19
from haem_kinetics.models.nf54 import as_nf54

KW = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
          t_eval=range(0, 1700, 20), plot=None)


def _run(cls):
    m = cls()
    m.run(**KW)
    m.score_vs_experiment()
    return m


@pytest.mark.parametrize('strain', ['Dd2', 'NF54'])
def test_shares_sum_to_one_hundred(strain):
    for age, obs in share_targets(strain).items():
        total = sum(obs[s][0] for s in SERIES)
        assert total == pytest.approx(100.0, abs=1e-6), (age, total)


@pytest.mark.parametrize('strain', ['Dd2', 'NF54'])
def test_every_target_has_a_positive_error(strain):
    for age, obs in share_targets(strain).items():
        for s in SERIES:
            assert obs[s][1] > 0.0, (age, s)


def test_47h_is_excluded():
    assert 47.0 not in share_targets('Dd2')


def test_nf54_holds_a_constant_haemoglobin_share():
    """The measured fact the model has to explain.

    NF54's Hb share does not decay across the window - it is ~1 % at every
    age. Dd2's falls by more than half over the same span.
    """
    nf = share_targets('NF54')
    shares = [nf[a]['Hb'][0] for a in sorted(nf)]
    assert min(shares) > 0.6 and max(shares) < 1.4, shares
    assert shares[-1] > shares[0], shares          # flat-to-rising, not decaying

    dd = share_targets('Dd2')
    dshares = [dd[a]['Hb'][0] for a in sorted(dd)]
    assert dshares[-1] < dshares[0] / 2.0, dshares  # Dd2 genuinely decays


def test_share_scoring_refutes_the_absolute_overread_hypothesis():
    """If NF54's error were an absolute-scale artefact it would cancel here.

    Any overall scale factor divides out of a share, so scoring on shares
    removes the late fg/cell over-read that garnie_fractionation.md warns
    about. NF54 does not improve - it gets worse - so the over-read does not
    explain its residuals.
    """
    nf = share_chi2(_run(as_nf54(Model19)).concentrations, 'NF54')
    assert nf['chi2'] > 200.0, nf['chi2']
    # and the crystal share is a major part of it, not a rounding detail
    assert nf['Hz']['chi2_red'] > 5.0, nf['Hz']


def test_dd2_fits_on_shares_too():
    """Dd2 is not carried by the absolute normalisation either."""
    dd = share_chi2(_run(Model19).concentrations, 'Dd2')
    assert dd['chi2'] < 60.0, dd['chi2']
    for s in ('Hm', 'Hz'):
        assert dd[s]['chi2_red'] < 2.0, (s, dd[s])


def test_slower_crystallisation_fixes_nf54_shares_but_not_its_haemoglobin():
    """The same k_hz x 0.8 found on fg/cell also fixes the shares.

    Robust across two independent scoring bases, which is why it is recorded
    as a real discrepancy rather than a fitting artefact. It leaves Hb
    untouched, because Hb is upstream of crystallisation.
    """
    base = _run(as_nf54(Model19))
    slow = as_nf54(Model19)()
    slow.const.k_hz = slow.const.k_hz * 0.8
    slow.run(**KW)
    slow.score_vs_experiment()

    a = share_chi2(base.concentrations, 'NF54')
    b = share_chi2(slow.concentrations, 'NF54')
    assert b['chi2'] < a['chi2'] / 3.0, (a['chi2'], b['chi2'])
    assert b['Hm']['chi2_red'] < 3.0, b['Hm']
    assert b['Hz']['chi2_red'] < 3.0, b['Hz']
    # Hb is unmoved: crystallisation is downstream of the standing pool
    assert b['Hb']['chi2_red'] == pytest.approx(a['Hb']['chi2_red'], rel=0.05)
