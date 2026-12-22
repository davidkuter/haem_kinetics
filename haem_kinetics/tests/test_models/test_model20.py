"""Model 20: one shared lysis law, set by each strain's measured vacuole."""
import math

import numpy as np
import pytest

from haem_kinetics.components.fit_metrics import (
    SKIP_TOTAL, information_criteria, residual_table,
)
from haem_kinetics.models.helpers import GARNIE_VOLUME_FITS, garnie_vol_dv_fl
from haem_kinetics.models.model19 import Model19
from haem_kinetics.models.model20 import Model20
from haem_kinetics.models.nf54 import as_nf54

KW = dict(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))


def _run(cls):
    m = cls()
    m.run(**KW)
    m.score_vs_experiment()
    return m


def _chi2(m):
    r = residual_table(
        m.concentrations, m.exp_data,
        species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                     'Hz': 'conc_hz'},
        free_haem_cols=['conc_fe3pp_aq', 'conc_fe3pp_lip'])
    return information_criteria(r, m.N_FREE_PARAMS)['chi2']


def test_one_law_gives_two_different_clocks():
    """The rung's actual content: measured volumes differ, so the clocks do.

    Note this is NOT the 'the clock reverses between strains' story an earlier
    docstring told. That came from inverting Hb's quasi-steady state, which
    does not hold here - the clock moves by more than an order of magnitude
    across the window, so Hb is a transient. Both shipped clocks fall. What
    the rung provides is two different clock SHAPES from one law.
    """
    assert garnie_vol_dv_fl(44.0, 'Dd2') < garnie_vol_dv_fl(20.0, 'Dd2')
    assert garnie_vol_dv_fl(44.0, 'NF54') > garnie_vol_dv_fl(20.0, 'NF54')

    m_d, m_n = Model20(), as_nf54(Model20)()
    kd = [m_d._k_release((a - 16) * 60) for a in (20, 32, 44)]
    kn = [m_n._k_release((a - 16) * 60) for a in (20, 32, 44)]

    # same law, materially different trajectories
    assert kd[0] / kd[2] == pytest.approx(5.3, rel=0.2)
    assert kn[0] / kn[2] == pytest.approx(19.5, rel=0.2)
    assert kn[0] > kd[0] * 3, 'NF54 starts far faster, from its smaller lumen'
    # and both are monotone non-increasing, which the envelope guarantees
    assert kd[0] >= kd[1] >= kd[2]
    assert kn[0] >= kn[1] >= kn[2]


def test_no_strain_specific_lysis_parameter():
    """The strain difference comes from measured volumes, not a fitted rate."""
    assert (as_nf54(Model20).LYSIS_VOLUME_REF_FL
            == Model20.LYSIS_VOLUME_REF_FL)
    assert Model20.N_FREE_PARAMS == Model19.N_FREE_PARAMS


def test_envelope_is_bounded_and_needs_no_parameter():
    """Running maximum: equal to V_DV while filling, flat after the peak."""
    m = Model20()
    peak = GARNIE_VOLUME_FITS['Dd2'][3]
    for age in (20.0, 26.0, peak):
        t = (age - 16.0) * 60.0
        assert m._vol_envelope_fl(t) == pytest.approx(
            garnie_vol_dv_fl(age, 'Dd2'))
    plateau = m._vol_envelope_fl((peak - 16.0) * 60.0)
    for age in (36.0, 40.0, 44.0):
        assert m._vol_envelope_fl((age - 16.0) * 60.0) == pytest.approx(plateau)
    # and it tames the raw lumen's late spike
    t44 = (44.0 - 16.0) * 60.0
    assert m._vol_envelope_fl(t44) > m._vol_dv(t44) * 1e15 * 10


def test_fits_both_strains_far_better_jointly():
    """The binding requirement: one model, decent fits to both."""
    d19, n19 = _chi2(_run(Model19)), _chi2(_run(
        type('X', (as_nf54(Model19),), {'LYSIS_ANCHOR_AGE_H': 26.0})))
    d20, n20 = _chi2(_run(Model20)), _chi2(_run(as_nf54(Model20)))

    assert (d19 + n19) / (d20 + n20) > 10.0, (d19 + n19, d20 + n20)
    # NF54 goes from unfittable to comparable with Dd2
    assert n20 < n19 / 20.0
    assert 0.3 < d20 / n20 < 3.0, 'the two strains should now be comparable'


def test_dd2_haemoglobin_is_the_standing_cost():
    """Recorded, not hidden: sharing the law costs Dd2's Hb."""
    m20, m19 = _run(Model20), _run(Model19)
    assert m20.fit_metrics['Hb']['chi2_red'] > 5.0
    assert m19.fit_metrics['Hb']['chi2_red'] < 1.0
    # NF54's is the one that improved
    n20 = _run(as_nf54(Model20))
    assert n20.fit_metrics['Hb']['chi2_red'] < 10.0


def test_conserves_iron_on_both_strains():
    for cls in (Model20, as_nf54(Model20)):
        m = _run(cls)
        df = m.concentrations
        skip = {m.HOST_KEY, *SKIP_TOTAL}
        cols = [c for c in df.columns
                if c.startswith('conc_') and c not in skip]
        total = df[cols].sum(axis=1) + df[m.HOST_KEY]
        assert abs(float(total.iloc[0]) - m.const.total_fe_fg_cell) < 1e-3
        assert float(total.max() - total.min()) < 1e-2
        assert df[[c for c in df.columns
                   if c.startswith('conc_')]].min().min() >= 0.0


def test_half_lives_stay_physical():
    """Lysis must not run away as the lumen vanishes - the envelope's job."""
    for cls, strain in ((Model20, 'Dd2'), (as_nf54(Model20), 'NF54')):
        m = cls()
        for age in (20, 26, 32, 38, 44):
            half = math.log(2) / m._k_release((age - 16) * 60)
            assert 0.3 < half < 60.0, (strain, age, half)
