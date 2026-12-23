"""Model 18: lysis clocked by parasite growth, with s_PM removed."""
import math

import numpy as np
import pytest

from haem_kinetics.components.fit_metrics import (
    information_criteria, residual_table, runs_test,
)
from haem_kinetics.models.helpers import garnie_pm_amount_scale
from haem_kinetics.models.model16 import Model16
from haem_kinetics.models.model17b import Model17b
from haem_kinetics.models.model18 import Model18

KW = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))


def _run(cls):
    m = cls()
    m.run(**KW)
    m.score_vs_experiment()
    return m


def _info(m):
    r = residual_table(
        m.concentrations, m.exp_data,
        species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                     'Hz': 'conc_hz'},
        free_haem_cols=['conc_fe3pp_aq', 'conc_fe3pp_lip'],
    )
    return information_criteria(r, m.N_FREE_PARAMS), r


def test_model18_uses_no_spm_anywhere():
    """The point of the rung: the blot is gone from both of its roles."""
    m = Model18()
    t = (30.0 - 16.0) * 60.0
    assert garnie_pm_amount_scale(t) != pytest.approx(1.0)   # the blot is not flat

    # enzyme term carries no schedule
    from haem_kinetics.models.model1 import Model1
    assert m._enzyme_conc('plm_2', t) == pytest.approx(
        Model1._enzyme_conc(m, 'plm_2', t))

    # release term is the growth law, not the blot
    t_ref = (Model18.LYSIS_ANCHOR_AGE_H - 16.0) * 60.0
    expected = m.const.k_htv_release * math.exp(
        m.UPTAKE_B_PER_MIN * (t - t_ref))
    assert m._k_release(t) == pytest.approx(expected, rel=1e-12)


def test_model18_clock_is_monotone_and_has_no_24h_dip():
    """s_PM dips 23 % at 24 h and puts a bump in predicted Hb. Growth does not."""
    m = Model18()
    ages = np.arange(18.0, 45.0, 0.5)
    k = np.array([m._k_release((a - 16.0) * 60.0) for a in ages])
    assert np.all(np.diff(k) > 0), 'growth clock must be strictly monotone'

    spm = np.array([garnie_pm_amount_scale((a - 16.0) * 60.0) for a in ages])
    assert np.min(np.diff(spm)) < 0, 'the blot does dip; that is the contrast'

    hb = _run(Model18).concentrations['conc_hb_assay']
    w = (hb.index >= 19) & (hb.index <= 45)
    assert np.all(np.diff(hb[w].to_numpy(float)) > -1e-3), 'Hb must not bump'


def test_model18_beats_the_ladder_at_equal_parameter_count():
    m18, m17b, m16 = _run(Model18), _run(Model17b), _run(Model16)
    i18, _ = _info(m18)
    i17b, _ = _info(m17b)
    i16, _ = _info(m16)

    assert Model18.N_FREE_PARAMS == Model17b.N_FREE_PARAMS
    assert i18['chi2'] < i17b['chi2'] < i16['chi2']
    assert i18['aicc'] < i17b['aicc'] < i16['aicc']
    assert i18['bic'] < i17b['bic']
    # and the gain is in Hb, which is what the clock drives
    assert (m18.fit_metrics['Hb']['chi2_red']
            < m17b.fit_metrics['Hb']['chi2_red']
            < m16.fit_metrics['Hb']['chi2_red'])


def test_model18_is_not_a_relabel_of_its_chassis():
    m18, m16 = _run(Model18), _run(Model16)
    for col, floor in (('conc_hb_assay', 0.5), ('conc_hz', 0.5)):
        d = float(np.max(np.abs(m18.concentrations[col]
                                - m16.concentrations[col])))
        assert d > floor, (col, d)

    # the two clocks differ in rise as well as in shape
    ages = np.array([20.0, 44.0])
    gc = [m18._k_release((a - 16.0) * 60.0) for a in ages]
    spm = [garnie_pm_amount_scale((a - 16.0) * 60.0) for a in ages]
    assert gc[1] / gc[0] > 3.5          # ~3.73x
    assert spm[1] / spm[0] < 2.6        # ~2.48x


def test_model18_residuals_are_not_systematic():
    _, r = _info(_run(Model18))
    for series in ('Hb', 'Hm', 'Hz'):
        sub = r[r['series'] == series].sort_values('age_h')['resid']
        assert runs_test(sub)['z'] > -1.96, (series, runs_test(sub))


def test_lumen_alone_cannot_hold_hb_because_digestion_is_zero_order():
    """Why the vesicle compartment stays, independent of Klemba.

    At the measured DV inventory haemoglobin is ~3 mM tetramer against Km of
    0.29-4.0 uM, so digestion runs at Vmax and dHb/dt = v_up - Vmax has no
    stable fixed point. Scanning digestive capacity must therefore show a
    knife-edge, never a saturating pool at the measured ~2 fg.
    """
    from haem_kinetics.components.constants import Constants
    from haem_kinetics.models.model1 import Model1

    c = Constants()
    conc_tetramer = (2.0 * 1e-15 / c.mw_fe) / 3e-15 / 4.0
    for enzyme, k in c.k_enzymes.items():
        assert conc_tetramer / k['Km'] > 500, (enzyme, conc_tetramer / k['Km'])

    def lumen_hb_at(scale):
        """Standing lumen Hb at 44 h, or None if the pool diverges.

        A diverging pool can defeat the integrator outright, which is itself
        evidence of no stable fixed point. Before 2026-12-23 this returned a
        number for scale=1e-3 only because run() did not check sol.success and
        silently scored a trajectory that stopped early; base._solve_ivp now
        raises instead, so divergence is reported as divergence.
        """
        class LumenOnly(Model16):
            def _k_release(self, t):
                return 1.0e3                      # bypass the vesicle
            def _enzyme_conc(self, enzyme, t):
                return scale * Model1._enzyme_conc(self, enzyme, t)
        m = LumenOnly()
        try:
            m.run(**KW)
        except RuntimeError:
            return None                           # diverged
        hb = m.concentrations['conc_hb_assay']
        return float(np.interp(44.0, hb.index.to_numpy(float),
                               hb.to_numpy(float)))

    swept = lumen_hb_at(1e-2)
    assert swept is not None and swept < 0.1          # swept clean
    # Runaway: either a pool far above the measured ~2 fg, or outright
    # divergence. Both say the same thing - nothing lands near 2 fg.
    runaway = lumen_hb_at(1e-3)
    assert runaway is None or runaway > 20.0, runaway


def test_model18_conserves_iron_and_stays_non_negative():
    from haem_kinetics.components.fit_metrics import SKIP_TOTAL

    m = _run(Model18)
    df = m.concentrations
    skip = {m.HOST_KEY, *SKIP_TOTAL}
    cols = [c for c in df.columns if c.startswith('conc_') and c not in skip]
    total = df[cols].sum(axis=1) + df[m.HOST_KEY]
    assert abs(total.max() - total.min()) < 1e-3
    assert abs(total.iloc[0] - m.const.total_fe_fg_cell) < 1e-3
    assert df[[c for c in df.columns if c.startswith('conc_')]].min().min() >= 0.0
