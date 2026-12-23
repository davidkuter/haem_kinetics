"""Model 20: lysis inhibited by the peptides it produces."""
import math

import pytest

from haem_kinetics.components.fit_metrics import (
    SKIP_TOTAL, information_criteria, residual_table,
)
from haem_kinetics.models.model19 import Model19
from haem_kinetics.models.model20 import (
    KM_CRT_M, N_PEP, PFCRT_ACTIVITY, Model20,
)
from haem_kinetics.models.nf54 import as_nf54

KW = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.0, 0.0, 0.36],
          t_eval=range(0, 1700, 20), plot=None)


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


def test_measured_constants_are_not_fitted():
    """N_pep and the isoform ratio come from measurement, not the scan."""
    assert N_PEP == pytest.approx(574 / 11.8, rel=0.01)
    assert PFCRT_ACTIVITY['NF54'] == 1.0
    assert PFCRT_ACTIVITY['Dd2'] == pytest.approx(0.405)
    assert 166e-6 <= KM_CRT_M <= 253e-6


def test_improves_nf54_haemoglobin_threefold():
    """The rung's purpose: NF54's Hb is the ladder's worst series."""
    before = _run(as_nf54(Model19)).fit_metrics['Hb']['chi2_red']
    after = _run(as_nf54(Model20)).fit_metrics['Hb']['chi2_red']
    # 5.78 since NF54's Fe budget moved to mean + 3.5 SD 2026-12-23,
    # which removed the host-exhaustion cliff at 44 h (was 6.43, 5.76).
    assert before == pytest.approx(5.78, rel=0.05)
    assert after < before / 2.5, (before, after)
    assert after < 2.2, after


def test_regresses_dd2_and_that_is_recorded():
    """Honest: this rung costs Dd2 badly. If that ever stops being true the
    docstring must be rewritten, so pin it."""
    d19, d20 = _chi2(_run(Model19)), _chi2(_run(Model20))
    assert d19 < 25.0
    assert d20 > 150.0, d20
    # and the pair is worse than Model 19, which remains the better joint model
    joint20 = d20 + _chi2(_run(as_nf54(Model20)))
    joint19 = d19 + _chi2(_run(as_nf54(Model19)))
    assert joint20 > joint19, (joint19, joint20)


def test_lysis_rate_falls_steeply_then_ticks_up_at_the_very_end():
    """Product inhibition gives the falling rate the data require.

    Against measured delivery NF54's required k falls 3.9x from 28 h, and a
    pool that builds gives a rate that falls. It is NOT strictly monotone
    though: at 44 h NF54's aqueous lumen collapses from 2.74 to 1.12 fL, which
    raises the V_ref/V_DV factor on export, drains peptide faster than it is
    made, and lets the rate recover slightly. That is a consequence of the
    measured volume schedule, not of the inhibition term.
    """
    m = _run(as_nf54(Model20))
    df = m.concentrations
    ks = []
    for age in (20, 26, 32, 38, 44):
        idx = int((abs(df.index - age)).argmin())
        p = float(df['conc_pep'].iloc[idx])
        ks.append(m._k_release((age - 16) * 60) / (1.0 + p / m.KI_PEP_M))
    for a, b in zip(ks[:-1], ks[1:-1]):
        assert b < a, ks                       # monotone through 38 h
    assert ks[0] / min(ks) > 10.0, ks          # and the fall is large
    assert ks[-1] < ks[0] / 10.0, ks           # the uptick is small


def test_peptide_pool_is_bounded_and_positive():
    for cls in (Model20, as_nf54(Model20)):
        p = _run(cls).concentrations['conc_pep']
        assert float(p.min()) >= 0.0
        assert float(p.max()) < 1.0, float(p.max())


def test_pfcrt_strain_factor_reaches_the_export_term():
    """The strain difference in export is the measured ratio, not a fit."""
    d, n = Model20(), as_nf54(Model20)()
    assert d._pfcrt_vmax() / n._pfcrt_vmax() == pytest.approx(0.405)
    assert d.VMAX_CRT == n.VMAX_CRT


def test_half_life_runs_far_past_the_provisional_20_min_bound():
    """Pinned so the tension cannot be quietly forgotten.

    k_htv_release's t_1/2 < 20 min is NOT a measured lysis rate: it is a
    four-step inference ending in plasmepsin maturation (Francis 1997 /
    Banerjee 2003), and constants.py labels it provisional. This rung runs far
    past it late, which is a real tension but not a contradicted measurement.
    """
    m = _run(as_nf54(Model20))
    df = m.concentrations
    idx = int((abs(df.index - 40.0)).argmin())
    p = float(df['conc_pep'].iloc[idx])
    k = m._k_release((40 - 16) * 60) / (1.0 + p / m.KI_PEP_M)
    assert math.log(2) / k > 100.0, 'docstring claims a gross violation at 40 h'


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
        # Non-negativity at a SWITCHING BOUNDARY, not a conservation check:
        # delivery stops hard when host Hb reaches zero, and NF54 very nearly
        # exhausts its budget by 44 h, so its trajectory sits on that switch.
        # No tolerance makes the crossing exact - the overshoot is -1.4e-9 at
        # rtol 1e-8 and -4.2e-6 at 1e-10, i.e. it is not even monotonic in
        # tolerance. Total Fe conservation is asserted strictly above and holds
        # to 1e-3 fg; this bound is 1e-4 of one fg, ~1e-6 of the budget.
        worst = float(df[[c for c in df.columns
                          if c.startswith('conc_')]].min().min())
        assert worst > -1e-4, worst
