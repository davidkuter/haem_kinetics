"""Model 19: lysis clocked by parasite surface area rather than mass."""
import math

import numpy as np
import pytest

from haem_kinetics.components.fit_metrics import (
    SKIP_TOTAL, information_criteria, residual_table, runs_test,
)
from haem_kinetics.models.model18 import Model18
from haem_kinetics.models.model19 import Model19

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
        free_haem_cols=['conc_fe3pp_aq', 'conc_fe3pp_lip'])
    return information_criteria(r, m.N_FREE_PARAMS), r


def test_exponent_is_geometric_not_fitted():
    """2/3 is the surface-to-volume relation, and costs no parameter."""
    assert Model19.LYSIS_AREA_EXPONENT == pytest.approx(2.0 / 3.0)
    assert Model19.N_FREE_PARAMS == Model18.N_FREE_PARAMS

    m = Model19()
    t = (30.0 - 16.0) * 60.0
    t_ref = (Model19.LYSIS_ANCHOR_AGE_H - 16.0) * 60.0
    assert m._k_release(t) == pytest.approx(
        m.const.k_htv_release
        * math.exp(2.0 / 3.0 * m.UPTAKE_B_PER_MIN * (t - t_ref)), rel=1e-12)


def test_clock_rise_matches_what_the_standing_pool_requires():
    """Hb_ss = v_up/k, so the clock must rise by (delivery rise)/(Hb rise)."""
    from haem_kinetics.components.experimental_data import ExperimentalData

    exp = ExperimentalData(); exp.no_drug_dd2()
    hb = exp.data['Hb'].to_numpy(float)
    m = Model19()
    span = (44 - 20) * 60.0

    # Both numbers moved when transport was reweighted on 2026-12-23 (they are
    # functions of B), and the agreement got markedly BETTER: the geometric 2/3
    # clock now lands within 0.2% of what the standing pool requires, against
    # 2.41 vs 2.30 (4.8%) under the old log-unweighted B. Nothing was tuned to
    # achieve that - see docs/transport_calibration.md.
    required = math.exp(m.UPTAKE_B_PER_MIN * span) / (hb[-1] / hb[0])
    assert required == pytest.approx(2.658, abs=0.05)

    k20 = m._k_release((20 - 16) * 60.0)
    k44 = m._k_release((44 - 16) * 60.0)
    assert k44 / k20 == pytest.approx(2.653, abs=0.05)
    assert abs(k44 / k20 - required) / required < 0.01
    # closer to the requirement than Model 18's volume scaling (4.32x)
    m18 = Model18()
    rise18 = (m18._k_release((44 - 16) * 60.0)
              / m18._k_release((20 - 16) * 60.0))
    assert abs(k44 / k20 - required) < abs(rise18 - required)


def test_model19_beats_model18_at_equal_parameter_count():
    m19, m18 = _run(Model19), _run(Model18)
    i19, _ = _info(m19)
    i18, _ = _info(m18)
    assert i19['chi2'] < i18['chi2']
    assert i19['aicc'] < i18['aicc']
    assert i19['bic'] < i18['bic']
    # the gain is in Hb, which is what the clock sets
    assert (m19.fit_metrics['Hb']['chi2_red']
            < m18.fit_metrics['Hb']['chi2_red'])


def test_model19_hb_rises_instead_of_sitting_flat():
    """Model 18's Hb_ss is constant by construction; Model 19's is not."""
    m19, m18 = _run(Model19), _run(Model18)

    def span(model):
        hb = model.concentrations['conc_hb_assay']
        age = hb.index.to_numpy(float)
        y = hb.to_numpy(float)
        return float(np.interp(44.0, age, y) - np.interp(20.0, age, y))

    assert span(m18) < 0.1, 'Model 18 is flat by construction'
    assert span(m19) > 0.6, 'Model 19 must rise'
    # observed rise is 1.976 - 1.215 = 0.761 fg
    assert abs(span(m19) - 0.761) < 0.25
    assert abs(m19.fit_metrics['Hb']['mean_signed_error']) < 0.15


def test_model19_is_not_a_relabel_and_residuals_are_not_systematic():
    m19, m18 = _run(Model19), _run(Model18)
    for col in ('conc_hb_assay', 'conc_hz'):
        d = float(np.max(np.abs(m19.concentrations[col]
                                - m18.concentrations[col])))
        assert d > 0.3, (col, d)

    _, r = _info(m19)
    for series in ('Hb', 'Hm', 'Hz'):
        sub = r[r['series'] == series].sort_values('age_h')['resid']
        assert runs_test(sub)['z'] > -1.96, (series, runs_test(sub))


def test_model19_implied_half_life_respects_the_klemba_bound():
    """Klemba's t1/2 < 20 min is an upper bound in mature trophozoites."""
    m = Model19()
    half = {age: math.log(2) / m._k_release((age - 16) * 60.0)
            for age in (20, 26, 32, 38, 44)}
    assert half[38] == pytest.approx(20.0, abs=0.2)   # anchored there
    assert half[44] < 20.0                            # under it when mature
    assert half[20] > half[44]                        # monotone speed-up
    assert all(5.0 < v < 60.0 for v in half.values())


def test_model19_conserves_iron_and_stays_non_negative():
    m = _run(Model19)
    df = m.concentrations
    skip = {m.HOST_KEY, *SKIP_TOTAL}
    cols = [c for c in df.columns if c.startswith('conc_') and c not in skip]
    total = df[cols].sum(axis=1) + df[m.HOST_KEY]
    assert abs(total.max() - total.min()) < 1e-3
    assert abs(total.iloc[0] - m.const.total_fe_fg_cell) < 1e-3
    assert df[[c for c in df.columns if c.startswith('conc_')]].min().min() >= 0.0


# --- per-strain lytic capacity (added when NF54's anchor was properly fitted) ---

def test_capacity_form_is_identical_to_an_anchor_shift():
    """LYSIS_CAPACITY_REL is a reparameterisation, not a new degree of freedom.

    NF54's fitted capacity of 6.7727 on the shared 38 h anchor is exactly some
    NEGATIVE anchor age. The capacity form is used because a negative age is
    not a time any parasite experiences, while a capacity ratio is a physical
    (if unmeasured) quantity.

    The equivalent age is derived from B rather than hard-coded, because it
    moves whenever delivery is recalibrated: it was -9.0 h under the old
    log-unweighted B and is -6.75 h under the SEM-weighted B adopted
    2026-12-23. What must hold in either case is that it is negative, which is
    the whole argument for preferring the capacity parameterisation.
    """
    import math

    from haem_kinetics.models.nf54 import NF54_LYSIS_CAPACITY_REL, as_nf54

    nf54 = as_nf54(Model19)
    equivalent_age = (
        Model19.LYSIS_ANCHOR_AGE_H
        - math.log(NF54_LYSIS_CAPACITY_REL)
        / ((2.0 / 3.0) * nf54.UPTAKE_B_PER_MIN * 60.0)
    )
    assert equivalent_age < 0.0, equivalent_age
    assert equivalent_age == pytest.approx(-6.75, abs=0.05)

    rel = math.exp((2.0 / 3.0) * nf54.UPTAKE_B_PER_MIN
                   * (Model19.LYSIS_ANCHOR_AGE_H - equivalent_age) * 60.0)
    assert NF54_LYSIS_CAPACITY_REL == pytest.approx(rel, rel=1e-4)

    shifted = type('X', (nf54,), {'LYSIS_CAPACITY_REL': 1.0,
                                  'LYSIS_ANCHOR_AGE_H': equivalent_age})
    a, b = nf54(), shifted()
    for age in (20, 32, 44):
        t = (age - 16) * 60
        # 1e-4: NF54_LYSIS_CAPACITY_REL is stored rounded to 5 s.f.
        assert a._k_release(t) == pytest.approx(b._k_release(t), rel=1e-4)


def test_dd2_is_unchanged_by_the_capacity_parameter():
    """Dd2 keeps REL = 1.0, so its clock is bit-identical to before."""
    assert Model19.LYSIS_CAPACITY_REL == 1.0


def test_fits_both_strains():
    """The binding requirement, met by one law and one per-strain constant."""
    from haem_kinetics.components.fit_metrics import (
        information_criteria, residual_table,
    )
    from haem_kinetics.models.nf54 import as_nf54

    def chi2(cls):
        m = cls()
        m.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
              t_eval=range(0, 1700, 20), plot=None)
        m.score_vs_experiment()
        r = residual_table(
            m.concentrations, m.exp_data,
            species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                         'Hz': 'conc_hz'},
            free_haem_cols=['conc_fe3pp_aq', 'conc_fe3pp_lip'])
        return information_criteria(r, m.N_FREE_PARAMS)['chi2']

    d, n = chi2(Model19), chi2(as_nf54(Model19))
    assert d < 25.0, d
    assert n < 130.0, n
    # and better jointly than the withdrawn Model 20 (R9) managed at 219
    assert d + n < 180.0, (d, n)
