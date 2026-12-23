"""Model 22: the DV lipid fraction measured per strain, not shared."""
import math

import numpy as np
import pytest
from scipy.optimize import brentq

from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.components.fit_metrics import (
    information_criteria,
    residual_table,
)
from haem_kinetics.models.helpers import lipid_over_aq_ratio, variable_dv_volume_L
from haem_kinetics.models.model21 import Model21
from haem_kinetics.models.model22 import Model22
from haem_kinetics.models.nf54 import as_nf54

KW = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))


def _run(cls):
    m = cls()
    m.run(plot=None, **KW)
    m.score_vs_experiment()
    return m


def _chi2(m):
    cols = m._scoring_free_haem_cols() or ['conc_fe3pp_aq', 'conc_fe3pp_lip']
    r = residual_table(
        m.concentrations, m.exp_data,
        species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                     'Hz': 'conc_hz'},
        free_haem_cols=cols)
    return information_criteria(r, m.N_FREE_PARAMS)['chi2']


def _recovered_flip(strain):
    """Lipid fraction implied by the measurement at each age, plus its error.

    Free haem is a pure flux pool, so tau = Hm/delivery = (1 + k_eff)/k_hz,
    and k_eff inverts to the lipid fraction. No model is integrated.
    """
    m = (Model22 if strain == 'Dd2' else as_nf54(Model22))()
    A, B = m.UPTAKE_A_FG, m.UPTAKE_B_PER_MIN
    K, khz = m.const.K_partition, m.const.k_hz
    e = ExperimentalData()
    e.load_strain(strain)

    def flip_for(tau_h):
        target = tau_h * 60.0 * khz - 1.0
        return brentq(lambda f: lipid_over_aq_ratio(f, K) - target, 1e-9, 0.9)

    age, f, sf = [], [], []
    for i, a in enumerate(e.time):
        d = A * B * math.exp(B * a * 60.0) * 60.0
        hm, s = e.hm[i][0], e.hm[i][1]
        f.append(flip_for(hm / d))
        sf.append((flip_for((hm + s) / d) - flip_for(max(hm - s, 1e-6) / d)) / 2)
        age.append(a)
    return np.array(age), np.array(f), np.array(sf)


def test_the_lipid_fraction_is_constant_despite_a_swinging_lumen():
    """Myburgh had to ASSUME constancy; with a measured schedule we can test it.

    The thesis says in as many words "it will be assumed that this lip:aq ratio
    remains the same throughout the life-cycle", because only one borrowed DV
    volume existed. The measured lumen swings 5-11x, so this is a real test.
    """
    for strain, min_swing in (('Dd2', 5.0), ('NF54', 10.0)):
        age, f, sf = _recovered_flip(strain)
        vols = [variable_dv_volume_L((a - 16) * 60.0, strain=strain)[0]
                for a in age]
        assert max(vols) / min(vols) > min_swing, strain

        w = 1.0 / sf ** 2
        const = float((f * w).sum() / w.sum())
        chi_c = float((((f - const) / sf) ** 2).sum())
        design = np.vstack([np.ones_like(age), age - 20.0]).T
        coef, *_ = np.linalg.lstsq(design / sf[:, None], f / sf, rcond=None)
        chi_l = float((((f - design @ coef) / sf) ** 2).sum())

        # A constant already fits; the slope buys almost nothing.
        assert chi_c / (len(f) - 1) < 1.0, (strain, chi_c)
        assert chi_c - chi_l < 2.0, (strain, chi_c - chi_l)


def test_the_strains_differ_but_only_at_about_one_and_a_half_sigma():
    """The rung's content, and it is a CALIBRATION, not a measurement.

    The Hm-SEM-only error gives 1.34 +/- 0.096 (3.6 sigma). That figure is
    conditional on the delivery calibration being exact, which it is not:
    A and B are themselves a per-strain chi^2 fit, correlated at r = -0.98,
    carrying 3-16% uncertainty across the window. Propagating that too gives
    about 1.3 +/- 0.21, i.e. ~1.4 sigma. This test pins the stat-only figure
    because it is cheap and deterministic; the DEFENSIBLE claim is the 1.4
    sigma one, and the docstring must not be read as more than that.
    """
    vals = {}
    for strain in ('Dd2', 'NF54'):
        _age, f, sf = _recovered_flip(strain)
        w = 1.0 / sf ** 2
        vals[strain] = (float((f * w).sum() / w.sum()),
                        float(1.0 / math.sqrt(w.sum())))
    (d, sd), (n, sn) = vals['Dd2'], vals['NF54']
    assert d == pytest.approx(0.01414, abs=5e-4)
    assert n == pytest.approx(0.01895, abs=5e-4)
    ratio = n / d
    s_ratio = ratio * math.sqrt((sd / d) ** 2 + (sn / n) ** 2)
    assert ratio == pytest.approx(1.34, abs=0.05)
    assert (ratio - 1.0) / s_ratio > 3.0, (ratio, s_ratio)


def test_shipped_values_match_the_derivation_after_the_lag_correction():
    """Derived and fitted agree on the RATIO; the level differs uniformly.

    tau = Hm/delivery treats production as instantaneous, but it lags through
    the Hb and Fe(II) steps, so the recovered fraction is uniformly ~10% low.
    The correction must be the SAME in both strains or the agreement is an
    accident.
    """
    out = {}
    for strain, shipped in (('Dd2', Model22.VOL_FRACT_LIP),
                            ('NF54', Model22.NF54_VOL_FRACT_LIP)):
        _age, f, sf = _recovered_flip(strain)
        w = 1.0 / sf ** 2
        out[strain] = shipped / float((f * w).sum() / w.sum())
    assert out['Dd2'] == pytest.approx(out['NF54'], rel=0.05), out
    assert 1.0 < out['Dd2'] < 1.25, out


def test_fixes_nf54_free_haem_and_leaves_dd2_alone():
    d21, d22 = _run(Model21), _run(Model22)
    n21, n22 = _run(as_nf54(Model21)), _run(as_nf54(Model22))

    # Dd2's lipid fraction does not change, so nothing about Dd2 may move.
    assert Model22.VOL_FRACT_LIP == pytest.approx(0.016)
    assert _chi2(d22) == pytest.approx(_chi2(d21), rel=1e-9)

    # NF54's free haem was ~77 % of its error and survived every rung since 7.
    assert n21.fit_metrics['Hm']['chi2_red'] == pytest.approx(7.55, abs=0.1)
    assert n22.fit_metrics['Hm']['chi2_red'] == pytest.approx(0.75, abs=0.1)
    assert n22.fit_metrics['Hm']['chi2_red'] < 1.0

    # and it must not be paid for out of the other two series
    for k in ('Hb', 'Hz'):
        assert (n22.fit_metrics[k]['chi2_red']
                < n21.fit_metrics[k]['chi2_red'] + 0.1), k


def test_best_joint_score_in_the_ladder_and_the_strains_now_score_alike():
    joint21 = _chi2(_run(Model21)) + _chi2(_run(as_nf54(Model21)))
    d22, n22 = _chi2(_run(Model22)), _chi2(_run(as_nf54(Model22)))
    assert joint21 == pytest.approx(107.8, abs=1.0)
    assert d22 + n22 == pytest.approx(60.6, abs=1.0)
    assert d22 + n22 < joint21 / 1.5
    # NOT "the strains score alike": Dd2 is scored on 27 points and NF54 on
    # 21, so the similar raw totals hide NF54 still being ~24 % worse per
    # point. Pin that honestly rather than the flattering comparison.
    per_dd2, per_nf54 = d22 / 27.0, n22 / 21.0
    assert per_dd2 == pytest.approx(1.14, abs=0.05)
    assert per_nf54 == pytest.approx(1.42, abs=0.05)
    assert per_nf54 > per_dd2


def test_the_extra_parameter_is_declared_and_earns_its_place():
    assert Model22.N_FREE_PARAMS == Model21.N_FREE_PARAMS + 1
    n21, n22 = _run(as_nf54(Model21)), _run(as_nf54(Model22))
    assert _chi2(n21) - _chi2(n22) > 40.0


def test_nf54_override_reaches_the_integrated_equations():
    """Assert on _k_eff, which is the only route into the ODEs.

    `const.vol_fract_lip` is kept in step but nothing on the integrated path
    reads it, so asserting on it alone would pass even if the rung were inert.
    """
    from haem_kinetics.models.helpers import lipid_over_aq_ratio

    for cls, f in ((Model22, 0.0160), (as_nf54(Model22), 0.0208)):
        m = cls()
        expected = lipid_over_aq_ratio(f, m.const.K_partition)
        assert m._k_eff == pytest.approx(expected), cls
        assert m.const.vol_fract_lip == pytest.approx(f)
    # Model 21 and earlier stay on the shared value.
    assert as_nf54(Model21)()._k_eff == pytest.approx(
        lipid_over_aq_ratio(0.016, Model21().const.K_partition))


def test_only_phi_is_identifiable_so_the_claim_is_capacity_not_volume():
    """vol_fract_lip and K_partition trade off exactly; guard the framing.

    docs/model_interpretation.md records corr = -0.960 and recommends
    reporting phi. The same fit is reached by holding f at Dd2's value and
    raising K_partition instead, so this rung cannot distinguish a lipid
    VOLUME difference from an AFFINITY one.
    """
    from scipy.optimize import brentq

    from haem_kinetics.models.helpers import lipid_aqueous_fraction

    K = Model22().const.K_partition
    target = lipid_aqueous_fraction(Model22.NF54_VOL_FRACT_LIP, K)
    k_alt = brentq(
        lambda k: lipid_aqueous_fraction(Model22.VOL_FRACT_LIP, k) - target,
        50.0, 5000.0)
    assert k_alt == pytest.approx(520.5, abs=2.0)
    assert 'not a measurement of a lipid volume' in ' '.join(
        Model22.__doc__.split()).lower() or 'NOT a measurement of a lipid volume' in Model22.__doc__


def test_conserves_iron_against_the_host_budget():
    from haem_kinetics.components.fit_metrics import SKIP_TOTAL

    for cls in (Model22, as_nf54(Model22)):
        m = _run(cls)
        df = m.concentrations
        skip = {m.HOST_KEY, *SKIP_TOTAL}
        cols = [c for c in df.columns
                if c.startswith('conc_') and c not in skip]
        total = df[cols].sum(axis=1) + df[m.HOST_KEY]
        assert abs(float(total.iloc[0]) - m.const.total_fe_fg_cell) < 1e-3
        assert float(total.max() - total.min()) < 1e-2
