"""Model 21: lysis clocked by each strain's measured DV geometry."""
import pytest

from haem_kinetics.components.fit_metrics import (
    information_criteria, residual_table,
)
from haem_kinetics.models.helpers import variable_dv_volume_L
from haem_kinetics.models.model19 import Model19
from haem_kinetics.models.model21 import V_REF_FL, Model21
from haem_kinetics.models.nf54 import as_nf54

KW = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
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


def test_exponent_is_geometry_not_a_fitted_parameter():
    """1/3 is A_DV/V_DV, and the parameter count is unchanged from Model 19."""
    assert Model21.LYSIS_V_EXPONENT == pytest.approx(1.0 / 3.0)
    assert Model21.N_FREE_PARAMS == Model19.N_FREE_PARAMS == 3
    assert V_REF_FL == 1.0


def test_the_clock_now_carries_the_strain_difference():
    """Model 19's clock trends the same way in both strains; Model 21's does not.

    This is the whole point of the rung. R14 showed from the measurement
    alone that the strains require OPPOSITE lysis trends over 28-44 h.

    Model 19 is not quite strain-blind - `as_nf54` refits the delivery
    exponent B, so NF54's clock rises 1.92x against Dd2's 1.80x. But that is
    the same direction and nearly the same size, which is the thing that
    cannot work.
    """
    t28, t44 = (28 - 16) * 60.0, (44 - 16) * 60.0

    old = {}
    new = {}
    for strain, cls in (('Dd2', Model21), ('NF54', as_nf54(Model21))):
        m = cls()
        new[strain] = m._k_release(t44) / m._k_release(t28)
        m19 = (Model19 if strain == 'Dd2' else as_nf54(Model19))()
        old[strain] = m19._k_release(t44) / m19._k_release(t28)

    # Model 19: same direction, within 7 % of each other. The only strain
    # information exp(2/3 B t) carries is the refitted delivery exponent.
    # Values moved with the 2026-12-23 transport reweighting (they are
    # exp(2/3 B dt), so they track B); the POINT is unchanged - same direction,
    # within 7 % of each other.
    assert old['Dd2'] == pytest.approx(1.917, abs=0.01)
    assert old['NF54'] == pytest.approx(1.982, abs=0.01)
    assert old['Dd2'] == pytest.approx(old['NF54'], rel=0.07)
    assert old['Dd2'] > 1.0 and old['NF54'] > 1.0

    # Model 21: opposite signs, from the measured lumen schedules alone.
    assert new['Dd2'] > 1.5, 'Dd2 lysis must RISE as its lumen collapses'
    assert new['NF54'] < 1.0, 'NF54 lysis must FALL while its lumen fills'


def test_dd2_has_the_larger_and_earlier_vacuole():
    """Garnie: Dd2's lumen is larger at all timepoints and peaks ~8 h earlier.

    Pins the direction the mechanism depends on.
    """
    vols = {
        s: {a: variable_dv_volume_L((a - 16) * 60.0, strain=s)[0] * 1e15
            for a in (20, 28, 32, 36, 40, 44)}
        for s in ('Dd2', 'NF54')
    }
    for age in (20, 28, 32):
        assert vols['Dd2'][age] > vols['NF54'][age]
    assert vols['Dd2'][32] == pytest.approx(3.7, abs=0.3)   # Garnie's figure
    # Dd2 peaks at 32 h and is collapsing by 36; NF54 is still filling.
    assert vols['Dd2'][36] < vols['Dd2'][32]
    assert vols['NF54'][36] > vols['NF54'][32]
    assert vols['NF54'][40] > vols['NF54'][36]


def test_halves_nf54_haemoglobin_error():
    """The rung's purpose: NF54's Hb was the ladder's worst-fitted series.

    5.78 -> 2.45, a factor of 2.36. This briefly fell to 1.95x when transport
    was reweighted on 2026-12-23; restoring it was not a model change but the
    removal of the 44 h host-exhaustion cliff, once NF54's Fe budget was quoted
    as mean + 3.5 SD of the red-cell iron distribution rather than pinned at a
    hard ceiling that bound 20 min before the last timepoint.
    """
    before = _run(as_nf54(Model19)).fit_metrics['Hb']['chi2_red']
    after = _run(as_nf54(Model21)).fit_metrics['Hb']['chi2_red']
    assert before == pytest.approx(5.78, abs=0.1)
    assert after == pytest.approx(2.45, abs=0.1)
    assert after < before / 2.0


def test_best_joint_score_in_the_ladder():
    """Improves the pair, which is the non-negotiable target."""
    old = _chi2(_run(Model19)) + _chi2(_run(as_nf54(Model19)))
    new = _chi2(_run(Model21)) + _chi2(_run(as_nf54(Model21)))
    assert old == pytest.approx(115.7, abs=1.0)
    assert new == pytest.approx(107.8, abs=1.0)
    assert new < old


def test_regresses_dd2_and_that_is_recorded():
    """Honest status: the joint gain is paid for on Dd2."""
    assert _chi2(_run(Model21)) == pytest.approx(30.8, abs=1.0)
    assert _chi2(_run(Model19)) == pytest.approx(18.2, abs=1.0)
    assert 'HONEST STATUS' in Model21.__doc__
    assert 'does not unify' in Model21.__doc__


def test_the_per_strain_capacity_survives():
    """The DV difference explains the TREND, not the LEVEL. Do not overclaim."""
    ratio = Model21.NF54_CAPACITY_REL / Model21.LYSIS_CAPACITY_REL
    assert ratio == pytest.approx(5.62, abs=0.05)
    assert ratio > 5.0, 'still a large unexplained per-strain capacity'
    # Model 19 needed 6.77x; the DV only shaves this to 5.62x.
    assert ratio > 0.8 * (
        Model19.LYSIS_CAPACITY_REL * 6.7727 / Model19.LYSIS_CAPACITY_REL)


def test_nf54_capacity_override_is_honoured():
    """as_nf54 must pick up the rung's own NF54 capacity, not the default."""
    assert as_nf54(Model21).LYSIS_CAPACITY_REL == pytest.approx(4.50)
    assert Model21().LYSIS_CAPACITY_REL == pytest.approx(0.80)


def test_anchor_age_no_longer_drives_the_clock():
    """The measured schedule replaced the fitted anchor; changing it is inert."""
    m = Model21()
    base = m._k_release(600.0)
    m.LYSIS_ANCHOR_AGE_H = 12.0
    assert m._k_release(600.0) == pytest.approx(base, rel=1e-12)


def test_conserves_iron_against_the_host_budget():
    """Mass balance is a conservation law (AGENTS.md rule 5), both strains."""
    for cls in (Model21, as_nf54(Model21)):
        m = _run(cls)
        df = m.concentrations
        cols = [c for c in df.columns
                if c.startswith('conc_') and c not in (
                    'conc_hb_assay', 'conc_hb_dv_obs', 'conc_fe3pp_free',
                    'conc_pep')]
        tot = df[cols].sum(axis=1)
        budget = m.const.total_fe_fg_cell
        assert float(tot.iloc[0]) == pytest.approx(budget, abs=0.5)
        assert float(tot.iloc[-1]) == pytest.approx(budget, abs=0.5)
        # No clipping: negatives would mean the solve failed, not a plot bug.
        for col in cols:
            assert float(df[col].min()) > -1e-6, col


def test_lysis_is_one_fitted_constant_not_two():
    """k_release reads ONE rate per strain, not a base constant times a ratio.

    Models 19-20 write lysis as `k_htv_release * LYSIS_CAPACITY_REL`. Both are
    constants, so that is a single degree of freedom presented as two, and the
    split implied a measured base rate that Constants.k_htv_release itself says
    does not exist. Model 21 states it as one number; the VALUE is unchanged,
    so this is presentation, not a refit.
    """
    import math

    from haem_kinetics.components.constants import Constants

    legacy = math.log(2) / 20.0
    assert Model21.K_LYSIS_REF_PER_MIN == pytest.approx(
        legacy * Model21.LYSIS_CAPACITY_REL, rel=1e-6)
    assert Model21.NF54_K_LYSIS_REF_PER_MIN == pytest.approx(
        legacy * Model21.NF54_CAPACITY_REL, rel=1e-6)
    # k_release must NOT read the old pair any more.
    m = Model21()
    bumped = type('X', (Model21,), {'LYSIS_CAPACITY_REL': 99.0})()
    assert bumped._k_release(600.0) == pytest.approx(m._k_release(600.0))
    # and the strain difference survives the restatement
    assert (as_nf54(Model21).K_LYSIS_REF_PER_MIN
            / Model21.K_LYSIS_REF_PER_MIN) == pytest.approx(5.625, rel=1e-3)
    assert Constants().k_htv_release == pytest.approx(legacy, rel=1e-9)
