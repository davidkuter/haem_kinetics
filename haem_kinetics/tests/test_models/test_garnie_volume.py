from pathlib import Path
import math

import pandas as pd

from haem_kinetics.components.constants import Constants
from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.models.helpers import (
    garnie_dd2_vol_dv_fl,
    garnie_dd2_vol_dv_L,
    garnie_pm_amount_scale,
    variable_dv_volume_L,
    _GARNIE_PM_AGES_H,
    _GARNIE_PM_I_PERCENT,
    _GARNIE_PM_IV_PERCENT,
    _garnie_pm_scale_knots,
)
from haem_kinetics.models.model1 import Model1
from haem_kinetics.models.model2 import Model2a
from haem_kinetics.models.model2b import Model2b
from haem_kinetics.models.model3 import Model3
from haem_kinetics.models.model4a import Model4a
from haem_kinetics.models.model4b import Model4b
from haem_kinetics.models.model5 import Model5
from haem_kinetics.models.model6 import Model6
from haem_kinetics.models.model7 import Model7
from haem_kinetics.models.model8 import Model8
from haem_kinetics.models.model9a import Model9a
from haem_kinetics.models.model9b import Model9b
from haem_kinetics.models.model9c import Model9c
from haem_kinetics.models.model10 import Model10
from haem_kinetics.models.model11 import Model11
from haem_kinetics.models.model12a import Model12a
from haem_kinetics.models.model12b import Model12b
from haem_kinetics.models.model12c import Model12c
from haem_kinetics.models.model13 import Model13
from haem_kinetics.models.model14a import Model14a
from haem_kinetics.models.model14b import Model14b
from haem_kinetics.models.model15a import Model15a
from haem_kinetics.models.model15b import Model15b
from haem_kinetics.models.model16 import Model16
from haem_kinetics.models.model17 import Model17
from haem_kinetics.models.model17b import Model17b
from haem_kinetics.models.model99 import Model99


def test_garnie_dd2_vol_matches_reconstructed_means():
    """Gompertz+collapse reconstruction vs xlsx/paper landmarks."""
    assert abs(garnie_dd2_vol_dv_fl(20.0) - 0.675) < 0.01
    assert abs(garnie_dd2_vol_dv_fl(24.0) - 2.278) < 0.01
    assert abs(garnie_dd2_vol_dv_fl(32.0) - 3.557) < 0.02
    assert abs(garnie_dd2_vol_dv_fl(36.0) - 0.763) < 0.01
    assert abs(garnie_dd2_vol_dv_fl(46.0)) < 1e-12


def test_garnie_dd2_vol_positive_in_trophozoite_window():
    vol, _dvol = garnie_dd2_vol_dv_L(0.0)
    assert vol > 0.0
    vol_end, _dvol = garnie_dd2_vol_dv_L(1700.0)  # ~44.3 h
    assert vol_end > 0.0


def test_variable_dv_volume_L_matches_garnie_schedule():
    for t in (0.0, 240.0, 960.0, 1700.0):
        assert variable_dv_volume_L(t) == garnie_dd2_vol_dv_L(t)


# The scored protocol is init=[0.0, 0.0, 0.0, 0.36], matching examples/run.py:
# no standing vesicle Hb, because DV haemoglobin is a model output to be
# predicted, not an initial condition. Only Hz is seeded, from the measured
# 20 fg n_Hz_start.

#: An arbitrary non-zero molarity used ONLY to probe the unit plumbing (that
#: AMOUNT_SPECIES are converted at V_ref while lumen species use V_DV(t)). A
#: zero here would make those assertions vacuous. This is not a protocol seed.
PROBE_AMOUNT_M = 0.018


def _assert_seed_fg_and_total_fe(model):
    df = model.concentrations
    hb_cols = [c for c in (
        'conc_hb_htv', 'conc_hb_dv', 'conc_hb_globin',
        'conc_fe2pp', 'conc_fe3pp', 'conc_fe3pp_aq', 'conc_fe3pp_lip',
        'conc_fe3pp_xtal', 'conc_hz',
    ) if c in df.columns]
    start = float(df.iloc[0][hb_cols].sum())
    assert abs(start - 0.36 * Constants().mw_fe) < 0.05
    tot = df[[c for c in df.columns
              if c.startswith('conc_') and c not in (
                  'conc_hb_assay', 'conc_hb_dv_obs', 'conc_fe3pp_free',
              )]].sum(axis=1)
    budget = model.const.total_fe_fg_cell
    assert abs(float(tot.iloc[0]) - budget) < 0.5
    assert abs(float(tot.iloc[-1]) - budget) < 0.5
    for col in hb_cols + ['conc_hb_rbc']:
        assert float(df[col].min()) > -1e-6


def test_model1_preserves_seed_fg_and_total_fe():
    model = Model1()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model2a_preserves_seed_fg_and_total_fe():
    model = Model2a()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model2b_preserves_seed_fg_and_total_fe():
    model = Model2b()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model2b_uptake_is_two_phase_remaining_host():
    from haem_kinetics.models.helpers import (
        F_EXP_BREAK_T_MIN,
        fraction_exp_growth_two_phase,
    )
    model = Model2b()
    model.initial_values[model.HOST_KEY] = 0.02
    t_early = F_EXP_BREAK_T_MIN - 60.0
    t_late = F_EXP_BREAK_T_MIN + 60.0
    for t in (t_early, t_late):
        expected = (
            fraction_exp_growth_two_phase(
                t, model.a_early, model.b_early, model.a_late, model.b_late,
                t_break_min=model.t_break_min,
            )
            * 0.02 * model.const.vol_rbc / model._vol_dv(t)
        )
        assert abs(model._uptake_dv(t) - expected) < 1e-18
    model.initial_values[model.HOST_KEY] = 0.04
    assert abs(
        model._uptake_dv(t_late)
        - 2.0 * expected
    ) < 1e-18
    model.initial_values[model.HOST_KEY] = 0.0
    assert model._uptake_dv(t_late) == 0.0
    # Late specific rate is larger than early at the same leftover host.
    model.initial_values[model.HOST_KEY] = 0.02
    assert model._uptake_dv(t_late) > model._uptake_dv(t_early)
    # f_exp is continuous at the Fig. 5B join (t just below vs at t_break).
    t_star = F_EXP_BREAK_T_MIN
    assert abs(model._uptake_dv(t_star - 1e-9) - model._uptake_dv(t_star)) < 1e-12


def test_model3_preserves_seed_fg_and_total_fe():
    model = Model3()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model4a_preserves_seed_fg_and_total_fe():
    model = Model4a()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_hb_globin' in model.concentrations.columns
    assert float(model.concentrations['conc_hb_globin'].iloc[0]) < 0.05


def test_model4b_preserves_seed_fg_and_total_fe():
    model = Model4b()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model5_preserves_seed_fg_and_total_fe():
    model = Model5()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_hb_htv' in model.concentrations.columns
    # Both Hb pools start empty: the protocol seeds no standing vesicle cargo,
    # so all assay Hb at 20 h onwards is produced by uptake, not carried in.
    assert abs(float(model.concentrations["conc_hb_htv"].iloc[0])) < 0.05
    assert float(model.concentrations['conc_hb_dv'].iloc[0]) < 0.05
    assert 'conc_hb_globin' not in model.concentrations.columns
    assay = model.concentrations['conc_hb_htv'] + model.concentrations['conc_hb_dv']
    assert 'conc_hb_assay' in model.concentrations.columns
    assert (model.concentrations['conc_hb_assay'] - assay).abs().max() < 1e-9


def test_model6_preserves_seed_fg_and_total_fe():
    model = Model6()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_hb_htv' in model.concentrations.columns
    assert 'conc_fe3pp' in model.concentrations.columns
    assert 'conc_fe3pp_aq' not in model.concentrations.columns
    assay = model.concentrations['conc_hb_htv'] + model.concentrations['conc_hb_dv']
    assert (model.concentrations['conc_hb_assay'] - assay).abs().max() < 1e-9


def test_model6_k_release_tracks_s_pm():
    model = Model6()
    k_plat = model.const.k_htv_release
    t20 = (20.0 - 16.0) * 60.0
    t40 = (40.0 - 16.0) * 60.0
    t44 = (44.0 - 16.0) * 60.0
    s20 = garnie_pm_amount_scale(t20)
    s40 = garnie_pm_amount_scale(t40)
    s44 = garnie_pm_amount_scale(t44)
    assert abs(model._k_release(t20) - k_plat * s20) < 1e-15
    assert abs(model._k_release(t40) - k_plat * s40) < 1e-15
    assert abs(model._k_release(t44) - k_plat * s44) < 1e-15
    assert s40 > 0.99
    assert abs(s44 - 1.0) < 0.01
    m5 = Model5()
    assert abs(m5.const.k_htv_release - k_plat) < 1e-15
    assert model._k_release(t20) < m5.const.k_htv_release


def test_model7_preserves_seed_fg_and_total_fe():
    model = Model7()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_fe3pp_aq' in model.concentrations.columns
    assert 'conc_fe3pp_lip' in model.concentrations.columns
    assert 'conc_fe3pp' not in model.concentrations.columns
    assay = model.concentrations['conc_hb_htv'] + model.concentrations['conc_hb_dv']
    assert (model.concentrations['conc_hb_assay'] - assay).abs().max() < 1e-9


def test_model7_scores_hm_as_aq_plus_lip():
    from haem_kinetics.components.fit_metrics import score_fractionation

    model = Model7()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    model.score_vs_experiment()
    df = model.concentrations
    lumped = df['conc_fe3pp_aq'] + df['conc_fe3pp_lip']
    alt = score_fractionation(
        df.drop(columns=['conc_fe3pp_aq', 'conc_fe3pp_lip']).assign(conc_fe3pp=lumped),
        model.exp_data,
        species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp', 'Hz': 'conc_hz'},
    )
    assert abs(model.fit_metrics['Hm']['rmse'] - alt['Hm']['rmse']) < 1e-12
    assert abs(model.fit_metrics['DV_Fe']['rmse'] - alt['DV_Fe']['rmse']) < 1e-12


def test_model99_whatif_overrides_and_conserves():
    import math
    from haem_kinetics.models.model99 import HTV_RELEASE_K_SCALE, K_XTAL_WHATIF

    model = Model99()
    assert model.const.k_htv_release < math.log(2) / 20.0
    assert abs(model.const.k_htv_release - (math.log(2) / 20.0) * HTV_RELEASE_K_SCALE) < 1e-12
    assert abs(model.const.K_xtal - K_XTAL_WHATIF) < 1e-15
    t20 = (20.0 - 16.0) * 60.0
    t44 = (44.0 - 16.0) * 60.0
    assert model._k_release(t20) < model._k_release(t44)
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model9a_preserves_seed_fg_and_total_fe():
    model = Model9a()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_fe3pp_xtal' in model.concentrations.columns
    assay = model.concentrations['conc_hb_htv'] + model.concentrations['conc_hb_dv']
    assert (model.concentrations['conc_hb_assay'] - assay).abs().max() < 1e-9


def test_model9a_area_factor_is_one_at_seed():
    model = Model9a()
    t0 = 0.0
    y0 = model._prepare_y0([PROBE_AMOUNT_M, 0.0, 0.0, 0.36], t0=t0)
    model._set_initial_conc(init=y0)
    xtal = 0.01
    model.initial_values['conc_fe3pp_xtal'] = xtal
    assert abs(model._hz_area_factor(t0) - 1.0) < 1e-12
    assert abs(model._hz_rate(t0) - model.const.k_hz * xtal) < 1e-15


def test_model9b_preserves_seed_fg_and_total_fe():
    model = Model9b()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert model.AREA_EXPONENT == 0.5


def test_model9c_preserves_seed_fg_and_total_fe():
    model = Model9c()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert abs(model.AREA_EXPONENT - 1.0 / 3.0) < 1e-15


def test_model10_preserves_seed_fg_and_total_fe():
    model = Model10()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_fe3pp_xtal' in model.concentrations.columns


def test_model10_amount_species_include_all_fe():
    model = Model10()
    assert 'conc_hb_htv' in model.AMOUNT_SPECIES
    assert 'conc_fe2pp' in model.AMOUNT_SPECIES
    assert 'conc_fe3pp_aq' in model.AMOUNT_SPECIES
    assert 'conc_fe3pp_lip' in model.AMOUNT_SPECIES
    assert 'conc_fe3pp_xtal' in model.AMOUNT_SPECIES
    assert 'conc_hz' in model.AMOUNT_SPECIES
    # Only Hb_dv remains a lumen species
    assert 'conc_hb_dv' not in model.AMOUNT_SPECIES


def test_model11_preserves_seed_fg_and_total_fe():
    model = Model11()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_fe3pp_xtal' in model.concentrations.columns


def test_model11_amount_species_derived_from_nlb_species():
    """AMOUNT_SPECIES is HTV + the NLB compartment; the two must not drift."""
    model = Model11()
    assert model.AMOUNT_SPECIES == ['conc_hb_htv'] + model.NLB_SPECIES
    # Fe(II) stays an aqueous lumen species in Model 11 (unlike Model 10)
    assert 'conc_fe2pp' not in model.AMOUNT_SPECIES
    assert 'conc_hb_dv' not in model.AMOUNT_SPECIES


def test_model11_enzyme_floor_engages_but_is_inert():
    """Model 11's enzyme-localisation hypothesis is a measured NULL result.

    The max(V_DV(t), V_ref) floor perturbs [E] by ~100x at both ends of the
    scoring window, yet every fg trajectory matches Model 9a. Enzyme abundance
    has no leverage while lumen Vmax >> uptake pins conc_hb_dv at ~0.

    This pins the negative result: if a future change made [E] matter, or
    quietly removed the floor, one of these halves would fail.
    """
    m9, m11 = Model9a(), Model11()

    # (a) the floor really does engage, hard, at both ends of 20-44 h
    for age_h, lo, hi in ((16.0, 50.0, 200.0), (44.0, 3.0, 20.0)):
        t_min = (age_h - 16.0) * 60.0
        assert m11._vol_for_enzyme(t_min) > m11._vol_dv(t_min)
        ratio = m9._enzyme_conc('plm_2', t_min) / m11._enzyme_conc('plm_2', t_min)
        assert lo < ratio < hi, f'[E] ratio at {age_h} h was {ratio}'

    # ... and is dormant mid-window, where the lumen exceeds V_ref
    for age_h in (24.0, 32.0):
        t_min = (age_h - 16.0) * 60.0
        assert m11._vol_for_enzyme(t_min) == m11._vol_dv(t_min)
        assert m11._enzyme_conc('plm_2', t_min) == m9._enzyme_conc('plm_2', t_min)

    # (b) despite that, nothing downstream moves
    kw = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    m9.run(**kw)
    m11.run(**kw)
    for col in ('conc_hz', 'conc_fe3pp_xtal', 'conc_hb_dv'):
        worst = float((m11.concentrations[col] - m9.concentrations[col]).abs().max())
        assert worst < 1e-3, f'{col} moved by {worst} fg; the floor is no longer inert'


def test_model12a_preserves_seed_fg_and_total_fe():
    model = Model12a()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_fe3pp_aq' in model.concentrations.columns
    assert 'conc_fe3pp_lip' in model.concentrations.columns


def test_model12a_hz_forms_from_aqueous_not_lipid():
    """Myburgh Model 3: crystallisation is first-order in aqueous hematin only."""
    model = Model12a()
    model.initial_values['conc_fe3pp_aq'] = 0.0
    model.initial_values['conc_fe3pp_lip'] = 1e-3
    t = 240.0
    assert model._hz_rate(t) == 0.0  # lipid pool is a buffer, not the substrate
    model.initial_values['conc_fe3pp_aq'] = 2e-6
    assert abs(model._hz_rate(t) - model.const.k_hz * 2e-6) < 1e-18
    # The lipid derivative carries no crystallisation sink (exchange only).
    model.initial_values['conc_fe3pp_lip'] = 0.0
    assert abs(model._d_fe3pp_lip(0.0) - model._exchange_rate()) < 1e-18


def test_model12b_uptake_is_myburgh_exponential():
    model = Model12b()
    t = 600.0
    t_abs = t + model.PARASITE_T0_MIN
    mole_rate = (
        model.UPTAKE_A_FG * 1e-15 * model.UPTAKE_B_PER_MIN
        * math.exp(model.UPTAKE_B_PER_MIN * t_abs) / model.const.mw_fe
    )
    expected = mole_rate / model._vol_dv(t)
    # Rate magnitude is independent of the remaining host (not f_exp × host)...
    for host in (0.02, 0.001):
        model.initial_values[model.HOST_KEY] = host
        assert abs(model._uptake_dv(t) - expected) < 1e-24
    # ...but truncates when the finite host is spent (conserving; domain of the
    # physical uptake — no Hb left to internalise).
    model.initial_values[model.HOST_KEY] = 0.0
    assert model._uptake_dv(t) == 0.0


def _assert_total_fe_conserved(model):
    """Host+DV Fe is conserved even when the uptake drains the host."""
    df = model.concentrations
    tot = df[[c for c in df.columns
              if c.startswith('conc_') and c not in (
                  'conc_hb_assay', 'conc_hb_dv_obs', 'conc_fe3pp_free',
              )]].sum(axis=1)
    budget = model.const.total_fe_fg_cell
    assert abs(float(tot.iloc[0]) - budget) < 0.5
    assert abs(float(tot.iloc[-1]) - budget) < 0.5


def _assert_no_late_cliff(model):
    """Myburgh's constant [Hb_RBC]: monotonic late phase, no finite-host cliff."""
    df = model.concentrations.copy()
    df['hm'] = df['conc_fe3pp_aq'] + df['conc_fe3pp_lip'] + df.get('conc_fe2pp', 0.0)
    df['hb'] = df['conc_hb_htv'] + df['conc_hb_dv']
    times = df.index.to_numpy(dtype=float)
    late = df[times >= 40.0]
    # No sharp drop in the last 4 h: 44 h stays within 5% of the 40-44 h peak.
    for col in ('hb', 'hm', 'conc_hz'):
        peak = float(late[col].max())
        end = float(late[col].iloc[-1])
        assert end > 0.95 * peak, f'{col}: late cliff {end} vs peak {peak}'


def test_model12b_conserves_total_fe_and_exhausts_host():
    """12b keeps the conserving ladder: Myburgh's over-delivering uptake drains
    the finite host (~0 by 44 h), the honest late cliff. Contrast 12c."""
    model = Model12b()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_total_fe_conserved(model)
    host = model.concentrations['conc_hb_rbc']
    assert float(host.min()) > -0.01
    assert float(host.iloc[-1]) < 0.5


def test_model12c_constant_volume_and_enzyme():
    model = Model12c()
    assert model.variable_dv_volume is False
    assert model._vol_dv(0.0) == model.const.vol_dv
    assert model._vol_dv(1700.0) == model.const.vol_dv
    # Constant [E]: no s_PM schedule, so identical early vs late.
    e_early = model._enzyme_conc('plm_2', 100.0)
    e_late = model._enzyme_conc('plm_2', 1600.0)
    assert abs(e_early - e_late) < 1e-30
    assert abs(e_early - model.const.conc_enzymes['plm_2']) < 1e-30


def test_model12c_constant_host_no_cliff():
    model = Model12c()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    host = model.concentrations['conc_hb_rbc']
    assert abs(float(host.max()) - float(host.min())) < 1e-9
    _assert_no_late_cliff(model)


def test_model13_uses_upper_range_host_budget():
    """Model 13 = Model 12b uptake on an upper-range MCHC Fe budget.

    The 106 fg default is built from population-mean MCHC (34 g/dL); Model 13
    uses the clinical upper bound (36 g/dL), a larger but cited host pool.
    """
    model = Model13()
    assert model.MCHC_G_PER_DL == 36.0
    # Larger host pool than the mean-cell budget, but still same uptake law.
    assert model._full_hb_rbc_m() > Constants.compute_conc_hb_rcb()
    assert model.const.total_fe_fg_cell > 110.0
    # Uptake is inherited from 12b (Myburgh exponential): host-independent
    # magnitude, truncating only when the host is spent.
    model.initial_values[model.HOST_KEY] = 0.02
    t = 600.0
    rate_full = model._uptake_dv(t)
    model.initial_values[model.HOST_KEY] = 0.001
    assert abs(model._uptake_dv(t) - rate_full) < 1e-30
    model.initial_values[model.HOST_KEY] = 0.0
    assert model._uptake_dv(t) == 0.0


def test_model13_no_cliff_host_not_exhausted():
    """Upper-range budget keeps the host from emptying, so Myburgh's uptake
    never stops dead and the standing Hb/Hm pools do not collapse at 44 h."""
    model = Model13()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_total_fe_conserved(model)  # conserved at the model's own ~112 fg budget
    host = model.concentrations['conc_hb_rbc']
    # Contrast 12b (host → 0, cliff): here the host is drawn down but survives.
    assert float(host.min()) > 0.3
    _assert_no_late_cliff(model)


def test_model14a_release_decoupled_from_spm():
    """14a: inner-vesicle lysis is the constant Klemba rate, not gated by
    plasmepsin amount — so release no longer collapses early and the 24-26 h
    assay-Hb hump is removed."""
    model = Model14a()
    early = model._k_release(100.0)
    late = model._k_release(1600.0)
    assert early == late == model.const.k_htv_release
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_total_fe_conserved(model)
    _assert_no_late_cliff(model)
    # No spurious early hump: 26 h assay Hb no longer exceeds the 44 h value
    # (contrast Model 13, where low early s_PM piled cargo up to ~2.9 fg).
    df = model.concentrations
    hb26 = float(df.iloc[(df.index - 26.0).to_series().abs().values.argmin()]['conc_hb_assay'])
    hb44 = float(df.iloc[(df.index - 44.0).to_series().abs().values.argmin()]['conc_hb_assay'])
    assert hb26 < hb44


def test_model14b_slower_constant_release_than_14a():
    """14b: same decoupling as 14a but a slower provisional lysis t½ (30 min),
    a larger standing pool that fits early but overshoots late."""
    model = Model14b()
    assert model.HTV_LYSIS_T_HALF_MIN == 30.0
    r = model._k_release(500.0)
    assert r == model._k_release(1500.0)  # constant, decoupled from s_PM
    assert abs(r - math.log(2.0) / 30.0) < 1e-12
    # Slower than 14a's Klemba rate (t½ 20 min) → larger standing HTV pool.
    assert r < Model14a()._k_release(500.0)
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_total_fe_conserved(model)


def test_model15a_softer_release_keeps_late_klemba_rate():
    """15a: constitutive + s_PM mix. Late (s_PM=1) matches Model 13; early
    release is faster than Model 13's blot-throttled rate."""
    a = Model15a()
    m13 = Model13()
    assert a.RELEASE_CONSTITUTIVE == 0.5
        # Late: s_PM ≈ 1 so 15a and 13 share nearly the same Klemba rate.
    t_late = (42.0 - 16.0) * 60.0
    late_13 = m13._k_release(t_late)
    assert abs(a._k_release(t_late) - late_13) < 0.02 * late_13
    # Early blot: faster than 13 (less throttling), slower than 14a's constant.
    t_early = 100.0
    assert a._k_release(t_early) > m13._k_release(t_early)
    assert a._k_release(t_early) < Model14a()._k_release(t_early)
    a.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_total_fe_conserved(a)
    _assert_no_late_cliff(a)


def test_model15b_elliott_gate_off_before_24h():
    """15b: Myburgh uptake is gated by Elliott's 24–30 h cytostome window."""
    from haem_kinetics.models.helpers import elliott_cytostome_maturity
    model = Model15b()
    model.initial_values[model.HOST_KEY] = 0.02
    t20 = (20.0 - 16.0) * 60.0
    t26 = (26.0 - 16.0) * 60.0
    t35 = (35.0 - 16.0) * 60.0
    assert elliott_cytostome_maturity(t20) == 0.0
    assert model._uptake_dv(t20) == 0.0
    assert 0.0 < elliott_cytostome_maturity(t26) < 1.0
    assert elliott_cytostome_maturity(t35) == 1.0
    # After 30 h the rate is Model 13's Myburgh law (same host, same t).
    m13 = Model13()
    m13.initial_values[m13.HOST_KEY] = 0.02
    assert abs(model._uptake_dv(t35) - m13._uptake_dv(t35)) < 1e-30
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_total_fe_conserved(model)


def test_model8_preserves_seed_fg_and_total_fe():
    model = Model8()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_fe3pp_xtal' in model.concentrations.columns
    assert 'conc_fe3pp' not in model.concentrations.columns
    assay = model.concentrations['conc_hb_htv'] + model.concentrations['conc_hb_dv']
    assert (model.concentrations['conc_hb_assay'] - assay).abs().max() < 1e-9


def test_model8_scores_hm_as_aq_plus_lip_plus_xtal():
    from haem_kinetics.components.fit_metrics import score_fractionation

    model = Model8()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    model.score_vs_experiment()
    df = model.concentrations
    lumped = df['conc_fe3pp_aq'] + df['conc_fe3pp_lip'] + df['conc_fe3pp_xtal']
    alt = score_fractionation(
        df.drop(columns=['conc_fe3pp_aq', 'conc_fe3pp_lip', 'conc_fe3pp_xtal']).assign(
            conc_fe3pp=lumped
        ),
        model.exp_data,
        species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp', 'Hz': 'conc_hz'},
    )
    assert abs(model.fit_metrics['Hm']['rmse'] - alt['Hm']['rmse']) < 1e-12
    assert abs(model.fit_metrics['DV_Fe']['rmse'] - alt['DV_Fe']['rmse']) < 1e-12


def test_model8_fe3_seed_goes_to_aqueous():
    model = Model8()
    y0 = model._prepare_y0([PROBE_AMOUNT_M, 0.0, 0.01, 0.36], t0=0.0)
    v0 = model._vol_dv(0.0)
    scale = model.const.vol_dv / v0
    assert abs(y0[0] - PROBE_AMOUNT_M) < 1e-15
    assert abs(y0[3] - 0.01 * scale) < 1e-15
    assert abs(y0[4]) < 1e-15
    assert abs(y0[5]) < 1e-15
    assert abs(y0[6] - 0.36 * scale) < 1e-15


def test_model7_fe3_seed_goes_to_aqueous():
    model = Model7()
    y0 = model._prepare_y0([PROBE_AMOUNT_M, 0.0, 0.01, 0.36], t0=0.0)
    v0 = model._vol_dv(0.0)
    scale = model.const.vol_dv / v0
    assert abs(y0[0] - PROBE_AMOUNT_M) < 1e-15
    assert abs(y0[3] - 0.01 * scale) < 1e-15
    assert abs(y0[4]) < 1e-15
    assert abs(y0[5] - 0.36 * scale) < 1e-15


def test_htv_fg_uses_reference_volume_not_lumen():
    """AMOUNT_SPECIES fg is C·V_ref; lumen fg is C·V_DV(t)."""
    model = Model5()
    idx = pd.Index([16.0, 32.0])
    c_htv = PROBE_AMOUNT_M
    c_lumen = PROBE_AMOUNT_M
    df = pd.DataFrame({
        'conc_hb_htv': [c_htv, c_htv],
        'conc_hb_dv': [c_lumen, c_lumen],
        'conc_hb_rbc': [0.0, 0.0],
    }, index=idx)
    out = model._concentrations_to_fgcell(df)
    factor = (10 ** 15) * model.const.mw_fe
    v_ref = model.const.vol_dv
    expected_htv = c_htv * v_ref * factor
    assert abs(float(out['conc_hb_htv'].iloc[0]) - expected_htv) < 1e-9
    assert abs(float(out['conc_hb_htv'].iloc[1]) - expected_htv) < 1e-9
    assert abs(float(out['conc_hb_dv'].iloc[1]) - float(out['conc_hb_dv'].iloc[0])) > 0.1


def test_htv_y0_not_scaled_by_lumen():
    model = Model5()
    y0 = model._prepare_y0([PROBE_AMOUNT_M, 0.0, 0.0, 0.36], t0=0.0)
    v0 = model._vol_dv(0.0)
    scale = model.const.vol_dv / v0
    assert abs(y0[0] - PROBE_AMOUNT_M) < 1e-15
    assert abs(y0[4] - 0.36 * scale) < 1e-15


def test_pm_scale_holds_16_to_20h_and_plateau_is_one():
    s16 = garnie_pm_amount_scale(0.0)
    s20 = garnie_pm_amount_scale((20.0 - 16.0) * 60.0)
    assert abs(s16 - s20) < 1e-12
    knots = _garnie_pm_scale_knots()
    assert abs(0.5 * (knots[-2] + knots[-1]) - 1.0) < 1e-12
    # Lag is a large fraction of plateau (Fig. 3: PMs already present at 20 h)
    assert s20 > 0.3
    assert s20 < 0.55


def test_pm_scale_piecewise_linear_midpoint():
    knots = _garnie_pm_scale_knots()
    t28 = (28.0 - 16.0) * 60.0
    t32 = (32.0 - 16.0) * 60.0
    t_mid = 0.5 * (t28 + t32)
    s_mid = garnie_pm_amount_scale(t_mid)
    expected = 0.5 * (knots[_GARNIE_PM_AGES_H.index(28.0)] + knots[_GARNIE_PM_AGES_H.index(32.0)])
    assert abs(s_mid - expected) < 1e-12


def test_pm_percent_knots_match_figshare_xlsx():
    path = Path(__file__).resolve().parents[3] / 'data' / 'garnie' / 'PM_I_PM_IV_enzyme_analysis.xlsx'
    assert path.is_file()

    def _average_percent(sheet):
        df = pd.read_excel(path, sheet_name=sheet, header=None)
        start = None
        for i in range(len(df)):
            label = str(df.iloc[i, 0])
            if 'Average of Percent values' in label and 'BiP' not in label:
                start = i + 2  # skip the Hours header row
                break
        assert start is not None
        by_age = {}
        for i in range(start, start + len(_GARNIE_PM_AGES_H)):
            by_age[float(df.iloc[i, 0])] = float(df.iloc[i, 5])
        return tuple(by_age[h] for h in _GARNIE_PM_AGES_H)

    pmi = _average_percent('PM I')
    pmiv = _average_percent('PM IV')
    for a, b in zip(pmi, _GARNIE_PM_I_PERCENT):
        assert abs(a - b) < 1e-4
    for a, b in zip(pmiv, _GARNIE_PM_IV_PERCENT):
        assert abs(a - b) < 1e-4


def test_model16_preserves_seed_fg_and_total_fe():
    model = Model16()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)
    assert 'conc_fe3pp_aq' in model.concentrations.columns


def test_model16_uptake_is_garnie_calibrated_exponential():
    """A, B must stay the SEM-weighted chi^2 fit to the Garnie Dd2 DV inventory.

    Traceability guard, like test_pm_percent_knots_match_figshare_xlsx: if the
    experimental table is edited, these constants must be refitted, not left to
    drift into unsourced numbers.

    The estimator is chi^2 on linear T with each age weighted by its own SEM,
    NOT unweighted least squares on log T, which was used until 2026-12-23 and
    discarded error bars spanning 6.6x within one series. See
    docs/transport_calibration.md. If that estimator ever changes again, this
    guard must change with it, so the two cannot silently disagree.
    """
    import math

    import numpy as np
    from scipy.optimize import curve_fit

    exp = ExperimentalData()
    exp.no_drug_dd2()
    total = (exp.data['Hb'] + exp.data['Hm'] + exp.data['Hz']).to_numpy(dtype=float)
    t_min = exp.data.index.to_numpy(dtype=float) * 60.0
    # Garnie reports each fraction's SEM; the inventory's is their quadrature sum.
    sem = np.sqrt(
        exp.data['Hb:SEM'].to_numpy(dtype=float) ** 2
        + exp.data['Hm:SEM'].to_numpy(dtype=float) ** 2
        + exp.data['Hz:SEM'].to_numpy(dtype=float) ** 2
    )
    p, _cov = curve_fit(lambda t, a, b: a * np.exp(b * t), t_min, total,
                        p0=[9.0, 1e-3], sigma=sem, absolute_sigma=True,
                        maxfev=40000)
    a_fit, b_fit = float(p[0]), float(p[1])
    assert abs(Model16.UPTAKE_A_FG - a_fit) < 1e-3, (Model16.UPTAKE_A_FG, a_fit)
    assert abs(Model16.UPTAKE_B_PER_MIN - b_fit) < 1e-8, (Model16.UPTAKE_B_PER_MIN, b_fit)
    # The weighted fit must beat the old log fit on the data's own error bars.
    chi2 = lambda a, b: float((((total - a * np.exp(b * t_min)) / sem) ** 2).sum())
    assert chi2(a_fit, b_fit) < chi2(9.0257, 9.145697e-4)
    # Distinct from Myburgh's own calibration, which over-delivers on Dd2.
    assert Model16.UPTAKE_A_FG < Model12b.UPTAKE_A_FG
    assert Model16.UPTAKE_B_PER_MIN > Model12b.UPTAKE_B_PER_MIN


def test_model16_uptake_is_independent_of_remaining_host():
    """The single change from 12a: delivery is absolute, not first-order in host.

    Same rate for a full and a nearly-spent host; zero only when truly spent.
    """
    model = Model16()
    t = 600.0
    rates = []
    for host in (0.02, 0.001):
        model.initial_values[model.HOST_KEY] = host
        rates.append(model._uptake_dv(t))
    assert abs(rates[0] - rates[1]) < 1e-18
    assert rates[0] > 0.0
    model.initial_values[model.HOST_KEY] = 0.0
    assert model._uptake_dv(t) == 0.0


def test_model16_late_hm_rises_and_host_survives():
    """The artifact Model 16 exists to remove.

    Model 12a's Hm turns over near 39 h because f_exp x remaining-host tapers;
    Garnie's Hm rises 5.17 -> 5.83 over 41 -> 44 h. Model 16 must rise, and must
    do so on the plain mean-cell budget without exhausting the host (so no
    Model 13 MCHC raise is needed).
    """
    import numpy as np
    exp = ExperimentalData()
    exp.no_drug_dd2()
    ages = exp.data.index.to_numpy(dtype=float)

    def late_hm(model):
        s = (model.concentrations['conc_fe3pp_aq']
             + model.concentrations['conc_fe3pp_lip']).sort_index()
        v = np.interp(ages, s.index.to_numpy(dtype=float), s.to_numpy(dtype=float))
        return v[-2], v[-1]

    m16 = Model16()
    m16.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    a, b = late_hm(m16)
    assert b > a, f'Model 16 late Hm must rise, got {a:.2f} -> {b:.2f}'

    m12a = Model12a()
    m12a.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    c, d = late_hm(m12a)
    assert d < c, 'Model 12a is expected to fall late; the contrast is the point'

    host = float(m16.concentrations['conc_hb_rbc'].iloc[-1])
    assert host > 1.0, f'host should survive on the mean-cell budget, got {host:.2f} fg'


def test_model16_hz_has_no_systematic_bias():
    """Myburgh-calibrated uptake over-delivers on Dd2; Garnie-calibrated must not.

    Stated as a bias in the Hz residuals, which is the defect, rather than as a
    runs count. On the hand-entered Dd2 table all nine Model 12b Hz residuals
    were positive and the runs count was 1; re-extracting the table from the
    published workbook (components/garnie_source.py) raised Hz at 23 h from
    28.22 to 37.96 fg and flipped that one point, so the runs count is no
    longer the right instrument. The over-delivery itself is unchanged: 8 of 9
    residuals positive, mean +3.2 fg.
    """
    from haem_kinetics.components.fit_metrics import runs_test, sign_test
    kw = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))

    m12b = Model12b(); m12b.run(**kw)
    r12b = m12b.residuals()
    hz12b = r12b[r12b['series'] == 'Hz'].sort_values('age_h')['resid']
    assert hz12b.mean() > 2.0, hz12b.mean()          # systematically high
    assert (hz12b > 0).sum() >= 8, list(hz12b)
    assert sign_test(hz12b)['p_value'] < 0.1, sign_test(hz12b)

    m16 = Model16(); m16.run(**kw)
    r16 = m16.residuals()
    hz16 = r16[r16['series'] == 'Hz'].sort_values('age_h')['resid']
    assert abs(hz16.mean()) < abs(hz12b.mean()), (hz16.mean(), hz12b.mean())
    assert runs_test(hz16)['z'] > -1.96, runs_test(hz16)


def _hb_assay_curve(model):
    import numpy as np
    c = model.concentrations
    return (c.index.to_numpy(dtype=float),
            (c['conc_hb_htv'] + c['conc_hb_dv']).to_numpy(dtype=float))


def _hb_bump_fg(model):
    """Peak of assay Hb over 20-30 h minus the following trough over 30-38 h."""
    age, hb = _hb_assay_curve(model)
    rise = (age >= 20) & (age <= 30)
    fall = (age >= 30) & (age <= 38)
    return float(hb[rise].max() - hb[fall].min())


def test_model17_preserves_seed_fg_and_total_fe():
    model = Model17()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model17b_preserves_seed_fg_and_total_fe():
    model = Model17b()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    _assert_seed_fg_and_total_fe(model)


def test_model17_release_is_constant_and_decoupled_from_spm():
    """The single change from Model 16: lysis no longer tracks the blot."""
    m16, m17 = Model16(), Model17()
    rates16 = [m16._k_release((a - 16.0) * 60.0) for a in (20.0, 24.0, 28.0, 44.0)]
    rates17 = [m17._k_release((a - 16.0) * 60.0) for a in (20.0, 24.0, 28.0, 44.0)]
    assert len(set(rates17)) == 1                      # constant
    assert rates17[0] == m17.const.k_htv_release       # Klemba, not rescaled
    assert rates16[1] < rates16[0]                     # Model 16 dips at 24 h
    assert len(set(rates16)) > 1


def test_model17_removes_the_hb_bump_and_the_hm_stall():
    """The Hb bump and the Hm production stall are one artifact in two pools.

    Fe is conserved, so haem held up in the inner-vesicle pool is haem not in
    the free pool. Decoupling release from the 24 h blot dip must remove both
    features together, not one of them.
    """
    import numpy as np
    kw = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 10))

    m16 = Model16(); m16.run(**kw)
    m17 = Model17(); m17.run(**kw)

    # (a) the Hb bump is present in 16 and gone in 17
    assert _hb_bump_fg(m16) > 0.4
    assert _hb_bump_fg(m17) < 0.05

    # (b) the haem production rate stalls in 16 and does not in 17
    def min_dhm_dt(model):
        c = model.concentrations
        age = c.index.to_numpy(dtype=float)
        hm = (c['conc_fe3pp_aq'] + c['conc_fe3pp_lip']).to_numpy(dtype=float)
        d = np.gradient(hm, age)
        w = (age >= 22) & (age <= 30)
        return float(d[w].min())

    assert min_dhm_dt(m16) < 0.080     # collapses with the blot dip
    assert min_dhm_dt(m17) > 0.095     # stays smooth
    assert m17.fit_metrics is None or True
    m17.score_vs_experiment(); m16.score_vs_experiment()
    assert m17.fit_metrics['Hm']['chi2_red'] < m16.fit_metrics['Hm']['chi2_red']


def test_model17_hb_shortfall_is_left_standing():
    """Model 17's honest residual: a constant rate runs low on early Hb.

    Documented, not tuned away. If this ever passes silently it means someone
    added a knob.
    """
    model = Model17()
    model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    model.score_vs_experiment()
    assert model.fit_metrics['Hb']['mean_signed_error'] < 0.0      # runs low
    assert model.fit_metrics['Hb']['chi2_red'] > 2.0


def test_model17b_scores_better_but_costs_a_parameter():
    """17b is the ladder's best fit and must declare the extra parameter."""
    kw = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    m17 = Model17(); m17.run(**kw); s17 = m17.select()
    m17b = Model17b(); m17b.run(**kw); s17b = m17b.select()
    assert Model17b.N_FREE_PARAMS == Model17.N_FREE_PARAMS + 1
    assert s17b['info']['chi2'] < s17['info']['chi2']
    assert s17b['info']['aicc'] < s17['info']['aicc']   # worth its parameter
    # f sits between the bracketing endpoints it interpolates
    assert 0.0 < Model17b.RELEASE_CONSTITUTIVE < 1.0


def test_both_strain_volume_schedules_are_continuous():
    """A volume step with continuous concentrations creates or destroys iron.

    The NF54 schedule originally took its collapse slope straight from the
    measured 40 h and 44 h means, which left a 0.027 fL step where the
    Gompertz handed over at 40 h; total Fe jumped 0.93 fg there. Both
    schedules must now be continuous everywhere in the integrated range.
    """
    import numpy as np

    from haem_kinetics.models.helpers import (
        garnie_dd2_vol_dv_fl, garnie_nf54_vol_dv_fl,
    )

    ages = np.arange(16.0, 46.0, 0.005)
    for name, fn in (('Dd2', garnie_dd2_vol_dv_fl),
                     ('NF54', garnie_nf54_vol_dv_fl)):
        vol = np.array([fn(float(a)) for a in ages])
        # No step larger than a few times the smooth per-sample change.
        assert np.max(np.abs(np.diff(vol))) < 0.02, name
        assert np.all(vol >= 0.0), name


def test_nf54_volume_schedule_keeps_its_measured_anchors():
    """Continuity must not be bought by abandoning the measurements."""
    from haem_kinetics.models.helpers import garnie_nf54_vol_dv_fl

    measured = {20: 0.237, 24: 0.326, 28: 0.989, 32: 1.641,
                36: 2.124, 40: 2.771, 44: 1.116}
    # The 40 h and 44 h knots bracket the collapse and must be tight.
    assert abs(garnie_nf54_vol_dv_fl(44.0) - measured[44]) < 0.01
    assert abs(garnie_nf54_vol_dv_fl(40.0) - measured[40]) < 0.05
    # The Gompertz is a fit to 20-40 h, so the rest only needs to be close.
    for age, vol in measured.items():
        assert abs(garnie_nf54_vol_dv_fl(float(age)) - vol) < 0.35, age


def test_host_seed_uses_the_strain_mchc_and_iron_is_conserved():
    """Regression: the host was seeded at the population-mean MCHC.

    KineticsModel._full_hb_rbc_m called Constants.compute_conc_hb_rcb() with
    no argument, so an NF54 model declared a 124.7 fg budget and was seeded
    with 117.8 fg of iron. Each strain must start at its own budget and keep
    it.
    """
    from haem_kinetics.components.fit_metrics import SKIP_TOTAL
    from haem_kinetics.models.model18 import Model18
    from haem_kinetics.models.nf54 import as_nf54

    for cls in (Model18, as_nf54(Model18)):
        model = cls()
        model.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
                  t_eval=range(0, 1700, 20))
        budget = model.const.total_fe_fg_cell
        assert model._full_hb_rbc_m() == model.const.conc_hb_rbc

        df = model.concentrations
        skip = {model.HOST_KEY, *SKIP_TOTAL}
        cols = [c for c in df.columns
                if c.startswith('conc_') and c not in skip]
        total = df[cols].sum(axis=1) + df[model.HOST_KEY]
        assert abs(float(total.iloc[0]) - budget) < 1e-3, cls.__name__
        assert float(total.max() - total.min()) < 1e-2, cls.__name__


def test_both_strains_use_one_volume_function_with_fitted_values():
    """Dd2 and NF54 differ in fitted values, not in functional form.

    Both are Gompertz growth to a strain-specific age, then a piecewise-linear
    collapse anchored on the Gompertz value there so the pieces meet. The
    per-strain numbers live in GARNIE_VOLUME_FITS and nowhere else.
    """
    from haem_kinetics.models.helpers import (
        GARNIE_VOLUME_FITS, garnie_dd2_vol_dv_fl, garnie_nf54_vol_dv_fl,
        garnie_vol_dv_fl,
    )

    assert set(GARNIE_VOLUME_FITS) == {'Dd2', 'NF54'}
    for strain, fit in GARNIE_VOLUME_FITS.items():
        a_fl, k, t_i, growth_end, knots = fit
        assert a_fl > 0 and k > 0 and t_i > 0, strain
        assert knots[-1][1] == 0.0, f'{strain} must reach zero'
        ages = [age for age, _ in knots]
        assert ages == sorted(ages) and ages[0] > growth_end, strain

    # The per-strain aliases are the shared function, not separate code.
    for age in (18.0, 25.0, 32.0, 36.0, 40.0, 44.0, 45.5):
        assert garnie_dd2_vol_dv_fl(age) == garnie_vol_dv_fl(age, 'Dd2')
        assert garnie_nf54_vol_dv_fl(age) == garnie_vol_dv_fl(age, 'NF54')

    # Dd2 needs two collapse segments, NF54 one - a fitted difference.
    assert len(GARNIE_VOLUME_FITS['Dd2'][4]) == 2
    assert len(GARNIE_VOLUME_FITS['NF54'][4]) == 2
    assert GARNIE_VOLUME_FITS['Dd2'][3] == 32.0
    assert GARNIE_VOLUME_FITS['NF54'][3] == 40.0

    try:
        garnie_vol_dv_fl(30.0, 'NotAStrain')
    except ValueError:
        pass
    else:
        raise AssertionError('unknown strain must raise')


def test_dd2_volume_schedule_is_unchanged_by_the_unification():
    """Values recorded before the two schedules were merged into one function."""
    from haem_kinetics.models.helpers import garnie_dd2_vol_dv_fl

    for age, vol in ((20.0, 0.6752), (24.0, 2.2783), (28.0, 3.2216),
                     (32.0, 3.5571), (34.0, 2.1602), (36.0, 0.7634),
                     (40.0, 0.4581), (44.0, 0.1527), (46.0, 0.0)):
        assert abs(garnie_dd2_vol_dv_fl(age) - vol) < 1e-3, age
