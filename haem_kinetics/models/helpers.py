"""Shared kinetic helpers."""
import math
from typing import Tuple


# Garnie, Egan & Wicht, Commun. Biol. (2025) Fig. 2B — Dd2 aqueous DV lumen.
# https://doi.org/10.1038/s42003-025-08991-z
# Growth: Gompertz Y = A·exp(−exp(−k·(age−t_i))); A = 3.7 fL is the published
# Dd2 peak (plateau begins near 32 h). k and t_i are reconstructed by least
# squares to mean lumen volumes in data/garnie/phrodo_Dd2.xlsx at 20, 24, 32 h
# (the paper does not print fit coefficients).
# Collapse: linear to (46 h, 0) as published; slope from 36 h and 40 h means
# constrained through that point. 32–36 h is a linear join between the two
# published pieces (Garnie fitted growth and collapse separately).
_DD2_GOMPERTZ_A_FL = 3.7
_DD2_GOMPERTZ_K_PER_H = 0.31377421
_DD2_GOMPERTZ_TI_H = 21.69318223
_DD2_GROWTH_END_H = 32.0
_DD2_COLLAPSE_START_H = 36.0
_DD2_COLLAPSE_END_H = 46.0
_DD2_COLLAPSE_SLOPE_FL_PER_H = 0.07634190716418995


def _dd2_gompertz_fl(age_h: float) -> float:
    return _DD2_GOMPERTZ_A_FL * math.exp(
        -math.exp(-_DD2_GOMPERTZ_K_PER_H * (age_h - _DD2_GOMPERTZ_TI_H))
    )


def _dd2_gompertz_dfl_per_h(age_h: float) -> float:
    y = _dd2_gompertz_fl(age_h)
    return y * _DD2_GOMPERTZ_K_PER_H * math.exp(
        -_DD2_GOMPERTZ_K_PER_H * (age_h - _DD2_GOMPERTZ_TI_H)
    )


def garnie_dd2_vol_dv_fl(age_h: float) -> float:
    """Dd2 DV lumen volume (fL) vs hours post-invasion (Garnie Fig. 2B form)."""
    if age_h <= _DD2_GROWTH_END_H:
        return _dd2_gompertz_fl(age_h)
    v_growth_end = _dd2_gompertz_fl(_DD2_GROWTH_END_H)
    v_collapse_start = _DD2_COLLAPSE_SLOPE_FL_PER_H * (
        _DD2_COLLAPSE_END_H - _DD2_COLLAPSE_START_H
    )
    if age_h < _DD2_COLLAPSE_START_H:
        span = _DD2_COLLAPSE_START_H - _DD2_GROWTH_END_H
        frac = (age_h - _DD2_GROWTH_END_H) / span
        return v_growth_end + frac * (v_collapse_start - v_growth_end)
    return _DD2_COLLAPSE_SLOPE_FL_PER_H * (_DD2_COLLAPSE_END_H - age_h)


def garnie_dd2_dvol_dv_fl_per_h(age_h: float) -> float:
    """dV/d(age_h) in fL/h for garnie_dd2_vol_dv_fl."""
    if age_h <= _DD2_GROWTH_END_H:
        return _dd2_gompertz_dfl_per_h(age_h)
    v_growth_end = _dd2_gompertz_fl(_DD2_GROWTH_END_H)
    v_collapse_start = _DD2_COLLAPSE_SLOPE_FL_PER_H * (
        _DD2_COLLAPSE_END_H - _DD2_COLLAPSE_START_H
    )
    if age_h < _DD2_COLLAPSE_START_H:
        span = _DD2_COLLAPSE_START_H - _DD2_GROWTH_END_H
        return (v_collapse_start - v_growth_end) / span
    return -_DD2_COLLAPSE_SLOPE_FL_PER_H


# Garnie, Egan & Wicht, Commun. Biol. (2025) — NF54 aqueous DV lumen.
# Mean "Calculated DV Volume" per timepoint from
# data/garnie/pHrodo NF54.xlsx, sheets T20-T44 (n = 12-23 cells per age):
#
#   20 h 0.237   24 h 0.326   28 h 0.989   32 h 1.641
#   36 h 2.124   40 h 2.771   44 h 1.116   (fL)
#
# NF54's DV is a materially different organelle trajectory from Dd2's: it
# peaks at 40 h and 2.77 fL where Dd2 peaks at 32 h and 3.70 fL, so NF54
# cannot be run on the Dd2 schedule. Same functional form as Dd2 for
# comparability: Gompertz through the rising phase (20-40 h, least squares,
# R^2 = 0.993), then linear collapse through the measured 40 h and 44 h means,
# which reaches zero at 46.7 h — consistent with rupture and with Dd2's 46 h.
#
# Caveat: the 20 h and 24 h sheets record one volume repeated for every cell
# (sd = 0), i.e. a single estimate rather than a per-cell mean, so the two
# earliest knots are weaker than the rest. They are the two the Gompertz fits
# worst (0.141 against 0.237; 0.445 against 0.326).
_NF54_GOMPERTZ_A_FL = 4.2346
_NF54_GOMPERTZ_K_PER_H = 0.10299871
_NF54_GOMPERTZ_TI_H = 31.88585461
_NF54_GROWTH_END_H = 40.0
_NF54_COLLAPSE_SLOPE_FL_PER_H = -0.41371
_NF54_COLLAPSE_END_H = 46.70


def _nf54_gompertz_fl(age_h: float) -> float:
    return _NF54_GOMPERTZ_A_FL * math.exp(
        -math.exp(-_NF54_GOMPERTZ_K_PER_H * (age_h - _NF54_GOMPERTZ_TI_H))
    )


def garnie_nf54_vol_dv_fl(age_h: float) -> float:
    """NF54 DV lumen volume (fL) vs hours post-invasion."""
    if age_h <= _NF54_GROWTH_END_H:
        return _nf54_gompertz_fl(age_h)
    # Linear collapse through the measured 40 h and 44 h means, to zero at
    # 46.7 h. Clamped at zero: beyond rupture there is no lumen, and a
    # negative volume would make the concentration ODEs undefined rather than
    # merely wrong.
    return max(0.0, -_NF54_COLLAPSE_SLOPE_FL_PER_H
               * (_NF54_COLLAPSE_END_H - age_h))


def garnie_nf54_dvol_dv_fl_per_h(age_h: float) -> float:
    """d(NF54 lumen volume)/d(age) in fL/h."""
    if age_h <= _NF54_GROWTH_END_H:
        y = _nf54_gompertz_fl(age_h)
        return y * _NF54_GOMPERTZ_K_PER_H * math.exp(
            -_NF54_GOMPERTZ_K_PER_H * (age_h - _NF54_GOMPERTZ_TI_H)
        )
    return _NF54_COLLAPSE_SLOPE_FL_PER_H


def garnie_nf54_vol_dv_L(
    t_min: float,
    parasite_t0_h: float = 16.0,
) -> Tuple[float, float]:
    """NF54 DV lumen volume (L) and dV/dt (L/min) at simulation time t_min."""
    age_h = parasite_t0_h + t_min / 60.0
    vol_L = garnie_nf54_vol_dv_fl(age_h) * 1e-15
    dvol_L_per_min = garnie_nf54_dvol_dv_fl_per_h(age_h) * 1e-15 / 60.0
    return vol_L, dvol_L_per_min


def garnie_dd2_vol_dv_L(
    t_min: float,
    parasite_t0_h: float = 16.0,
) -> Tuple[float, float]:
    """
    Dd2 DV lumen volume (L) and dV/dt (L/min) at simulation time t_min.

    Simulation t is minutes from parasite_t0_h. Volume is the Garnie aqueous
    lumen (Hz excluded). Not an uptake law.
    """
    age_h = parasite_t0_h + t_min / 60.0
    vol_fl = garnie_dd2_vol_dv_fl(age_h)
    dvol_fl_per_h = garnie_dd2_dvol_dv_fl_per_h(age_h)
    vol_L = vol_fl * 1e-15
    dvol_L_per_min = dvol_fl_per_h * 1e-15 / 60.0
    return vol_L, dvol_L_per_min


#: Per-strain aqueous-lumen schedules, both from Garnie pHrodo measurements.
VOLUME_SCHEDULES = {
    'Dd2': garnie_dd2_vol_dv_L,
    'NF54': garnie_nf54_vol_dv_L,
}


def variable_dv_volume_L(
    t_min: float,
    parasite_t0_h: float = 16.0,
    strain: str = 'Dd2',
) -> Tuple[float, float]:
    """
    Variable DV lumen volume (L) and dV/dt (L/min) at simulation time t_min.

    Generic bookkeeping API. `strain` selects the measured schedule; Dd2 is the
    default because the ladder is scored against Dd2. The two are not
    interchangeable - NF54's lumen peaks at 40 h / 2.77 fL against Dd2's 32 h /
    3.70 fL.
    """
    try:
        schedule = VOLUME_SCHEDULES[strain]
    except KeyError:
        raise ValueError(
            f'unknown strain {strain!r}; known: {sorted(VOLUME_SCHEDULES)}'
        ) from None
    return schedule(t_min, parasite_t0_h)


def fraction_exp_growth(t: float, a: float = 0.1578, b: float = 0.001102) -> float:
    """Fractional exponential growth for Hb uptake (t in minutes from 16 h).

    Phenomenological accelerating rate of remaining host Hb — not V_DV(t).
    Empirically fit to cumulative DV Fe (see docs/models/model2.md).
    """
    return a * b * math.exp(b * t)


# Garnie Fig. 5B Dd2 delivery-phase break (hours post-invasion), not fitted.
# Simulation t is minutes from 16 h, so t_break = (29 − 16) × 60 = 780 min.
F_EXP_BREAK_AGE_H = 29.0
F_EXP_PARASITE_T0_H = 16.0
F_EXP_BREAK_T_MIN = (F_EXP_BREAK_AGE_H - F_EXP_PARASITE_T0_H) * 60.0

# Elliott et al., PNAS (2008) 105:2463 — cytostomal SHV pathway "increases its
# contribution to total hemoglobin uptake" once the parasite is a trophozoite
# (defined there as 24–30 h post-invasion). Independent of Garnie Fe inventory.
ELLIOTT_CYTOSTOME_START_AGE_H = 24.0
ELLIOTT_CYTOSTOME_MATURE_AGE_H = 30.0


def elliott_cytostome_maturity(
    t_min: float,
    parasite_t0_h: float = F_EXP_PARASITE_T0_H,
    start_age_h: float = ELLIOTT_CYTOSTOME_START_AGE_H,
    mature_age_h: float = ELLIOTT_CYTOSTOME_MATURE_AGE_H,
) -> float:
    """Smooth 0→1 cytostomal-delivery maturity from Elliott 2008 (not Garnie).

    Hermite smoothstep over the 24–30 h trophozoite window when the cytostome
    becomes a major continuous uptake path. Before 24 h the gate is 0: ring
    uptake is Elliott's one-shot Big Gulp, not Myburgh's continuous exponential.
    After 30 h the gate is 1 (full Myburgh rate). No free amplitude.
    """
    age_h = parasite_t0_h + t_min / 60.0
    if age_h <= start_age_h:
        return 0.0
    if age_h >= mature_age_h:
        return 1.0
    x = (age_h - start_age_h) / (mature_age_h - start_age_h)
    return x * x * (3.0 - 2.0 * x)


def two_phase_a_late(
    a_early: float,
    b_early: float,
    b_late: float,
    t_break_min: float = F_EXP_BREAK_T_MIN,
) -> float:
    """Late prefactor so f_exp is continuous at t_break.

    a_l b_l exp(b_l t*) = a_e b_e exp(b_e t*). b_late must be > 0.
    """
    return a_early * (b_early / b_late) * math.exp((b_early - b_late) * t_break_min)


def fraction_exp_growth_two_phase(
    t: float,
    a_early: float,
    b_early: float,
    a_late: float,
    b_late: float,
    t_break_min: float = F_EXP_BREAK_T_MIN,
) -> float:
    """Two-phase f_exp(t); still a specific rate of remaining host Hb.

    Same constitutive class as fraction_exp_growth: mole rate = f(t)·n_host.
    The break is Garnie Fig. 5B (29 h), not a fitted knot. Callers should
    set a_late = two_phase_a_late(...) so f_exp is continuous at t_break.
    """
    if t < t_break_min:
        return fraction_exp_growth(t, a_early, b_early)
    return fraction_exp_growth(t, a_late, b_late)


def enzyme_logistic_scale(
    t_min: float,
    parasite_t0_h: float = 16.0,
    t_mid_h: float = 26.0,
    steepness: float = 0.35,
) -> float:
    """
    Unused by the active ladder (legacy Models 5–6 only).

    Not from a paper: a logistic from ~0 at 16 h contradicts Garnie Fig. 3
    (PM I/IV already present at 20 h). Active Model 3 uses
    garnie_pm_amount_scale instead.
    """
    age_h = parasite_t0_h + t_min / 60.0
    return 1.0 / (1.0 + math.exp(-steepness * (age_h - t_mid_h)))


# Garnie Fig. 3 (NF54), Figshare “PM I and PM IV raw data_enzyme analysis.xlsx”
# https://doi.org/10.6084/m9.figshare.28801805
# Sheet column “Average of Percent values”: mean blot % of total PM signal
# (amount per 50k parasites), n = 4 except 24 h where the spreadsheet drops one
# replicate (PM I: NF2 3.415; PM IV: NF1 0.23) and 28 h in PM IV (NF1 6.98).
# Amount, not vs BiP. Immunoblot ≠ the Dd2 Hb/Hm/Hz scoring target.
#
# THE 24 h DIP IS REAL, and this project previously had that backwards.
# It was recorded as an artefact of the dropped replicate and used to justify
# decoupling lysis from the blot (Model 17). Checking the raw sheet:
#
#   PM I  24 h replicates: 5.84, 3.42, 10.01, 7.54   (20 h mean 9.74)
#   PM IV 24 h replicates: 0.23, 0.82,  4.98, 10.06  (20 h mean 7.28)
#
# every series is below its own 20 h and 28 h value, in two independent
# proteases across four blots. Averaging all four replicates instead of the
# sheet's three gives s_PM(24 h) = 0.2555 against the shipped 0.3117 — the
# exclusion makes the dip SHALLOWER, so the shipped knots are the conservative
# choice and are kept. Dropping the dip is not supported by the source.
_GARNIE_PM_AGES_H = (20.0, 24.0, 28.0, 32.0, 36.0, 40.0, 44.0)
_GARNIE_PM_I_PERCENT = (
    9.7395, 7.796667, 11.15625, 16.206, 17.22275, 19.62675, 19.348,
)
_GARNIE_PM_IV_PERCENT = (
    7.27675, 5.286667, 10.050333, 14.97225, 19.48, 22.1955, 22.77275,
)


def _garnie_mean_pm_percent() -> Tuple[float, ...]:
    return tuple(
        0.5 * (a + b)
        for a, b in zip(_GARNIE_PM_I_PERCENT, _GARNIE_PM_IV_PERCENT)
    )


def _garnie_pm_scale_knots() -> Tuple[float, ...]:
    """s_PM at blot ages; plateau (mean of 40 h and 44 h) = 1."""
    mean_pct = _garnie_mean_pm_percent()
    plateau = 0.5 * (mean_pct[-2] + mean_pct[-1])
    return tuple(m / plateau for m in mean_pct)


def _interp_hold(x: float, xs: Tuple[float, ...], ys: Tuple[float, ...]) -> float:
    """Piecewise-linear interpolation; hold at first/last knot outside the range."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if x <= xs[i + 1]:
            w = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + w * (ys[i + 1] - ys[i])
    return ys[-1]


def garnie_pm_amount_scale(
    t_min: float,
    parasite_t0_h: float = 16.0,
) -> float:
    """
    Relative plasmepsin amount s_PM(age) from Garnie Fig. 3 (mean of PM I and IV).

    Plateau (40–44 h) = 1. Ages 16–20 h held at the first measured (20 h) point.
    Applied to all haem-releasing proteases (only I and IV were blotted).

    WHAT THIS IS ACTUALLY FOR. s_PM enters the ladder in two places and only
    one of them carries anything:

      (a) Model 3 onward, the protease schedule
          [E](t) = s_PM(t) · n_E / V_DV(t)
          INERT. Switching it off moves chi2 by 0.0001 out of 38.94, and
          Model 3 — whose single documented change IS this schedule — is a
          numerical relabel of Model 2b (identical chi2_red to 4 dp). The
          proteases run at ~1300x excess, so lumen Hb never accumulates and
          digestion is delivery-limited. Every rung from 3 up carries this
          term and none of them is affected by it.

      (b) Model 6 onward, the inner-vesicle lysis clock
          k_release(t) = k_htv_release · s_PM(t)
          LOAD-BEARING. Switching it off costs ~15 chi2 (38.94 -> 54.39,
          Hb chi2_red 2.85 -> 4.59). This is the only reason s_PM is in the
          model at all.

    Both pinned by test_spm_in_the_enzyme_term_is_inert_but_in_the_release_term_is_not
    and test_model3_is_a_numerical_relabel_of_model2b.

    OPEN QUESTION, and it is a real one. In role (b) s_PM is not functioning
    as a plasmepsin measurement. It is functioning as an empirical
    DV-maturation curve that happens to have been obtained by blotting
    plasmepsins. Nothing here argues that an aspartic protease acting on
    haemoglobin sets the rate at which a transport-vesicle membrane lyses, and
    the ladder should not be read as claiming it does. What s_PM supplies is a
    measured, mostly monotone maturation time course with a reproducible dip
    at 24 h. A mechanistic replacement — whatever actually lyses the inner
    vesicle — is the honest next step, and would also remove the awkwardness
    that this curve is NF54 data driving Dd2 runs (see constants.py).
    """
    age_h = parasite_t0_h + t_min / 60.0
    return _interp_hold(age_h, _GARNIE_PM_AGES_H, _garnie_pm_scale_knots())


def lipid_aqueous_fraction(vol_fract_lip: float, k_partition: float) -> float:
    """
    Equilibrium aqueous fraction of total Fe(III) for DV-referenced amounts.

    Same formula as Constants.compute_lipid_seq_constant().
    """
    return (1.0 - vol_fract_lip) / (1.0 + vol_fract_lip + vol_fract_lip * k_partition)


def lipid_over_aq_ratio(vol_fract_lip: float, k_partition: float) -> float:
    """Equilibrium ratio [Fe3]_lip / [Fe3]_aq for DV-referenced concentrations."""
    phi = lipid_aqueous_fraction(vol_fract_lip, k_partition)
    if phi <= 0.0 or phi >= 1.0:
        raise ValueError(f'Invalid aqueous fraction phi={phi}')
    return (1.0 - phi) / phi
