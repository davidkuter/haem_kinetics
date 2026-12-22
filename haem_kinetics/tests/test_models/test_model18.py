"""Tests for Model 18 / 18b: the crystal-surface haem reservoir."""
import math

from haem_kinetics.components.constants import Constants
from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.models.model18 import Model18, Model18b
from haem_kinetics.models.surface import (
    CELL_HAEM_COUNT,
    SURFACE_HAEM_PER_FOOTPRINT,
    cell_area_001_ang2,
    cell_area_010_ang2,
    cell_area_100_ang2,
    monolayer_haem_per_crystal_haem,
    unit_cell_volume_ang3,
)

T_SPAN = [0, 1700]
T_EVAL = range(0, 1700, 20)
INIT = [0.018, 0.0, 0.0, 0.36]


def _run(cls):
    model = cls()
    model.run(t=T_SPAN, init=INIT, t_eval=T_EVAL)
    return model


# --- crystallography: no fitted content, so it is pinned exactly -------------

def test_unit_cell_matches_pagola_2000():
    """The Pagola cell computes to 1.4158 nm^3.

    Not 1.407: that is Straaso's refinement, which the Kapishnikov SI uses and
    which an earlier version of surface.py cited as independent confirmation of
    this cell. Pinned tightly enough to keep the two apart.
    """
    assert abs(unit_cell_volume_ang3() / 1000.0 - 1.4158) < 1e-3


def test_monolayer_fraction_carries_an_explicit_coverage_assumption():
    """f_mono = (V_cell / A_face) x (N_f / n_cell) x (2/L + 4/w).

    The N_f / n_cell factor must be visible: it is 1 only because the code
    assumes one unit-cell-thick layer, and an earlier docstring claimed the
    haem count "cancels" and that there was "no coverage amplitude to fit".
    Halving the coverage must halve f_mono.
    """
    w, aspect = 91.0, 10.0
    expected = (unit_cell_volume_ang3() / cell_area_100_ang2()) * (
        SURFACE_HAEM_PER_FOOTPRINT / CELL_HAEM_COUNT
    ) * (2.0 / (w * aspect * 10.0) + 4.0 / (w * 10.0))
    assert abs(monolayer_haem_per_crystal_haem(w, w * aspect) - expected) < 1e-12
    assert SURFACE_HAEM_PER_FOOTPRINT == CELL_HAEM_COUNT


def test_face_choice_moves_the_amplitude_by_a_fifth_not_a_twentieth():
    """The {100} and {010} footprints differ by 21.3%, not the 4% once claimed."""
    ratio = cell_area_100_ang2() / cell_area_010_ang2()
    assert abs(ratio - 1.2125) < 1e-3
    assert cell_area_001_ang2() > cell_area_100_ang2()
    w = 91.0
    f_100 = monolayer_haem_per_crystal_haem(w, 10 * w)
    f_010 = monolayer_haem_per_crystal_haem(
        w, 10 * w, face_area_ang2=cell_area_010_ang2())
    assert abs(f_010 / f_100 - 1.2125) < 1e-3


def test_no_habit_bracket_is_claimed():
    """The withdrawn Kapishnikov 'bracket' must not come back.

    Both endpoints were misreadings of the SI (see surface.habit_note): the
    50x50x500 nm habit is a hypothetical in an in-vitro rate conversion, and the
    103 nm 'tomography' figure divided cell 8's segmented volume by a crystal
    count borrowed from that hypothetical. The amplitude is a free parameter.
    """
    import haem_kinetics.models.surface as surface
    assert not [n for n in dir(surface) if 'KAPISHNIKOV' in n]
    assert 'hypothetical' in surface.habit_note().lower()
    assert Model18.N_FREE_PARAMS == 3


# --- the model ---------------------------------------------------------------

def test_model18_monolayer_is_slaved_to_crystal_mass():
    """n_ads / n_Hz is f_mono at every age, seed included - the model's one
    structural prediction, and what distinguishes it from the lipid buffer."""
    model = _run(Model18)
    ratio = model.concentrations['conc_fe3pp_ads'] / model.concentrations['conc_hz']
    assert abs(float(ratio.max()) - model.f_mono) < 1e-9
    assert abs(float(ratio.min()) - model.f_mono) < 1e-9


def test_model18_seeds_the_monolayer_out_of_the_crystal_not_on_top():
    """Hz(0) + ads(0) must equal the Model 17 seed, so the comparison is
    like-for-like rather than 1.1 fg of extra DV iron."""
    model = _run(Model18)
    row = model.concentrations.iloc[0]
    seeded = float(row['conc_hz'] + row['conc_fe3pp_ads'])
    assert abs(seeded - 0.36 * Constants().mw_fe) < 0.05


def test_model18_removes_the_lipid_reservoir():
    model = _run(Model18)
    assert model._exchange_rate() == 0.0
    assert float(model.concentrations['conc_fe3pp_lip'].abs().max()) < 1e-12


def test_model18_preserves_seed_fg_and_total_fe():
    for cls in (Model18, Model18b):
        model = _run(cls)
        df = model.concentrations
        cols = [c for c in df.columns if c.startswith('conc_') and c not in (
            'conc_hb_assay', 'conc_hb_dv_obs', 'conc_fe3pp_free')]
        tot = df[cols].sum(axis=1)
        budget = model.const.total_fe_fg_cell
        assert abs(float(tot.iloc[0]) - budget) < 0.5
        assert abs(float(tot.iloc[-1]) - budget) < 0.5
        assert float(tot.max() - tot.min()) < 1e-3
        for col in cols:
            assert float(df[col].min()) > -1e-6


def test_model18_crystallisation_rate_law_is_unchanged():
    """The monolayer adds a sink, it does not re-write dHz/dt = k_hz [Fe3]_aq."""
    model = Model18()
    model.initial_values['conc_fe3pp_aq'] = 1.5e-3
    assert abs(model._hz_rate(0.0) - model.const.k_hz * 1.5e-3) < 1e-18


def test_model18_is_not_a_relabel_of_its_chassis():
    """Guards against the failure mode that killed two earlier builds.

    Hm must move and Hb must not: the reservoir has no back-action on
    haemoglobin, so the whole effect is in the free-haem series. Both halves are
    asserted, because the second is the honest limit of what Model 18 does.
    """
    from haem_kinetics.models.model16 import Model16
    e = _run(Model18)
    base = Model16()
    base.run(t=T_SPAN, init=INIT, t_eval=T_EVAL)
    e.score_vs_experiment()
    base.score_vs_experiment()
    assert (base.fit_metrics['Hm']['chi2_red']
            - e.fit_metrics['Hm']['chi2_red']) > 2.0
    assert abs(e.fit_metrics['Hb']['chi2_red']
               - base.fit_metrics['Hb']['chi2_red']) < 1e-6
    hb_diff = (e.concentrations['conc_hb_assay']
               - base.concentrations['conc_hb_assay']).abs().max()
    assert float(hb_diff) < 1e-6


def test_free_haem_tracks_crystal_mass_not_surface_area_all_nine_points():
    """Model 18's one amplitude-free claim, tested on every point.

    SEM-weighted least squares of Hm = c Hz^p through the origin. The earlier
    version of this test compared unweighted CVs after dropping the 23 h point,
    which is the series' largest ratio - i.e. it dropped the point that decides
    the comparison. With all nine points the CV comparison reverses (23.3%
    against 19.9%), so the CV statistic is withdrawn; the weighted fit below
    supports the same conclusion without excluding anything.
    """
    data = ExperimentalData()
    data.no_drug_dd2()
    df = data.data
    hm = list(df['Hm'])
    hz = list(df['Hz'])
    sem = list(df['Hm:SEM'])

    def chi2_for(p):
        x = [z ** p for z in hz]
        c = (sum(h * xi / s ** 2 for h, xi, s in zip(hm, x, sem))
             / sum(xi * xi / s ** 2 for xi, s in zip(x, sem)))
        return sum(((c * xi - h) / s) ** 2 for h, xi, s in zip(hm, x, sem)), c

    chi2_mass, c_mass = chi2_for(1.0)
    chi2_area, _ = chi2_for(2.0 / 3.0)
    assert len(hm) == 9
    assert chi2_mass < 10.0            # ~6.6 over 8 dof
    assert chi2_area > 4.0 * chi2_mass  # ~28.2
    assert abs(c_mass - 0.0642) < 5e-4


def test_the_withdrawn_cv_statistic_really_does_reverse():
    """Pins the reason the CV comparison was withdrawn, so it is not restored."""
    data = ExperimentalData()
    data.no_drug_dd2()
    df = data.data

    def cv(v):
        n = len(v)
        mean = sum(v) / n
        return math.sqrt(sum((x - mean) ** 2 for x in v) / (n - 1)) / mean

    linear = list(df['Hm'] / df['Hz'])
    two_thirds = list(df['Hm'] / df['Hz'] ** (2.0 / 3.0))
    assert cv(linear) > cv(two_thirds)        # 23.3% vs 19.9% - reversed
    kept = df.drop(index=23)
    assert cv(list(kept['Hm'] / kept['Hz'])) < cv(
        list(kept['Hm'] / kept['Hz'] ** (2.0 / 3.0)))


def test_23h_is_not_the_largest_sem_in_the_series():
    """44 h is, at 1.699 against 0.9283 - an earlier doc claim to the contrary."""
    data = ExperimentalData()
    data.no_drug_dd2()
    sem = data.data['Hm:SEM']
    assert sem.idxmax() == 44
