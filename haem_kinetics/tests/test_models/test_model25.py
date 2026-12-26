"""Model 25: haemozoin crystallises at the lipid-water interface."""
import numpy as np
import pytest

from haem_kinetics.components.fit_metrics import (
    information_criteria,
    residual_table,
)
from haem_kinetics.models.model22 import Model22
from haem_kinetics.models.model24 import Model24
from haem_kinetics.models.model25 import Model25, LIPID_AREA_REF_FRACT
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


def _hz_at(m, age_h):
    c = m.concentrations
    i = int(np.argmin(np.abs(np.asarray(c.index, dtype=float) - age_h)))
    return float(c['conc_hz'].iloc[i])


def _hm_at(m, age_h):
    c = m.concentrations
    i = int(np.argmin(np.abs(np.asarray(c.index, dtype=float) - age_h)))
    return float(c['conc_fe3pp_aq'].iloc[i] + c['conc_fe3pp_lip'].iloc[i])


def _with_lipid(cls, f):
    return type('X', (cls,), {'VOL_FRACT_LIP': f, 'NF54_VOL_FRACT_LIP': f})


def test_rate_is_first_order_in_lipid_area_and_in_aqueous_haem():
    """v_hz = k_hz . (f_lip/f_ref) . [Fe3]_aq, exactly."""
    m = Model25()
    m.initial_values['conc_fe3pp_aq'] = 1.0e-3
    expected = (
        m.const.k_hz * (Model25.VOL_FRACT_LIP / LIPID_AREA_REF_FRACT) * 1.0e-3
    )
    assert m._hz_rate(0.0) == pytest.approx(expected)
    # linear in lipid: double the fraction, double the rate
    m2 = _with_lipid(Model25, 2 * Model25.VOL_FRACT_LIP)()
    m2.initial_values['conc_fe3pp_aq'] = 1.0e-3
    assert m2._hz_rate(0.0) == pytest.approx(2 * expected)
    # and zero substrate gives zero rate (domain of the physical rate law)
    m.initial_values['conc_fe3pp_aq'] = 0.0
    assert m._hz_rate(0.0) == 0.0


def test_the_normalisation_anchor_recovers_the_literature_constant():
    """At f_ref the rate law collapses to Models 12a-24's k_hz . [Fe3]_aq."""
    m = _with_lipid(Model25, LIPID_AREA_REF_FRACT)()
    m.initial_values['conc_fe3pp_aq'] = 2.5e-4
    assert m._hz_rate(0.0) == pytest.approx(m.const.k_hz * 2.5e-4)


def test_the_old_lipid_term_had_the_wrong_sign():
    """F2, pinned: on the Model 22 chassis LESS lipid gave MORE haemozoin.

    Asad 2021 measured ~40% LESS haemozoin after depleting DV-associated
    neutral lipid. This is the defect Model 25 exists to fix, so it must stay
    visible in the suite.
    """
    base = _hz_at(_run(Model22), 30.0)
    starved = _hz_at(_run(_with_lipid(Model22, 0.1 * Model22.VOL_FRACT_LIP)),
                     30.0)
    assert starved > base, 'Model 22 should wrongly gain Hz when lipid is cut'


def test_lipid_depletion_now_cuts_haemozoin_and_backs_haem_up():
    """The measured phenotype: less Hz, free haem accumulating.

    Asad 2021: ~40% less haemozoin, reduced TAG, vacuoles "without clearly
    developed hemozoin". Objection 1 is that the magnitude is still short, so
    this asserts the SIGN and the direction of both pools, not the 40%.
    """
    for cls, base in ((Model25, Model25.VOL_FRACT_LIP),
                      (as_nf54(Model25), Model25.NF54_VOL_FRACT_LIP)):
        full = _run(cls)
        cut = _run(_with_lipid(cls, 0.1 * base))
        assert _hz_at(cut, 30.0) < _hz_at(full, 30.0)
        assert _hm_at(cut, 30.0) > _hm_at(full, 30.0)


def test_magnitude_objection_is_honest_about_falling_short():
    """Objection 1: ~90% lipid loss drops Hz well short of the measured 40%."""
    drops = []
    for cls, base in ((Model25, Model25.VOL_FRACT_LIP),
                      (as_nf54(Model25), Model25.NF54_VOL_FRACT_LIP)):
        full = _hz_at(_run(cls), 30.0)
        cut = _hz_at(_run(_with_lipid(cls, 0.1 * base)), 30.0)
        drops.append(1.0 - cut / full)
    # right sign, but none of them reaches Asad's ~40%
    assert all(0.0 < d < 0.40 for d in drops), drops


def test_the_fit_is_unchanged_so_the_gain_is_mechanistic_not_numerical():
    """The data cannot distinguish a lipid sink from a lipid surface."""
    for cls24, cls25 in ((Model24, Model25),
                         (as_nf54(Model24), as_nf54(Model25))):
        c24, c25 = _chi2(_run(cls24)), _chi2(_run(cls25))
        assert abs(c25 - c24) < 1.0, (c24, c25)


def test_the_per_strain_lipid_ordering_reverses():
    """Objection 2, pinned: Model 22 needed NF54 high, Model 25 needs it low."""
    assert Model22.NF54_VOL_FRACT_LIP > Model22.VOL_FRACT_LIP
    assert Model25.NF54_VOL_FRACT_LIP < Model25.VOL_FRACT_LIP


def test_no_new_free_parameter():
    """The lipid fraction was already fitted; this rung only re-uses it."""
    assert Model25.N_FREE_PARAMS == Model24.N_FREE_PARAMS


def test_three_objections_are_recorded():
    """AGENTS.md rules 1 and 6: unresolved problems stay visible."""
    doc = ' '.join(Model25.__doc__.split())
    assert 'THE MAGNITUDE IS STILL WRONG' in doc
    assert 'THE PER-STRAIN LIPID DIFFERENCE REVERSES' in doc
    assert 'NUCLEATION VERSUS GROWTH' in doc
    assert 'IDENTIFIABILITY, STATED UP FRONT' in doc


def test_conserves_iron_against_the_host_budget():
    from haem_kinetics.components.fit_metrics import SKIP_TOTAL

    for cls in (Model25, as_nf54(Model25)):
        m = _run(cls)
        df = m.concentrations
        skip = {m.HOST_KEY, *SKIP_TOTAL}
        cols = [c for c in df.columns
                if c.startswith('conc_') and c not in skip]
        total = df[cols].sum(axis=1) + df[m.HOST_KEY]
        assert abs(float(total.iloc[0]) - m.const.total_fe_fg_cell) < 1e-3
        assert float(total.max() - total.min()) < 1e-2


def test_no_negative_species():
    for cls in (Model25, as_nf54(Model25)):
        m = _run(cls)
        assert float(m.concentrations[m.DV_SPECIES].min().min()) >= -1e-9
