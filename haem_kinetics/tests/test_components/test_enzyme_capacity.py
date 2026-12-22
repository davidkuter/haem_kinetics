"""The digestive capacity implied by peptide kcat, checked against the cell.

This pins the ~1000x overstatement documented in docs/enzyme_kinetics.md so it
cannot drift silently. Nothing here is fitted: the check uses the enzyme
amounts, the peptide kcat values, the host cell's haemoglobin content and the
observed duration of the trophozoite stage.
"""
import pytest

from haem_kinetics.components.constants import Constants
from haem_kinetics.models.model19 import Model19

#: Mean mass of one globin chain plus its haem (g/mol).
MW_HB_MONOMER = 16100.0

PLASMEPSINS = ('plm_1', 'plm_2', 'hap', 'plm_4')


def _capacity_pg_per_min(m, age_h):
    """Zero-order digestive capacity in pg Hb/min."""
    c = m.const
    t = (age_h - 16.0) * 60.0
    rate_m_per_min = sum(
        c.k_enzymes[e]['kcat'] * 60.0 * m._enzyme_conc(e, t)
        for e in PLASMEPSINS)
    return rate_m_per_min * 4.0 * m._vol_dv(t) * MW_HB_MONOMER * 1e12


@pytest.fixture(scope='module')
def model():
    m = Model19()
    m.run(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36],
          t_eval=range(0, 1700, 20), plot=None)
    return m


def test_capacity_is_age_invariant(model):
    """Enzyme AMOUNT per parasite is fixed, so the lumen volume cancels."""
    caps = [_capacity_pg_per_min(model, a) for a in (20, 26, 32, 38, 44)]
    assert max(caps) - min(caps) < 1e-6 * max(caps), caps
    assert caps[0] == pytest.approx(20.84, rel=0.02)


def test_peptide_kcat_overstates_capacity_by_about_1000x(model):
    """The whole point: 88 seconds to eat the cell, against ~28 hours."""
    c = Constants()
    hb_pg = c.total_fe_fg_cell / c.fe_fg_per_pg_hb()
    cap = _capacity_pg_per_min(model, 32)

    minutes_to_clear_cell = hb_pg / cap
    assert minutes_to_clear_cell < 2.0, minutes_to_clear_cell

    observed = hb_pg / ((44.0 - 20.0) * 60.0)
    assert cap / observed == pytest.approx(981, rel=0.05)


# --- R10: why a kcat rescale cannot remove the vesicle ----------------------

def test_lumen_hb_is_saturating_at_the_observed_level(model):
    """The structural reason R10 fails, independent of any kcat value.

    For a single Hb pool to hold a stable standing level, digestion must rise
    with Hb - i.e. [Hb] must be at or below Km. At the haemoglobin level the
    measurement requires, the lumen sits far above every native-table Km, so
    v_dig is Hb-independent and dHb/dt = v_up - Vmax has no stable fixed
    point. Rescaling kcat moves Vmax but never the order of the reaction.
    """
    from haem_kinetics.models.native_hb import NATIVE_HB_ENZYMES

    c = model.const
    kms = [c.k_enzymes_native[e]['Km'] for e in NATIVE_HB_ENZYMES]
    smallest_km = min(kms)
    assert smallest_km == pytest.approx(0.49e-6)

    # 1-2 fg of Fe as Hb is what Garnie measures in the Dd2 DV; express it as
    # a lumen tetramer concentration at the measured volumes.
    from haem_kinetics.models.helpers import garnie_vol_dv_fl
    for age, hb_fg in ((26.0, 2.105), (32.0, 1.992), (44.0, 1.976)):
        vol_l = garnie_vol_dv_fl(age, 'Dd2') * 1e-15
        conc_tet = hb_fg / (vol_l * 1e15 * 55.845) / 4.0
        assert conc_tet / smallest_km > 10.0, (age, conc_tet / smallest_km)
