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
