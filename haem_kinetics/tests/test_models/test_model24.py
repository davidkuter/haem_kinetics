"""Model 24: Dd2's clock reads measured protease, not a transport proxy."""
import math

import numpy as np
import pytest

from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.components.fit_metrics import (
    information_criteria,
    residual_table,
)
from haem_kinetics.models.helpers import garnie_pm_amount_scale
from haem_kinetics.models.model23 import Model23
from haem_kinetics.models.model24 import Model24, S_PM_REF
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


def test_the_clock_is_first_order_in_measured_protease():
    """k ~ s_PM(t) exactly: exponent 1, no fitted power."""
    m = Model24()
    for age in (20, 28, 36, 44):
        t = (age - 16) * 60.0
        expected = m.K_LYSIS_REF_PER_MIN * garnie_pm_amount_scale(t) / S_PM_REF
        assert m._k_release(t) == pytest.approx(expected), age
    # normalised to 1 at the first scored age
    assert m._k_release(240.0) == pytest.approx(m.K_LYSIS_REF_PER_MIN)


def test_the_old_clock_was_algebraically_tied_to_transport():
    """Why Model 23's Dd2 clock had to go: it only damped the delivery law.

    With delivery = A B exp(B t) and k = K exp(a B t), the quasi-steady pool
    is (AB/K) exp((1-a) B t) - a rescaling, not a second process. Solving
    the measurement for a returns 2/3 for Dd2, which is where Model 19's
    "geometry" actually came from.
    """
    m = Model23()
    e = ExperimentalData()
    e.load_strain('Dd2')
    B = m.UPTAKE_B_PER_MIN
    span = (e.time[-1] - e.time[0]) * 60.0
    hb_rise = e.hb[-1][0] / e.hb[0][0]
    implied_a = 1.0 - math.log(hb_rise) / math.log(math.exp(B * span))
    assert implied_a == pytest.approx(2.0 / 3.0, abs=0.02), implied_a
    # NF54 needs no damping at all, which is why one exponent cannot serve both
    e2 = ExperimentalData()
    e2.load_strain('NF54')
    m2 = as_nf54(Model23)()
    span2 = (e2.time[-1] - e2.time[0]) * 60.0
    a2 = 1.0 - math.log(e2.hb[-1][0] / e2.hb[0][0]) / math.log(
        math.exp(m2.UPTAKE_B_PER_MIN * span2))
    assert abs(a2) < 0.1, a2


def test_haemozoin_is_the_inventory_so_it_is_not_an_independent_series():
    """The obvious alternative fails the same test as the exponential."""
    for strain in ('Dd2', 'NF54'):
        e = ExperimentalData()
        e.load_strain(strain)
        hz = e.hz[-1][0] / e.hz[0][0]
        tot = ((e.hb[-1][0] + e.hm[-1][0] + e.hz[-1][0])
               / (e.hb[0][0] + e.hm[0][0] + e.hz[0][0]))
        assert hz / tot == pytest.approx(1.0, abs=0.05), (strain, hz / tot)


def test_s_pm_is_independent_of_the_delivery_fit():
    """The whole point: the rising term must not be a function of B.

    Perturbing the delivery exponent must leave the clock untouched.
    """
    m = Model24()
    bumped = type('X', (Model24,), {'UPTAKE_B_PER_MIN':
                                    Model24.UPTAKE_B_PER_MIN * 1.5})()
    for age in (20, 32, 44):
        t = (age - 16) * 60.0
        assert bumped._k_release(t) == pytest.approx(m._k_release(t)), age
    # Model 23's clock, by contrast, moves with B
    m23 = Model23()
    b23 = type('Y', (Model23,), {'UPTAKE_B_PER_MIN':
                                 Model23.UPTAKE_B_PER_MIN * 1.5})()
    assert b23._k_release(1680.0) != pytest.approx(m23._k_release(1680.0))


def test_improves_dd2_and_leaves_nf54_identical():
    d23, d24 = _run(Model23), _run(Model24)
    n23, n24 = _run(as_nf54(Model23)), _run(as_nf54(Model24))
    assert _chi2(n24) == pytest.approx(_chi2(n23), rel=1e-9)
    assert d24.fit_metrics['Hb']['chi2_red'] == pytest.approx(0.41, abs=0.05)
    assert d24.fit_metrics['Hb']['chi2_red'] < d23.fit_metrics['Hb']['chi2_red']
    assert _chi2(d24) < _chi2(d23)


def test_the_dd2_residual_has_no_trend():
    e = ExperimentalData()
    e.load_strain('Dd2')
    m = _run(Model24)
    idx = m.concentrations.index.to_numpy(float)
    hb = m.concentrations['conc_hb_assay'].to_numpy(float)
    z = np.array([(float(np.interp(a, idx, hb)) - e.hb[i][0]) / e.hb[i][1]
                  for i, a in enumerate(e.time)])
    assert abs(z).max() < 1.5, z
    assert abs(float(np.corrcoef(np.array(e.time, float), z)[0, 1])) < 0.4


def test_all_four_objections_are_recorded():
    """AGENTS.md rule 1 and 6: the unresolved problems must be visible.

    Objection 0 is the one that matters most and was added after the project
    owner asked which hydrolase actually does this: Klonis 2007 assigns the
    membrane step to a PHOSPHOLIPASE and the Hb step to the proteases, so
    s_PM is the wrong enzyme class for this term.
    """
    doc = ' '.join(Model24.__doc__.split())
    assert 'THE ENZYME CLASS IS WRONG' in doc
    assert 'PHOSPHOLIPASES' in doc
    assert 'THE BLOT IS NF54 MATERIAL' in doc
    assert 'IT CONTRADICTS NF54' in doc
    assert 'THE FIT CANNOT DISCRIMINATE' in doc
    # and the rung must not claim s_PM measures the lysing enzyme
    assert 'NOT A MEASUREMENT OF THE ENZYME THAT DOES THIS JOB' in doc


def test_adding_the_protease_term_to_nf54_makes_it_worse():
    """Objection 2, pinned: the mechanism is contradicted by the other strain."""
    base = _chi2(_run(as_nf54(Model24)))
    forced = type('X', (as_nf54(Model24),), {'CLOCK': 'protease'})
    assert _chi2(_run(forced)) > base * 1.5


def test_conserves_iron_against_the_host_budget():
    from haem_kinetics.components.fit_metrics import SKIP_TOTAL

    for cls in (Model24, as_nf54(Model24)):
        m = _run(cls)
        df = m.concentrations
        skip = {m.HOST_KEY, *SKIP_TOTAL}
        cols = [c for c in df.columns
                if c.startswith('conc_') and c not in skip]
        total = df[cols].sum(axis=1) + df[m.HOST_KEY]
        assert abs(float(total.iloc[0]) - m.const.total_fe_fg_cell) < 1e-3
        assert float(total.max() - total.min()) < 1e-2
