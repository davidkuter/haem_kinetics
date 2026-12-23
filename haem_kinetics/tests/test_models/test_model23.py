"""Model 23: the lysis clock takes a different FORM in each strain."""
import math

import numpy as np
import pytest

from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.components.fit_metrics import (
    information_criteria,
    residual_table,
)
from haem_kinetics.models.model19 import Model19
from haem_kinetics.models.model22 import Model22
from haem_kinetics.models.model23 import Model23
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


def test_the_two_strains_use_different_clock_forms():
    """The rung's whole content, and it is a change in KIND, not degree."""
    assert Model23().CLOCK == 'growth'
    assert as_nf54(Model23)().CLOCK == 'volume'
    # Every earlier rung shares one form.
    assert not hasattr(Model22, 'NF54_CLOCK')

    d, n = Model23(), as_nf54(Model23)()
    # Dd2's clock must be monotonic; NF54's must dip where its lumen peaks.
    kd = [d._k_release((a - 16) * 60.0) for a in range(20, 45)]
    assert all(b > a for a, b in zip(kd, kd[1:])), 'Dd2 clock must rise monotonically'
    kn = [n._k_release((a - 16) * 60.0) for a in range(20, 45)]
    assert min(kn) < kn[0], 'NF54 clock must fall as its lumen fills'


def test_a_shared_form_cannot_satisfy_both_strains():
    """Why the rung exists: the required clocks have OPPOSITE signs.

    k_required = delivery / Hb_measured, with no model integrated.
    """
    req = {}
    for strain, cls in (('Dd2', Model23), ('NF54', as_nf54(Model23))):
        m = cls()
        e = ExperimentalData()
        e.load_strain(strain)
        A, B = m.UPTAKE_A_FG, m.UPTAKE_B_PER_MIN
        k = [A * B * math.exp(B * a * 60.0) * 60.0 / e.hb[i][0]
             for i, a in enumerate(e.time)]
        req[strain] = k[-1] / k[0]
    assert req['Dd2'] == pytest.approx(2.66, abs=0.15)
    assert req['NF54'] == pytest.approx(0.95, abs=0.15)
    # One rises, the other does not. No single-signed law gives both.
    assert req['Dd2'] > 1.5 > req['NF54']


def test_fixes_dd2_haemoglobin_shape_and_leaves_nf54_identical():
    d22, d23 = _run(Model22), _run(Model23)
    n22, n23 = _run(as_nf54(Model22)), _run(as_nf54(Model23))

    # NF54 keeps Model 22 exactly - it is the same clock and same constants.
    assert _chi2(n23) == pytest.approx(_chi2(n22), rel=1e-9)

    # Dd2's gain is specifically the haemoglobin SHAPE.
    assert d22.fit_metrics['Hb']['chi2_red'] == pytest.approx(2.17, abs=0.1)
    assert d23.fit_metrics['Hb']['chi2_red'] == pytest.approx(0.71, abs=0.1)
    for k in ('Hm', 'Hz'):
        assert (d23.fit_metrics[k]['chi2_red']
                < d22.fit_metrics[k]['chi2_red'] + 0.1), k


def test_the_dd2_residual_loses_its_systematic_trend():
    """Model 22's Dd2 Hb residual is an S; Model 23's is scatter.

    This is the defect the rung exists to remove, so pin the SHAPE rather
    than only the summary chi2.
    """
    e = ExperimentalData()
    e.load_strain('Dd2')
    z = {}
    for lbl, cls in (('v', Model22), ('g', Model23)):
        m = _run(cls)
        idx = m.concentrations.index.to_numpy(float)
        hb = m.concentrations['conc_hb_assay'].to_numpy(float)
        z[lbl] = np.array([(float(np.interp(a, idx, hb)) - e.hb[i][0]) / e.hb[i][1]
                           for i, a in enumerate(e.time)])
    # Correlation of residual with age: strong under the volume clock,
    # absent under the growth clock.
    age = np.array(e.time, float)
    rv = abs(float(np.corrcoef(age, z['v'])[0, 1]))
    rg = abs(float(np.corrcoef(age, z['g'])[0, 1]))
    assert rv > 0.6, rv
    assert rg < 0.4, rg
    assert abs(z['g']).max() < abs(z['v']).max()


def test_the_form_choice_is_counted_as_fitted():
    """It was selected from two candidates by score, so it costs a parameter."""
    assert Model23.N_FREE_PARAMS == Model22.N_FREE_PARAMS + 1
    # The losing combination must really be worse on each strain.
    dd2_volume = _chi2(_run(Model22))
    dd2_growth = _chi2(_run(Model23))
    assert dd2_growth < dd2_volume
    nf54_growth = type('X', (as_nf54(Model23),), {'CLOCK': 'growth'})
    assert _chi2(_run(nf54_growth)) > _chi2(_run(as_nf54(Model23)))


def test_the_post_hoc_label_is_present():
    """AGENTS.md rule 1: the mechanistic story must not read as a derivation."""
    doc = Model23.__doc__
    assert 'POST-HOC' in doc
    assert 'constructed AFTER seeing which form won' in doc
    assert 'By FIT' in doc


def test_best_joint_score_in_the_ladder():
    joint22 = _chi2(_run(Model22)) + _chi2(_run(as_nf54(Model22)))
    joint23 = _chi2(_run(Model23)) + _chi2(_run(as_nf54(Model23)))
    assert joint22 == pytest.approx(60.6, abs=1.0)
    assert joint23 == pytest.approx(48.0, abs=1.0)
    # NF54 remains the worse-fitted strain per point; do not claim parity.
    assert _chi2(_run(Model23)) / 27.0 < _chi2(_run(as_nf54(Model23))) / 21.0


def test_conserves_iron_against_the_host_budget():
    from haem_kinetics.components.fit_metrics import SKIP_TOTAL

    for cls in (Model23, as_nf54(Model23)):
        m = _run(cls)
        df = m.concentrations
        skip = {m.HOST_KEY, *SKIP_TOTAL}
        cols = [c for c in df.columns
                if c.startswith('conc_') and c not in skip]
        total = df[cols].sum(axis=1) + df[m.HOST_KEY]
        assert abs(float(total.iloc[0]) - m.const.total_fe_fg_cell) < 1e-3
        assert float(total.max() - total.min()) < 1e-2
