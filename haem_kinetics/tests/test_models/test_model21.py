"""Model 21: the DV peptide pool and whether PfCRT can clear it."""
import numpy as np
import pytest

from haem_kinetics.components.fit_metrics import SKIP_TOTAL
from haem_kinetics.models.model19 import Model19
from haem_kinetics.models.model21 import Model21
from haem_kinetics.models.nf54 import as_nf54

KW = dict(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))


def _run(cls, **over):
    C = type('V', (cls,), over) if over else cls
    m = C()
    m.run(**KW)
    m.score_vs_experiment()
    return m


def test_adding_the_pool_changes_no_fit():
    """By design: accounting plus a question, not a new fit."""
    m21, m19 = _run(Model21), _run(Model19)
    for series in ('Hb', 'Hm', 'Hz'):
        assert (m21.fit_metrics[series]['chi2_red']
                == pytest.approx(m19.fit_metrics[series]['chi2_red'],
                                 abs=1e-6)), series
    # Identical to integrator tolerance: the extra state perturbs the BDF
    # step selection, nothing more. Stated as a relative bound because Hz is
    # ~90 fg, so 3e-5 fg absolute is 3e-7 relative.
    for col in ('conc_hb_assay', 'conc_hz', 'conc_fe3pp_aq'):
        ref = m19.concentrations[col]
        d = float(np.max(np.abs(m21.concentrations[col] - ref)))
        assert d / max(float(np.max(np.abs(ref))), 1e-30) < 1e-5, (col, d)


def test_peptides_carry_no_iron():
    """conc_pep must stay out of the Fe budget - the haem was already counted."""
    assert 'conc_pep' in SKIP_TOTAL
    m = _run(Model21)
    df = m.concentrations
    skip = {m.HOST_KEY, *SKIP_TOTAL}
    cols = [c for c in df.columns if c.startswith('conc_') and c not in skip]
    total = df[cols].sum(axis=1) + df[m.HOST_KEY]
    assert abs(float(total.iloc[0]) - m.const.total_fe_fg_cell) < 1e-3
    assert float(total.max() - total.min()) < 1e-2


def test_npep_is_derived_from_sequence_not_fitted():
    """574 residues per tetramer over 11.8 aa mean peptide length."""
    assert Model21.N_PEP_PER_TETRAMER == pytest.approx(48.5, abs=0.5)
    assert (2 * 141 + 2 * 146) / Model21.N_PEP_PER_TETRAMER == pytest.approx(
        11.8, abs=0.3)


def test_strain_capacity_comes_from_shafik():
    """Dd2 at the measured 40.5 %, NF54 (= 3D7 clone) at 100 %."""
    assert Model21.PFCRT_ACTIVITY == pytest.approx(0.405, abs=0.001)
    assert as_nf54(Model21).PFCRT_ACTIVITY == pytest.approx(1.0)
    assert Model21.PFCRT_PPM == pytest.approx(8.74, abs=0.01)
    assert Model21.KM_CRT_M == pytest.approx(200e-6)


def test_there_is_a_window_where_nf54_clears_and_dd2_does_not():
    """The rung's whole point, and what makes it falsifiable.

    Below the window both strains diverge and PfCRT cannot be the exporter;
    above it both clear and PfCRT cannot explain any strain difference.
    """
    def peak_mM(cls, kcat):
        m = _run(cls, KCAT_CRT_PER_S=float(kcat))
        return float(np.nanmax(m.peptide_molar().to_numpy())) * 1e3

    # inside the window: NF54 bounded, Dd2 not
    assert peak_mM(as_nf54(Model21), 250) < 1.0
    assert peak_mM(Model21, 250) > 100.0

    # above it: both bounded, and the gap collapses
    assert peak_mM(as_nf54(Model21), 450) < 1.0
    assert peak_mM(Model21, 450) < 1.0

    # below it: even NF54 fails
    assert peak_mM(as_nf54(Model21), 150) > 10.0


def test_shipped_kcat_keeps_both_strains_bounded():
    """300 /s is the lowest scanned value at which Dd2's pool stays finite."""
    assert Model21.KCAT_CRT_PER_S == pytest.approx(300.0)
    dd2 = float(np.nanmax(_run(Model21).peptide_molar().to_numpy())) * 1e3
    nf54 = float(np.nanmax(
        _run(as_nf54(Model21)).peptide_molar().to_numpy())) * 1e3
    assert 1.0 < dd2 < 100.0, dd2       # elevated but finite
    assert nf54 < 1.0, nf54             # comfortably cleared
    assert dd2 / nf54 > 10.0            # the predicted strain difference


def test_export_saturates_and_is_strain_scaled():
    m = Model21()
    m.run(**KW)
    t = (32.0 - 16.0) * 60.0
    m.initial_values['conc_pep'] = 1e-3        # 1 mM, well above Km
    high = m._peptide_export(t)
    m.initial_values['conc_pep'] = 1e-9        # far below Km
    low = m._peptide_export(t)
    assert high > low
    # Michaelis-Menten: at [P] >> Km the rate approaches Vmax
    vmax = (m.KCAT_CRT_PER_S * 60.0 * m.PFCRT_ACTIVITY * m._pfcrt_conc(t))
    assert high == pytest.approx(vmax * 1e-3 / (m.KM_CRT_M + 1e-3), rel=1e-9)
    assert m._peptide_export.__self__.PFCRT_ACTIVITY < 1.0   # Dd2
