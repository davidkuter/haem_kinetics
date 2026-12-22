"""Crystal volume from measured iron, via the Pagola beta-haematin cell."""
import pytest

from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.models import haemozoin
from haem_kinetics.models.helpers import garnie_vol_dv_fl


def test_crystal_volume_follows_from_the_published_cell():
    """No fitted density: the conversion comes out of the unit cell."""
    assert haemozoin.unit_cell_volume_ang3() == pytest.approx(1415.79, abs=0.1)
    assert haemozoin.hz_volume_fl_per_fg_fe() == pytest.approx(7.6337e-3,
                                                               rel=1e-4)
    assert haemozoin.hz_volume_fl(0.0) == 0.0
    assert haemozoin.hz_volume_fl(-1.0) == 0.0
    assert haemozoin.hz_volume_fl(97.653) == pytest.approx(0.745, abs=0.005)


def test_implied_density_matches_beta_haematin():
    """The check that the derivation is right rather than merely arithmetic."""
    assert haemozoin.crystal_density_g_per_cm3() == pytest.approx(1.446,
                                                                  abs=0.01)
    assert 1.3 < haemozoin.crystal_density_g_per_cm3() < 1.6


def test_crystal_is_most_of_the_late_dd2_vacuole():
    """What the apparent late Dd2 'lumen collapse' largely is.

    Used by examples/dv_volume.py. The aqueous pHrodo measurement excludes
    haemozoin, so as crystal fills the vacuole the aqueous signal falls much
    faster than the membrane-enclosed volume does.
    """
    exp = ExperimentalData()
    exp.no_drug_dd2()

    lumen_44 = garnie_vol_dv_fl(44.0, 'Dd2')
    crystal_44 = haemozoin.hz_volume_fl(float(exp.data.loc[44, 'Hz']))
    assert crystal_44 / (lumen_44 + crystal_44) > 0.80

    lumen_32 = garnie_vol_dv_fl(32.0, 'Dd2')
    total_32 = lumen_32 + haemozoin.hz_volume_fl(float(exp.data.loc[32, 'Hz']))
    total_44 = lumen_44 + crystal_44

    assert lumen_32 / lumen_44 > 20.0          # 23x in lumen terms
    assert 3.0 < total_32 / total_44 < 6.0     # ~4x in total-DV terms


def test_adding_the_crystal_barely_changes_the_volume_shape():
    """Why R6 was withdrawn: the crystal term is nearly collinear with lumen.

    Normalised to its own mean, lumen+Hz tracks lumen at r > 0.98 in both
    strains, so a clock built on either has almost the same shape. The
    elaboration cannot be doing mechanistic work where the two agree.
    """
    import numpy as np

    for strain, loader in (('Dd2', 'no_drug_dd2'), ('NF54', 'no_drug_nf54')):
        exp = ExperimentalData()
        getattr(exp, loader)()
        ages = exp.data.index.to_numpy(float)
        lumen = np.array([garnie_vol_dv_fl(float(a), strain) for a in ages])
        total = lumen + np.array([haemozoin.hz_volume_fl(float(v))
                                  for v in exp.data['Hz']])
        r = np.corrcoef(lumen / lumen.mean(), total / total.mean())[0, 1]
        assert r > 0.98, (strain, r)
