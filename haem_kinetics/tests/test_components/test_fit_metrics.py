import numpy as np
import pandas as pd

from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.components.fit_metrics import dv_total_fe_fg, score_fractionation
from haem_kinetics.models.model1 import Model1
from haem_kinetics.models.model2 import Model2a
from haem_kinetics.models.model2b import Model2b


def test_perfect_match_is_zero_rmse():
    exp = ExperimentalData()
    exp.no_drug_dd2()
    df = pd.DataFrame({
        'conc_hb_dv': exp.data['Hb'],
        'conc_fe3pp': exp.data['Hm'],
        'conc_hz': exp.data['Hz'],
        'conc_fe2pp': 0.0,
        'conc_hb_rbc': 0.0,
    }, index=exp.data.index)
    m = score_fractionation(df, exp)
    for name in ('Hb', 'Hm', 'Hz', 'DV_Fe'):
        assert m[name]['rmse'] < 1e-12
        assert m[name]['chi2_red'] < 1e-12


def test_model2a_hz_beats_model1():
    kwargs = dict(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    m1 = Model1()
    m1.run(**kwargs)
    m1.score_vs_experiment()
    m2 = Model2a()
    m2.run(**kwargs)
    m2.score_vs_experiment()
    assert m2.fit_metrics['Hz']['rmse'] < m1.fit_metrics['Hz']['rmse']
    assert m2.fit_metrics['DV_Fe']['rmse'] < m1.fit_metrics['DV_Fe']['rmse']
    assert np.isfinite(m1.fit_metrics['Hb']['chi2_red'])


def test_model2b_dv_fe_beats_model2a():
    """Two-phase f_exp (still × remaining host) should improve Dd2 inventory vs one phase."""
    kwargs = dict(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    m2 = Model2a()
    m2.run(**kwargs)
    m2.score_vs_experiment()
    m2b = Model2b()
    m2b.run(**kwargs)
    m2b.score_vs_experiment()
    assert m2b.fit_metrics['DV_Fe']['rmse'] < m2.fit_metrics['DV_Fe']['rmse']
    assert m2b.fit_metrics['Hz']['rmse'] < m2.fit_metrics['Hz']['rmse']


def test_dv_fe_skips_hb_assay_and_free_haem_lumped_cols():
    """Assay Hb and aq+lip+xtal Hm lumps must not double-count in DV Fe."""
    idx = [20.0, 24.0]
    df = pd.DataFrame({
        'conc_hb_htv': [1.0, 1.0],
        'conc_hb_dv': [0.0, 0.0],
        'conc_hb_assay': [1.0, 1.0],
        'conc_fe2pp': [0.0, 0.0],
        'conc_fe3pp_aq': [0.4, 0.4],
        'conc_fe3pp_lip': [0.4, 0.4],
        'conc_fe3pp_xtal': [0.2, 0.2],
        'conc_fe3pp_free': [1.0, 1.0],
        'conc_hz': [0.0, 0.0],
        'conc_hb_rbc': [10.0, 10.0],
    }, index=idx)
    tot = dv_total_fe_fg(df)
    assert abs(float(tot.iloc[0]) - 2.0) < 1e-12


def test_dv_fe_skips_hb_assay_column():
    """Assay Hb is native+globin; must not double-count in DV Fe."""
    idx = [20.0, 24.0]
    df = pd.DataFrame({
        'conc_hb_dv': [1.0, 1.0],
        'conc_hb_globin': [1.0, 1.0],
        'conc_hb_assay': [2.0, 2.0],
        'conc_fe2pp': [0.0, 0.0],
        'conc_fe3pp': [0.0, 0.0],
        'conc_hz': [0.0, 0.0],
        'conc_hb_rbc': [10.0, 10.0],
    }, index=idx)
    tot = dv_total_fe_fg(df)
    assert abs(float(tot.iloc[0]) - 2.0) < 1e-12


def test_hb_assay_map_differs_from_native_only():
    exp = ExperimentalData()
    exp.no_drug_dd2()
    df = pd.DataFrame({
        'conc_hb_dv': 0.5,
        'conc_hb_globin': 0.5,
        'conc_fe3pp': exp.data['Hm'],
        'conc_hz': exp.data['Hz'],
        'conc_fe2pp': 0.0,
        'conc_hb_rbc': 0.0,
    }, index=exp.data.index)
    df['conc_hb_assay'] = df['conc_hb_dv'] + df['conc_hb_globin']
    m_sum = score_fractionation(
        df, exp, species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp', 'Hz': 'conc_hz'}
    )
    m_nat = score_fractionation(
        df, exp, species_map={'Hb': 'conc_hb_dv', 'Hm': 'conc_fe3pp', 'Hz': 'conc_hz'}
    )
    assert m_sum['Hb']['rmse'] != m_nat['Hb']['rmse']
    assert abs(m_sum['DV_Fe']['rmse'] - m_nat['DV_Fe']['rmse']) < 1e-12


# --- model-selection diagnostics -------------------------------------------

def test_likelihood_series_excludes_dv_fe():
    """DV Fe is Hb+Hm+Hz; counting it would weight the same tubes twice."""
    from haem_kinetics.components.fit_metrics import LIKELIHOOD_SERIES
    assert LIKELIHOOD_SERIES == ('Hb', 'Hm', 'Hz')
    assert 'DV_Fe' not in LIKELIHOOD_SERIES


def test_runs_test_detects_all_one_sign():
    from haem_kinetics.components.fit_metrics import runs_test
    r = runs_test([1.0, 2.0, 3.0, 4.0, 5.0])
    assert r['runs'] == 1
    assert r['z'] == float('-inf')     # structural failure, not scatter
    assert r['n_pos'] == 5 and r['n_neg'] == 0


def test_runs_test_alternating_is_not_systematic():
    from haem_kinetics.components.fit_metrics import runs_test
    r = runs_test([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])
    assert r['runs'] == 6
    assert r['z'] > 0           # more runs than expected, not fewer
    assert r['z'] > -1.96


def test_runs_test_ignores_zeros_and_nans():
    from haem_kinetics.components.fit_metrics import runs_test
    r = runs_test([1.0, 0.0, -1.0, float('nan'), 1.0])
    assert r['n_pos'] == 2 and r['n_neg'] == 1


def test_sign_test_two_sided_binomial():
    from haem_kinetics.components.fit_metrics import sign_test
    assert sign_test([1.0] * 9)['p_value'] < 0.005      # 2 * 0.5**9
    balanced = sign_test([1.0, -1.0, 1.0, -1.0])
    assert balanced['p_value'] == 1.0


def test_information_criteria_penalise_free_parameters():
    import pandas as pd
    from haem_kinetics.components.fit_metrics import information_criteria
    resid = pd.DataFrame({'std_resid': [1.0] * 10})
    a = information_criteria(resid, n_free_params=0)
    b = information_criteria(resid, n_free_params=3)
    assert a['chi2'] == b['chi2'] == 10.0
    assert b['aicc'] > a['aicc']
    assert b['bic'] > a['bic']
    assert a['k'] == 0 and b['k'] == 3


def test_early_late_split_partitions_by_age():
    import pandas as pd
    from haem_kinetics.components.fit_metrics import early_late_split
    resid = pd.DataFrame({
        'age_h': [20.0, 32.0, 35.0, 44.0],
        'std_resid': [2.0, 2.0, 1.0, 1.0],
    })
    s = early_late_split(resid, split_age_h=32.0)
    assert s['n_early'] == 2 and s['n_late'] == 2
    assert s['chi2_early'] == 4.0 and s['chi2_late'] == 1.0


def test_residual_table_and_model_selection_on_a_real_model():
    from haem_kinetics.components.fit_metrics import LIKELIHOOD_SERIES
    from haem_kinetics.models.model16 import Model16
    model = Model16()
    model.run(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
    resid = model.residuals()
    assert set(resid['series']) == set(LIKELIHOOD_SERIES)
    assert len(resid) == 27                      # 9 ages x 3 series
    report = model.select()
    assert report['info']['n'] == 27
    assert report['info']['k'] == Model16.N_FREE_PARAMS
    assert set(report['runs']) == set(LIKELIHOOD_SERIES)
    assert model.format_selection()
