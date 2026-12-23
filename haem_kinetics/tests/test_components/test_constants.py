import pytest

from haem_kinetics.components.constants import Constants


def test_compute_conc_hb_rcb():
    """Uninfected RBC Hb as haem-equivalents (~21 mM)."""
    c = Constants()
    assert round(c.conc_hb_rbc, 3) == 0.021


def test_dv_ppm_to_molar_lasonder_asexual():
    """PaxDB ppm -> DV M with current N_prot and V_DV, on the ASEXUAL dataset.

    The abundances must come from an asexual blood-stage proteome. They were
    previously taken from PaxDB "Whole organism, Dd2, SC (Tao,MCP,2014)", whose
    source study (PMID 25056935) is a stage V GAMETOCYTE proteome: its Methods
    remove asexual parasites with N-acetylglucosamine from day 8, and both of
    its PaxDB datasets - Dd2 and GiRBC (gametocyte-infected RBC, the NF54 arm)
    - are MACS-purified stage V gametocytes. Gametocytes do not catabolise
    haemoglobin as trophozoites do, so those values were the wrong life stage.
    """
    c = Constants()

    def expected(ppm: float) -> float:
        return ppm * 1e-6 * c.num_prots / (c.avogadro * c.vol_dv)

    # PaxDB 36329-Lasonder_2016_NAR_mix_infected_erythrocyte.txt (NSAF).
    for enzyme, ppm in (('plm_1', 897.0), ('plm_2', 935.0), ('hap', 1721.0),
                        ('plm_4', 4438.0), ('fp_2', 5.2), ('fp_3', 77.4)):
        assert abs(c.conc_enzymes[enzyme] - expected(ppm)) < 1e-15, enzyme

    # The withdrawn gametocyte values must not come back.
    for enzyme, ppm in (('plm_1', 752), ('plm_2', 1204), ('hap', 1373),
                        ('plm_4', 3139), ('fp_2', 20.2), ('fp_3', 23.5)):
        assert c.ppm_enzymes[enzyme] != ppm, f'{enzyme} is a gametocyte value'


def test_absolute_enzyme_level_is_inert_for_the_current_models():
    """Why the life-stage correction moves no score, stated as a test.

    The proteases run at ~1300x excess over supply, so lumen Hb sits near zero
    and digestion is delivery-limited. Scaling every abundance over two orders
    of magnitude moves chi2 by ~0.0012 out of 38.94 - 3e-5 in relative terms,
    four orders of magnitude below the difference between adjacent rungs of
    the ladder. Not identically zero (the lumen Hb pool is small, not absent),
    so the bound is relative. If this ever fails, a model has
    made digestion rate-determining and the abundances have become load-bearing
    - at which point their provenance starts to matter numerically, not just
    for the record.
    """
    from haem_kinetics.components.fit_metrics import (
        information_criteria, residual_table,
    )
    from haem_kinetics.models.model16 import Model16

    def chi2_at(scale):
        class Scaled(Model16):
            def __init__(self):
                super().__init__()
                self.const.ppm_enzymes = {
                    k: v * scale for k, v in self.const.ppm_enzymes.items()
                }
        m = Scaled()
        m.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
              t_eval=range(0, 1700, 20))
        resid = residual_table(
            m.concentrations, m.exp_data,
            species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                         'Hz': 'conc_hz'},
            free_haem_cols=['conc_fe3pp_aq', 'conc_fe3pp_lip'],
        )
        return information_criteria(resid, m.N_FREE_PARAMS)['chi2'], m

    base, model = chi2_at(1.0)
    assert model.concentrations['conc_hb_dv'].max() < 1e-4   # lumen Hb ~ 0
    for scale in (0.1, 10.0):
        other, _ = chi2_at(scale)
        assert abs(other - base) / base < 1e-3, (scale, other, base)


def test_native_kcat_gluzman_ranking_not_garnie_fit():
    """PM II native kcat is not the peptide 11 s-1 (would invert Gluzman)."""
    c = Constants()
    assert c.k_enzymes['plm_2']['kcat'] == 11
    assert c.k_enzymes_native['plm_1']['kcat'] == c.k_enzymes['plm_1']['kcat']
    assert c.k_enzymes_native['plm_2']['kcat'] == c.k_enzymes_native['plm_1']['kcat']
    assert c.k_enzymes_native['plm_2']['kcat'] != c.k_enzymes['plm_2']['kcat']
    assert c.k_enzymes_native['fp_2']['kcat'] == c.k_enzymes['fp_2']['kcat']
    assert 'hap' not in c.k_enzymes_native
    assert 'plm_4' not in c.k_enzymes_native
    assert 'fp_3' not in c.k_enzymes_native


def test_k_xtal_is_thin_shell_volume_ratio():
    """K_xtal = 3δ/R from cited NLB radius and film thickness, not a free scalar."""
    c = Constants()
    assert abs(c.nlb_radius_m - 150e-9) < 1e-18
    assert abs(c.interface_shell_m - 4e-9) < 1e-18
    assert abs(c.K_xtal - 3.0 * c.interface_shell_m / c.nlb_radius_m) < 1e-15
    assert abs(c.K_xtal - 0.08) < 1e-15


def test_k_htv_release_is_klemba_half_life_bound():
    """ln(2)/20 min — Klemba delivery t½ bound, not Garnie-fitted."""
    import math
    c = Constants()
    assert abs(c.k_htv_release - math.log(2) / 20.0) < 1e-15


def test_spm_in_the_enzyme_term_is_inert_but_in_the_release_term_is_not():
    """s_PM(t) enters twice and only one of the two carries anything.

      (a) Model 3 onward:  [E](t)        = s_PM(t) . n_E / V_DV(t)
      (b) Model 6 onward:  k_release(t)  = k_Klemba . s_PM(t)

    (a) is inert for the same reason the absolute abundances are: the
    proteases run far in excess, so lumen Hb never accumulates and digestion
    is delivery-limited. (b) is load-bearing - it is the inner-vesicle lysis
    clock, and switching it off costs ~15 chi2.

    This matters for how s_PM is described. In (b) it is not functioning as a
    plasmepsin measurement; it is functioning as an empirical DV-maturation
    curve that happens to have been measured by blotting plasmepsins. What
    actually lyses the transport vesicle membrane is not an aspartic protease
    acting on haemoglobin, and the ladder should not imply that it is.
    """
    from haem_kinetics.components.fit_metrics import (
        information_criteria, residual_table,
    )
    from haem_kinetics.models.helpers import garnie_pm_amount_scale
    from haem_kinetics.models.model1 import Model1
    from haem_kinetics.models.model16 import Model16

    def variant(enzyme_spm, release_spm):
        class V(Model16):
            def _enzyme_conc(self, enzyme, t):
                base = Model1._enzyme_conc(self, enzyme, t)
                return garnie_pm_amount_scale(t) * base if enzyme_spm else base

            def _k_release(self, t):
                k = self.const.k_htv_release
                return k * garnie_pm_amount_scale(t) if release_spm else k
        return V

    def chi2(enzyme_spm, release_spm):
        m = variant(enzyme_spm, release_spm)()
        m.run(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
              t_eval=range(0, 1700, 20))
        resid = residual_table(
            m.concentrations, m.exp_data,
            species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                         'Hz': 'conc_hz'},
            free_haem_cols=['conc_fe3pp_aq', 'conc_fe3pp_lip'],
        )
        return information_criteria(resid, m.N_FREE_PARAMS)['chi2']

    both = chi2(True, True)
    no_enzyme_schedule = chi2(False, True)
    no_release_clock = chi2(True, False)

    # (a) is inert: dropping it changes nothing measurable.
    assert abs(both - no_enzyme_schedule) < 1e-2, (both, no_enzyme_schedule)
    # (b) is not: dropping it costs real chi2.
    assert no_release_clock - both > 10.0, (both, no_release_clock)


def test_model3_is_a_numerical_relabel_of_model2b():
    """Model 3's single documented change is the s_PM enzyme schedule, and it
    does nothing. Recorded rather than removed: the rung is history, but the
    docs must not present an inert term as a mechanistic step.
    """
    import numpy as np

    from haem_kinetics.models.model2b import Model2b
    from haem_kinetics.models.model3 import Model3

    kw = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
              t_eval=range(0, 1700, 20))
    m2b = Model2b(); m2b.run(**kw)
    m3 = Model3(); m3.run(**kw)

    for col in (c for c in m2b.concentrations.columns if c.startswith('conc_')):
        scale = max(float(np.max(np.abs(m2b.concentrations[col]))), 1e-30)
        diff = float(np.max(np.abs(m2b.concentrations[col]
                                   - m3.concentrations[col])))
        assert diff / scale < 1e-3, (col, diff / scale)

    s2b, s3 = m2b.score_vs_experiment(), m3.score_vs_experiment()
    for series in ('Hb', 'Hm', 'Hz'):
        assert abs(s2b[series]['chi2_red'] - s3[series]['chi2_red']) < 1e-3


def test_fe_budget_is_quoted_against_the_red_cell_distribution():
    """The budget is positioned in a DISTRIBUTION, not under a hard ceiling.

    Treating the adult reference ranges as central 95 % intervals gives
    MCHC = 34.0 +/- 1.0 g/dL and MCV = 90.0 +/- 5.0 fL, hence red-cell iron of
    105.98 +/- 6.66 fg. Each strain is then quoted by how many SD it sits
    above the mean, which is auditable in a way that "under the ceiling" was
    not: the previous framing hid the fact that NF54 already sat at +2.81 SD.

    This replaced the hard-ceiling test on 2026-12-23. See the
    STRAIN_RBC_INDICES note in constants.py for why NF54 needs +3.5 SD and why
    that is a threshold rather than a tuned value.
    """
    import math

    assert Constants.fe_fg_per_pg_hb() == pytest.approx(3.4633, abs=1e-4)
    assert Constants.max_rbc_fe_fg() == pytest.approx(114.3, abs=0.1)

    # The distribution the budgets are quoted against, rederived here so the
    # stored constants cannot drift away from their own definition.
    fe = Constants.fe_fg_per_pg_hb()
    mch_mu = 34.0 * 90.0 / 100.0
    rel = math.sqrt((1.0 / 34.0) ** 2 + (5.0 / 90.0) ** 2)
    assert Constants.RBC_FE_MEAN_FG == pytest.approx(mch_mu * fe, abs=1e-3)
    assert Constants.RBC_FE_SD_FG == pytest.approx(mch_mu * rel * fe, abs=1e-3)

    z = lambda v: (v - Constants.RBC_FE_MEAN_FG) / Constants.RBC_FE_SD_FG
    assert z(Constants(strain='Dd2').total_fe_fg_cell) == pytest.approx(0.0, abs=0.01)
    assert z(Constants(strain='NF54').total_fe_fg_cell) == pytest.approx(3.5, abs=0.01)

    for strain in ('Dd2', 'NF54'):
        c = Constants(strain=strain)
        # No budget may exceed what the assay itself allows: the measured 44 h
        # inventory plus one SEM. For NF54 that is 119.49 + 13.20 = 132.69 fg.
        assert c.total_fe_fg_cell <= 132.69, strain
        assert c.vol_rbc == pytest.approx(c.mcv_fl * 1e-15)
        assert 80.0 <= c.mcv_fl <= 100.0, strain


def test_budget_is_comfortable_but_implied_consumption_is_not():
    """Separates the two issues, because only one of them is a problem.

    The budget is fine: the 44 h SEMs are ~11 % of the value, so every
    strain-and-host combination sits within 1.6 sigma of an in-range red cell.
    What is not fine is the implied consumption - even granting the largest
    cell in the reference range and taking a full SEM off the measurement, the
    parasite still ends up holding 75 % (Dd2) and 85 % (NF54) of the host's
    iron, against the 61 +- 2 % Egan 2002 measured. Near-total consumption
    contradicts the standing literature that infected cells retain
    haemoglobin.

    This is a question about the assay's absolute scale, raised with the
    Garnie authors rather than resolved here. The test exists so the
    arithmetic stays visible.
    """
    from haem_kinetics.components.experimental_data import ExperimentalData

    hosts = (106.0, Constants.max_rbc_fe_fg(), Constants.max_rbc_fe_fg(36.0))
    egan_share = 0.61

    worst_floor = 1.0
    for loader in ('no_drug_dd2', 'no_drug_nf54'):
        exp = ExperimentalData()
        getattr(exp, loader)()
        d = exp.data
        total = float((d['Hb'] + d['Hm'] + d['Hz']).loc[44])
        sem = float(((d['Hb:SEM'] ** 2 + d['Hm:SEM'] ** 2
                      + d['Hz:SEM'] ** 2) ** 0.5).loc[44])

        # (a) the budget is comfortable: within 1.6 sigma of some in-range host
        assert min(abs(total - h) / sem for h in hosts) < 1.6, loader
        assert sem / total > 0.10, 'SEMs are large; that is the point'

        # (b) the consumption is not: generous host, generous measurement
        floor = (total - sem) / max(hosts)
        worst_floor = min(worst_floor, floor)
        assert floor > egan_share + 0.10, (loader, floor)

    assert worst_floor > 0.70, worst_floor


def test_raising_the_budget_does_not_rescue_nf54():
    """The budget was a confounder in the NF54 failure, not its cause.

    Freeing the host improves free haem (the late points stop being starved)
    and leaves haemoglobin untouched. Recorded so the budget change is not
    later mistaken for a mechanism result.
    """
    from haem_kinetics.models.model18 import Model18
    from haem_kinetics.models.nf54 import as_nf54

    kw = dict(t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
              t_eval=range(0, 1700, 20))

    def scored(mchc, mcv):
        base = as_nf54(Model18)
        hb_m = Constants.compute_conc_hb_rcb(mchc)

        class V(base):
            def __init__(self):
                super().__init__()
                self.const.vol_rbc = mcv * 1e-15
                self.const.conc_hb_rbc = hb_m
                self.const.total_fe_fg_cell = hb_m * mcv * self.const.mw_fe

            def _full_hb_rbc_m(self):
                return hb_m
        m = V(); m.run(plot=None, **kw)
        return m.score_vs_experiment()

    starved = scored(34.0, 90.0)     # population mean: host exhausted
    freed = scored(36.0, 100.0)      # the shipped NF54 value

    assert freed['Hm']['chi2_red'] < 0.5 * starved['Hm']['chi2_red']
    # ... and Hb is untouched, so this is not the fix NF54 needs.
    assert abs(freed['Hb']['chi2_red'] - starved['Hb']['chi2_red']) < 5.0
    assert freed['Hb']['chi2_red'] > 100.0


def test_egan_2002_host_iron_share_is_recorded_and_contradicted_at_44h():
    """The parasite's share of host iron is measured, and we exceed it.

    Egan et al., Biochem J 365:343 (2002): trophozoites contain 61 +- 2 % of
    the iron within parasitized erythrocytes. The Garnie series reaches
    99.5 % (Dd2) and 112.8 % (NF54) of a mean-cell budget by 44 h, which no
    red cell can supply at 61 % occupancy. This test records the arithmetic so
    the contradiction stays visible rather than being absorbed into a budget.
    """
    from haem_kinetics.components.experimental_data import ExperimentalData

    egan_share = 0.61
    mean_cell = 105.9756          # 34 g/dL x 90 fL

    for strain, loader, expected in (('Dd2', 'no_drug_dd2', 0.995),
                                     ('NF54', 'no_drug_nf54', 1.128)):
        exp = ExperimentalData()
        getattr(exp, loader)()
        total = exp.data['Hb'] + exp.data['Hm'] + exp.data['Hz']
        at_44 = float(total.loc[44])
        assert at_44 / mean_cell == pytest.approx(expected, abs=0.01), strain

        # Reading that point as Egan's 61 % needs an impossible host.
        implied_host = at_44 / egan_share
        assert implied_host > 1.35 * Constants.compute_conc_hb_rcb(36.0) \
            * 100.0 * 55.845, strain

        # Where the two papers CAN be compared they agree: Hz share of
        # parasite iron, Egan 0.92 x 0.88 = 0.81 against Garnie ~0.91.
        hz_share = float((exp.data['Hz'] / total).mean())
        assert 0.80 < hz_share < 0.95, (strain, hz_share)
