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
        m.run(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36],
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
