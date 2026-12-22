"""Model 21: the digestive vacuole's peptide pool, and whether PfCRT can clear it."""
from typing import List, Optional

import pandas as pd

from haem_kinetics.components.fit_metrics import score_fractionation
from haem_kinetics.models.model19 import Model19


class Model21(Model19):
    """
    Model 19 plus an explicit haemoglobin-peptide pool exported by PfCRT.

    What this rung is for
    ---------------------
    It adds no feedback and changes no fit. Hb, Hm and Hz are bit-identical to
    Model 19's. The point is to put the peptide pool on the same conserved
    footing as every other species and then ask one question the project
    cannot otherwise answer:

        **given the digestion rate we already fit, can PfCRT clear the
        peptides it produces - and does the answer differ between strains?**

    If the pool stays bounded in NF54 and diverges in Dd2, that is a real
    prediction about a pool nobody has measured, and it is what a mechanism
    for the 3.4x processing gap would have to look like. If it stays bounded
    in both, the PfCRT account is wrong and this rung says so.

    Deliberately NO feedback term. A feedback would be invented: competitive
    product inhibition is already ruled out on arithmetic (it needs ~58 mM
    free peptide at Ki = 1 uM), and nothing in the literature supplies another
    form. Adding one to make the fit move would be exactly the fudge rule 1
    forbids. This rung is accounting plus a question.

    The equations
    -------------
        d[P]/dt = (N_pep / 4) . v_haem_release(t)      production
                - v_export(t)                           PfCRT
                - [P] . V'/V                            dilution

        v_export = Vmax_crt . [P] / (Km_crt + [P])
        Vmax_crt = kcat_crt . n_PfCRT / V_DV(t)

    `v_haem_release` is the existing protease term in haem-equivalent M/min,
    so dividing by four gives tetramers.

    Where the numbers come from
    ---------------------------
    * **N_pep = 48.5 peptides per tetramer.** Derived, not fitted: a
      haemoglobin tetramer is 2 alpha (141 aa) + 2 beta (146 aa) = 574
      residues, and the mean length of the 125 haemoglobin-derived peptides in
      Shafik's peptidomics is 11.8 residues.
    * **n_PfCRT = 8.74 ppm** -> ~1650 copies/cell. PaxDB, Lasonder 2016 mixed
      infected erythrocyte, the asexual dataset (PF3D7_0709000). Note PaxDB
      spans 8.7-537 ppm for this protein across datasets, so this is the
      weakest input here; see docs/peptide_transport_model.md.
    * **Km_crt = 200 uM.** Shafik 2020 Fig. 4a apparent Km for direct [3H]VF-6
      transport, reported across isoforms as 166-253 uM.
    * **kcat_crt is SCANNED, not fitted.** No source gives it: Shafik
      normalised oocyte expression to PfCRT3D7 rather than counting
      transporters, so pmol/oocyte/h cannot be converted. The scan reports
      which turnover numbers clear the load, which is a prediction a targeted
      proteomics or single-molecule measurement could test.
    * **Strain ratio 0.405.** Shafik 2020 Fig. 4a source data, n = 5: Dd2
      isoform transports VF-6 at 40.5 +- 0.8 % of PfCRT3D7, with oocyte
      expression shown not to differ between isoforms. 3D7 is a clone of
      NF54, so this is the exact comparison. Applied by nf54.as_nf54.

    What the scan says
    ------------------
    Peak lumen peptide concentration against PfCRT turnover, each strain on
    its own measured transport capacity:

        kcat /s     NF54 (100 %)      Dd2 (40.5 %)     ratio
          180          2.49 mM          diverges
          200          1.00 mM          diverges
          250          0.40 mM          diverges
          275          0.31 mM          460 mM          1490x
          300          0.25 mM         14.0 mM            56x
          350          0.18 mM          1.12 mM            6x
          450          0.12 mM          0.39 mM          3.3x

    There is a **window around 200-350 s^-1 in which NF54 clears its peptide
    load and Dd2 does not**, which is exactly the behaviour the 3.4x
    processing gap would need. Below ~180 s^-1 both strains diverge and PfCRT
    cannot be the exporter at all; above ~450 s^-1 both clear comfortably and
    PfCRT cannot explain any strain difference.

    So the model turns the missing turnover number into a prediction:
    **PfCRT's true kcat should lie near 200-400 s^-1.** That is measurable,
    and it falsifies the account in both directions.

    Independently, the mean peptide flux at peak digestion needs ~120
    turnovers/s per transporter (N_pep 48.5, 1661 copies/cell), so a Vmax
    comfortably above that is required - consistent with the window the scan
    finds, since Michaelis-Menten kinetics need Vmax well above the mean flux
    to hold a low standing pool.

    What it does not claim
    ----------------------
    The peptidomics that motivates this is directionally right but not
    specific: in Shafik's isogenic C4-Dd2 vs C2-GC03 comparison, peptides in
    PfCRT's 4-11 residue window accumulate 1.38x against 1.28x for the longer
    peptides it cannot transport (Welch t = +1.07, ns), and both fall short of
    the 2.47x the transport ratio predicts. That measurement is on whole
    infected erythrocytes rather than isolated vacuoles, which may explain it,
    but the weakness is real and recorded.
    """

    DV_SPECIES = [
        'conc_hb_htv',
        'conc_hb_dv',
        'conc_fe2pp',
        'conc_fe3pp_aq',
        'conc_fe3pp_lip',
        'conc_hz',
        'conc_pep',
    ]

    #: Peptides per haemoglobin tetramer. 574 residues / 11.8 aa mean length.
    N_PEP_PER_TETRAMER = 48.5

    #: PaxDB Lasonder asexual, PF3D7_0709000.
    PFCRT_PPM = 8.74

    #: Shafik 2020 Fig. 4a, apparent Km for [3H]VF-6 transport (166-253 uM).
    KM_CRT_M = 200e-6

    #: Turnover number (s^-1). SCANNED, not fitted - no source gives it.
    #: 300 is the lowest value at which BOTH strains keep a bounded pool;
    #: see the scan in the class docstring.
    KCAT_CRT_PER_S = 300.0

    #: Fraction of wild-type peptide-transport capacity. 1.0 for NF54/3D7;
    #: nf54.as_nf54 leaves it, Dd2 runs at Shafik's measured 0.405.
    PFCRT_ACTIVITY = 0.405

    def __init__(self, model_name: str = 'Model 21'):
        super().__init__(model_name=model_name)
        self._set_initial_conc(
            init=[0.005, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, self._full_hb_rbc_m()]
        )

    # --- PfCRT ---------------------------------------------------------
    def _pfcrt_conc(self, t):
        """PfCRT concentration in the current lumen (M)."""
        return self.const._dv_ppm_to_molar(self.PFCRT_PPM,
                                           vol_dv=self._vol_dv(t))

    def _peptide_export(self, t):
        """PfCRT-mediated peptide efflux (M/min on the current lumen)."""
        pep = self._nonneg(self.initial_values['conc_pep'])
        if pep <= 0.0:
            return 0.0
        vmax = (self.KCAT_CRT_PER_S * 60.0 * self.PFCRT_ACTIVITY
                * self._pfcrt_conc(t))
        return vmax * pep / (self.KM_CRT_M + pep)

    def _peptide_production(self, t):
        """Peptides released by digestion (M/min). Four haem per tetramer."""
        return (self.N_PEP_PER_TETRAMER / 4.0) * self._hb_removal(t)

    def _d_pep(self, t):
        pep = self._nonneg(self.initial_values['conc_pep'])
        return (self._peptide_production(t) - self._peptide_export(t)
                + self._dilution(t, pep))

    # --- plumbing for the extra state ------------------------------------
    def _expand_init(self, init: Optional[List[float]]) -> List[float]:
        base = super()._expand_init(init)
        # Model 19's layout is the 6 Model 7 species; append an empty pool.
        if len(base) == len(self.DV_SPECIES) - 1:
            return list(base) + [0.0]
        return list(base)

    def _set_initial_conc(self, init: List[float]):
        init = self._expand_init(list(init))
        if len(init) == len(self.DV_SPECIES):
            init = self._pad_init_with_host(init)
        if len(init) != len(self.DV_SPECIES) + 1:
            raise ValueError(
                'Model21 requires 7 DV values '
                '[HTV, Hb_lumen, Fe2, Fe3_aq, Fe3_lip, Hz, pep] '
                'or the 4-value Model 3 init [Hb, Fe2, Fe3, Hz]'
            )
        for key, val in zip(self.DV_SPECIES + [self.HOST_KEY], init):
            self.initial_values[key] = val

    def _integrate(self, t, init):
        raw = [float(x) for x in init]
        self._set_initial_conc(init=raw)
        uptake = self._uptake_dv(t)
        return [
            self._d_hb_htv(t),
            self._d_hb_dv(t),
            self._d_fe2pp(t),
            self._d_fe3pp_aq(t),
            self._d_fe3pp_lip(t),
            self._d_hz(t),
            self._d_pep(t),
            self._d_host_from_dv_uptake(uptake, t),
        ]

    # --- scoring: the peptide pool is not iron and must not enter mass balance
    def score_vs_experiment(self, exp_data=None, free_haem_cols=None):
        data = exp_data if exp_data is not None else getattr(self, 'exp_data', None)
        df = self.concentrations.copy()
        if 'conc_hb_assay' not in df.columns:
            df['conc_hb_assay'] = df['conc_hb_htv'] + df['conc_hb_dv']
        self.fit_metrics = score_fractionation(
            df, data,
            species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                         'Hz': 'conc_hz'},
            free_haem_cols=free_haem_cols or ['conc_fe3pp_aq',
                                              'conc_fe3pp_lip'],
        )
        return self.fit_metrics

    def run(self, t, init: Optional[List[float]] = None,
            plot: Optional[str] = None, **kwargs):
        init = self._expand_init(init)
        t0 = float(t[0]) if t is not None else 0.0
        y0 = self._prepare_y0(init, t0=t0)

        self.solution = self._solve_ivp(self._integrate, t, y0, **kwargs)
        self.time = 16 + self.solution.t / 60
        self.concentrations = pd.DataFrame(
            self.solution.y, columns=self.time,
            index=list(self.initial_values.keys()),
        ).T
        self.concentrations = self._concentrations_to_fgcell(
            self.concentrations)
        self.concentrations['conc_hb_assay'] = (
            self.concentrations['conc_hb_htv']
            + self.concentrations['conc_hb_dv']
        )

        if plot:
            self._plot(
                save_file=plot, title=self.model_name,
                exp_data=self.exp_data,
                columns=['conc_hb_assay', 'conc_hz', 'conc_fe3pp_free'],
                free_haem_cols=['conc_fe3pp_aq', 'conc_fe3pp_lip'],
                plot_total_fe=True,
            )

    def peptide_molar(self):
        """Lumen peptide concentration (M) vs age - the model's prediction."""
        df = self.concentrations
        ages = df.index.to_numpy(dtype=float)
        vols = [self._vol_dv((a - 16.0) * 60.0) for a in ages]
        factor = (10 ** 15) * self.const.mw_fe
        # conc_pep was converted to "fg" by the shared converter; undo it.
        fg_like = df['conc_pep'].to_numpy(dtype=float)
        return pd.Series(fg_like / (factor * pd.Series(vols, index=df.index)),
                         index=df.index)
