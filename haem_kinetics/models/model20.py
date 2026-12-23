"""Model 20: inner-vesicle lysis slowed by the peptides it produces."""
from haem_kinetics.models.model19 import Model19

#: Peptides released per haemoglobin tetramer. 574 residues per tetramer
#: divided by the 11.8 aa mean length of the peptides Shafik 2020 observes
#: accumulating. Arithmetic from measured quantities, not a fit.
N_PEP = 48.5

#: PfCRT apparent Km for Hb-derived peptides. Shafik 2020 Fig. 4a reports
#: 166-253 uM; the midpoint is used.
KM_CRT_M = 200e-6

#: Measured isoform transport capacity, relative to wild type. Shafik 2020
#: Fig. 4a source data: Dd2 is 40.5 +- 0.8 % of PfCRT-3D7 (n = 5), and 3D7 is
#: a clone of NF54, so NF54 is the 100 % arm. MEASURED, not fitted.
PFCRT_ACTIVITY = {'Dd2': 0.405, 'NF54': 1.0}


class Model20(Model19):
    """
    Model 19 with lysis inhibited by the peptide pool it generates.

    The single change: the rate constant for inner-vesicle lysis is divided by
    a product-inhibition term in the lumenal peptide concentration, and a
    peptide pool is tracked explicitly::

        d[P]/dt   = N_pep . v_dig(t)/4  -  Vmax_crt . (V_ref/V_DV) . [P]/(Km+[P])
        k_lysis   = k_release(t) / (1 + [P]/Ki)

    PfCRT is a membrane transporter, so its capacity enters as a per-parasite
    AMOUNT rate converted by `V_ref/V_DV(t)` - the same bookkeeping every
    enzyme amount gets. Production is already a lumen concentration rate, so
    both scale alike and the balance is volume-independent.

    Why this rung exists
    --------------------
    NF54's haemoglobin is the ladder's worst-fitted series (Model 19 chi2_red
    5.76, systematically low from 32 h). Inverting the ODE against **measured**
    delivery - the derivative of NF54's own measured inventory, rather than the
    exponential law which overshoots 1.7x by 44 h - shows the required lysis
    rate **declines 3.9x** from 28 h (0.181 -> 0.046 /min). Lysis must start
    fast and slow down.

    Peptide product inhibition produces exactly that: the pool builds as
    digestion proceeds, so the rate falls monotonically. The mechanism is
    ordinary enzymology - Hb-derived peptides compete for the same hydrolases
    that attack the inner-vesicle membrane - and it is the one place such
    feedback can act, because lysis is the rate-limiting step and the vesicle
    membrane is a poor substrate, so those enzymes are **not** saturated with
    respect to it. Bulk Hb digestion runs at ~1000x excess and is unaffected,
    which is why the same feedback was inert in rejected hypothesis R8.

    Scores
    ------
                      Dd2 chi2   Hb      NF54 chi2   Hb      joint
        Model 19          18.4   0.73        108.6   5.76     127.0
        Model 20         217.0  22.15         88.1   1.86     305.2

    **NF54's haemoglobin improves 3.1x, from chi2_red 5.76 to 1.86**, with
    every residual inside +-1.9 sigma. That is the best fit any rung has
    achieved to the series, and it is the first time NF54's Hb has been fitted
    on a mechanism rather than a tuned clock.

    HONEST STATUS: this rung costs Dd2, badly
    -----------------------------------------
    Dd2 goes from chi2 18.4 to **217.0** even with its own capacity refitted to
    45. The inhibition strength NF54 needs is far more than Dd2 can absorb:
    Dd2's haemoglobin is flat, so its lysis must keep pace with a delivery that
    rises 3.7x, and a monotonically falling rate constant cannot do that. The
    trade-off was mapped and there is no shared setting that improves both:

        Vmax, Ki            NF54 chi2 (Hb)   Dd2 chi2 (Hb)   joint
        4e-2, 2e-5 (here)      88.1 (1.86)   217.0 (22.15)   305.2
        5e-2, 3e-3            134.1 (9.42)    26.3  (1.52)   160.4
        1e-1, 1e-2            136.5 (9.78)    18.4  (0.73)   154.9

    The last row is the no-inhibition limit, where the rung reduces to Model 19.
    **So Model 20 is an NF54-targeted rung and a regression on Dd2**, kept
    because the NF54 mechanism is the first that works and Dd2 is being
    addressed next. Model 19 remains the better model for Dd2 and for the pair.

    What is fitted, and what is not
    -------------------------------
    MEASURED: `N_PEP` = 48.5 (arithmetic), `KM_CRT_M` (Shafik Fig. 4a), and the
    0.405 isoform ratio (Shafik Fig. 4a source data, n = 5).

    FITTED TO NF54, EMPIRICALLY: `VMAX_CRT`, `KI_PEP_M`, and each strain's
    `LYSIS_CAPACITY_REL`. These are a fit, not a derivation. Shafik normalised
    PfCRT expression rather than counting it, so no absolute turnover is
    obtainable from the literature and `VMAX_CRT` cannot be sourced.

    The rate is not quite monotone
    ------------------------------
    It falls steeply to 38 h and then recovers slightly at 44 h, because
    NF54's aqueous lumen collapses from 2.74 to 1.12 fL there. That raises the
    `V_ref/V_DV` factor on export, drains peptide faster than digestion makes
    it, and relieves the inhibition. The uptick comes from the measured volume
    schedule, not from the inhibition term.

    Tension with the 20 min bound, and how strong that bound is
    -----------------------------------------------------------
    The implied vesicle half-life runs from 22 min at 20 h to **1070 min at
    40 h** - the model says lysis very nearly stops after ~30 h, far outside
    `k_htv_release`'s t_1/2 < 20 min.

    How strong is the 20 min bound? The authors' own words
    ------------------------------------------------------
    Klemba 2004 (now in data/200307147.pdf) says, verbatim:

        "The half-time for biosynthesis and maturation of untagged PMs has
        been estimated to be 20 min (Francis et al., 1997a; Banerjee et al.,
        2003). IF PM II is trafficked exclusively through the cytostome, we
        can estimate that the half-time for the delivery of cytostomal
        vacuolar contents to the food vacuole is less than 20 min; HOWEVER,
        OUR DATA DO NOT EXCLUDE THE POSSIBILITY OF ALTERNATE PM II
        TRAFFICKING PATHWAYS"
        (emphasis added)

    So the authors themselves: attribute the 20 min to Francis and Banerjee
    for plasmepsin BIOSYNTHESIS AND MATURATION, not to any measurement of
    theirs; make the delivery figure explicitly CONDITIONAL on exclusive
    cytostomal routing; and decline to exclude alternative routes.

    And what it bounds is "delivery of cytostomal vacuolar CONTENTS to the
    food vacuole" - transit of the vesicle to the organelle. The ladder
    applies it to lysis of the inner vesicle membrane AFTER arrival, which is
    a later and separate step. model14.md already flagged this ("Klemba's
    <20 min bounds PM trafficking, not necessarily vesicle-membrane lysis")
    and constants.py labels the constant "Provisional".

    **There is therefore no measured lysis rate for this rung to contradict.**

    What survives is an indirect argument, and it is worth keeping. If vesicles
    persisted ~17.8 h as this rung implies late, PM II riding those same
    vesicles would arrive correspondingly late, which sits awkwardly with PM II
    being mature and active in the DV throughout the trophozoite stage. A real
    tension - but an inference about protease trafficking, not a bound on lysis.
    """

    N_FREE_PARAMS = 5

    #: Lumen peptide concentration that halves lysis. FITTED to NF54.
    KI_PEP_M = 2.0e-5

    #: PfCRT export capacity at the reference volume, M/min. FITTED to NF54;
    #: the strain difference is the measured PFCRT_ACTIVITY ratio, not this.
    VMAX_CRT = 4.0e-2

    #: Per-strain lytic capacity. Both FITTED. Model 20 needs its own NF54
    #: value because the peptide term changes what the capacity absorbs.
    LYSIS_CAPACITY_REL = 45.0
    NF54_CAPACITY_REL = 30.0

    DV_SPECIES = ['conc_hb_htv', 'conc_hb_dv', 'conc_pep', 'conc_fe2pp',
                  'conc_fe3pp_aq', 'conc_fe3pp_lip', 'conc_hz']
    AMOUNT_SPECIES = ['conc_hb_htv']

    def __init__(self, model_name: str = 'Model 20'):
        super().__init__(model_name=model_name)

    # --- peptide pool ----------------------------------------------------
    def _pep(self):
        return self._nonneg(self.initial_values['conc_pep'])

    def _pfcrt_vmax(self):
        """Per-parasite export capacity; strain factor is measured."""
        return self.VMAX_CRT * PFCRT_ACTIVITY[self.STRAIN]

    def _d_pep(self, t):
        """Peptides made by digestion, removed by PfCRT (lumen M/min)."""
        make = N_PEP * self._hb_removal(t) / 4.0
        p = self._pep()
        if p > 0.0:
            scale = self.const.vol_dv / self._vol_dv(t)
            export = self._pfcrt_vmax() * scale * p / (KM_CRT_M + p)
        else:
            export = 0.0
        return make - export + self._dilution(t, p)

    # --- lysis, now product-inhibited ------------------------------------
    def _k_release_inhibited(self, t):
        return self._k_release(t) / (1.0 + self._pep() / self.KI_PEP_M)

    def _d_hb_htv(self, t):
        htv = self._nonneg(self.initial_values['conc_hb_htv'])
        appear = self._uptake_dv(t) * self._vol_dv(t) / self.const.vol_dv
        return appear - self._k_release_inhibited(t) * htv

    def _htv_release_lumen(self, t):
        htv = self._nonneg(self.initial_values['conc_hb_htv'])
        if htv <= 0.0:
            return 0.0
        return (self._k_release_inhibited(t) * htv
                * self.const.vol_dv / self._vol_dv(t))

    # --- plumbing for the extra species ----------------------------------
    def _integrate(self, t, init):
        self._set_initial_conc(init=[float(x) for x in init])
        uptake = self._uptake_dv(t)
        return [
            self._d_hb_htv(t),
            self._d_hb_dv(t),
            self._d_pep(t),
            self._d_fe2pp(t),
            self._d_fe3pp_aq(t),
            self._d_fe3pp_lip(t),
            self._d_hz(t),
            self._d_host_from_dv_uptake(uptake, t),
        ]

    def _expand_init(self, init):
        """[HTV, Hb_lumen, peptide, Fe2, Fe3_aq, Fe3_lip, Hz].

        Accepts the ladder's shorter init shapes, as the other rungs do, so one
        protocol init works across the ladder: callers pass the 4-value
        [Hb, Fe2, Fe3, Hz] form and the extra pools default to empty.
        """
        if init is None:
            return [0.0] * 7
        init = list(init)
        n = len(init)
        if n in (7, 8):
            return init
        if n == 6:
            return [init[0], init[1], init[2], init[3], init[4], 0.0, init[5]]
        if n == 4:        # [Hb, Fe2, Fe3, Hz]
            return [init[0], 0.0, 0.0, init[1], init[2], 0.0, init[3]]
        if n == 5:        # constructor seed
            return [init[0], 0.0, 0.0, init[1], init[2], init[3], init[4]]
        raise ValueError(f'Model20 cannot expand a {n}-value init')
