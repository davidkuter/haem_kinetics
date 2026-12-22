"""Model 18: the non-crystalline haem pool as a surface layer on the haemozoin."""
import math

from typing import List, Optional

import pandas as pd

from haem_kinetics.components.fit_metrics import score_fractionation
from haem_kinetics.models.helpers import garnie_pm_amount_scale
from haem_kinetics.models.model16 import Model16
from haem_kinetics.models.surface import monolayer_haem_per_crystal_haem


class Model18(Model16):
    """
    Model 16 with the Myburgh lipid buffer replaced by a crystal-surface pool.

    What this changes
    -----------------
    Models 7-17 hold assayable free haem in a bulk-lipid reservoir in rapid
    equilibrium with the aqueous pool ([lip]/[aq] = 6.5 from K_partition = 398,
    vol_fract_lip = 0.016). Model 18 removes that reservoir - the lipid exchange
    rate is set to zero, so `conc_fe3pp_lip` stays at its zero seed - and
    replaces it with a haem layer on the beta-haematin crystal faces:

        n_ads = f_mono . n_Hz

    imposed as `dn_ads/dt = f_mono . dn_Hz/dt`, with the haem drawn from the
    aqueous pool. The governing crystallisation rate law is untouched:
    dn_Hz/dt is still k_hz . [Fe3]_aq . V_DV(t), the literature constant on the
    Model 12a aqueous substrate. The chassis is Model 16, i.e. the s_PM(t)
    release clock at Klemba's ln2/20 min - see "Why Model 16's chassis" below.

    The testable content: the form, not the amplitude
    ------------------------------------------------
    f_mono is a single free parameter, counted as one. surface.py explains why
    it cannot be derived here: the coverage (haem per unit-cell footprint) is an
    assumption that moves it by over 2x, the face choice moves it 21%, and this
    project has no defensible habit measurement. An earlier version of this file
    claimed a 4.89-10.07% "published bracket" from the Kapishnikov SI; both
    endpoints were withdrawn on reading the source (surface.habit_note).

    What IS predicted, with no amplitude, is that the pool scales with crystal
    *mass*: n_ads/n_Hz is constant by construction, at fixed habit, however many
    crystals there are and however large. The competing surface law - a fixed
    number of growing crystals, surface ~ mass^(2/3) - predicts a falling ratio.
    SEM-weighted fits of Hm = c . Hz^p to all nine Garnie Dd2 ages:

        p = 1      chi2 =  6.6   (c = 0.0642)
        p = 2/3    chi2 = 28.2
        p = 1/2    chi2 = 50.4

    so the pool tracks crystal mass, not crystal surface area at fixed number -
    which means the habit is near-constant and the crystal *number* grows:
    continuous nucleation through the trophozoite stage. (An unweighted CV of
    the ratio was used for this at first and is withdrawn: it only favours p = 1
    if the 23 h point is dropped, and 23 h is the series' largest ratio, so
    dropping it assumes the conclusion. With all nine points the CV comparison
    reverses, 23.3% against 19.9%. The weighted fit above uses every point.)

    Why Model 16's chassis, and what separates the two reservoirs
    -------------------------------------------------------------
    The two reservoirs differ in what they track: the lipid pool is
    proportional to instantaneous aqueous haem, i.e. to the haem-release flux;
    the surface pool to accumulated crystal. They are therefore distinguishable
    only where the flux is not smooth - and the one place it is not is the 23%
    dip in the Garnie Fig. 3 plasmepsin blot at 24 h, which Model 16's release
    clock carries into the flux. Optimum against optimum, both amplitudes free,
    at equal k = 3:

        chassis                       bulk lipid        surface pool
        Model 16 (measured s_PM clock) 40.65 (K=450)    27.15 (w=90-92 nm)
        Model 17b (fitted f = 0.5)     23.46 (K=431)    21.08 (w=93 nm)

    On Model 16's chassis the gap is 13.5 chi2 over 27 points - resolvable. On
    Model 17b's it is 2.4 - not. 17b's fitted f exists precisely to damp the
    blot dip, so it removes the feature that does the discriminating. This is
    the one claim in Model 18 that survives scrutiny of the amplitude, because
    both amplitudes are optimised before the comparison.

    What is NOT a reason to prefer it
    ---------------------------------
    Two arguments were made for the surface pool and both are void:

    1. "Its amplitude is better sourced." False, and backwards. K_partition =
       398 is 10^2.6 from Hoang's *measured* logP for neutral Fe(III)PPIX
       (docs/models/model12.md:81); the optimum K = 450 is logP 2.653, well
       inside a logP error of +/- 0.1 (K = 316-501). The lipid amplitude has the
       better literature bracket of the two, and the surface pool has none.
    2. "It predicts the flatness of the ratio." Empty: Model 17's lipid pool
       already predicts a flat Hm/Hz (CV 1.3% against the data's own 7.7%
       scatter), because both pools are driven by the same delivery. Flatness
       does not discriminate; the response to the blot dip does.

    Kapishnikov's 13 +/- 8 mM non-crystalline heme is also NOT support for this
    pool, though it was cited as such: their SI defines it as the iron measured
    "within the DV but away from the hemozoin crystals", multiplied by the DV
    volume "excluding that occupied by the crystals", with everything else
    assigned to Fe(Hz) by subtraction. A layer *on* the crystal faces falls
    inside their crystal mask and is counted in their Fe(Hz), not in the pool
    they report. This repo reads the same sentence as undigested haemoglobin at
    docs/model_interpretation.md:264; both readings cannot hold.

    What the reservoir does not touch
    ---------------------------------
    Nothing on the Hb side. Model 18's assay-Hb trajectory is identical to its
    chassis's to 3e-9 fg - the reservoir has no back-action on haemoglobin - so
    the entire gain is in Hm, and Hb's standing residual (chi2_red 1.63 on this
    chassis, with the +0.94 fg bump at 25.3 h intact) is untouched. The
    32 h / 35 h Hm step (obs 2.49 -> 3.88 fg, SEMs 0.20 and 0.30) is steeper
    than any smooth production curve and survives in every model on either
    family: ~2 sigma at 32 h, ~1.6 sigma at 35 h.

    Implementation note
    -------------------
    `conc_fe3pp_ads` is algebraically slaved to `conc_hz`, so it is a derived
    quantity carried as a state rather than an independent degree of freedom.
    There is genuine feedback - the (1 + f_mono) aqueous sink - but it is small:
    removing it (mass balance deliberately broken, for diagnosis only) moves Hz
    by 4.0% and chi2 by 3.7. Most of the effect is the amplitude term f . n_Hz.
    `conc_fe3pp_lip` is kept in the state vector as a permanently-zero component
    so the layout stays comparable with Models 7-17.
    """

    DV_SPECIES = [
        'conc_hb_htv',
        'conc_hb_dv',
        'conc_fe2pp',
        'conc_fe3pp_aq',
        'conc_fe3pp_lip',
        'conc_fe3pp_ads',
        'conc_hz',
    ]

    # Model 16's A, B plus the surface-pool amplitude (expressed as a crystal
    # width). Unbracketed and set by the data: counted as free.
    N_FREE_PARAMS = 3

    CRYSTAL_WIDTH_NM = 91.0
    CRYSTAL_ASPECT = 10.0

    def __init__(self, model_name: str = 'Model 18'):
        # Before super().__init__: the base constructor seeds the states, and
        # the seed crystal's own monolayer needs f_mono to be known already.
        self.f_mono = monolayer_haem_per_crystal_haem(
            self.CRYSTAL_WIDTH_NM, self.CRYSTAL_WIDTH_NM * self.CRYSTAL_ASPECT
        )
        super().__init__(model_name=model_name)
        self._set_initial_conc(
            init=[0.005, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, self._full_hb_rbc_m()]
        )

    # --- the lipid reservoir is removed, not re-parameterised ---------------
    def _exchange_rate(self):
        """No bulk-lipid reservoir: the aqueous pool exchanges with the crystal."""
        return 0.0

    # --- the new surface pool ----------------------------------------------
    def _d_fe3pp_ads(self, t):
        """Monolayer growth slaved to crystal growth: dn_ads/dt = f_mono dn_Hz/dt."""
        ads = self._nonneg(self.initial_values['conc_fe3pp_ads'])
        return self.f_mono * self._hz_rate(t) + self._dilution(t, ads)

    def _d_fe3pp_aq(self, t):
        """Model 12a's aqueous balance, with the new surface taken from the pool."""
        aq = self._nonneg(self.initial_values['conc_fe3pp_aq'])
        remove = (
            self.const.k_fe3pp_red * aq * self.const.conc_supoxy
        ) + (1.0 + self.f_mono) * self._hz_rate(t)
        return self._ox_rate() - remove + self._dilution(t, aq)

    # --- plumbing for the extra state ---------------------------------------
    def _expand_init(self, init: Optional[List[float]]) -> List[float]:
        if init is None:
            init = [0.0, 0.0, 0.0, 0.0]
        # The seed crystal carries its own monolayer: n_ads(0) = f_mono n_Hz(0).
        # Without it the surface pool only ever covers crystal grown after t0,
        # so the ratio starts at zero and climbs - an initial-condition
        # artifact, not a prediction of the model.
        #
        # The monolayer is PARTITIONED OUT of the seeded crystal inventory
        # rather than added to it: the seed value is the 16 h DV haem
        # inventory, and the surface haem is part of that inventory, not
        # extra. So Hz(0) = seed/(1 + f_mono) and ads(0) = f_mono x Hz(0),
        # which leaves the seeded Fe identical to Model 17's and keeps the
        # comparison a like-for-like test of the reservoir.
        f = getattr(self, 'f_mono', 0.0)
        split = (lambda seed: (seed / (1.0 + f), f * seed / (1.0 + f)))
        if len(init) == 4:
            hz, ads = split(init[3])
            return [init[0], 0.0, init[1], init[2], 0.0, ads, hz]
        if len(init) == 5:
            hz, ads = split(init[4])
            return [init[0], init[1], init[2], init[3], 0.0, ads, hz]
        if len(init) == 6:
            hz, ads = split(init[5])
            return [init[0], init[1], init[2], init[3], init[4], ads, hz]
        return list(init)

    def _set_initial_conc(self, init: List[float]):
        init = self._expand_init(list(init))
        if len(init) == len(self.DV_SPECIES):
            init = self._pad_init_with_host(init)
        if len(init) != len(self.DV_SPECIES) + 1:
            raise ValueError(
                'Model18 requires 7 DV values '
                '[HTV, Hb_lumen, Fe2, Fe3_aq, Fe3_lip, Fe3_ads, Hz] '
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
            self._d_fe3pp_ads(t),
            self._d_hz(t),
            self._d_host_from_dv_uptake(uptake, t),
        ]

    # --- the assay reads the monolayer as free haem --------------------------
    # Combrinck 2015: the sonicated pellet is taken up in SDS and pyridine and
    # read as the Fe(III)PPIX-bis-pyridine complex; only the SDS-insoluble
    # residue is dissolved in NaOH and counted as haemozoin. This mapping
    # requires the surface layer to be NON-CRYSTALLINE - a disordered outer
    # layer, which SDS/pyridine solubilises. It is not consistent with the layer
    # being ordered beta-haematin, which is SDS-insoluble by the assay's own
    # construction and would report as Hz. The coverage assumption in
    # surface.py (one unit-cell-thick layer, 2 haem per footprint) sets only how
    # much haem the layer holds, not whether it is ordered; a disordered layer
    # of the same thickness is what is meant here, and it is an assumption.
    FREE_HAEM_COLS = ['conc_fe3pp_aq', 'conc_fe3pp_lip', 'conc_fe3pp_ads']

    def _scoring_free_haem_cols(self):
        return list(self.FREE_HAEM_COLS)

    def score_vs_experiment(self, exp_data=None, free_haem_cols=None):
        data = exp_data if exp_data is not None else getattr(self, 'exp_data', None)
        df = self.concentrations.copy()
        if 'conc_hb_assay' not in df.columns:
            df['conc_hb_assay'] = df['conc_hb_htv'] + df['conc_hb_dv']
        self.fit_metrics = score_fractionation(
            df,
            data,
            species_map={'Hb': 'conc_hb_assay', 'Hm': 'conc_fe3pp_free',
                         'Hz': 'conc_hz'},
            free_haem_cols=free_haem_cols or list(self.FREE_HAEM_COLS),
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
        self.concentrations = self._concentrations_to_fgcell(self.concentrations)
        self.concentrations['conc_hb_assay'] = (
            self.concentrations['conc_hb_htv'] + self.concentrations['conc_hb_dv']
        )

        if plot:
            self._plot(
                save_file=plot,
                title=self.model_name,
                exp_data=self.exp_data,
                free_haem_cols=list(self.FREE_HAEM_COLS),
                columns=['conc_hb_assay', 'conc_hz', 'conc_fe3pp_free'],
                plot_total_fe=True,
            )


class Model18b(Model18):
    """Model 18 with the mature vesicle-lysis half-life fitted inside Klemba's bound.

    A scan of the mature anchor on Model 16's lipid reservoir
    (docs/rejected_hypotheses.md) established that the blot *shape* is right for
    the release clock and only its mature anchor is in question - Klemba's
    t_1/2 < 20 min is an upper bound, not a value. On that reservoir, fitting the
    anchor traded Hb against Hm with no interior optimum satisfying both. With
    the surface pool, Hm is nearly independent of the clock (chi2_red 1.06-1.34
    across t_1/2 = 10-20 min, against 4.92 -> 1.83 before), so the trade is gone
    and the anchor is free to serve Hb alone.

    chi2 = 19.1 at k = 4 (A, B, w, t_1/2), AICc 28.9, Hb/Hm/Hz chi2_red
    0.75/1.13/0.24 - the best fit in the ladder. Its fourth parameter is a
    half-life bounded by the one citation that bears on the step (18 < 20 min).
    Still a calibration, and labelled as one.
    """

    N_FREE_PARAMS = 4
    LYSIS_HALF_LIFE_MIN = 18.0

    def __init__(self, model_name: str = 'Model 18b'):
        super().__init__(model_name=model_name)

    def _k_release(self, t):
        return (math.log(2.0) / self.LYSIS_HALF_LIFE_MIN) * garnie_pm_amount_scale(t)
