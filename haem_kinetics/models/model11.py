"""Model 11: Model 9a + two-compartment volume model.

Separates the aqueous DV lumen (V_aq = V_DV(t), collapses 36-46h) from the
NLB compartment (V_nlb = constant). This tests whether separating the volumes
changes the late-phase dynamics.

Compartments:
- **Aqueous lumen** (V_aq = V_DV(t)): Hb_dv, Fe2, Fe3_aq — dilute during collapse
- **NLB compartment** (V_nlb = 1 fL constant): Fe3_lip, Fe3_xtal, Hz — no dilution

When Fe moves from aq → lip, the flux (mol/min) is the same, but the
concentration change is scaled by the volume ratio V_aq/V_nlb.

Mechanistic basis:
- NLBs are lipid droplets that don't shrink with aqueous lumen (Jackson 2004)
- Hz crystals are solid, excluded from pHrodo volume (Garnie 2025)
- The aq↔lip exchange occurs at the NLB-water interface

Second hypothesis tested here, and FALSIFIED — enzyme localisation:
This model also asks whether protease concentration during lumen collapse
matters, by holding [E] on max(V_DV(t), V_ref) instead of V_DV(t) (see
_vol_for_enzyme). Measured: that floor engages below ~20.8 h and above
~35.7 h — both ends of the 20-44 h scoring window — and suppresses [E] by
~105x at 16 h and ~7.7x at 44.3 h. It changes the fg outputs by < 1e-4 fg,
the same magnitude as Model 10's integrator noise against Model 9a.

So enzyme abundance has NO leverage on this pathway: lumen Vmax >> uptake
pins conc_hb_dv near zero whatever [E] does (the same effect the ladder
already records as "standing DV Hb stayed collapsed through Model 4").
The floor is retained as the evidence for that null, not as a tuning knob
-- it cannot be, since it does nothing. Pinned by
test_model11_enzyme_floor_engages_but_is_inert.
"""
import pandas as pd

from haem_kinetics.models.model9a import Model9a


class Model11(Model9a):
    """
    Model 9a + two-compartment volumes (V_aq shrinks, V_nlb constant).

    Aqueous species (Fe2, Fe3_aq) use V_DV(t) and have dilution terms.
    NLB species (Fe3_lip, Fe3_xtal, Hz) use V_nlb (constant) with no dilution.
    Fluxes between compartments are scaled by the volume ratio.
    """

    # NLB species use V_nlb instead of V_DV(t) - includes Fe3_aq since it
    # rapidly equilibrates with the NLB phase.
    NLB_SPECIES = ['conc_fe3pp_aq', 'conc_fe3pp_lip', 'conc_fe3pp_xtal', 'conc_hz']

    # For fg conversion: HTV (inner-vesicle cargo, amount-encoded from Model 5
    # onward) plus the NLB compartment species, all on V_ref rather than the
    # aqueous lumen. Derived from NLB_SPECIES so the two cannot drift apart.
    AMOUNT_SPECIES = ['conc_hb_htv'] + NLB_SPECIES

    def __init__(self, model_name: str = 'Model 11'):
        super().__init__(model_name=model_name)
        # NLB compartment volume. 1 fL is a BOOKKEEPING REFERENCE (= V_ref),
        # not a measured NLB volume: constants.vol_fract_lip = 0.016 puts the
        # physical nanosphere volume near 0.016 * 3.7 = 0.059 fL at peak lumen,
        # ~17x smaller. The choice is harmless here only because the dynamics
        # are volume-invariant (see the module docstring); a model that claims
        # a physical NLB volume must derive it from vol_fract_lip instead.
        self._vol_nlb = self.const.vol_dv  # 1e-15 L
        # Floor on the volume used for enzyme concentration. This is the
        # model's enzyme-localisation hypothesis, tested and falsified --
        # see _vol_for_enzyme and the module docstring.
        self._vol_e_min = self.const.vol_dv  # 1 fL

    def _vol_for_enzyme(self, t: float) -> float:
        """Volume carrying the protease amount: max(V_DV(t), V_ref).

        Hypothesis under test: proteases are membrane-associated, so they do
        not concentrate as the aqueous lumen collapses. Note the floor only
        half-states that idea -- a strictly membrane-bound pool would sit at
        n_E / V_ref at ALL times, whereas this lets the growing lumen dilute
        it normally and only arrests the rise.

        RESULT: inert. The floor is active below ~20.8 h and above ~35.7 h and
        moves [E] by up to ~105x, yet every fg trajectory matches Model 9a to
        < 1e-4 fg. Enzyme abundance has no leverage while lumen Vmax >> uptake
        holds conc_hb_dv at ~0. Kept as the record of that null result.
        """
        v_dv = self._vol_dv(t)
        return max(v_dv, self._vol_e_min)

    def _enzyme_conc(self, enzyme: str, t: float) -> float:
        """n_E / max(V_DV(t), V_ref) -- the falsified localisation test.

        Same form as Model 3; only the volume differs. Measured to leave all
        outputs unchanged (see _vol_for_enzyme).

        The s_PM(t) factor was dropped here with Model 3's, for the same
        reason: it is inert in the enzyme term (protease excess pins lumen Hb
        near zero), and carrying an inert factor makes the integrated
        equations disagree with the documentation. Model 11's own hypothesis -
        the volume floor - is untouched and still measured to be null.
        """
        v_eff = self._vol_for_enzyme(t)
        ppm = self.const.ppm_enzymes[enzyme]
        return self.const._dv_ppm_to_molar(ppm, vol_dv=v_eff)

    def _vol_ratio_aq_nlb(self, t: float) -> float:
        """Ratio V_aq(t) / V_nlb for aq→NLB flux conversion."""
        return self._vol_dv(t) / self._vol_nlb

    def _n_hz_amount(self) -> float:
        """Hz amount (mol) from the NLB-encoded species."""
        return self._nonneg(self.initial_values['conc_hz']) * self._vol_nlb

    def _hz_area_factor(self, t: float) -> float:
        """Area factor for crystal-area growth.

        Hz is in the NLB compartment at V_nlb basis, so amount = conc * V_nlb.
        """
        n_start = self._n_hz_start()
        n_hz = self._n_hz_amount()
        if n_start <= 0.0 or n_hz <= 0.0:
            return 0.0
        return (n_hz / n_start) ** self.AREA_EXPONENT

    # --- Aqueous lumen species (V_aq = V_DV(t), with dilution) ---

    def _d_fe2pp(self, t):
        """Fe(II) derivative — aqueous lumen species with dilution."""
        fe2 = self._nonneg(self.initial_values['conc_fe2pp'])
        # Fe3 reduction term uses Fe3_aq (also in aqueous lumen)
        form = self._hb_removal(t) + (
            self.const.k_fe3pp_red
            * self._nonneg(self.initial_values['conc_fe3pp_aq'])
            * self.const.conc_supoxy
        )
        return form - self._ox_rate() + self._dilution(t, fe2)

    def _d_fe3pp_aq(self, t):
        """Aqueous Fe(III) derivative — NLB compartment, no dilution.
        
        Fe3_aq rapidly equilibrates with NLB, so it effectively doesn't see
        the aqueous lumen collapse. Oxidation produces Fe3 from lumen Fe2.
        """
        aq = self._nonneg(self.initial_values['conc_fe3pp_aq'])
        vol_ratio = self._vol_ratio_aq_nlb(t)
        # Oxidation from Fe2 (lumen) → Fe3_aq (NLB): scale by volume ratio
        ox_flux = self._ox_rate() * vol_ratio
        remove = (
            self.const.k_fe3pp_red * aq * self.const.conc_supoxy
        ) + self._exchange_rate()
        return ox_flux - remove  # No dilution

    # --- NLB compartment species (V_nlb = constant, no dilution) ---

    def _d_fe3pp_lip(self, t):
        """Lipid Fe(III) derivative — NLB compartment, no dilution.
        
        Both Fe3_aq and Fe3_lip are now in the NLB compartment (same V_nlb basis).
        """
        return self._exchange_rate() - self._lip_xtal_exchange()  # No dilution

    def _d_fe3pp_xtal(self, t):
        """Interfacial Fe(III) derivative — NLB compartment, no dilution."""
        return self._lip_xtal_exchange() - self._hz_rate(t)  # No dilution

    def _d_hz(self, t):
        """Hz derivative — NLB compartment (solid), no dilution."""
        return self._hz_rate(t)  # No dilution

    def _concentrations_to_fgcell(self, df):
        """Convert ODE outputs to fg Fe/cell.
        
        - Aqueous lumen species (Fe2, Fe3_aq, Hb_dv) use V_DV(t)
        - NLB species (Fe3_lip, Fe3_xtal, Hz) use V_nlb (= V_ref)
        - HTV uses V_ref (already in AMOUNT_SPECIES)
        - Host uses vol_rbc
        """
        t_min = (df.index.to_numpy(dtype=float) - 16.0) * 60.0
        vols = [self._vol_dv(float(t)) for t in t_min]
        vol_series = pd.Series(vols, index=df.index)
        factor = (10 ** 15) * self.const.mw_fe
        amount = set(self.AMOUNT_SPECIES)
        out = pd.DataFrame(index=df.index)
        for col in df.columns:
            if col == self.HOST_KEY:
                out[col] = df[col] * self.const.vol_rbc * factor
            elif col in amount:
                out[col] = df[col] * self._vol_nlb * factor
            else:
                out[col] = df[col] * vol_series * factor
        return out
