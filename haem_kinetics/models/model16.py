"""Model 16: Model 12a chemistry with Garnie-calibrated absolute delivery.

Fixes Model 12a's late-phase Hm/Hb turnover by changing the *constitutive form*
of uptake, not the crystallisation chemistry.
"""
import math

from haem_kinetics.models.model12a import Model12a


class Model16(Model12a):
    """
    Model 12a + accelerating, host-independent delivery calibrated to Garnie.

    The single change from Model 12a is the uptake law. Everything downstream
    (aqueous-hematin crystallisation with the lipid buffer, HTV inner-vesicle
    Hb, s_PM(t) enzyme schedule, host conservation) is exactly Model 12a.

    Why 12a's uptake is wrong in form
    ---------------------------------
    Models 2a-12a use `v_up = f_exp(t) x [Hb]_RBC,remaining`: delivery is
    first-order in how much host haemoglobin is *left*. As the host depletes
    the feed tapers, while k_hz keeps draining free haem, so assay Hm turns
    over near 39 h (5.63 -> 4.14 fg at 41 -> 44 h). Garnie's Dd2 Hm *rises*
    across the same window (5.17 -> 5.83 fg), so the turnover is an artifact.

    That first-order form is not defensible as chemistry. Cytostomal ingestion
    is a vesicular process: the parasite engulfs bulk RBC cytosol at a rate set
    by its own machinery (cytostome formation rate x vesicle volume), not by
    the haemoglobin concentration it encounters. And host [Hb] stays near MCHC
    as Hb is consumed, because the cell loses volume along with the protein
    (Myburgh 2023 S4.4.1.1: "any decrease in Hb in the RBC due to uptake is
    compensated for by the decrease in RBC cytoplasm volume"). So uptake is
    first-order in a substrate that is effectively saturating, and the taper it
    produces is a modelling artifact rather than biology.

    Delivery is therefore made *absolute* - a rate set by the parasite, drawn
    from (and limited by) the finite host pool, but not proportional to it.

    Why the rate must accelerate
    ----------------------------
    The late Hm direction is determined by the shape of delivery at 41-44 h:

        tapering    (f_exp x host, Model 12a)  -> Hm falls  5.63 -> 4.14
        constant    (Garnie Fig. 5B steps)     -> Hm flat   5.05 -> 5.01
        accelerating (this model)              -> Hm rises  4.73 -> 5.59

    Garnie's Hm rises, so delivery is still accelerating at 44 h. A constant
    two-phase rate cannot reproduce it.

    Why Garnie's calibration, not Myburgh's
    ---------------------------------------
    Models 12b-15b take the exponential form with Myburgh's own coefficients
    (A = 13.1 fg, B = 8.3e-4 /min), fitted to *his* data. On Dd2 that
    over-delivers at every age - 117.2 fg predicted at 44 h against Garnie's
    measured 105.5 - which is the origin of that family's systematic Hz excess
    (all nine Hz residuals one sign, runs-test z = -inf). Refitting the same
    functional form to Garnie's own cumulative DV inventory is the like-for-like
    move. It removes the Hz bias (runs z = -0.12) and, because over-delivery was
    what exhausted the host, it also removes the need for Model 13's
    upper-range MCHC budget: the host survives on the plain ~106 fg mean-cell
    budget with ~3.9 fg to spare at 44 h. Two assumptions drop out at once.

    Provisional / honest accounting
    -------------------------------
    A and B are fitted to the Garnie Dd2 cumulative DV Fe series (Hb+Hm+Hz) -
    the same in-sample status as the f_exp a, b of Models 2a/2b, and counted as
    N_FREE_PARAMS = 2. This is a calibrated empirical delivery law, not a
    derived cytostome model. A mechanistic replacement (cytostome number and
    vesicle volume vs parasite age) would be the next step beyond it.
    """

    # A, B fitted to Garnie Dd2 cumulative DV Fe (same target as f_exp a,b)
    N_FREE_PARAMS = 2

    # Least-squares fit of T(t) = A exp(B t) to the Garnie Dd2 cumulative DV
    # inventory (Hb + Hm + Hz) at the nine measured ages, t in minutes from
    # invasion. Verified against experimental_data.py by
    # test_model16_uptake_is_garnie_calibrated_exponential.
    #
    # REWEIGHTED 2026-12-23 (was A = 9.0257, B = 9.145697e-4). The earlier fit
    # minimised unweighted residuals on log T, which discards the measured
    # SEMs even though they vary 6.6x across the series (2.0 to 13.2 fg) and
    # over-weights the large late values. These constants minimise chi^2 on
    # linear T with each point weighted by its own SEM - the estimator the
    # measurement's error structure calls for. On the data's own error bars the
    # transport fit improves from chi2 = 9.17 to 6.80 (chi2_red 0.971, p =
    # 0.450, 7 dof). No parameter was added. The single-exponential FORM was
    # tested against one- and two-phase alternatives and retained; see
    # docs/transport_calibration.md.
    #
    # Caution: A and B are strongly anti-correlated (r = -0.983), so neither is
    # meaningful alone - quote the pair, or T(t) itself. Dropping the two
    # largest-SEM points moves Dd2's A by +18%; NF54's by -2.4%, which is one
    # reason NF54 is the better-conditioned strain for calibration.
    #
    # REFITTED 2026-12-22 (was A = 7.9471, B = 9.62985e-4, R^2 0.990) when the
    # Dd2 table was re-extracted from the published workbook by
    # components/garnie_source.py: the previous table was hand-entered and
    # wrong at 13 of 27 entries. These constants are fitted to the data, so a
    # corrected target means a refit, not a kept value. The poorer R^2 is the
    # honest one - the old table's 23 h and 41 h Hz digits happened to sit
    # closer to a clean exponential than the real measurements do.
    # Compare Myburgh's own fit: A = 13.1 fg, B = 8.3e-4 /min.
    UPTAKE_A_FG = 7.0746
    UPTAKE_B_PER_MIN = 1.016546e-3
    PARASITE_T0_MIN = 16.0 * 60.0

    def __init__(self, model_name: str = 'Model 16'):
        super().__init__(model_name=model_name)

    def _uptake_dv(self, t):
        """Absolute delivery dT/dt = A B exp(B t), as M/min on the current lumen.

        Truncated only when the finite host is spent - the domain of the
        physical process (no haemoglobin left to internalise), not a cap.
        Host depletion is handled by the conserving base class.
        """
        if self._nonneg(self.initial_values[self.HOST_KEY]) <= 0.0:
            return 0.0
        t_abs = t + self.PARASITE_T0_MIN
        mole_rate = (
            self.UPTAKE_A_FG * 1e-15 * self.UPTAKE_B_PER_MIN
            * math.exp(self.UPTAKE_B_PER_MIN * t_abs) / self.const.mw_fe
        )
        return mole_rate / self._vol_dv(t)
