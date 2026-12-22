"""Model 18: inner-vesicle lysis clocked by parasite growth, not by the blot."""
import math

from haem_kinetics.models.model1 import Model1
from haem_kinetics.models.model16 import Model16


class Model18(Model16):
    """
    Model 16 with s_PM(t) removed from the model entirely.

    The single change: the inner-vesicle lysis rate is scaled by the
    parasite's own growth instead of by the Garnie plasmepsin blot.

        k_release(t) = k_htv_release . exp(B (t - t_ref))

    with B the delivery exponent **already fitted** in Model 16, and t_ref the
    age at which lysis runs at Klemba's measured rate.

    Why remove s_PM
    ---------------
    s_PM entered the ladder in two places and only one of them ever did
    anything (helpers.garnie_pm_amount_scale documents both, with tests):

      * as a protease schedule, [E](t) = s_PM(t) . n_E / V_DV(t), it is inert -
        the proteases run at ~1300x excess, so Model 3, whose single change is
        that schedule, is a numerical relabel of Model 2b;
      * as the lysis clock, k_release = k_Klemba . s_PM(t), it was carrying
        ~15 chi2.

    So the only real job s_PM had was supplying a rising clock for vesicle
    lysis. But it was never a mechanism for that job: plasmepsins are aspartic
    proteases acting on haemoglobin, not the activity that lyses a transport
    vesicle membrane. s_PM was an empirical maturation curve standing in for
    one, and it brought two liabilities with it - a 24 h dip that put a bump in
    predicted Hb that the data do not support, and NF54 provenance driving Dd2
    runs (every blot in the Garnie workbook is labelled NF 1-4).

    Why growth is the right driver
    ------------------------------
    Hb sits in a compartment with first-order escape, so its standing pool is
    Hb_ss = v_up(t) / k_release(t). Measured Hb rises only 1.63x across
    20-44 h while delivery rises 3.73x, so k_release must rise with delivery.
    It is the same parasite doing both: the biosynthetic expansion that drives
    cytostomal ingestion also delivers hydrolytic capacity to the DV. Scaling
    lysis by the growth already in the model makes Hb_ss exactly constant, and
    the observed rise becomes the transient from the 16 h seed. That is a
    mechanistic coupling, not a fitted shape - and it introduces no new
    functional form, because exp(B t) is Model 16's own delivery law.

    What this is NOT
    ----------------
    Not a relabel: the clock rises 3.73x against s_PM's 2.48x, is monotone
    where s_PM dips 23 % at 24 h, and the trajectories differ by 1.05 fg in
    assay Hb and 0.96 fg in Hz.

    Why the lumen cannot hold Hb instead (so the vesicle stays)
    ----------------------------------------------------------
    Removing the compartment and letting Hb stand in the lumen does not work,
    for a structural reason rather than a numerical one. At the measured DV
    inventory (~2 fg Fe in a ~3 fL lumen) haemoglobin is ~3 mM tetramer while
    the protease Km values are 0.29-4.0 uM, so [S]/Km is 750-10000 and
    digestion runs zero-order at Vmax. dHb/dt = v_up - Vmax then has no stable
    fixed point: scanning the digestive capacity, lumen Hb is 0.000 fg at a
    scale of 1e-2 and 50 fg at 1e-3, with nothing in between. A saturating Hb
    pool cannot come from saturated Michaelis-Menten digestion; it needs a
    compartment with first-order escape. That is the vesicle's justification,
    and it is independent of Klemba.

    Provisional / honest accounting
    -------------------------------
    N_FREE_PARAMS = 3: Model 16's A and B, plus LYSIS_ANCHOR_AGE_H. The anchor
    is a calibration and is labelled one, the same status as Model 17b's fitted
    f. It is not unconstrained: it says at what age lysis runs at Klemba's
    measured t_1/2 <= 20 min, and the fitted 34 h is squarely in the mature
    trophozoite window Klemba worked in. The implied t_1/2 runs 43 min at 20 h,
    20 min at 34 h, 11.6 min at 44 h.

    Scores (Dd2, 27 points)
    -----------------------
        model      chi2   k   AICc    BIC    Hb    Hm    Hz
        Model 16  38.94   2  43.44  45.53  2.85  0.68  0.79
        Model 17b 26.21   3  33.25  36.10  1.51  0.50  0.90
        Model 18  22.61   3  29.65  32.50  1.15  0.47  0.89

    Best fit and best AICc/BIC in the ladder, at the same parameter count as
    17b, while deleting a data dependency rather than adding one. All three
    runs tests are non-significant (z = -0.82, 0.00, -1.04) and all three sign
    tests have p >= 0.5, so no series is systematically off.

    Known limit
    -----------
    Predicted Hb is nearly flat (1.52 -> 1.54 fg over 20-44 h) where the
    measurement rises 1.215 -> 1.976. Hb_ss is constant by construction once
    the transient decays, so the residual slope is real and unexplained. It is
    left standing rather than tuned away.
    """

    N_FREE_PARAMS = 3

    #: Age (h post-invasion) at which inner-vesicle lysis runs at Klemba's
    #: measured rate. Calibrated against the Dd2 Hb series; inside the mature
    #: trophozoite window that measurement was made in.
    LYSIS_ANCHOR_AGE_H = 34.0

    def __init__(self, model_name: str = 'Model 18'):
        super().__init__(model_name=model_name)

    def _enzyme_conc(self, enzyme, t):
        """PaxDB amount in the current lumen, with no blot schedule.

        Model 3's s_PM factor is dropped. This is provably output-neutral
        (test_spm_in_the_enzyme_term_is_inert_but_in_the_release_term_is_not);
        it is removed so the integrated equations match what the model claims.
        """
        return Model1._enzyme_conc(self, enzyme, t)

    def _k_release(self, t):
        """Lysis capacity scaled by the parasite growth that also drives uptake."""
        t_ref = (self.LYSIS_ANCHOR_AGE_H - 16.0) * 60.0
        return self.const.k_htv_release * math.exp(
            self.UPTAKE_B_PER_MIN * (t - t_ref)
        )
