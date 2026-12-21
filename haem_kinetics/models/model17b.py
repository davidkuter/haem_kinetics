"""Model 17b: Model 17 with a two-component lysis clock instead of a constant one."""
from haem_kinetics.models.helpers import garnie_pm_amount_scale
from haem_kinetics.models.model17 import Model17


class Model17b(Model17):
    """
    Model 17 with Model 15a's constitutive + protease-modulated lysis clock.

        k_release(t) = k_Klemba * [f + (1 - f) * s_PM(t)]

    Model 17 shows a single constant rate cannot serve both ends of the window:
    standing cargo n_HTV ~ v_up / k_release runs low early (Hb chi2_red 3.41).
    Model 17b keeps a constitutive Klemba floor but lets a fraction of lysis
    still track the plasmepsin blot, so early release is faster than the raw
    blot allows (f = 1/2 gives t_1/2 ~ 28 min at 20 h, against 49 min for the
    raw clock and Klemba's < 20 min bound) while the late limit is unchanged.

    This is the best-scoring model on the ladder: chi2 = 32.8 over the 27
    independent points, AICc = 39.8 at k = 3, against Model 12a's 46.3 / 53.3.
    All three series are free of systematic residual structure.

    Why it is NOT presented as the ladder's answer
    ----------------------------------------------
    f is a fitted parameter in all but name, and the headline improvement
    should be discounted accordingly:

      * Model 13 (f = 0, pure blot clock) is biased HIGH on Hb (+0.52 fg);
        Model 14a (f = 1, constant) is biased LOW (-0.25 fg). They bracket the
        data, so *any* intermediate f fits better than either end.
      * Sweeping f on this topology puts the optimum at f ~ 0.42; the chosen
        0.5 sits within 6% of it.
      * f is also strongly anti-correlated with k_htv_release (-0.81 in the
        Fisher information), so f and the Klemba half-life cannot be pinned
        independently from these data.

    So 17b demonstrates that *some* accelerating lysis clock closes the gap -
    which is a real result, and the direction Model 6's coupling was reaching
    for - without establishing that this particular one is correct. The honest
    one-change step is Model 17; this is its upper bound on achievable fit.

    Replacing f with a measured developmental lysis rate, bounded by Klemba
    and with no free amplitude, would convert this from a calibration into a
    prediction. That remains the open experiment.
    """

    # A, B (Model 16) + the constitutive fraction f.
    N_FREE_PARAMS = 3

    # Provisional: equal constitutive and protease-modulated weights.
    # Not derived; see the class docstring for why it is not defensible as one.
    RELEASE_CONSTITUTIVE = 0.5

    def __init__(self, model_name: str = 'Model 17b'):
        super().__init__(model_name=model_name)

    def _k_release(self, t):
        f = self.RELEASE_CONSTITUTIVE
        return self.const.k_htv_release * (f + (1.0 - f) * garnie_pm_amount_scale(t))
