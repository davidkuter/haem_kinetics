"""Model 20: one lysis law for both strains, set by the measured vacuole."""
from haem_kinetics.models.helpers import GARNIE_VOLUME_FITS, garnie_vol_dv_fl
from haem_kinetics.models.model19 import Model19


class Model20(Model19):
    """
    Model 19's growth clock replaced by dilution in the measured vacuole.

        k_release(t) = k_htv_release . V_ref / V_env(t)

    `V_env(t)` is the running maximum of that strain's measured aqueous lumen
    volume, and `V_ref` is a single constant **shared by both strains**.

    Why this rung exists
    --------------------
    The ladder's binding requirement is one model fitting Dd2 AND NF54.
    Model 19 does not: Dd2 chi2 18.8, NF54 3005. Every clock in Models 6-19
    is built from age or parasite growth, so it has the same shape in both
    strains and differs only through a fitted per-strain anchor - and no
    setting of that anchor fits both.

    This rung makes the clock a function of something that is **measured
    separately in each strain** and differs strongly between them: the
    vacuole. The strains' lumens peak eight hours apart,

        Dd2   0.68 fL -> peak 3.56 @ 32 h -> 0.15 fL at 44 h
        NF54  0.14 fL -> peak 2.74 @ 40 h -> 1.12 fL at 44 h

    so one law, `k ~ 1/V_env`, produces two different clocks with **no
    strain-specific parameter**. That is the whole content of the rung.

    HONEST STATUS OF THE REASONING. This is an empirical result, not a
    derivation. An earlier version of this docstring argued that the required
    clock "reverses" between the strains - rising 2.68x in Dd2 and falling to
    0.81x in NF54 - and that an inverse volume law supplies both directions.
    That argument came from solving `k = (v_up - dHb/dt)/Hb`, which assumes
    haemoglobin is at quasi-steady state. It is not: the clock here changes by
    more than an order of magnitude across the window, so Hb is a transient
    and the inversion does not hold. In the shipped model **both** clocks in
    fact fall (Dd2 0.19x, NF54 0.05x over 20-44 h). The fit is 14x better
    jointly; the mechanism-level story for why is not established.

    Why the running maximum
    -----------------------
    A vacuole membrane that has grown does not shrink back. The *aqueous*
    lumen falls late because crystal displaces it - haemozoin is 83 % of Dd2's
    DV by 44 h (models/haemozoin.py, examples/dv_volume.py) - so the aqueous
    collapse of 23x corresponds to a membrane-enclosed fall of only ~4x.
    Using the raw lumen makes Dd2's clock spike as the lumen vanishes (t_1/2
    drops to 0.7 min at 44 h) and drains haemoglobin the data say is still
    there; the envelope is bounded by construction, needs no extra parameter,
    and fits better (joint 219 against 249). The peak ages come from the
    measured volume fits in GARNIE_VOLUME_FITS, not from fitting.

    Candidate mechanism
    -------------------
    A fixed per-parasite amount of vesicle-lysing activity, diluted by the
    vacuole it works in: [activity] = n/V, so a first-order lysis rate goes as
    1/V. A concentration argument rather than Model 19's geometric one. It is
    offered as a reading of the form, not as its justification - the form was
    found empirically and the fit is the evidence for it.

    Scores
    ------
                                  Dd2 chi2   Hb      NF54 chi2   Hb     joint
        Model 19, per-strain anchor   18.8   0.74       3005    419.2    3024
        Model 20, one shared law     107.9  10.52        111      4.54     219

    A 14-fold improvement in the joint fit, and the first time NF54 has been
    fitted at all. Parameter count for the pair falls from six (A, B and an
    anchor per strain) to five (A, B per strain plus one shared V_ref).

    Known limit, left standing
    --------------------------
    **Dd2's haemoglobin is still 2-10x too low** (chi2_red 10.5 against Model
    19's 0.74 on its own tuned clock). NF54's shape is right; Dd2's is low
    throughout. This is the price of sharing the law, and it is real: no
    configuration scanned - raw lumen or envelope, with or without a
    saturating offset, V_ref from 0.1 to 15 fL - fits both strains' Hb well at
    once. Ruled out as the cause: delivery (a shared A, B changes v_up by less
    than 1.2x, against a 2-10x deficit) and the crystal volume (including it
    moves the joint fit by 1 unit).
    """

    N_FREE_PARAMS = 3

    #: Vacuole volume (fL) at which lysis runs at Klemba's measured rate.
    #: One constant, SHARED by both strains - the only fitted quantity in the
    #: clock. The strain difference comes from the measured volumes.
    LYSIS_VOLUME_REF_FL = 4.0

    def __init__(self, model_name: str = 'Model 20'):
        super().__init__(model_name=model_name)

    def _vol_envelope_fl(self, t):
        """Running maximum of the measured lumen volume (fL).

        Equal to V_DV(t) while the vacuole is still filling and to its peak
        thereafter. The peak age is the growth_end of that strain's measured
        volume fit, so this introduces no parameter.
        """
        age_h = 16.0 + t / 60.0
        peak_age_h = GARNIE_VOLUME_FITS[self.STRAIN][3]
        return garnie_vol_dv_fl(min(age_h, peak_age_h), self.STRAIN)

    def _k_release(self, t):
        """Fixed lytic capacity, diluted by the vacuole it works in."""
        vol_fl = self._vol_envelope_fl(t)
        if vol_fl <= 0.0:
            return self.const.k_htv_release
        return self.const.k_htv_release * self.LYSIS_VOLUME_REF_FL / vol_fl
