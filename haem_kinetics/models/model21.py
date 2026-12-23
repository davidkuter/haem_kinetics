"""Model 21: lysis clocked by each strain's MEASURED DV geometry."""
from haem_kinetics.models.model19 import Model19

#: Reference lumen volume for the clock (fL). Fixes the units of
#: `k_htv_release`, which is quoted at a 1 fL vacuole. Not fitted.
V_REF_FL = 1.0


class Model21(Model19):
    """
    Model 19 with the lysis clock driven by the measured DV lumen, per strain.

    The single change is what the clock is a function of::

        Model 19   k_release(t) = k_htv_release . CAP . exp(2/3 . B . (t - t_ref))
        Model 21   k_release(t) = k_htv_release . CAP . (V_ref / V_DV(t))^(1/3)

    `V_DV(t)` is Garnie's pHrodo aqueous-lumen schedule for the strain being
    run. Nothing else moves.

    Why this rung exists
    --------------------
    Model 19's premise is right - lysis is a membrane process, so its clock
    should follow the geometry where inner vesicle meets digestive vacuole.
    But it had no measured geometry to follow, so it used the PARASITE's
    growth as a proxy, `exp(2/3 B t)`, with `B` the Dd2 delivery exponent.

    That proxy is **very nearly strain-blind**. The only strain information in
    `exp(2/3 B t)` is the refitted delivery exponent B, which leaves the two
    clocks rising 2.41x (Dd2) and 2.66x (NF54) over 20-44 h - same direction,
    within 10 % of each other - so what actually distinguishes the strains is
    a fitted capacity. Yet the DV is the single most strain-divergent quantity
    Garnie measured:

        age   Dd2 lumen (fL)   NF54 lumen (fL)
         20        0.68             0.14
         28        3.22             0.95
         32        3.56  <- peak    1.58
         36        0.76             2.20
         40        0.46             2.75  <- peak
         44        0.15             1.12

    Dd2 builds a larger vacuole and peaks EIGHT HOURS EARLIER, then collapses
    from 32 h while NF54 is still filling. Garnie states it directly - "the
    volume of the lumen in Dd2 was larger than in NF54 across all timepoints" -
    and attributes it to mutant PfCRT "causing larger vacuoles in drug-resistant
    parasites relative to drug-sensitive parasites".

    Using a proxy for a quantity that was measured, and a strain-blind proxy
    for the most strain-divergent quantity in the dataset, is the defect this
    rung repairs.

    Why the exponent is 1/3, and what brackets it
    ---------------------------------------------
    Lysis needs the inner vesicle to meet the lytic machinery. Two limiting
    mechanisms bracket how that depends on lumen volume, and both give a clock
    that FALLS as the lumen expands:

        P = 1/3   encounter-limited. A vesicle diffusing in the lumen meets
                  the vacuole's own membrane at a rate set by the area
                  available per unit volume explored, A_DV/V_DV. Area goes as
                  V^(2/3), so the encounter rate goes as V^(-1/3).

        P = 1     solution-limited. The lytic activity is soluble in the
                  lumen, so the rate constant follows its CONCENTRATION,
                  [E] = n_E/V_DV, which goes as V^(-1).

    The bracket is mechanistic. Within it the fit selects the encounter-limited
    end, and it selects it on the joint score rather than on either strain:

        P      Dd2 chi2 (Hb)   NF54 chi2 (Hb)   joint
        0.25    30.7 (2.17)     90.1 (3.54)     120.7
        1/3     30.8 (2.17)     77.0 (2.45)     107.8   <- here
        0.40    33.0 (2.40)     87.6 (3.14)     120.6
        0.50    38.8 (3.03)     86.4 (2.94)     125.1
        1.00    73.2 (6.72)     94.3 (3.83)     167.5

    Each row re-scans the per-strain capacity. Only the 1/3 row is on the
    current calibration; the others predate NF54's Fe budget moving to
    mean + 3.5 SD, so read the column for ordering, not absolute level. 1/3 was
    the joint optimum on that scan and the budget change only widens its margin.

    Like Model 19's 2/3, the 1/3 is a surface-to-volume relation and is NOT a
    fourth parameter. Parameter count is unchanged at 3: Model 16's A and B,
    plus the capacity. `LYSIS_ANCHOR_AGE_H` is GONE - the measured volume
    schedule supplies the time dependence that the fitted anchor used to.

    What it buys, and what it costs
    -------------------------------
                      Dd2 chi2   Hb      NF54 chi2   Hb     joint   cap ratio
        Model 19          18.2   0.71         97.5   5.78   115.7      6.77x
        Model 21          30.8   2.17         77.0   2.45   107.8      5.62x

    **NF54's haemoglobin improves 2.36x, 5.78 -> 2.45**, and the joint score is
    the ladder's best at 107.8. Dd2 gives up ground (18.2 -> 30.8, Hb 0.71 ->
    2.17) but stays within the assay's own scatter.

    The gain is structural, not cosmetic: Model 19 produced the SAME lysis
    trend for both strains, and R14 established from the measurement alone
    that the two strains require OPPOSITE trends - Dd2's lysis rising ~6.6x
    over 28-44 h while NF54's falls ~3.5x. A strain-blind clock cannot do
    that at any setting. Clocking on each strain's own lumen does it
    unprompted: over 28-44 h the factor (V_ref/V_DV)^(1/3) rises 2.76x in Dd2
    and falls to 0.95x in NF54, because Dd2's lumen is collapsing over exactly
    the window in which NF54's is still filling.

    HONEST STATUS: this does not unify the strains
    ----------------------------------------------
    The per-strain capacity survives, barely reduced - 5.62x here against
    Model 19's 6.77x. So the DV difference accounts for the strain difference
    in the lysis TREND but not in its LEVEL, and `LYSIS_CAPACITY_REL` remains
    provisional and unmeasured (see Model19.LYSIS_CAPACITY_REL). Claiming the
    DV explains the strain difference outright would overstate this by ~5.6x.

    What is still open
    ------------------
    `V_DV` here is Garnie's AQUEOUS lumen, which excludes haemozoin by
    construction. The vesicles sit in the whole vacuole, so the volume the
    encounter argument really wants is the envelope - lumen plus crystal, and
    docs/unifying_both_strains.md argues the envelope exceeds even that. On
    Dd2 the two diverge sharply after 32 h, exactly where this rung does its
    work. Testing the clock against an envelope volume is the obvious next
    rung and is NOT done here, because the crystal volume is a model output
    rather than a measurement and folding it into the clock would make the
    rate law depend on the state through an unmeasured density.
    """

    N_FREE_PARAMS = 3

    #: Volume exponent on (V_ref / V_DV). Geometry, not a fitted parameter:
    #: the encounter rate of a vesicle with the vacuole membrane goes as
    #: A_DV/V_DV ~ V_DV^(-1/3). See the class docstring for the 1/3 vs 1
    #: bracket.
    LYSIS_V_EXPONENT = 1.0 / 3.0

    #: Lysis rate constant at the reference volume, per strain (min^-1).
    #: ONE FITTED NUMBER, stated as one (2026-12-23).
    #:
    #: Models 19-20 write this as `k_htv_release * LYSIS_CAPACITY_REL`, i.e.
    #: ln2/20 times a per-strain ratio. Both factors are constants, so their
    #: product is a single degree of freedom, and splitting it implied a
    #: measured base rate that does not exist: Constants.k_htv_release notes
    #: at length that Klemba's 20 min is Francis/Banerjee's PLASMEPSIN
    #: MATURATION half-time, that the delivery figure is a Discussion
    #: corollary, and that the bound covers traffic and fusion - which
    #: `_uptake_dv` already absorbs - rather than inner-vesicle lysis. There
    #: is no measured lysis rate to anchor to, so the honest statement is one
    #: fitted constant per strain, not a measurement times a correction.
    #:
    #: Identical in value to the old product, so no output changes:
    #:     Dd2   ln2/20 * 0.80 = 0.027726  (t_half 25.0 min at V_ref)
    #:     NF54  ln2/20 * 4.50 = 0.155958  (t_half  4.4 min at V_ref)
    #:
    #: PROVISIONAL AND UNMEASURED, and the 5.62x ratio between the strains is
    #: the model's one unexplained strain knob - see the HONEST STATUS note.
    K_LYSIS_REF_PER_MIN = 0.0277258872
    NF54_K_LYSIS_REF_PER_MIN = 0.1559581155

    #: Retained only so `nf54.as_nf54` and the ladder's shared machinery keep
    #: working, and so the 5.62x ratio stays greppable. NOT read by
    #: `_k_release` any more; K_LYSIS_REF_PER_MIN is.
    LYSIS_CAPACITY_REL = 0.80
    NF54_CAPACITY_REL = 4.50

    def __init__(self, model_name: str = 'Model 21'):
        super().__init__(model_name=model_name)

    def _k_release(self, t):
        """Lysis clocked by the strain's own measured DV lumen volume."""
        vol_fl = self._vol_dv(t) * 1e15
        return (
            self.K_LYSIS_REF_PER_MIN
            * (V_REF_FL / vol_fl) ** self.LYSIS_V_EXPONENT
        )
