"""Model 25: haemozoin crystallises at the lipid-water interface, so lipid sets the rate."""
from haem_kinetics.models.model24 import Model24

#: Lipid volume fraction at which `k_hz` keeps its cited literature value.
#: Fixed normalisation anchor, NOT a fitted quantity: it is Model 22's Dd2
#: `VOL_FRACT_LIP`, the value the rate constant was adopted against. Changing
#: it rescales `k_hz` and nothing else.
LIPID_AREA_REF_FRACT = 0.01414


class Model25(Model24):
    """
    Model 24 with the lipid moved from a DEAD-END SINK to the CRYSTAL SURFACE.

        Model 12a-24   v_hz = k_hz . [Fe3]_aq                 lipid absent
        Model 25       v_hz = k_hz . (f_lip/f_ref) . [Fe3]_aq  lipid = interface

    WHY THE OLD TERM HAD TO GO: IT HAD THE WRONG SIGN
    -------------------------------------------------
    From Model 12a onward haemozoin formed from the aqueous pool and
    `_d_fe3pp_lip` carried NO removal term, so the lipid pool was a
    thermodynamic dead end that COMPETED with crystallisation. Draining it
    returned iron to the aqueous phase and made MORE haemozoin.

    Asad et al. 2021 (BMC Biol 19:159, data/12915_2021_Article_1042.pdf) is the
    only experiment that removes DV-associated neutral lipid and then measures
    haemozoin. PfLPL1 knock-down gave ~40% LESS haemozoin, reduced TAG in the
    food-vacuole-associated neutral lipid body, and vacuoles "without clearly
    developed hemozoin"; 30 uM C16:0 + 45 uM C18:1 fully restored it.

    Scaling VOL_FRACT_LIP down on the Model 22 chassis RAISED Hz at 30 h by
    +1.1/+2.3/+3.4/+4.1% (Dd2) at x0.75/x0.50/x0.25/x0.10. No value of
    vol_fract_lip or K_partition reconciles a predicted rise with a measured
    40% fall - the sign is wrong, not the magnitude. Recorded as F2 in
    docs/rejected_hypotheses.md.

    THE RATE LAW, AND WHERE IT COMES FROM
    -------------------------------------
    beta-haematin forms at the lipid-water interface, not in bulk lipid and not
    in bulk water (Egan; Pisciotta 2007; Kapishnikov 2012 has nucleation at the
    interface with growth in the aqueous phase). This project's own
    `vol_fract_lip` is derived from Pisciotta's lipid:heme = 0.15:1 measured on
    SUCROSE-PURIFIED haemozoin - i.e. the lipid co-purifies with the crystal.

    Aqueous Fe(III) is the substrate; the lipid supplies the surface. For lipid
    dispersed as spheres of radius r, interfacial area per unit DV volume is

        a_lw = 3 f_lip / r

    so a rate first order in substrate and first order in area is

        v_hz = k_surf . (3 f_lip / r) . [Fe3]_aq
             = k_hz . (f_lip / f_ref) . [Fe3]_aq

    IDENTIFIABILITY, STATED UP FRONT. Only the lumped product 3 k_surf / r is
    identifiable; r is not separately constrained by anything here, exactly as
    phi lumps vol_fract_lip with K_partition. The CONTENT of this rung is the
    LINEAR SCALING with f_lip, not the value of any surface rate constant. The
    normalisation at f_ref = LIPID_AREA_REF_FRACT lets k_hz keep its cited
    value, and is bookkeeping, not a parameter.

    NO NEW FREE PARAMETER. N_FREE_PARAMS stays 5. The lipid fraction was
    already a fitted per-strain parameter in Model 22; this rung gives it a
    second, physically obligatory job rather than adding anything.

    WHAT IT BUYS, AND WHAT IT DOES NOT
    ----------------------------------
                   Dd2 chi2  Hm       NF54 chi2  Hm      joint
        Model 22       30.8  0.75         29.8  0.75     60.6
        Model 24       16.6  0.85         29.8  0.75     46.4
        Model 25       16.4  0.68         29.8  0.75     46.1

    The fit is UNCHANGED to within rounding. That is the honest headline: the
    data cannot distinguish a lipid sink from a lipid surface, because
    throughput is delivery-limited in both strains. The gain is that Model 25
    has the right sign under the one available perturbation, at the same
    parameter count - the same kind of gain Model 24 made over Model 23.

    Independent support that crystallisation is NOT rate-limiting: fitting
    Hz(t) = C exp(g(t-20)) to the measured series gives g = 0.0630 +- 0.0064 /h
    (Dd2) and 0.0646 +- 0.0043 /h (NF54), z = 0.21 apart, and g/B = 1.032 and
    1.007 against each strain's own delivery exponent. Haemozoin tracks
    delivery one-for-one in both strains.

    THREE OBJECTIONS
    ----------------
    1. THE MAGNITUDE IS STILL WRONG. At x0.10 lipid - matching Asad's ~90%
       protein loss - this law drops Hz by only ~6%, not 40%, because the
       backed-up iron appears as free haem instead (Hm roughly doubles). The
       SIGN and the PHENOTYPE are now right (less Hz, haem accumulating,
       "no clearly developed hemozoin"); the magnitude is not, and reaching 40%
       would need crystallisation to become rate-limiting. Recorded, not tuned.

    2. THE PER-STRAIN LIPID DIFFERENCE REVERSES. Model 22 needed NF54 to hold
       MORE lipid than Dd2 (0.01895 vs 0.01414, 1.34x); Model 25 needs it to
       hold LESS (0.00365 vs 0.00890, 0.41x). NF54's high measured free haem is
       explained either by more lipid STORAGE or by less lipid SURFACE, and the
       Hm series cannot tell them apart. Model 22's phi narrative does not
       survive this rung and should not be quoted alongside it.

    3. NUCLEATION VERSUS GROWTH. Kapishnikov puts nucleation at the interface
       and growth in the aqueous phase. If lipid sets crystal NUMBER rather
       than rate, the dependence is weaker than linear - e.g. N^(2/3) - and
       Model 8's K_xtal = 3 delta / R already has that geometry. The linear law
       is taken as the simpler first rung, not as the settled form.
    """

    #: Dd2 lipid volume fraction, REFITTED for this rate law.
    #: Model 22's 0.01414 scores 18.07 against 16.36 here, because f_lip now
    #: also sets the crystallisation rate. Shallow interior optimum
    #: (0.0088 -> 16.365, 0.0089 -> 16.363, 0.0090 -> 16.365).
    VOL_FRACT_LIP = 0.00890

    #: NF54, refitted. Note this is BELOW Dd2, reversing Model 22's ordering;
    #: see objection 2. Interior optimum (0.0036 -> 29.831, 0.00365 -> 29.782,
    #: 0.0037 -> 29.796) and sharply bounded below - 0.0020 scores 136.5.
    NF54_VOL_FRACT_LIP = 0.00365

    def __init__(self, model_name: str = 'Model 25'):
        super().__init__(model_name=model_name)

    def _hz_rate(self, t):
        """Crystallisation at the lipid-water interface: first order in both."""
        aq = self._nonneg(self.initial_values['conc_fe3pp_aq'])
        if aq <= 0.0:
            return 0.0
        area_rel = self.VOL_FRACT_LIP / LIPID_AREA_REF_FRACT
        return self.const.k_hz * area_rel * aq
