"""Model 19: vesicle lysis limited by membrane area, not by parasite mass."""
import math

from haem_kinetics.models.model18 import Model18


class Model19(Model18):
    """
    Model 18 with the lysis clock scaled by parasite SURFACE area.

    The single change is one exponent:

        Model 18   k_release(t) = k_htv_release . exp(    B (t - t_ref))
        Model 19   k_release(t) = k_htv_release . exp(2/3 B (t - t_ref))

    B is Model 16's delivery exponent, already fitted. The 2/3 is geometry,
    not a fit: see below.

    Why 2/3
    -------
    Model 18 scaled lysis by the parasite's growth because the same expansion
    that drives cytostomal ingestion also builds the DV. That made Hb_ss =
    v_up/k_release exactly constant, and predicted Hb went flat (1.52 ->
    1.54 fg over 20-44 h) where the measurement rises 1.215 -> 1.976.

    The flatness is the clue. Delivery is a volume process - bulk cytosol
    ingested per unit time, so it scales with the parasite's mass. Lysis of
    the inner vesicle is a MEMBRANE process: the cargo is released where
    vesicle membrane meets the DV, and the capacity for that scales with
    available membrane area, not with the mass behind it. Area goes as
    volume^(2/3), so if delivery rises as exp(B t) the clock should rise as
    exp(2/3 B t).

    That is the whole content of the rung, and it is the right size. Solving
    the standing pool from the data: Hb_ss = v_up/k_release, so the clock must
    rise by (delivery rise) / (Hb rise) = 3.73 / 1.63 = 2.30x across 20-44 h.
    Fitting the exponent freely gives p = 0.631. The geometric 2/3 gives
    2.41x against the required 2.30x, and scores slightly better than the free
    optimum does on the anchor grid, so nothing is gained by fitting it.

        clock                      rise 20-44 h   required 2.30
        exp(B t)       Model 18        3.73
        exp(2/3 B t)   Model 19        2.41
        exp(1/2 B t)                   1.93
        s_PM           Models 6-17     2.48

    Scores (Dd2, 27 points)
    -----------------------
        model      chi2   k   AICc    BIC    Hb    Hm    Hz
        Model 16  38.94   2  43.44  45.53  2.85  0.68  0.79
        Model 17b 26.21   3  33.25  36.10  1.51  0.50  0.90
        Model 18  22.61   3  29.65  32.50  1.15  0.47  0.89
        Model 19  18.83   3  25.88  28.72  0.74  0.46  0.88

    Best chi2, AICc and BIC in the ladder, at the same parameter count as 17b
    and 18. The gain is where the mechanism acts: assay Hb now rises
    1.350 -> 2.124 fg against the measured 1.215 -> 1.976, and its mean signed
    error is -0.045 fg, against Model 18's flat trajectory. All three runs
    tests are non-significant (z = +1.12, 0.00, -1.04) and all three sign
    tests have p >= 0.5.

    Not a relabel of Model 18: assay Hb differs by 0.58 fg and Hz by 0.54 fg.

    Accounting
    ----------
    N_FREE_PARAMS = 3, unchanged from Model 18: Model 16's A and B, plus
    LYSIS_ANCHOR_AGE_H. The exponent is NOT a fourth parameter - it is fixed
    at 2/3 by the surface-to-volume relation. The anchor is a calibration and
    is labelled one; the fitted 38 h implies

        20 h  t_1/2 = 38.6 min      32 h  24.9 min      44 h  16.1 min
        26 h          31.0 min      38 h  20.0 min

    i.e. lysis reaches Klemba's measured t_1/2 <= 20 min in the mature
    trophozoite and stays under it thereafter, which is the sense in which
    that measurement is an upper bound.

    What is unchanged
    -----------------
    Everything else is Model 18: s_PM absent from both of its former roles,
    the vesicle compartment retained for the structural reason that saturated
    Michaelis-Menten digestion cannot hold a standing Hb pool, Garnie-
    calibrated delivery, and the Model 12a aqueous crystallisation chemistry.

    Known limit
    -----------
    Hz carries a mean signed error of -0.74 fg - the model runs slightly low
    on crystal - and NF54 remains unfixed by any clock on this chassis, its
    haemoglobin being over-predicted by roughly fourfold whatever the lysis
    rate. See models/nf54.py.
    """

    N_FREE_PARAMS = 3

    #: Surface-to-volume exponent. Geometry, not a fitted parameter: lysis is
    #: a membrane process and membrane area scales as volume^(2/3) while
    #: delivery scales with volume.
    LYSIS_AREA_EXPONENT = 2.0 / 3.0

    #: Age (h post-invasion) at which lysis runs at Klemba's measured rate.
    LYSIS_ANCHOR_AGE_H = 38.0

    #: Per-parasite inner-vesicle LYTIC CAPACITY, relative to Dd2.
    #:
    #: PROVISIONAL AND UNMEASURED (AGENTS.md rule 4). This is kcat x amount of
    #: the activity that lyses the inner vesicle membrane. No assay reports it
    #: for either strain: Klemba 2004 gives only an upper bound on the
    #: half-life (< 20 min) and Garnie's plasmepsin blots are all NF54 (NF 1-4
    #: in PM_I_PM_IV_enzyme_analysis.xlsx), so there is no Dd2 protease
    #: measurement to calibrate against.
    #:
    #: It is NOT a new term. Models 6-19 already carried one fitted per-strain
    #: constant in the clock, as LYSIS_ANCHOR_AGE_H; this makes the same single
    #: degree of freedom explicit and dimensionless instead of hiding it in an
    #: anchor age that has to go negative to fit NF54. Parameter count for the
    #: pair is unchanged, and Dd2 keeps 1.0, so Dd2 output is bit-identical.
    LYSIS_CAPACITY_REL = 1.0

    def __init__(self, model_name: str = 'Model 19'):
        super().__init__(model_name=model_name)

    def _k_release(self, t):
        """Lysis capacity scaled by parasite surface area."""
        t_ref = (self.LYSIS_ANCHOR_AGE_H - 16.0) * 60.0
        return self.const.k_htv_release * self.LYSIS_CAPACITY_REL * math.exp(
            self.LYSIS_AREA_EXPONENT * self.UPTAKE_B_PER_MIN * (t - t_ref)
        )
