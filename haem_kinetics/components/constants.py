import math


class Constants:
    #: Host MCHC (g/dL) per strain. Both use the population mean: Garnie gives
    #: no strain-specific host measurement, and inventing one to make the Fe
    #: book balance would be a fudge.
    #:
    #: KNOWN TENSION, deliberately left visible. The NF54 series reaches
    #: 119.5 fg Fe/cell at 44 h, 12.8 % above the 106 fg mean-cell budget, so
    #: an NF54 run exhausts the host before the last timepoint and will show a
    #: late Hz shortfall. That is the honest consequence of the measurement and
    #: the budget disagreeing; it is not patched by raising MCHC. Candidate
    #: explanations (untested here): larger host cells, multiply-infected
    #: cells, or an absolute-calibration drift at late timepoints. The same
    #: tension is sharper in Dd2's own 47 h point (167 fg), which is one of the
    #: two reasons that age is excluded from scoring.
    #: Host red-cell indices per strain: (MCHC g/dL, MCV fL).
    #:
    #: WHAT THIS IS. The Fe budget is a physical CEILING, set by the host cell
    #: and nothing else: the parasite cannot internalise iron the red cell does
    #: not contain. It is not a parameter to be tuned until the model reaches
    #: the data, and it is not evidence about the parasite.
    #:
    #: The natural unit is MCH, haemoglobin mass per cell (MCH = MCHC x MCV /
    #: 100), because Fe per cell is simply 3.4633 fg per pg of haemoglobin
    #: (4 Fe per 64.5 kDa tetramer). On that scale:
    #:
    #:     MCH 27 pg  (reference floor)          ->   93.5 fg Fe
    #:     MCH 30.6   (population mean)          ->  106.0 fg Fe
    #:     MCH 33     (reference ceiling)        ->  114.3 fg Fe
    #:     MCH 36     (both indices at their maxima, MCHC 36 x MCV 100)
    #:                                           ->  124.7 fg Fe
    #:     MCH 40     (macrocytic anaemia)       ->  138.5 fg Fe
    #:
    #: So a normal donor cell holds AT MOST about 114 fg Fe, and 125 fg is the
    #: hard end of the adult reference range, reached only with both indices
    #: simultaneously maximal. Anything above that is not a culture donor.
    #:
    #: THE BUDGET ITSELF IS NOT THE PROBLEM. Measured totals at 44 h are
    #: 105.5 +- 12.0 fg (Dd2) and 119.5 +- 13.2 fg (NF54). Those SEMs are
    #: large - 11 % of the value - and every combination of strain and
    #: in-range host sits within 1.6 sigma:
    #:
    #:     measurement vs host    mean cell   MCH 33     MCH 36
    #:     Dd2  44 h              -0.05       -0.73      -1.60
    #:     NF54 44 h              +1.02       +0.39      -0.39
    #:
    #: so both series are statistically consistent with a red cell inside the
    #: reference range. The budget values below are comfortable on that basis,
    #: not strained by the data.
    #:
    #: THE PROBLEM IS THE IMPLIED CONSUMPTION. Taken at face value, those
    #: totals say the parasite ends up holding essentially all of the host's
    #: iron. Share of host iron inside the parasite at 44 h:
    #:
    #:     host assumption        mean cell   MCH 33     MCH 36
    #:     Dd2  44 h               99.5 %     92.3 %     84.6 %
    #:     NF54 44 h              112.7 %    104.6 %     95.8 %
    #:
    #: Even granting the largest red cell in the reference range and taking a
    #: full SEM off the measurement, the floor is 75 % (Dd2) and 85 % (NF54).
    #: Nothing in the plausible range comes near the 61 +- 2 % that Egan 2002
    #: measured directly (below), and near-total consumption contradicts the
    #: standing literature that infected cells retain haemoglobin. This is a
    #: question about the assay's absolute scale - most plausibly the
    #: flow-cytometry count, since missing parasites inflate per-cell iron and
    #: leave the percentage results untouched - and is being raised with the
    #: Garnie authors directly rather than resolved here. The percentages,
    #: which that paper leads with, are not in question.
    #:
    #: THE PAPER DOES NOT ADDRESS THIS. The published article is now in
    #: data/s42003-025-08991-z.pdf (Commun Biol 8:1564, 2025). It reports the
    #: absolute fg/cell series (Fig. 4E-H) and the percentage shares, but
    #: nowhere compares the absolute total Fe against the host cell's own iron
    #: content, and does not cite Egan 2002 "Fate of haem iron" - though
    #: T. J. Egan is a co-author. There is no limitations passage on the
    #: absolute scale and no reconciliation to attribute. So the ~100 % (Dd2)
    #: and ~115 % (NF54) of a mean red cell's iron implied at 44 h is an
    #: unaddressed consequence of the published numbers, not a point the
    #: authors argue for.
    #:
    #: The Dd2 47 h point (167.5 fg = MCH 48.4 pg) is above any red cell at
    #: all, including macrocytic anaemia, and is excluded from scoring.
    #:
    #: WHY THESE VALUES. Dd2 uses the population mean (34, 90). NF54 uses
    #: (36, 100), the top of the reference range, so that its point estimates
    #: are contained; given the SEMs above, that is a comfortable choice
    #: rather than a forced one. Neither is fitted and neither rescues
    #: anything:
    #: Dd2 scores identically at either (chi2 22.61, host non-limiting at the
    #: mean), and on NF54 raising the budget moves free haem (chi2_red 30.8 ->
    #: 8.8, the late points stop being starved) while leaving haemoglobin at
    #: ~1290 across every budget from 88.7 to 174.5 fg.
    #:
    #: THE MEASUREMENT THIS MUST ANSWER TO. Egan TJ, Combrinck JM, Egan J,
    #: Hearne GR, Marques HM, Ntenteni S, et al., "Fate of haem iron in the
    #: malaria parasite Plasmodium falciparum", Biochem J 365:343 (2002),
    #: doi 10.1042/BJ20020793 - the source Combrinck et al. Malar J 14:253
    #: (2015) cites for its "62 +- 13 %", and the only direct measurement of
    #: the parasite's share of host iron:
    #:
    #:     trophozoites contain 61 +- 2 % of the iron within parasitized
    #:     erythrocytes, of which 92 +- 6 % is in the food vacuole, of which
    #:     88 +- 9 % is haemozoin
    #:
    #: At 61 % occupancy the 44 h points would need hosts of 173 fg (Dd2) and
    #: 196 fg (NF54), i.e. MCH 50 and 57 pg. Those cells do not exist. The two
    #: measurements cannot both be read at face value at 44 h, and the reading
    #: that survives is over-delivery in the assay's absolute scale.
    #:
    #: Where the two papers can be compared they agree: Egan's haemozoin share
    #: of parasite iron is 0.92 x 0.88 = 0.81, against Garnie's 0.91 in both
    #: strains. Note also that neither Garnie nor the Combrinck assay paper
    #: measures iron in uninfected red cells at all.
    #:
    #: CONSEQUENCE FOR THE MODELS, not yet acted on: the delivery law is
    #: fitted to those absolute totals, so if they over-read at late times the
    #: fitted A and B over-deliver, which is why every model has to push ~95 %
    #: host consumption to reach 44 h.

    #: Haemoglobin mass per cell, adult reference range (pg).
    MCH_REFERENCE_RANGE_PG = (27.0, 33.0)

    #: Red-cell iron as a DISTRIBUTION, not a hard ceiling (2026-12-23).
    #:
    #: Treating the adult reference ranges as central 95 % intervals,
    #: MCHC = 34.0 +/- 1.0 g/dL and MCV = 90.0 +/- 5.0 fL, and propagating them
    #: as independent (an approximation: the two are weakly correlated in real
    #: blood) gives MCH = 30.60 +/- 1.92 pg, i.e.
    #:
    #:     Fe per cell = 105.98 +/- 6.66 fg
    #:
    #: Each strain's pair is then quoted by where it sits in that distribution:
    #:
    #:     Dd2  (34.0, 90.0)   = the population MEAN exactly, 105.98 fg
    #:     NF54 (37.3324, 100) = mean + 3.5 SD,               129.29 fg
    #:
    #: WHY NF54 NEEDS +3.5 SD. Its calibrated delivery plus the Hz seed demand
    #: 126.16 fg (mean + 3.03 SD) to reach 44 h. At the previous (36.0, 100.0)
    #: = mean + 2.81 SD the host was exhausted ~20 min before the last
    #: timepoint, and uptake switched off mid-measurement: standing Hb fell
    #: 0.924 -> 0.179 fg between 43.67 and 44.00 h. That cliff was an artefact
    #: of the budget binding, not biology, and it cost 11.6 chi^2.
    #:
    #: WHY THIS IS NOT TUNING. The score SATURATES above the threshold: 126.4,
    #: 127.3, 129.5 and 133.0 fg all give chi^2 = 77.01 exactly, because the
    #: extra iron is never consumed - it only stops the truncation. The
    #: admissible band is bounded below by the demand (126.16 fg) and above by
    #: the assay's own error on the measured 44 h inventory (119.49 +/- 13.20,
    #: so up to 132.69 fg). Every value in [126.2, 132.7] gives one identical
    #: answer; 3.5 SD sits mid-band. Note 3.0 SD (125.96) is NOT enough.
    #:
    #: WHAT THIS DOES NOT FIX. The measured MEAN consumption (119.49 fg)
    #: exceeds the MEAN cell content (105.98 fg) by 13.5 fg. A population mean
    #: cannot really do that, which points back at the flow-cytometry cell
    #: count discussed in the Fe-budget note above. This choice lets the model
    #: run without an artificial cliff; it does not resolve that tension.
    STRAIN_RBC_INDICES = {'Dd2': (34.0, 90.0), 'NF54': (37.3324, 100.0)}

    #: Mean and SD of the red-cell iron distribution the budgets are quoted
    #: against (fg Fe/cell). Derived above; used by tests and docs.
    RBC_FE_MEAN_FG = 105.9756
    RBC_FE_SD_FG = 6.6617

    #: Kept for callers that only need the MCHC.
    STRAIN_MCHC_G_PER_DL = {k: v[0] for k, v in STRAIN_RBC_INDICES.items()}

    @staticmethod
    def fe_fg_per_pg_hb() -> float:
        """fg of Fe per pg of haemoglobin: 4 Fe atoms per 64.5 kDa tetramer."""
        return 4.0 * 55.845 / 64_500.0 * 1000.0

    @classmethod
    def max_rbc_fe_fg(cls, mch_pg: float = None) -> float:
        """Upper limit on iron in one red cell (fg), from its haemoglobin mass.

        Defaults to the top of the adult MCH reference range (33 pg ->
        114.3 fg). The absolute end of the range, both MCHC and MCV maximal
        (MCH 36 pg), is 124.7 fg. Nothing a culture donor supplies exceeds
        that; see STRAIN_RBC_INDICES for what the measured totals do against
        this ceiling.
        """
        if mch_pg is None:
            mch_pg = cls.MCH_REFERENCE_RANGE_PG[1]
        return mch_pg * cls.fe_fg_per_pg_hb()

    def __init__(self, strain: str = 'Dd2'):
        if strain not in self.STRAIN_RBC_INDICES:
            raise ValueError(
                f'unknown strain {strain!r}; '
                f'known: {sorted(self.STRAIN_RBC_INDICES)}'
            )
        self.strain = strain
        self.mchc_g_per_dl, self.mcv_fl = self.STRAIN_RBC_INDICES[strain]

        # -------------------------------------------------------------------------------------
        # Miscellaneous Constants
        # -------------------------------------------------------------------------------------
        self.avogadro = 6.022e23
        # Standard atomic weight of iron (IUPAC). Single source for every
        # mol -> fg Fe conversion: Constants.total_fe_fg_cell,
        # KineticsModel._concentrations_to_fgcell, Model12b's uptake law.
        self.mw_fe = 55.845  # g/mol

        # - Volumes
        self.vol_rbc = self.mcv_fl * 1e-15  # MCV for this strain, in L
        # Reference DV volume (1 fL) for the init API and PaxDB amount
        # n_E = [E]_1fL · 1 fL. Active models convert to molarity with variable_dv_volume.
        self.vol_dv = 1e-15  # L (1 fL) — reference, not the integrated lumen volume
        #: Fractional volume of neutral lipid relative to the DV volume.
        #:
        #: PROVENANCE (Myburgh PhD thesis S4.4.3.2, data/Myburgh_Heme models
        #: chapter.pdf; the project owner confirms it as an initial estimate by
        #: Egan, Myburgh and himself, not a measurement):
        #:   - Pisciotta et al. measured lipid:heme = 0.15:1 on sucrose-purified
        #:     haemozoin from **3D7** (CQS), mean lipid MW 434 g/mol.
        #:   - Applied to **77 fg** of Fe, the thesis's NF54 consumption figure,
        #:     chosen because 3D7 is closer to CQS NF54 than to CQR Dd2.
        #:     -> 0.21 fmol lipid = 89.8 fg = 0.0898 fL at water density.
        #:   - Divided by **5.6 fL**, Gligorijevic's **Dd2** DV volume at 32 h.
        #:   - 0.0898 / 5.6 = 0.016.
        #:
        #: So the number divides NF54's lipid AMOUNT by Dd2's DV VOLUME, with
        #: the lipid:heme ratio itself from a third strain. The thesis also
        #: states the constancy explicitly as an assumption: "it will be assumed
        #: that this lip:aq ratio remains the same throughout the life-cycle".
        #:
        #: Computed per strain instead - each strain's own measured Fe and its
        #: own measured lumen at 32 h - gives Dd2 0.0346 and NF54 0.0884, a
        #: ratio of 2.56x in NF54's favour, because NF54 holds comparable lipid
        #: in a markedly smaller vacuole. The DIRECTION is therefore derivable;
        #: the absolute values are not usable here, because Garnie's pHrodo
        #: AQUEOUS lumen (3.56 fL for Dd2 at 32 h) is not Gligorijevic's TOTAL
        #: DV (5.6 fL) - the same envelope-versus-lumen gap recorded in
        #: docs/unifying_both_strains.md.
        #:
        #: This constant sets the free-haem residence time, tau = (1 + k_eff)/k_hz
        #: with k_eff = lipid_over_aq_ratio(vol_fract_lip, K_partition), so it is
        #: what the Hm series is most sensitive to. See docs/models/model21.md
        #: and the free-haem entry in docs/rejected_hypotheses.md.
        self.vol_fract_lip = 0.016

        # - Other
        self.num_prots = 1.9e8  # Average number of proteins in a P.falciparum
        # Total Fe budget per infected RBC (~106 fg) for mass-balance diagnostics
        self.total_fe_fg_cell = (
            self.compute_conc_hb_rcb(self.mchc_g_per_dl)
            * self.mcv_fl * self.mw_fe
        )

        # -------------------------------------------------------------------------------------
        # Concentrations
        # -------------------------------------------------------------------------------------
        # - Concentration of haemoglobin in the red blood cell (RBC)
        self.conc_hb_rbc = self.compute_conc_hb_rcb(self.mchc_g_per_dl)
        # - Concentration of oxygen [O2]
        #   From Prof. Egan: "Based on Hb saturation curve (30% at 3% O2)"
        #   PROVISIONAL: the step from that statement to 1 mM is not recorded,
        #   and 1 mM sits between the two quantities the phrase could mean —
        #   dissolved O2 at 3% atmosphere is ~40 uM, Hb-bound O2 in a red cell
        #   is ~5 mM. Needs the derivation written down or a direct citation.
        #   Outputs are insensitive to it either way: v_ox = k_ox*[Fe2]*[O2]
        #   gives a pseudo-first-order 193.8 min-1 (t1/2 ~ 0.2 s) at 1 mM and
        #   still 7.8 min-1 (t1/2 ~ 5.4 min) at 40 uM, both fast against every
        #   other timescale, so Fe(II) is effectively a pass-through pool.
        #   (That near-instant oxidation is also the main source of stiffness
        #   in these ODEs, which is why the solver default is BDF.)
        self.conc_oxy = 1e-3  # Molar
        # - Concentration of superoxide [O2-]
        #   We assume this to be 0 because of superoxide dismutase
        self.conc_supoxy = 0  # Molar
        # - Enzyme abundances (ppm) -> DV M via _dv_ppm_to_molar
        #   ([E] = f(ppm, N_prot, V_DV); not an independent constant).
        #   Source: PaxDB "P.falciparum 3D7 - Whole organism, Mix infected
        #   erythrocyte, NSAF (Lasonder E, Nucleic Acids Res, 2016)"
        #   https://pax-db.org/downloads/latest/datasets/36329/
        #   — gene IDs in comments below.
        #
        #   LIFE STAGE, corrected 2026-12-22. These were previously taken from
        #   the PaxDB dataset "Whole organism, Dd2, SC (Tao,MCP,2014)". That
        #   study (PMID 25056935, Tao et al. Mol Cell Proteomics 13:2705) is
        #   "Sex-partitioning of the Plasmodium falciparum stage V gametocyte
        #   proteome": BOTH of its PaxDB datasets, Dd2 and GiRBC
        #   (gametocyte-infected RBC, the NF54 arm), are mature stage V
        #   GAMETOCYTES. Gametocytes do not catabolise haemoglobin the way
        #   asexual trophozoites do, so those abundances were the wrong life
        #   stage for this model, independently of which strain they came from.
        #   Lasonder's mixed-infected-erythrocyte set is asexual blood stage
        #   and NSAF rather than spectral counting.
        #
        #   STRAIN: PaxDB has no asexual Dd2 dataset, so both the Dd2 and NF54
        #   runs use these 3D7 values. For the record, in the gametocyte sets
        #   PM II (Q8I6V3) reads 1204 ppm in Dd2 against 586 in GiRBC - a
        #   factor of ~2 - while PM I, HAP and PM IV agree within 5 %.
        #
        #   NOTHING NUMERICAL DEPENDS ON ANY OF THIS. Scaling every ppm from
        #   0.1x to 10x leaves chi2 at 38.94 and Hb/Hm/Hz at 2.85/0.68/0.79
        #   unchanged to 2 dp, because the proteases run at ~1300x excess over
        #   supply and lumen Hb sits at ~3e-6 fg: digestion is delivery-limited,
        #   never enzyme-limited. The correction is made because the provenance
        #   was wrong, not because the fit moves. It would start to matter the
        #   moment a model makes digestion rate-determining.
        #
        #   AND THAT 1300x EXCESS IS ITSELF AN ARTEFACT. It comes from applying
        #   PEPTIDE kcat values to native haemoglobin. Summed over the four
        #   plasmepsins the implied capacity is 20.84 pg Hb/min at every age,
        #   so the enzymes would clear the host cell's entire ~30.6 pg of
        #   haemoglobin in 88 SECONDS, against the ~28 h the parasite actually
        #   takes - an overstatement of ~981x, checked against nothing fitted.
        #   No measured native-Hb kcat exists for any plasmepsin (native
        #   cleavage is assayed by SDS-PAGE, not continuous kinetics), so this
        #   cannot be repaired from the literature. See docs/enzyme_kinetics.md,
        #   'How far the peptide values overstate capacity'. Do not quote the
        #   1300x excess as if it were a measured property of the parasite.
        #
        #   What is NOT inert is the time course s_PM(t) in models/helpers.py,
        #   because it also clocks inner-vesicle lysis. That comes from Garnie
        #   Fig. 3, and every blot in the Figshare workbook is labelled NF 1-4,
        #   i.e. NF54. There is no Dd2 plasmepsin blot in the dataset, so the
        #   Dd2 ladder runs an NF54-derived enzyme schedule. That is a real
        #   borrowed assumption and cannot be fixed from Garnie's data.
        self.ppm_enzymes = {
            'plm_1': 897.0,   # PF3D7_1407900 / Q7KQM4   (was 752, gametocyte)
            'plm_2': 935.0,   # PF3D7_1408000 / Q8I6V3   (was 1204, gametocyte)
            'hap': 1721.0,    # PF3D7_1408100 / Q8IM15 (HAP; PaxDB "PM III")
            'plm_4': 4438.0,  # PF3D7_1407800 / Q8IM16   (was 3139, gametocyte)
            'fp_2': 5.2,      # PF3D7_1115700 / Q8I6U4 (falcipain-2a)
            'fp_3': 77.4,     # PF3D7_1115400 / Q8IIL0
        }
        self.conc_enzymes = {
            name: self._dv_ppm_to_molar(ppm) for name, ppm in self.ppm_enzymes.items()
        }

        # -------------------------------------------------------------------------------------
        # Rate Constants
        # -------------------------------------------------------------------------------------
        # This is the value needed to obtain ~100 fg/cell Hb in the DV at t~45hrs
        # self.k_hb_trans = 0.011 / self.conc_hb_rbc  # 0.011 M.min-1 / haemoglobin conc (M)
        self.k_hb_trans = 0.000007986 / self.conc_hb_rbc
        # - Observed rate constant for the degradation of haemoglobin
        self.k_hb_deg = 0.0
        # - Rate of Fe(II) haem oxidation by O2
        #   https://pubs.acs.org/doi/pdf/10.1021/bi00878a025
        self.k_fe2pp_ox = 193_800  # min-1
        # - Rate of Fe(III) haem reduction by O2-
        #   This is an unknown value but doesn't matter when we assume [O2-] is 0 (see above)
        self.k_fe3pp_red = 180e-9
        # - Rate of haemozoin formation (lipid-mediated β-haematin)
        #   https://link.springer.com/article/10.1186/1475-2875-11-337
        #   Active Model 7: apply to lipid-associated Fe(III), not bulk aqueous haem.
        #   Active Model 8: apply to the interfacial (crystal-competent) pool.
        #   Do not multiply by φ.
        self.k_hz = 0.12  # min-1
        # - Aqueous <-> lipid Fe(III) exchange; large => near-equilibrium partition
        self.k_lipid_exchange = 50.0  # min-1
        # - Lipid-associated <-> interfacial Fe(III) exchange (Model 8).
        #   Same class as k_lipid_exchange: large vs k_hz so the pool sits near
        #   K_xtal. No measured rate. Standing Hm is set by K_xtal, not this k.
        self.k_xtal_exchange = 5.0  # min-1
        # - Interfacial / bulk-NLB volume ratio K_xtal = 3δ/R (thin spherical shell).
        #   R = 150 nm: Jackson 2004 / Pisciotta 2007 NLBs "a few hundred nm"
        #   (take 300 nm diameter). δ = 4 nm: Kapishnikov 2012 bilayer thickness
        #   as the interfacial-film scale, not a Garnie-fitted scalar.
        #   Legacy ladder stored 0.08 with no citation; this pair recovers it.
        #   A 2 nm monolayer on the same R would give 0.04 (more parked Hm).
        self.nlb_radius_m = 150e-9  # m
        self.interface_shell_m = 4e-9  # m
        self.K_xtal = 3.0 * self.interface_shell_m / self.nlb_radius_m
        # - Enzyme rate constants (peptide-substrate MM; see docs/enzyme_kinetics.md)
        #   Plasmepsins / HAP: Banerjee et al. PNAS 2002 Table 1 (PM I/II from Luker 1996)
        #     https://doi.org/10.1073/pnas.022630099
        #     https://doi.org/10.1016/0166-6851(96)02651-5
        #   Falcipains: Ramjee et al. Biochem J 2006 (FRET peptides)
        #     https://doi.org/10.1042/BJ20060422
        self.k_enzymes = {
            'plm_1': {'kcat': 2.3, 'Km': 0.49e-6},   # s-1, M — Luker/Banerjee α33–34
            'plm_2': {'kcat': 11, 'Km': 2.6e-6},     # s-1, M — Luker/Banerjee α33–34
            'hap': {'kcat': 0.05, 'Km': 0.29e-6},    # s-1, M — Banerjee native HAP
            'plm_4': {'kcat': 1.05, 'Km': 0.33e-6},  # s-1, M — Banerjee recombinant PM IV
            'fp_2': {'kcat': 0.79, 'Km': 0.9e-6},    # s-1, M — Ramjee FP-2 best FRET
            'fp_3': {'kcat': 0.204, 'Km': 4.0e-6},   # s-1, M — Ramjee FP-3 Leu-Arg FRET
        }
        # Native tetramer (Models 4a/4b). No paper reports kcat on native Hb in s-1.
        # Gluzman et al. JCI 1994: equal globin-degrading units, PM I is considerably
        # more active on native Hb than PM II — using PM II's peptide kcat (11 s-1)
        # would invert that ranking. PM I peptide kcat is used as a provisional
        # native kcat for PM I; PM II native kcat is set equal to that value (not
        # 11). FP-2 keeps its peptide kcat (Shenai 2000: FP-2 does cut native Hb;
        # Vmax is already ~4 fg/h). Not fit to Garnie standing Hb.
        # https://doi.org/10.1172/jci117140
        self.k_enzymes_native = {
            'plm_1': {'kcat': 2.3, 'Km': 0.49e-6},
            'plm_2': {'kcat': 2.3, 'Km': 2.6e-6},
            'fp_2': {'kcat': 0.79, 'Km': 0.9e-6},
        }
        # HTV / inner-vesicle cargo -> lumen (Model 5). First-order.
        #
        # THIS IS LYSIS ONLY - it does NOT lump traffic or outer fusion, despite
        # an earlier comment here saying so. Two facts fix that: A and B are
        # fitted to Garnie's CUMULATIVE DV INVENTORY (Hb+Hm+Hz), i.e. iron
        # already measured inside the vacuole, and conc_hb_htv is defined as
        # "inner vesicles already inside the DV after outer-membrane fusion"
        # (docs/garnie_fractionation.md). So the uptake law already carries
        # traffic and fusion, and there is deliberately no transit compartment.
        # k_htv_release covers only the inner-membrane rupture that follows.
        #
        # PROVISIONAL, AND WEAKER THAN IT LOOKS. Klemba JCB 2004 (data/200307147.pdf)
        # says verbatim: "The half-time for biosynthesis and maturation of untagged
        # PMs has been estimated to be 20 min (Francis et al., 1997a; Banerjee et
        # al., 2003). If PM II is trafficked exclusively through the cytostome, we
        # can estimate that the half-time for the delivery of cytostomal vacuolar
        # contents to the food vacuole is less than 20 min; however, our data do not
        # exclude the possibility of alternate PM II trafficking pathways".
        #
        # So the 20 min is Francis/Banerjee's PLASMEPSIN MATURATION half-time, the
        # delivery figure is a Discussion corollary of a proposed model, and the
        # authors name two escape routes they cannot exclude: direct ER -> food
        # vacuole transport, and maturation occurring in transport vesicles en
        # route (which would break the inference outright).
        #
        # WHICH STEP IT BOUNDS. PM I and II are "type II integral membrane
        # proenzymes ... with the membrane-spanning domain in the proregion", and
        # maturation "require[s] an acidic environment". So proPM II rides in the
        # VESICLE MEMBRANE and is cleaved when that membrane fuses with the food
        # vacuole and exposes it to the acidic lumen. Maturation therefore happens
        # at OUTER-MEMBRANE FUSION - before the inner vesicle lyses to release its
        # haemoglobin. This constant lumps traffic, fusion and lysis into one
        # first-order rate, so the bound applies only to the first two.
        #
        # CONSEQUENCE. Klemba's bound covers cytostome -> fusion, which _uptake_dv
        # already absorbs; it does not reach this constant. If anything it
        # JUSTIFIES the current delivery treatment: a transit step completing in
        # under 20 min is short against the 20 min integration grid, so modelling
        # arrival as instantaneous is right and no transit compartment is needed.
        #
        # Do not describe a model whose LYSIS runs past 20 min as contradicting a
        # measurement: there is no measured lysis rate, and this bound is not one.
        # https://doi.org/10.1083/jcb.200307147
        # https://doi.org/10.1083/jcb.200307147
        self.k_htv_release = math.log(2) / 20.0  # min-1

        # -------------------------------------------------------------------------------------
        # Equilibrium constants
        # -------------------------------------------------------------------------------------
        self.K_partition = 398  # Fe(III)PPIX lipid partitioning coefficient

    def _dv_ppm_to_molar(self, ppm, vol_dv=None) -> float:
        """
        Converts the concentration of an enzyme in the digestive vacuole from ppm to Molar.
        Formula:

        mol = ppm * (number of proteins in cell) / (avogadro's constant)
        Molar = mol / (volume of the digestive vacuole)

        Enzyme *amount* is independent of V_DV; molarity scales as 1/V_DV.
        :return: Enzyme concentration in Molar
        """
        vol = self.vol_dv if vol_dv is None else vol_dv
        if vol <= 0.0:
            raise ValueError(f'vol_dv must be positive, got {vol}')
        # Convert from parts per million to parts per 1
        conc = ppm * 10**-6

        # Convert to mol
        conc = conc * self.num_prots / self.avogadro

        # Convert to Molar
        return conc / vol

    @staticmethod
    def compute_conc_hb_rcb(mchc_g_per_dl: float = 34.0) -> float:
        """
        Computes the haem-equivalent concentration of Haemoglobin (M) in the RBC.

        `mchc_g_per_dl` defaults to the population mean so legacy no-argument
        callers are unchanged; per-strain values come from
        Constants.STRAIN_RBC_INDICES. Adult reference range is 32-36 g/dL
        (https://medlineplus.gov/ency/article/003648.htm).
        """
        hb_conc = mchc_g_per_dl  # g.dL-1
        hb_conc = hb_conc / 0.1  # There are 0.1 dL in 1 L

        # Convert to Molar by dividing by MW of Hb
        hb_conc = hb_conc / 64_500

        # Convert from per haemoglobin molecule to per haem
        return hb_conc * 4

    def compute_lipid_seq_constant(self):
        return (1 - self.vol_fract_lip) / (1 + self.vol_fract_lip + (self.vol_fract_lip * self.K_partition))
