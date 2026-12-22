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
    #: Host red-cell indices per strain: (MCHC g/dL, MCV fL). The Fe budget
    #: is MCHC x MCV, and it is a hard ceiling - the parasite cannot
    #: internalise more iron than the cell contains.
    #:
    #: Dd2 uses the population mean (34, 90) -> 106.0 fg Fe/cell. Its measured
    #: total reaches 105.5 fg at 44 h, which the mean-cell budget just covers.
    #:
    #: NF54 uses (36, 100) -> 124.7 fg. This is NOT a fit. Its measured total
    #: reaches 119.5 fg Fe/cell at 44 h, so a 106 fg host is arithmetically
    #: impossible: the model would be asked to deliver iron that does not
    #: exist, and the host is exhausted before the last timepoint. (36, 100)
    #: is the top of the standard adult reference range (MCHC 32-36 g/dL,
    #: MCV 80-100 fL) and the smallest in-range value that accommodates the
    #: measurement. Garnie's cultures use a particular blood batch, not the
    #: population mean, so taking the upper end for one strain is a choice
    #: about the host, not a tuned model parameter.
    #:
    #: Raising it changes nothing on Dd2 (chi2 22.61 either way - the host is
    #: already non-limiting at the mean) and removes a confounder on NF54:
    #: free-haem chi2_red falls 30.79 -> 8.81. It does NOT rescue NF54, whose
    #: Hb chi2_red stays at ~1290 across the whole range from 88.7 to 174.5 fg.
    #: The budget was never the cause of that failure.
    #:
    #: OPEN TENSION, quantified but not resolved. The figure the model must
    #: eventually answer to is Egan TJ, Combrinck JM, Egan J, Hearne GR,
    #: Marques HM, Ntenteni S, et al. "Fate of haem iron in the malaria
    #: parasite Plasmodium falciparum", Biochem J 365:343 (2002),
    #: doi 10.1042/BJ20020793 - the source Combrinck 2015 cites for its
    #: "62 +- 13 %" and the only direct measurement of the parasite's share of
    #: host iron:
    #:
    #:     trophozoites contain 61 +- 2 % of the iron within parasitized
    #:     erythrocytes, of which 92 +- 6 % is in the food vacuole, of which
    #:     88 +- 9 % is haemozoin
    #:
    #: On a mean 106 fg cell that is 64.6 fg in the parasite. The Garnie
    #: series passes 61 % at about 37 h (Dd2) and 34 h (NF54) and keeps going:
    #:
    #:     Dd2  44 h  105.46 fg =  99.5 % of a mean cell
    #:     NF54 44 h  119.49 fg = 112.8 % of a mean cell
    #:
    #: Taking the 44 h points as 61 % instead would need a host of 173 fg
    #: (Dd2) or 196 fg (NF54), i.e. MCHC x MCV near 5000-5700 against a normal
    #: maximum of 3600. No red cell is that iron-rich, so the two measurements
    #: cannot both be read at face value at 44 h.
    #:
    #: Three readings, none tested here:
    #:   1. Egan's "trophozoites" are a mid-stage snapshot, not a ceiling, and
    #:      uptake continues past it. Plausible, but 99-113 % of host iron
    #:      inside the parasite contradicts the standing observation that
    #:      infected cells retain haemoglobin.
    #:   2. The Garnie absolute fg/cell run high at late timepoints - a
    #:      flow-cytometry count that misses parasites inflates per-cell Fe,
    #:      and would leave their percentage results untouched. This is the
    #:      reading that would most affect this project, because the delivery
    #:      law is fitted to those absolute totals.
    #:   3. The host cells are unusually iron-rich. Bounded: even MCHC 36 /
    #:      MCV 100 gives only 124.7 fg.
    #:
    #: The two papers do agree where they can be compared: Egan's haemozoin
    #: share of parasite iron is 0.92 x 0.88 = 0.81, against Garnie's 0.91 in
    #: both strains.
    #:
    #: The same tension is sharper in Dd2's own 47 h point (167.5 fg total,
    #: above any normal red cell), one reason that age is excluded from
    #: scoring. Note also that the original assay paper (Combrinck et al.,
    #: Malar J 14:253, 2015) does NOT measure iron in uninfected red cells;
    #: it reports haem Fe per isolated trophozoite only.
    STRAIN_RBC_INDICES = {'Dd2': (34.0, 90.0), 'NF54': (36.0, 100.0)}

    #: Kept for callers that only need the MCHC.
    STRAIN_MCHC_G_PER_DL = {k: v[0] for k, v in STRAIN_RBC_INDICES.items()}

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
        self.vol_fract_lip = 0.016  # Fractional volume of a lipid nanosphere relative to the DV volume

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
        # HTV / inner-vesicle cargo → lumen (Model 5). First-order; lumps traffic,
        # outer fusion, and inner-membrane lysis. Klemba JCB 2004: if PM II is
        # trafficked exclusively through the cytostome, delivery t½ is < 20 min
        # (PM biosynthesis/maturation t½ ≈ 20 min; Francis 1997; Banerjee 2003).
        # Provisional: use that 20 min bound, not a Garnie standing-Hb fit.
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
