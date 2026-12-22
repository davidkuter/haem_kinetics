"""Heme fractionation time courses used as experimental targets.

Primary Dd2 / NF54 digits: Garnie LF, Egan TJ, Wicht KJ.
*Commun. Biol.* (2025) 8:1564. https://doi.org/10.1038/s42003-025-08991-z
Raw / related files: data/garnie/ (Figshare https://doi.org/10.6084/m9.figshare.28801805).

These Hb / Hm / Hz series are Combrinck-style fractionation of saponin-isolated
trophozoites (host cytosol washed away), not isolated DVs. Garnie still treats
the three fractions as DV-localized. Not pHrodo Fig. 2C.
See docs/garnie_fractionation.md.
"""
import pandas as pd


class ExperimentalData:

    def __init__(self):
        self.data = pd.DataFrame()
        self.time = []
        self.hb = []
        self.hm = []
        self.hz = []

    def _convert_to_dataframe(self):
        """Build self.data fresh from the current hb/hm/hz tables.

        Assigns rather than appends. Concatenating onto an already-populated
        self.data silently corrupted the table: loading one strain twice
        doubled the rows and split Hm/Hz into _x/_y suffixes, and loading two
        strains kept only the intersection of their age grids (Dd2 20-44 h vs
        NF54 21-47 h), yielding a 12-row hybrid of two strains with no error.
        """
        # Start from the Haemoglobin table; do not append to prior contents.
        self.data = pd.DataFrame(self.hb, columns=['Hb', 'Hb:SEM'], index=self.time)

        # Add free haem to dataframe
        df_temp = pd.DataFrame(self.hm, columns=['Hm', 'Hm:SEM'], index=self.time)
        self.data = self.data.merge(df_temp, left_index=True, right_index=True)

        # Add haemozoin to dataframe
        df_temp = pd.DataFrame(self.hz, columns=['Hz', 'Hz:SEM'], index=self.time)
        self.data = self.data.merge(df_temp, left_index=True, right_index=True)

    #: Strain name -> loader. Both tables are extracted from the published
    #: workbooks by components/garnie_source.py and pinned by its test.
    STRAIN_LOADERS = {'Dd2': 'no_drug_dd2', 'NF54': 'no_drug_nf54'}

    def load_strain(self, strain: str = 'Dd2'):
        """Load the fractionation series for `strain` (default Dd2)."""
        try:
            loader = self.STRAIN_LOADERS[strain]
        except KeyError:
            raise ValueError(
                f'unknown strain {strain!r}; known: {sorted(self.STRAIN_LOADERS)}'
            ) from None
        getattr(self, loader)()
        return self

    def no_drug_nf54(self):
        """NF54 no-drug fractionation (fg Fe/cell) — Garnie et al. Commun. Biol. 2025.

        Re-extracted 2026-12-22 from the Figshare source, file
        "Haem fractionation_NF54 raw data.xlsx", sheet "Collated Results",
        blocks "Absolute Haemoglobin" / "Absolute Haem" / "Absolute Haemozoin"
        (figshare 28801805 v4; local copy in data/garnie/). Values are the
        sheet's own Average and Std Error rows, n = 6 (2 experiments x 3
        replicates); SEM = SD/sqrt(6) checks out against the sheet's Std Dev.

        This REPLACES an earlier hand-entered table that was wrong in both
        axes: it listed ten ages 21-47 h where the source has seven at
        20-44 h, and its Hb column peaked at 26.55 fg Fe/cell, ~80x the
        source's 0.32 fg. The volume-budget contradiction recorded against
        that table (26.55 fg Fe as Hb needs ~22 fL of haemoglobin in a ~1 fL
        lumen) is now resolved: the digits were simply not Garnie's. The
        source Hb column rises 0.32 -> 1.59 fg, matching the published
        0.28 -> 1.3 fg to within the quoted errors, so it is usable.

        Total Fe reaches 119.5 fg/cell at 44 h, above the ~106 fg mean-cell
        budget this project uses for Dd2 — NF54 is scored on its own totals.
        """
        self.time = [20, 24, 28, 32, 36, 40, 44]  # In hours

        # Haemoglobin: fg/cell, SEM
        self.hb = [[0.323310, 0.169543], [0.412004, 0.097925], [0.276868, 0.018726],
                   [0.609236, 0.146832], [0.978443, 0.189298], [1.271323, 0.216981],
                   [1.586706, 0.506577]]

        # Free haem: fg/cell, SEM
        self.hm = [[2.685602, 0.427281], [3.132840, 0.280518], [3.382272, 0.281470],
                   [4.502218, 0.343059], [6.018556, 0.610794], [7.584050, 0.372369],
                   [9.499326, 0.683348]]

        # Haemozoin: fg/cell, SEM
        self.hz = [[27.826544, 2.875722], [33.021317, 2.142893], [37.785237, 1.983901],
                   [55.645779, 2.545631], [78.947214, 10.113071], [92.777190, 6.272044],
                   [108.405914, 13.173286]]

        # Convert to dataframe
        self._convert_to_dataframe()

    def no_drug_dd2(self):
        """Dd2 no-drug fractionation (fg Fe/cell) — Garnie et al. Commun. Biol. 2025.

        Saponin-trophozoite Combrinck assay, scored as DV-associated inventory.
        See docs/garnie_fractionation.md.

        Re-extracted 2026-12-22 by `components/garnie_source.py` from
        "Haem fractionation_Dd2 raw data.xlsx" (figshare 28801805 v4, local copy
        in data/garnie/), pooling every A/B/C replicate across all four
        experiments at each age; SEM = SD/sqrt(n), n = 6-12 by age.

        This REPLACES a hand-entered table that matched the source at only 14 of
        27 entries, with errors up to 38 %. The corrections that matter:

          * Hm at 23 h was 3.115, source 2.344. That single digit created the
            "23 h outlier" (Hm/Hz 11.0 % against ~6.5 % either side) which
            several earlier analyses had to argue around. At the source value
            the ratio is 6.2 % and the outlier does not exist.
          * Hz at 23 h was 28.22, source 37.96; Hz at 41 h was 76.97, source
            83.36. The other seven Hz ages were already right.
          * Hb at 29-41 h was high by 10-26 %.

        47 h is present in the source (Hb 2.563, Hm 9.084, Hz 155.874, n = 6)
        and is deliberately NOT included: the Garnie pHrodo volume schedule
        takes the DV lumen to zero at 46 h, so V_DV(47 h) <= 0 and the
        concentration ODEs are undefined there. See garnie_source.UNSCOREABLE_AGES.
        """
        self.time = [20, 23, 26, 29, 32, 35, 38, 41, 44]  # In hours

        # Haemoglobin: fg/cell, SEM
        self.hb = [[1.215155, 0.215718], [1.442124, 0.195706], [2.105445, 0.244173],
                   [1.457085, 0.410286], [1.992378, 0.569313], [1.751511, 0.435371],
                   [1.948677, 0.540987], [1.946350, 0.546244], [1.975915, 0.528479]]

        # Free haem: fg/cell, SEM
        self.hm = [[1.478706, 0.183486], [2.343709, 0.706583], [1.815144, 0.332819],
                   [2.040953, 0.362917], [4.043424, 1.539595], [3.535609, 0.449488],
                   [3.672532, 0.666138], [5.171523, 0.681990], [5.830353, 0.890830]]

        # Haemozoin: fg/cell, SEM
        self.hz = [[23.046665, 4.511561], [37.961407, 6.143289], [31.287603, 4.717355],
                   [33.762871, 2.956915], [43.751599, 4.570174], [54.594269, 5.829435],
                   [66.762871, 8.497170], [83.362101, 8.921433], [97.652952, 11.972083]]

        # Convert to dataframe
        self._convert_to_dataframe()

