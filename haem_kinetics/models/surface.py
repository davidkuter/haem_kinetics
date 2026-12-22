"""Haemozoin crystal-surface geometry from the beta-haematin structure.

What this module does and does not supply
-----------------------------------------
It supplies the *functional form* of a surface-held haem pool: for a crystal of
fixed habit, the haem in a surface layer is proportional to the haem inside the
crystal, so n_surface / n_bulk is a constant independent of crystal size and
number. That is the claim Model 18 tests, and it is what the lattice gives.

It does NOT supply the amplitude. The constant is

    f_mono = (V_cell / A_face) x (N_f / n_cell) x (2/L + 4/w)

and two of its inputs are not measured in this project:

  * N_f, the haem per unit-cell footprint in the surface layer. The code takes
    N_f = n_cell = 2, i.e. one unit-cell-thick layer (d_100 = 1.199 nm), so the
    two cancel. That is an ASSUMPTION about coverage, not a cancellation: a
    monolayer of flat-lying monomers at ~1.4 nm^2 per haem would be ~0.42x the
    coded value, and the choice moves f_mono by more than a factor of two.
  * w and L, the habit. See `habit_note()` - this project has no habit
    measurement it can defend (the numbers in the Kapishnikov SI are not one).

So the amplitude is a single free parameter and Model 18 counts it as one. The
functions here exist to express it in physical units, not to derive it.
"""
import math

# Pagola, Stephens, Bohle, Kosar & Madsen, Nature 404:307 (2000) - beta-haematin
# single-crystal structure, triclinic P-1, one cyclic Fe(III)PPIX dimer
# (= 2 haem) per cell. Computes to 1.4158 nm^3. Kapishnikov's SI uses
# 1.407 nm^3, which it attributes to Straaso et al., not to Pagola - a 0.6%
# difference between two refinements of the same phase, not an independent
# confirmation of this cell.
CELL_A_ANG = 12.196
CELL_B_ANG = 14.684
CELL_C_ANG = 8.040
CELL_ALPHA_DEG = 90.22
CELL_BETA_DEG = 96.80
CELL_GAMMA_DEG = 97.92
CELL_HAEM_COUNT = 2

# Haem per unit-cell footprint in the surface layer: one cell-thick layer.
# Stated explicitly because it is the coverage assumption, not a derivation.
SURFACE_HAEM_PER_FOOTPRINT = 2


def unit_cell_volume_ang3() -> float:
    al, be, ga = (math.radians(x) for x in
                  (CELL_ALPHA_DEG, CELL_BETA_DEG, CELL_GAMMA_DEG))
    return CELL_A_ANG * CELL_B_ANG * CELL_C_ANG * math.sqrt(
        1.0 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2
        + 2.0 * math.cos(al) * math.cos(be) * math.cos(ga)
    )


def cell_area_100_ang2() -> float:
    """Unit-cell footprint on {100}: b x c sin(alpha) = 118.06 A^2."""
    return CELL_B_ANG * CELL_C_ANG * math.sin(math.radians(CELL_ALPHA_DEG))


def cell_area_010_ang2() -> float:
    """Unit-cell footprint on {010}: a x c sin(beta) = 97.37 A^2."""
    return CELL_A_ANG * CELL_C_ANG * math.sin(math.radians(CELL_BETA_DEG))


def cell_area_001_ang2() -> float:
    """Unit-cell footprint on {001}: a x b sin(gamma) = 177.38 A^2."""
    return CELL_A_ANG * CELL_B_ANG * math.sin(math.radians(CELL_GAMMA_DEG))


def monolayer_haem_per_crystal_haem(
    width_nm: float,
    length_nm: float,
    face_area_ang2: float = None,
) -> float:
    """Surface-layer haem as a fraction of the haem inside the crystal.

    For a brick w x w x L the surface-to-volume ratio is 2/L + 4/w, giving

        n_surface / n_bulk = (V_cell / A_face) x (N_f / n_cell) x (2/L + 4/w)

    with N_f / n_cell = 1 under SURFACE_HAEM_PER_FOOTPRINT (see module
    docstring - an assumption, not a cancellation).

    The {100} footprint is the default. The published habit is elongated along
    c, so {100} and {010} are the large side faces and {001} the end caps; the
    two side footprints differ by 21.3% (118.06 vs 97.37 A^2), which moves the
    width this implies by the same factor, so the face choice is part of the
    amplitude uncertainty rather than a detail.
    """
    if width_nm <= 0.0 or length_nm <= 0.0:
        raise ValueError('crystal dimensions must be positive')
    area = cell_area_100_ang2() if face_area_ang2 is None else face_area_ang2
    coverage = SURFACE_HAEM_PER_FOOTPRINT / CELL_HAEM_COUNT
    return (unit_cell_volume_ang3() / area) * coverage * (
        2.0 / (length_nm * 10.0) + 4.0 / (width_nm * 10.0)
    )


def habit_note() -> str:
    """Why no habit bracket is quoted here.

    An earlier version of this module built a 'published bracket' of
    4.89-10.07% from two numbers in the Kapishnikov et al. 2017 SI
    (Sci. Rep. 7:7610, doi 10.1038/s41598-017-06650-w). Both were withdrawn on
    reading the source:

      * '20 crystals with dimensions 500x50x50 nm3' is a HYPOTHETICAL inside an
        in-vitro rate conversion - 'would grow by 1600 nm3/s' - applying
        Olafson's beta-haematin growth rate in buffer-saturated octanol. It is
        not a measurement, not a habit, and not about a parasite's crystals.
      * V(Hz) = 2.13e8 nm3 is the SXT-segmented total haemozoin volume of their
        cell 8. The SI gives no crystal count for cell 8, so dividing that
        volume by the 20 crystals of the unrelated hypothetical, at its aspect
        ratio, invents the quotient rather than reading it.

    The two numbers were never descriptions of the same objects, so there was
    no inconsistency to bracket. A defensible amplitude needs a real measured
    habit - Kapishnikov et al., PNAS 109:11188 (2012) cryo-TEM/tomography, or
    Noland/Pisciotta - which this project has not yet read. Until then the
    crystal width is an unbracketed free parameter.
    """
    return habit_note.__doc__
