"""Haemozoin crystal volume from measured iron, via the beta-haematin cell.

The fractionation assay reports haemozoin as fg of Fe per cell. The crystal
structure converts that to a volume with no free parameter, which is what lets
the DV be treated as lumen + crystal rather than lumen alone.

Source
------
Pagola S, Stephens PW, Bohle DS, Kosar AD, Madsen SK. "The structure of
malaria pigment beta-haematin." Nature 404:307-310 (2000).
Triclinic P-1, Z = 1 cyclic Fe(III)PPIX dimer = 2 haem (hence 2 Fe) per cell.

Derivation
----------
    V_cell = abc sqrt(1 - cos^2a - cos^2b - cos^2g + 2 cosa cosb cosg)
           = 1415.79 A^3
    volume per Fe = V_cell / 2 = 707.894 A^3
    Fe atoms per fg Fe = 1e-15 / 55.845 x N_A = 1.07837e7
    so V_Hz (fL) = 7.633698e-3 x Fe_Hz (fg)

Cross-check: the implied density is 2 x 616.5 Da / 1415.79 A^3 =
1.446 g/cm^3, against a literature beta-haematin density of ~1.4-1.5. The
conversion is therefore not a fitted or assumed density - it falls out of the
published cell, and the density agreeing is the check that it is right.

What this is NOT
----------------
It assumes the haemozoin is fully crystalline beta-haematin of the published
polymorph, with no included solvent or amorphous fraction. Any such fraction
would make the real crystal volume larger than this estimate, so the value is
a lower bound on the space haemozoin occupies.
"""
import math

#: Pagola et al., Nature 404:307 (2000) - beta-haematin unit cell.
CELL_A_ANG = 12.196
CELL_B_ANG = 14.684
CELL_C_ANG = 8.040
CELL_ALPHA_DEG = 90.22
CELL_BETA_DEG = 96.80
CELL_GAMMA_DEG = 97.92

#: One cyclic dimer per cell, so two haem and two Fe.
FE_PER_UNIT_CELL = 2

AVOGADRO = 6.02214076e23
MW_FE = 55.845
MW_HAEM = 616.5


def unit_cell_volume_ang3() -> float:
    """Triclinic cell volume in cubic Angstrom (1415.79)."""
    al, be, ga = (math.radians(x) for x in
                  (CELL_ALPHA_DEG, CELL_BETA_DEG, CELL_GAMMA_DEG))
    return CELL_A_ANG * CELL_B_ANG * CELL_C_ANG * math.sqrt(
        1.0 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2
        + 2.0 * math.cos(al) * math.cos(be) * math.cos(ga)
    )


def hz_volume_fl_per_fg_fe() -> float:
    """Crystal volume (fL) per fg of haemozoin iron: 7.633698e-3."""
    volume_per_fe_ang3 = unit_cell_volume_ang3() / FE_PER_UNIT_CELL
    atoms_per_fg = 1e-15 / MW_FE * AVOGADRO
    # 1 A^3 = 1e-24 cm^3 and 1 fL = 1e-12 cm^3
    return atoms_per_fg * volume_per_fe_ang3 * 1e-24 / 1e-12


def hz_volume_fl(fe_fg: float) -> float:
    """Volume (fL) of haemozoin holding `fe_fg` femtograms of iron."""
    if fe_fg <= 0.0:
        return 0.0
    return fe_fg * hz_volume_fl_per_fg_fe()


def crystal_density_g_per_cm3() -> float:
    """Implied density, as a check against the literature ~1.4-1.5 g/cm^3."""
    mass_g = FE_PER_UNIT_CELL * MW_HAEM / AVOGADRO
    return mass_g / (unit_cell_volume_ang3() * 1e-24)
