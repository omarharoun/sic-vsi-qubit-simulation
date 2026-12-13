
"""
microdisk_mode.py

Mode profile of a real, published SiC microdisk, replacing the ASSUMED 250 nm
Gaussian radial half-width used in qubit_performance.py section C.

GEOMETRY (Lukin et al., Phys. Rev. X 13, 011005 (2023); arXiv:2202.04845):
  - 4H-SiC, c-cut: a 20 um low-N CVD epilayer on a (0001) substrate, bonded to
    Si with flowable oxide, thinned to 450-620 nm (thickness range stated for
    the platform; the device's own value is not given).
  - SUSPENDED disk: the device layer is undercut with HF + XeF2 and sits on a
    Si pedestal, so it has air above and below.
  - Radius: not stated in the text. Measured here from the SEM scale bar in
    Fig. 1(a): diameter 24.9 +/- 0.3 um -> R = 12.4 +/- 0.15 um (edge detection
    at local half-maximum, 24.4 px/um; tilt foreshortening does not affect the
    horizontal extent). A measurement from a figure, not a quoted value.
  - Wavelength 916.5 nm (327.113 THz), fundamental "TM00" mode.

METHOD: effective-index method (EIM).
  1. Vertical: exact TM0 mode of a symmetric air/SiC/air slab (H_y even).
     Dominant field E_z (along c = along the V2 dipole); E_x (along the
     propagation, i.e. azimuthal) is kept in the energy integral.
  2. In-plane: exact 2D whispering-gallery resonance of a disk of index n_eff
     in air for the out-of-plane field E_z, solving
        n_in J_m'(n_in x) / J_m(n_in x) = n_out H_m'(n_out x) / H_m(n_out x),
     x = k0 R complex, by secant iteration from Lam's asymptotic formula.
     The slab dispersion n_eff(lambda) is iterated to self-consistency.
  3. 3D field approximated as E_z(r, z) = R(r) Z(z) x azimuthal factor.

APPROXIMATIONS (stated, not hidden):
  - EIM neglects the radial derivative contribution to E_r and the coupling
    between vertical and radial problems; accurate when the radial lobe is
    wider than the film (here ~0.5 um vs 0.45-0.62 um: marginal, so the mode
    volume check below is the real test).
  - Isotropic index n = 2.60 (swept 2.55-2.65 to cover the ordinary /
    extraordinary difference of 4H-SiC and the uncertainty of the value).
  - Vertical sidewalls; no pedestal (the pedestal sits under the disk centre,
    ~microns from the edge-localized mode).
  - No material or scattering loss: Q_rad from this model is a radiation
    bound only; the measured Q (1.3e5) is used for Purcell numbers.

VALIDATION:
  (a) numerical root vs Lam's asymptotic expansion (solver check);
  (b) mode volume vs Lukin's independently simulated 128 (lambda/n)^3 and
      their theoretical maximum Purcell factor of 77 at Q = 1.3e5.
  Nothing in this module is adjusted to reproduce a placement or yield result.

Requires scipy (Bessel/Hankel functions of complex argument).
"""

import numpy as np
from scipy import special as sp
from scipy.optimize import brentq

LAMBDA_NM = 916.5
N_SIC = 2.60
N_SIC_RANGE = (2.55, 2.65)
N_OUT = 1.0                          # suspended: air around the disk edge
RADIUS_UM = 12.4
RADIUS_ERR_UM = 0.15
THICKNESS_RANGE_NM = (450.0, 620.0)
THICKNESS_NM = 535.0                 # mid-range; the device value is unknown
LUKIN_V_LAMBDA_N3 = 128.0
LUKIN_Q_LOADED = 1.3e5
LUKIN_F_MAX = 77.0
AIRY_A1 = 2.338107410                # first zero of Ai
AIRY_A1P = 1.018792972               # first zero of Ai'


# ---------------------------------------------------------------------------
# 1. Vertical problem: symmetric slab, TM0 (H_y even)
# ---------------------------------------------------------------------------
def slab_tm0(t_nm, lam_nm=LAMBDA_NM, n_core=N_SIC, n_clad=1.0):
    """
    Fundamental TM mode of a symmetric slab. Returns dict with n_eff, kappa,
    gamma (1/nm). Dispersion (H_y even): kappa tan(kappa t/2) = (n_core/n_clad)^2 gamma.
    """
    k0 = 2.0 * np.pi / lam_nm
    ratio = (n_core / n_clad) ** 2

    def f(ne):
        kap = k0 * np.sqrt(n_core ** 2 - ne ** 2)
        gam = k0 * np.sqrt(ne ** 2 - n_clad ** 2)
        return kap * np.tan(kap * t_nm / 2.0) - ratio * gam

    # TM0 branch: kappa t/2 in (0, pi/2)
    ne_lo = np.sqrt(max(n_core ** 2 - (np.pi / (k0 * t_nm)) ** 2 * 0.999999, n_clad ** 2 + 1e-9))
    ne_hi = n_core * (1.0 - 1e-12)
    ne = brentq(f, ne_lo + 1e-12, ne_hi)
    kap = k0 * np.sqrt(n_core ** 2 - ne ** 2)
    gam = k0 * np.sqrt(ne ** 2 - n_clad ** 2)
    return dict(n_eff=ne, kappa=kap, gamma=gam, t=t_nm, k0=k0, n_core=n_core, n_clad=n_clad)


def slab_vertical_factor(z_nm, slab):
    """|E_z(z)|^2 / |E_z(0)|^2 inside the film (z from the mid-plane): cos^2(kappa z)."""
    return np.cos(slab["kappa"] * np.asarray(z_nm, float)) ** 2


def slab_energy_length_nm(slab, n_pts=4001):
    """
    Effective vertical length  L_z = int eps |E|^2 dz / (eps_core |E_z(0)|^2),
    with |E_z| ~ (beta/eps) H_y and |E_x| ~ (1/eps) dH_y/dz.
    """
    t, kap, gam = slab["t"], slab["kappa"], slab["gamma"]
    beta = slab["n_eff"] * slab["k0"]
    e1, e0 = slab["n_core"] ** 2, slab["n_clad"] ** 2
    z_in = np.linspace(0.0, t / 2.0, n_pts)
    Hy = np.cos(kap * z_in)
    dH = -kap * np.sin(kap * z_in)
    inside = np.trapezoid((beta ** 2 * Hy ** 2 + dH ** 2) / e1, z_in)
    z_out = np.linspace(0.0, 12.0 / gam, n_pts)          # distance beyond the surface
    Hy_o = np.cos(kap * t / 2.0) * np.exp(-gam * z_out)
    dH_o = -gam * Hy_o
    outside = np.trapezoid((beta ** 2 * Hy_o ** 2 + dH_o ** 2) / e0, z_out)
    norm = beta ** 2 / e1                                # eps1 |E_z(0)|^2 with H_y(0) = 1
    return 2.0 * (inside + outside) / norm


# ---------------------------------------------------------------------------
# 2. In-plane problem: 2D disk, out-of-plane field E_z
# ---------------------------------------------------------------------------
def _char(x, m, n_in, n_out):
    """Characteristic function, written without division by J_m."""
    a, b = n_in * x, n_out * x
    return n_in * sp.jvp(m, a) * sp.hankel1(m, b) - n_out * sp.h1vp(m, b) * sp.jv(m, a)


def lam_asymptotic_x(m, n_in, n_out=N_OUT, radial_order=1):
    """Lam et al. (1992)-type expansion for the first radial order, E_z (P = 1)."""
    n = n_in / n_out
    nu = float(m)
    a = AIRY_A1 if radial_order == 1 else None
    nx = (nu + 2 ** (-1 / 3) * a * nu ** (1 / 3) - 1.0 / np.sqrt(n ** 2 - 1.0)
          + (3.0 / 10.0) * 2 ** (-2 / 3) * a ** 2 * nu ** (-1 / 3))
    return nx / n_in                      # k0 R = (n x_out) / n_in


def disk_resonance_x(m, n_in, n_out=N_OUT, tol=1e-12, max_iter=60):
    """Complex x = k0 R of the fundamental radial WGM with azimuthal number m."""
    x0 = lam_asymptotic_x(m, n_in, n_out)
    x_asym = x0  # Preserve the independent approximation before secant updates.
    x1 = x0 * (1 + 1e-6)
    f0, f1 = _char(x0, m, n_in, n_out), _char(x1, m, n_in, n_out)
    for _ in range(max_iter):
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        if abs(x2 - x1) < tol * abs(x2):
            return x2, x_asym
        x0, f0 = x1, f1
        x1, f1 = x2, _char(x2, m, n_in, n_out)
    raise RuntimeError(f"secant did not converge for m={m}")


def solve_microdisk(R_um=RADIUS_UM, t_nm=THICKNESS_NM, n_core=N_SIC, n_out=N_OUT,
                    lam_target_nm=LAMBDA_NM):
    """
    Fundamental TM-like WGM nearest lam_target: iterate n_eff(lambda) <-> x(m).
    Returns a dict with the resonance, profiles and figures of merit.
    """
    R_nm = R_um * 1e3
    slab = slab_tm0(t_nm, lam_target_nm, n_core)
    m = int(round(2 * np.pi * R_nm * slab["n_eff"] / lam_target_nm - 1.8558 * (
        2 * np.pi * R_nm * slab["n_eff"] / lam_target_nm) ** (1 / 3)))
    best = None
    for mm in range(m - 4, m + 5):
        lam = lam_target_nm
        for _ in range(8):                               # self-consistent n_eff(lambda)
            slab = slab_tm0(t_nm, lam, n_core)
            x, x_asym = disk_resonance_x(mm, slab["n_eff"], n_out)
            lam_new = 2 * np.pi * R_nm / x.real
            if abs(lam_new - lam) < 1e-6:
                break
            lam = lam_new
        cand = dict(m=mm, x=x, x_asym=x_asym, lam_nm=lam, slab=slab)
        if best is None or abs(lam - lam_target_nm) < abs(best["lam_nm"] - lam_target_nm):
            best = cand
    res = best
    slab, x, mm = res["slab"], res["x"], res["m"]
    k0 = 2 * np.pi / res["lam_nm"]
    n_in = slab["n_eff"]
    # radial profile of |E_z|^2, normalized to its maximum inside the disk
    r_in = np.linspace(R_nm - 4000.0, R_nm, 16001)
    Ein = sp.jv(mm, n_in * x.real / R_nm * r_in)
    Eedge = sp.jv(mm, n_in * x.real)
    r_out = np.linspace(R_nm, R_nm + 2000.0, 8001)
    Eout = Eedge * sp.hankel1(mm, n_out * x.real / R_nm * r_out) / sp.hankel1(mm, n_out * x.real)
    I_in, I_out = np.abs(Ein) ** 2, np.abs(Eout) ** 2
    Imax = I_in.max()
    r_pk = r_in[np.argmax(I_in)]
    prof_r = np.concatenate([r_in, r_out[1:]])
    prof_I = np.concatenate([I_in, I_out[1:]]) / Imax
    # radial FWHM of the first lobe
    half = prof_I >= 0.5
    idx = np.where(half)[0]
    lobe = idx[(prof_r[idx] > r_pk - 1500) & (prof_r[idx] < r_pk + 1500)]
    fwhm = prof_r[lobe].max() - prof_r[lobe].min()
    # mode volume: int eps|E|^2 dV / (eps1 max|E_z|^2), inside-film normalization
    Lz = slab_energy_length_nm(slab)
    # radial integral: inside weighted by the slab energy; outside the disk the
    # field lives in air with the same vertical extent (EIM approximation)
    # outside the disk the (evanescent) field sits in air: weight by n_out^2 / n_eff^2
    rad_int = np.trapezoid(I_in / Imax * r_in, r_in) + np.trapezoid(I_out / Imax * r_out, r_out) \
        * (n_out ** 2 / n_in ** 2)
    V_tw_nm3 = 2 * np.pi * rad_int * Lz
    V_sw_nm3 = V_tw_nm3 / 2.0
    unit = (res["lam_nm"] / n_core) ** 3
    Q_rad = x.real / (2 * abs(x.imag)) if x.imag != 0 else np.inf
    res.update(dict(k0=k0, r_nm=prof_r, I_r=prof_I, r_peak_nm=r_pk, inset_nm=R_nm - r_pk,
                    fwhm_nm=fwhm, w_equiv_nm=fwhm / np.sqrt(2 * np.log(2)),
                    Lz_nm=Lz, V_tw=V_tw_nm3 / unit, V_sw=V_sw_nm3 / unit, Q_rad=Q_rad,
                    R_nm=R_nm, t_nm=t_nm, n_core=n_core))
    return res


def free_spectral_range_ghz(res, R_um=None, t_nm=None, n_core=None):
    """FSR from the resonances m and m+1 (includes dispersion)."""
    R_um = res["R_nm"] / 1e3 if R_um is None else R_um
    t_nm = res["t_nm"] if t_nm is None else t_nm
    n_core = res["n_core"] if n_core is None else n_core
    lam = res["lam_nm"]
    out = []
    for mm in (res["m"], res["m"] + 1):
        lam_i = lam
        for _ in range(8):
            slab = slab_tm0(t_nm, lam_i, n_core)
            x, _ = disk_resonance_x(mm, slab["n_eff"])
            lam_i = 2 * np.pi * R_um * 1e3 / x.real
        out.append(299792.458 / lam_i)                  # THz
    return abs(out[1] - out[0]) * 1e3


def radial_factor(r_offset_nm, res):
    """Normalized |E_z|^2 at radial offset from the intensity peak (+ = toward the edge)."""
    return np.interp(res["r_peak_nm"] + np.asarray(r_offset_nm, float), res["r_nm"], res["I_r"],
                     left=0.0, right=0.0)


def coupling(r_offset_nm, z_nm, res):
    """u = radial x vertical factor (dipole along c, azimuthally uniform / unresolved doublet)."""
    slab = res["slab"]
    z = np.asarray(z_nm, float)
    r_abs = res["r_peak_nm"] + np.asarray(r_offset_nm, float)
    inside = (np.abs(z) <= res["t_nm"] / 2.0) & (r_abs <= res["R_nm"])   # defect must sit in SiC
    return np.where(inside, radial_factor(r_offset_nm, res) * slab_vertical_factor(z, slab), 0.0)


def volume_above(res, u_min, nr=1200, nz=400):
    """Volume (um^3) of film where coupling u >= u_min (for uniform defect creation)."""
    R, t = res["R_nm"], res["t_nm"]
    r = np.linspace(R - 2500.0, R, nr)
    z = np.linspace(-t / 2, t / 2, nz)
    rr, zz = np.meshgrid(r, z, indexing="ij")
    u = coupling(rr - res["r_peak_nm"], zz, res)
    dr, dz = r[1] - r[0], z[1] - z[0]
    return float(np.sum((u >= u_min) * 2 * np.pi * rr) * dr * dz / 1e9)
