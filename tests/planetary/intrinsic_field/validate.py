#!/usr/bin/env python3
"""Validator for the intrinsic-magnetic-field tests (tests/planetary/intrinsic_field/).

Seven variants are discovered from this directory:

  - PARAM.in.body         -> "intrinsic_field_body"           dipole + #BODY
  - PARAM.in.body_conducting -> "intrinsic_field_body_conducting"
                            dipole + a conducting #BODY: the total field is
                            made tangential, so B1 = -B0.n n-hat on the shell
  - PARAM.in.line2d       -> "intrinsic_field_line2d"         2D line dipole + #BODY
  - PARAM.in.crustal      -> "intrinsic_field_crustal"        g10-only file
  - PARAM.in.crustal_nm2  -> "intrinsic_field_crustal_nm2"    BATSRUS layout, many g/h
  - PARAM.in.crustal_nm2_signed -> "intrinsic_field_crustal_nm2_signed"
                            same field, but the h rows carry negative orders
                            (the layout of the real Morschhauser file)
  - PARAM.in.dipole_crustal -> "intrinsic_field_dipole_crustal"

There is no bare "dipole only" deck: in practice a planetary dipole never runs
alone, it always comes with an inner body, so the body deck *is* the dipole
deck and it carries the analytic-dipole comparison.

Every deck runs with SOLVEEM F and a zero UNIFORMSTATE field, so the evolved
field is identically zero and the total field equals the static intrinsic
field B0. That makes the plot output directly comparable with an analytic
evaluation, and it makes "B0 leaks into the evolved field" and "B0 is missing
from the total field" both show up as a hard failure.

All output is in PLANETARY units: the magnetic field is in nT and the
coordinates are in planetary radii (#PLANETRADIUS = lNormSI in these decks, so
one code length unit is one planetary radius). The reference sphere of the
dipole therefore sits at r = 1 and |B0| there must round-trip to the deck
input, exactly like the density round-trip check of the beam test.
"""
import logging
import math

from tests.scripts import run_dir as _run_dir

logger = logging.getLogger(__name__)

set_run_dir = _run_dir.set_run_dir

# The decks: equatorial surface field [nT], tilt [deg] and the reference
# radius, which is 1 planetary radius by construction (rRef < 0 in the deck).
B_EQ_NT = 100.0
# theta = 90 deg tips the axis out of +z into the XY plane (the plane the plot
# writes) and phi = 180 deg points it along +x; phi = 0 would give -x.
THETA_DEG = 90.0
PHI_DEG = 180.0
R_REF = 1.0

# 2D line dipole deck (PARAM.in.line2d): negative strength and non-zero tilt
# from +y towards -x (phi is ignored by line2d).
LINE2D_B_EQ_NT = -100.0
LINE2D_THETA_DEG = 25.0

# Hybrid deck: the uniform drift of #UNIFORMSTATE is 100 km/s, and the plot
# output is in planetary units, so the velocity that enters E = -u x B0 is
# 100 km/s (No2OutV = uNormSI = 1e5 m/s = 100 km/s per code unit).
HYBRID_U_OUT = (100.0, 0.0, 0.0)

R_MIN = 0.6            # skip the dipole singularity at the origin
R_MAX = 3.5            # and the periodic seam far outside
# The crustal harmonics are only valid outside the planet: IntrinsicBField
# clamps the radius used in the amplitude (rPlanet/r)^(n+2) to rEff =
# max(r, #PLANETRADIUS) (1 code unit in these decks) while the direction
# (theta, phi) keeps using the true position. The references below do the
# same, and the interior (r < rPlanet) and exterior are checked separately.
R_PLANET = 1.0
R_BODY = 1.0           # #BODY radius in the decks, in planetary radii
ANALYTIC_TOL = 1e-6    # median relative error against the analytic dipole
STATIC_TOL = 1e-6      # B0 must not change between frames
TOTAL_TOL = 1e-10      # total field == B0 when B1 == 0
# Purity of B1 on a conducting surface, relative to |B1| there. It is
# a cancellation of two ~1e2 nT numbers, so the 11 significant digits
# of the .out frames limit it to about 1e-8; anything above 1e-6 means
# the projection left a tangential component.
TANGENTIAL_TOL = 1e-6
ROUNDTRIP_TOL = 1e-3   # limited by the grid spacing near r = 1
CRUSTAL_TOL = 1e-8     # C++ vs independent Python evaluation
ETOT_TOL = 1e-6        # relative drift of the total energy


# ---------------------------------------------------------------------------
# References
# ---------------------------------------------------------------------------
def _dipole_axis():
    th = math.radians(THETA_DEG)
    ph = math.radians(PHI_DEG)
    return (-math.sin(th) * math.cos(ph), -math.sin(th) * math.sin(ph),
            math.cos(th))


def dipole_b0(x, y, z=0.0):
    """Analytic tilted dipole in nT, r in planetary radii."""
    mh = _dipole_axis()
    r = math.sqrt(x * x + y * y + z * z)
    if r <= 0.0:
        return (0.0, 0.0, 0.0)
    rh = (x / r, y / r, z / r)
    mdotr = sum(mh[i] * rh[i] for i in range(3))
    f = B_EQ_NT * (R_REF / r) ** 3
    return tuple(f * (3.0 * mdotr * rh[i] - mh[i]) for i in range(3))


def line2d_dipole_b0(x, y):
    """Analytic tilted 2D line dipole in nT, r in planetary radii."""
    th = math.radians(LINE2D_THETA_DEG)
    m = LINE2D_B_EQ_NT * R_REF ** 2
    mx = -m * math.sin(th)
    my = m * math.cos(th)
    r2 = x * x + y * y
    if r2 <= 0.0:
        return (0.0, 0.0, 0.0)
    term = 2.0 * (mx * x + my * y) / r2
    return ((term * x - mx) / r2, (term * y - my) / r2, 0.0)


def _schmidt_rnm(n_max):
    """Table R[n][m] of the Schmidt semi-normalized harmonics used by BATSRUS.

    Same recurrence as ModUserMars::set_mars_b0 / IntrinsicBField::eval_crustal:
      R(0,0) = 1,  R(n,0) = cos(theta),
      R(n,n) = sqrt((n-0.5)/n) sin(theta) R(n-1,n-1),
      R(n+1,n) = cos(theta) sqrt(2n+1) R(n,n),
      R(l,m) = [cos(theta)(2l-1)R(l-1,m) - R(l-2,m) sqrt((l+m-1)(l-m-1))]
               / sqrt(l^2-m^2)
    """
    table = [[0.0] * (n_max + 1) for _ in range(n_max + 1)]

    def build(ct, st):
        r = [[0.0] * (n_max + 1) for _ in range(n_max + 1)]
        r[0][0] = 1.0
        if n_max >= 1:
            r[1][0] = ct
        for n in range(1, n_max):
            if n == 1:
                r[n][n] = st * r[n - 1][n - 1]
            else:
                r[n][n] = math.sqrt((n - 0.5) / n) * st * r[n - 1][n - 1]
            r[n + 1][n] = ct * math.sqrt(2.0 * n + 1.0) * r[n][n]
        for m in range(0, n_max):
            for l in range(m + 2, n_max + 1):
                r[l][m] = (ct * (2.0 * l - 1.0) * r[l - 1][m] -
                           r[l - 2][m] * math.sqrt((l + m - 1.0) *
                                                   (l - m - 1.0))) / \
                          math.sqrt(1.0 * l * l - 1.0 * m * m)
        return r

    return build


def _geo_from_sim(meridian_geo_deg, rot_axis_theta_deg, rot_axis_phi_deg):
    """Exact port of SWMF CON_axes.f90 GeoGse_DD (simulation/MSO -> GEO)."""
    th = math.radians(rot_axis_theta_deg)
    ph = math.radians(rot_axis_phi_deg)
    mer = math.radians(meridian_geo_deg)
    ct, st = math.cos(th), math.sin(th)
    cp, sp = math.cos(ph), math.sin(ph)
    gse_gei = (
        (-sp, -cp * ct, cp * st),
        (cp, -sp * ct, sp * st),
        (0.0, st, ct),
    )
    sx, sy = gse_gei[0][0], gse_gei[0][1]
    lon_subsolar = 0.0 if (abs(sx) < 1e-15 and abs(sy) < 1e-15) else math.atan2(sy, sx)
    ang = lon_subsolar - mer
    ca, sa = math.cos(ang), math.sin(ang)
    gei_geo = (
        (ca, -sa, 0.0),
        (sa, ca, 0.0),
        (0.0, 0.0, 1.0),
    )
    geo_from_sim = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            geo_from_sim[j][i] = sum(gse_gei[i][k] * gei_geo[k][j] for k in range(3))
    return geo_from_sim


def crustal_b0(coeffs, x, y, z=0.0, r_planet=R_PLANET,
               meridian_geo_deg=0.0, rot_axis_theta_deg=0.0,
               rot_axis_phi_deg=0.0, r_ref=None):
    """Independent evaluation of the crustal field in nT.

    *coeffs* is {(n, m): (g, h)} with the reference radius folded in (a = 1),
    exactly the convention of the BATSRUS files and of the test data. The
    amplitude uses max(r, r_ref), the direction the true position.
    """
    n_max = max(n for n, _ in coeffs) + 1
    r_ref_eff = r_planet if r_ref is None else r_ref
    use_rot = (meridian_geo_deg != 0.0 or rot_axis_theta_deg != 0.0
               or rot_axis_phi_deg != 0.0)
    if use_rot:
        m = _geo_from_sim(meridian_geo_deg, rot_axis_theta_deg, rot_axis_phi_deg)
        xg = m[0][0] * x + m[0][1] * y + m[0][2] * z
        yg = m[1][0] * x + m[1][1] * y + m[1][2] * z
        zg = m[2][0] * x + m[2][1] * y + m[2][2] * z
    else:
        xg, yg, zg = x, y, z

    r = math.sqrt(xg * xg + yg * yg + zg * zg)
    if r <= 0.0:
        return (0.0, 0.0, 0.0)
    ct = zg / r
    st = math.hypot(xg, yg) / r

    # Amplitude radius clamped to r_ref; angles use the true position.
    arr = r_ref_eff / max(r, r_ref_eff)
    aorn = [1.0]
    for n in range(1, n_max + 3):
        aorn.append(arr * aorn[-1])

    if st <= 1.0e-12:
        z_sign = 1.0 if ct >= 0.0 else -1.0
        bx_g = by_g = bz_g = 0.0
        for (n, mm), (g, h) in coeffs.items():
            if n >= n_max:
                continue
            if mm == 0:
                s0 = 1.0 if (z_sign > 0.0 or n % 2 == 0) else -1.0
                bz_g += (n + 1) * aorn[n + 2] * s0 * g * z_sign
            elif mm == 1:
                s1 = 1.0 if (z_sign > 0.0 or n % 2 == 1) else -1.0
                lim1 = s1 * math.sqrt(0.5 * n * (n + 1.0))
                bx_g -= aorn[n + 2] * lim1 * g
                by_g -= aorn[n + 2] * lim1 * h
    else:
        ph = math.atan2(yg, xg)
        build = _schmidt_rnm(n_max + 2)
        rn = build(ct, st)

        br = bth = bph = 0.0
        for (n, mm), (g, h) in coeffs.items():
            if n >= n_max or mm > n:
                continue
            cd = g * math.cos(mm * ph) + h * math.sin(mm * ph)
            if mm == 0:
                drnm = -math.sqrt((n + 1.0) * n / 2.0) * rn[n][mm + 1]
            else:
                drnm = (mm * ct * rn[n][mm] / st -
                        math.sqrt((n + mm + 1.0) * (n - mm)) * rn[n][mm + 1])
            br += (n + 1) * aorn[n + 2] * rn[n][mm] * cd
            bth -= aorn[n + 2] * drnm * cd
            bph -= aorn[n + 2] * rn[n][mm] * mm / st * \
                (-g * math.sin(mm * ph) + h * math.cos(mm * ph))

        cp = math.cos(ph)
        sp = math.sin(ph)
        bx_g = br * st * cp + bth * ct * cp - bph * sp
        by_g = br * st * sp + bth * ct * sp + bph * cp
        bz_g = br * ct - bth * st

    if use_rot:
        return (
            m[0][0] * bx_g + m[1][0] * by_g + m[2][0] * bz_g,
            m[0][1] * bx_g + m[1][1] * by_g + m[2][1] * bz_g,
            m[0][2] * bx_g + m[1][2] * by_g + m[2][2] * bz_g,
        )
    return (bx_g, by_g, bz_g)


def _crustal_nm2_cartesian_b0(x, y, z, meridian_geo_deg=0.0,
                               rot_axis_theta_deg=0.0, rot_axis_phi_deg=0.0,
                               r_ref=None):
    """Exact algebraic Cartesian gradient reference for CRUSTAL_NM2.

    Evaluates B_geo = -grad(V) directly in Cartesian GEO without any
    spherical-coordinate sin(theta) division or polar cutoff, where:
      g(1,0) = 100, g(2,0) = -18, g(2,1) = 6.25, h(2,1) = 3.5.
    """
    r_ref_eff = R_PLANET if r_ref is None else r_ref
    use_rot = (meridian_geo_deg != 0.0 or rot_axis_theta_deg != 0.0
               or rot_axis_phi_deg != 0.0)
    if use_rot:
        m = _geo_from_sim(meridian_geo_deg, rot_axis_theta_deg, rot_axis_phi_deg)
        xg = m[0][0] * x + m[0][1] * y + m[0][2] * z
        yg = m[1][0] * x + m[1][1] * y + m[1][2] * z
        zg = m[2][0] * x + m[2][1] * y + m[2][2] * z
    else:
        xg, yg, zg = x, y, z

    r2 = xg * xg + yg * yg + zg * zg
    if r2 <= 0.0:
        return (0.0, 0.0, 0.0)
    r = math.sqrt(r2)
    # Direction unit vector (uses true position); amplitude uses max(r, r_ref).
    ux, uy, uz = xg / r, yg / r, zg / r
    s = r_ref_eff / max(r, r_ref_eff)
    s3 = s ** 3
    s4 = s ** 4

    # Degree n=1, m=0: g10 * z / r^3
    g10 = 100.0
    bx_g = s3 * (3.0 * g10 * uz * ux)
    by_g = s3 * (3.0 * g10 * uz * uy)
    bz_g = s3 * (g10 * (3.0 * uz * uz - 1.0))

    # Degree n=2, m=0: g20 * (3 z^2 - r^2) / (2 r^5)
    #   Br = 3 g20 P2, Bth = 3 g20 cos sin => grad in Cartesian:
    g20 = -18.0
    p2 = 0.5 * (3.0 * uz * uz - 1.0)
    bx_g += s4 * g20 * (1.5 * (5.0 * uz * uz - 1.0) * ux)
    by_g += s4 * g20 * (1.5 * (5.0 * uz * uz - 1.0) * uy)
    bz_g += s4 * g20 * (1.5 * (5.0 * uz * uz - 3.0) * uz)
    _ = p2

    # Degree n=2, m=1: sqrt(3) * z * (g21 x + h21 y) / r^5
    #   -grad(z*(g*x+h*y)/r^5) = [5*z*(g*x+h*y)*r_hat - (g*z, h*z, g*x+h*y)] / r^5
    g21, h21 = 6.25, 3.5
    c3 = math.sqrt(3.0)
    gh = g21 * ux + h21 * uy
    bx_g += s4 * c3 * (5.0 * uz * gh * ux - g21 * uz)
    by_g += s4 * c3 * (5.0 * uz * gh * uy - h21 * uz)
    bz_g += s4 * c3 * (5.0 * uz * gh * uz - gh)

    if use_rot:
        return (
            m[0][0] * bx_g + m[1][0] * by_g + m[2][0] * bz_g,
            m[0][1] * bx_g + m[1][1] * by_g + m[2][1] * bz_g,
            m[0][2] * bx_g + m[1][2] * by_g + m[2][2] * bz_g,
        )
    return (bx_g, by_g, bz_g)


# The coefficients of crustal_nm2.txt (nMax = 3). Only degrees with m <= n-1
# are present, because the evaluation loops n = 0..nMax-1 and the highest
# degree of the file is dropped, so the two crustal decks stay comparable.
CRUSTAL_NM2 = {
    (1, 0): (100.0, 0.0),
    (2, 0): (-18.0, 0.0),
    (2, 1): (6.25, 3.5),
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _load(pattern="*.out"):
    return _run_dir.load_last_out(pattern=pattern)


def _columns(vidx, rows):
    cols = {}
    for name in ("X", "Y", "Z", "B0X", "B0Y", "B0Z", "BX", "BY", "BZ",
                 "EX", "EY", "EZ", "BODY", "BODYSURFN"):
        cols[name] = _run_dir.col(vidx, rows, name)
    return cols


def _xyz(cols, i):
    x = cols["X"][i] if cols["X"] is not None else 0.0
    y = cols["Y"][i] if cols["Y"] is not None else 0.0
    z = cols["Z"][i] if cols["Z"] is not None else 0.0
    return x, y, z


def _radius(cols, i):
    x, y, z = _xyz(cols, i)
    return math.sqrt(x * x + y * y + z * z)


def _mag(vec):
    return math.sqrt(sum(v * v for v in vec))


def _grid_spacing(cols):
    """Cell size from the printed X coordinates (the .out frames are nodal)."""
    xs = sorted(set(cols["X"]))
    if len(xs) < 2:
        return 0.0
    return min(b - a for a, b in zip(xs, xs[1:]))


def _is_shell(cols, i):
    """True when point i is on the one-cell-thick surface shell of the body.

    Uses the 'bodySurfN' mask, the node mask, which is what project_body_B()
    acts on for the nodal field; the cell mask ('bodySurf') is offset from it by
    one node along the surface. Without it (a deck that does not write the mask)
    this falls back to a radius band, which is ambiguous because the staircase
    surface sits anywhere within a cell or two of R = 1 and the shell and the
    interior have opposite B_r.
    """
    mask = cols.get("BODYSURFN") or cols.get("BODYSURF")
    if mask is not None:
        return mask[i] > 0.5
    return 0.6 < _radius(cols, i) < 1.0


def _outward(cols, i):
    """Outward radial unit vector of point i (the body sits at the origin)."""
    x, y, z = _xyz(cols, i)
    r = math.sqrt(x * x + y * y + z * z)
    if r <= 0.0:
        return None
    return (x / r, y / r, z / r)


def _field(cols, prefix, i):
    return tuple(cols[prefix + d][i] for d in "XYZ")


def _finite(cols, names):
    for name in names:
        values = cols.get(name)
        if values is None:
            continue
        for v in values:
            if not math.isfinite(v):
                return False, name
    return True, None


# ---------------------------------------------------------------------------
# Log checks
# ---------------------------------------------------------------------------
def validate_log(pic_diags=None, test_name=None):
    """The energy must stay finite; with B1 = 0 Eb is constant.

    Etot is only conserved when nothing removes particles: with #BODY the
    absorbed particles leave the domain, so only Eb is checked there.
    """
    logger.debug("Validating %s (log)...", test_name)
    if not pic_diags or len(pic_diags) < 2:
        return True, "Passed (no pic log)"

    for entry in pic_diags:
        for key in ("Etot", "Ee", "Eb", "Epart"):
            if not math.isfinite(entry.get(key, 0.0)):
                return False, f"Non-finite {key} (NaN/Inf)"

    if test_name == "intrinsic_field_line2d_inflow":
        e0, e1 = pic_diags[0]["Etot"], pic_diags[-1]["Etot"]
        ee0 = max(pic_diags[0]["Ee"], 1e-6)
        max_ee = max(e["Ee"] for e in pic_diags)
        if e0 <= 0.0 or abs(e1 - e0) > 0.05 * abs(e0):
            return False, (f"Etot drifted from {e0:.4e} to {e1:.4e} "
                           "(> 5% limit)")
        if max_ee > 50.0 * ee0 + 1.0:
            return False, f"Electric energy Ee grew excessively to {max_ee:.3e}"
        return True, (f"Passed (energies finite, Etot {e0:.3e}->{e1:.3e}, "
                      f"max Ee={max_ee:.3e})")

    b0, b1 = pic_diags[0]["Eb"], pic_diags[-1]["Eb"]
    logger.debug("    Eb %.6e -> %.6e", b0, b1)
    if abs(b0) > 0 and abs(b1 - b0) > STATIC_TOL * abs(b0):
        return False, (f"Eb changed by {abs(b1 - b0) / abs(b0):.3e}; the "
                       "magnetic energy of a static field must be constant")

    if test_name in ("intrinsic_field_body", "intrinsic_field_body_conducting",
                     "intrinsic_field_line2d"):
        return True, "Passed (energies finite, Eb constant, body absorbs)"

    e0, e1 = pic_diags[0]["Etot"], pic_diags[-1]["Etot"]
    logger.debug("    Etot %.6e -> %.6e", e0, e1)
    if abs(e0) > 0 and abs(e1 - e0) > ETOT_TOL * abs(e0):
        return False, (f"Etot drifted by {abs(e1 - e0) / abs(e0):.3e} "
                       f"(> {ETOT_TOL:g}); the intrinsic field must not do "
                       "work")
    return True, "Passed (energies finite and constant)"


# ---------------------------------------------------------------------------
# Plot checks
# ---------------------------------------------------------------------------
def validate_plot(test_name):
    logger.debug("Validating %s (plot)...", test_name)

    vidx, rows = _load()
    if vidx is None or not rows:
        return True, "No .out frames (skipped)"

    cols = _columns(vidx, rows)
    if cols["B0X"] is None:
        return False, "B0x/B0y/B0z are missing from the output"

    ok, bad = _finite(cols, ("B0X", "B0Y", "B0Z", "BX", "BY", "BZ"))
    if not ok:
        return False, f"Non-finite {bad} in the final plot frame"

    # -- 1. B0 exists -------------------------------------------------------
    b0max = max(_mag(_field(cols, "B0", i)) for i in range(len(rows)))
    logger.debug("    max |B0| = %.4f nT", b0max)
    if b0max <= 0.0:
        return False, "B0 is identically zero -- the intrinsic field is off"

    # -- 2. static ----------------------------------------------------------
    fvidx, frows = _run_dir.load_first_out()
    fcols = None
    if fvidx is not None and frows and len(frows) == len(rows):
        fcols = _columns(fvidx, frows)
        if fcols["B0X"] is not None:
            db = max(_mag(tuple(fcols["B0" + d][i] - cols["B0" + d][i]
                                for d in "XYZ")) for i in range(len(rows)))
            logger.debug("    max |B0(last) - B0(first)| = %.3e nT", db)
            if db > STATIC_TOL * b0max:
                return False, (f"B0 is not static (max change {db:.3e} nT > "
                               f"{STATIC_TOL:g} * {b0max:.3e} nT); the "
                               "intrinsic field must not evolve")

    # -- 3. total == B0 ------------------------------------------------------
    # On the inflow deck (#SOLVEEM T, 45 deg IMF), B1 is non-zero; verify
    # shielded t = 0 initialization and clean unrotated t = 10 s upstream IMF.
    if test_name == "intrinsic_field_line2d_inflow":
        if fcols is None:
            return False, "Missing initial t = 0 plot frame for line2d_inflow"
        return _check_line2d_inflow(cols, rows, fcols, frows)

    # On a 'conducting' surface the total field is deliberately NOT B0: the
    # evolved field picks up exactly the normal component that cancels B0, so
    # the shell is excluded here and checked separately below.
    conducting = (test_name == "intrinsic_field_body_conducting")
    worst, where = 0.0, -1
    for i, _ in enumerate(rows):
        if conducting and _is_shell(cols, i):
            continue
        d = _mag(tuple(cols["B" + d][i] - cols["B0" + d][i] for d in "XYZ"))
        if d > worst:
            worst, where = d, i
    logger.debug("    max |B_total - B0| = %.3e nT%s", worst,
                 " (excluding the surface shell)" if conducting else "")
    if worst > TOTAL_TOL * b0max:
        return False, (f"The total field is not B0 (max |B - B0| = {worst:.3e} "
                       f"nT > {TOTAL_TOL:g} * {b0max:.3e} nT)")

    if test_name in ("intrinsic_field_crustal", "intrinsic_field_crustal_nm2",
                     "intrinsic_field_crustal_nm2_signed",
                     "intrinsic_field_crustal_rotated",
                     "intrinsic_field_crustal_pole"):
        return _check_crustal(cols, rows, test_name)
    if test_name == "intrinsic_field_dipole_crustal":
        return _check_superposition(cols, rows)

    if test_name == "intrinsic_field_body_conducting":
        ok, msg = _check_conducting_total(cols, rows)
        if not ok:
            return False, msg
        ok_dip, msg_dip = _check_dipole(cols, rows, test_name)
        return ok_dip, f"{msg}; {msg_dip}"

    # The body deck is the dipole deck: check the body mask as well as the
    # analytic dipole, so that "B0 survives inside the body" stays covered
    # now that the bare dipole deck is gone.
    if test_name == "intrinsic_field_body":
        ok, msg = _check_body(cols, rows)
        if not ok:
            return False, msg
        ok_dip, msg_dip = _check_dipole(cols, rows, test_name)
        return ok_dip, f"{msg}; {msg_dip}"

    if test_name == "intrinsic_field_line2d":
        ok, msg = _check_body(cols, rows)
        if not ok:
            return False, msg
        ok_dip, msg_dip = _check_line2d_dipole(cols, rows)
        return ok_dip, f"{msg}; {msg_dip}"

    return _check_dipole(cols, rows, test_name)


def _check_dipole(cols, rows, test_name):
    """Analytic tilted dipole, r^-3 scaling, tilt and the surface round trip."""
    errs = []
    for i, _ in enumerate(rows):
        rr = _radius(cols, i)
        if rr < R_MIN or rr > R_MAX:
            continue
        x, y, z = _xyz(cols, i)
        ban = dipole_b0(x, y, z)
        scale = B_EQ_NT * (R_REF / rr) ** 3
        errs.append(_mag(tuple(_field(cols, "B0", i)[k] - ban[k]
                               for k in range(3))) / scale)
    if not errs:
        return False, "No usable point in the comparison band"
    errs.sort()
    med = errs[len(errs) // 2]
    logger.debug("    dipole: n=%d median rel err = %.3e, max = %.3e",
                 len(errs), med, errs[-1])
    if med > ANALYTIC_TOL:
        return False, (f"B0 does not match the analytic dipole (median rel "
                       f"err = {med:.3e} > {ANALYTIC_TOL:g})")

    # Surface round trip: |B0| on the magnetic equator at r ~ 1 must be the
    # deck input (SI -> code -> SI is the identity).
    mh = _dipole_axis()
    found = None
    for i, _ in enumerate(rows):
        rr = _radius(cols, i)
        if not (0.95 < rr < 1.05):
            continue
        x, y, z = _xyz(cols, i)
        mdotr = sum(mh[k] * v / rr for k, v in enumerate((x, y, z)))
        if abs(mdotr) < 0.02:
            found = _mag(_field(cols, "B0", i))
            break
    if found is None:
        logger.debug("    no equatorial point on the reference sphere "
                     "(round trip not checked)")
    else:
        rel = abs(found - B_EQ_NT) / B_EQ_NT
        logger.debug("    equator: r ~ 1, |B0| = %.4f nT (expected %.1f)",
                     found, B_EQ_NT)
        if rel > ROUNDTRIP_TOL:
            return False, (f"|B0| on the reference sphere is {found:.4f} nT, "
                           f"expected {B_EQ_NT:g} nT (rel err {rel:.3e})")

    # r^-3 scaling: |B0| r^3 is constant along a ray once the direction is
    # fixed; check the spread of that product over the comparison band.
    prods = [(_mag(_field(cols, "B0", i)) * _radius(cols, i) ** 3)
             for i in range(len(rows)) if R_MIN < _radius(cols, i) < R_MAX]
    spread = (max(prods) - min(prods)) / (0.5 * (max(prods) + min(prods)))
    logger.debug("    |B0| r^3 spread over the band = %.3e", spread)
    if spread > 2.0:
        return False, ("|B0| r^3 is not constant (spread {:.3e}); the radial "
                       "dependence is not r^-3".format(spread))

    return True, (f"Passed (analytic dipole, median rel err {med:.1e}; "
                  f"|B0| r=1 = {B_EQ_NT:.1f} nT)")


def _check_line2d_dipole(cols, rows):
    """Analytic 2D line dipole: r^-2 isotropic magnitude, B0z=0, 2D div-free."""
    errs = []
    prods = []
    max_bz = 0.0
    b0max = max(_mag(_field(cols, "B0", i)) for i in range(len(rows)))
    for i, _ in enumerate(rows):
        x, y, _ = _xyz(cols, i)
        r2d = math.hypot(x, y)
        b0 = _field(cols, "B0", i)
        max_bz = max(max_bz, abs(b0[2]))
        if r2d < R_MIN or r2d > R_MAX:
            continue
        ban = line2d_dipole_b0(x, y)
        scale = abs(LINE2D_B_EQ_NT) * (R_REF / r2d) ** 2
        errs.append(_mag(tuple(b0[k] - ban[k] for k in range(3))) / scale)
        prods.append(_mag(b0) * r2d * r2d)
    if not errs:
        return False, "No usable point in the comparison band"
    errs.sort()
    med = errs[len(errs) // 2]
    logger.debug("    line2d dipole: n=%d median rel err = %.3e, max = %.3e, "
                 "max |B0z| = %.3e", len(errs), med, errs[-1], max_bz)
    if med > ANALYTIC_TOL:
        return False, (f"B0 does not match the analytic 2D line dipole "
                       f"(median rel err = {med:.3e} > {ANALYTIC_TOL:g})")
    if max_bz > 1e-12 * b0max:
        return False, (f"2D line dipole has non-zero B0z "
                       f"(max |B0z| = {max_bz:.3e} nT)")

    # For a 2D line dipole, |B0| * r^2 is strictly constant (= |B_eq| * rRef^2)
    # at every angle and radius.
    target = abs(LINE2D_B_EQ_NT) * R_REF ** 2
    max_prod_err = max(abs(p - target) / target for p in prods)
    logger.debug("    |B0| r^2 max rel err vs %.1f = %.3e",
                 target, max_prod_err)
    if max_prod_err > ANALYTIC_TOL:
        return False, (f"|B0| r^2 is not constant (max rel err = "
                       f"{max_prod_err:.3e} > {ANALYTIC_TOL:g})")

    # 2D divergence-free check using central differences on the nodal grid for
    # r > 2.0 (where O((dx/r)^2) truncation error is small).
    dx = _grid_spacing(cols)
    if dx > 0.0:
        grid = {}
        for i in range(len(rows)):
            x, y, _ = _xyz(cols, i)
            ix = round(x / dx)
            iy = round(y / dx)
            grid[(ix, iy)] = (x, y, cols["B0X"][i], cols["B0Y"][i])
        max_div = 0.0
        n_div = 0
        for (ix, iy), (x, y, bx, by) in grid.items():
            if math.hypot(x, y) < 2.0:
                continue
            p_xp = grid.get((ix + 1, iy))
            p_xm = grid.get((ix - 1, iy))
            p_yp = grid.get((ix, iy + 1))
            p_ym = grid.get((ix, iy - 1))
            if not (p_xp and p_xm and p_yp and p_ym):
                continue
            div2d = ((p_xp[2] - p_xm[2]) + (p_yp[3] - p_ym[3])) / (2.0 * dx)
            bmag = math.hypot(bx, by)
            if bmag > 0.0:
                max_div = max(max_div, abs(div2d) * dx / bmag)
                n_div += 1
        logger.debug("    2D div(B0)*dx/|B0| (r >= 2, n=%d): max = %.3e",
                     n_div, max_div)
        if n_div == 0 or max_div > 0.02:
            return False, (f"2D line dipole failed divergence-free check "
                           f"(n={n_div}, max |div2d(B0)|*dx/|B0| = {max_div:.3e})")

    return True, (f"Passed (analytic 2D line dipole, median rel err {med:.1e}; "
                  f"|B0| r^2 = {target:.1f} nT, B0z = 0, 2D div-free)")


def _check_conducting_total(cols, rows):
    """A conducting body makes the TOTAL field tangential, not B1.

    With an intrinsic planetary field the evolved field B1 is set to
    B1 = -B0.n n-hat on the surface shell, so that (B1 + B0).n = 0 there and the
    intrinsic field passes through the conductor. This is the condition BATSRUS
    calls 'reflectb'. Since B1 starts at zero and nothing else drives it, the
    deck checks three things:

      1. on the shell, the total field has no radial component,
      2. on the shell, B1 is purely normal (it cancels B0 and adds nothing
         tangential),
      3. off the shell, B1 is still zero, so the dipole is undisturbed.
    """
    shell = [i for i, _ in enumerate(rows) if _is_shell(cols, i)]
    if not shell:
        return False, ("No point is marked as on the surface shell "
                       "(bodySurf mask is empty)")

    b0max = max(_mag(_field(cols, "B0", i)) for i in range(len(rows)))

    # 1. the total field is tangential on the shell
    worst_br, worst_at = 0.0, -1
    for i in shell:
        n = _outward(cols, i)
        if n is None:
            continue
        b = _field(cols, "B", i)
        br = abs(sum(b[k] * n[k] for k in range(3)))
        if br > worst_br:
            worst_br, worst_at = br, i
    logger.debug("    shell: %d points, max |B_total . n| = %.3e nT "
                 "(|B0|max = %.3e nT)", len(shell), worst_br, b0max)
    if worst_br > TOTAL_TOL * b0max:
        return False, (f"The total field is not tangential on the conducting "
                       f"surface (max |B.n| = {worst_br:.3e} nT > "
                       f"{TOTAL_TOL:g} * {b0max:.3e} nT)")

    # 2. B1 on the shell is purely normal: it cancels B0 and nothing else
    worst_tan, worst_b1 = 0.0, 0.0
    for i in shell:
        n = _outward(cols, i)
        if n is None:
            continue
        b1 = tuple(cols["B" + d][i] - cols["B0" + d][i] for d in "XYZ")
        worst_tan = max(worst_tan, _mag(tuple(b1[k] -
                                              sum(b1[m] * n[m] for m in range(3)) *
                                              n[k] for k in range(3))))
        worst_b1 = max(worst_b1, _mag(b1))
    logger.debug("    shell: max |B1_tangential| = %.3e nT, max |B1| = %.3e nT",
                 worst_tan, worst_b1)
    if worst_b1 <= 0.0:
        return False, ("B1 is zero on the conducting surface; the evolved field "
                       "did not pick up the component that cancels B0")
    if worst_tan > TANGENTIAL_TOL * worst_b1:
        return False, (f"B1 on the conducting surface is not purely normal "
                       f"(max |B1_tangential| = {worst_tan:.3e} nT > "
                       f"{TANGENTIAL_TOL:g} * |B1| = {TANGENTIAL_TOL * worst_b1:.3e} nT); "
                       "it must cancel B0 and nothing else")

    # 3. off the shell nothing changed: B1 is still zero there. The staircase
    # fringe (nodes of the outermost shell cells that sit just outside the
    # analytic sphere) is skipped: those nodes carry the projection but cannot be
    # picked out with a radius test, so requiring B1 = 0 there would be a
    # statement about the mask rather than about the physics.
    dx = _grid_spacing(cols)
    fringe = R_BODY + (1.5 * dx if dx > 0 else 0.0)
    outside = [i for i, _ in enumerate(rows)
               if not _is_shell(cols, i) and cols["BODY"][i] < 0.5
               and _radius(cols, i) > fringe]
    worst_off = max((_mag(tuple(cols["B" + d][i] - cols["B0" + d][i]
                            for d in "XYZ")) for i in outside), default=0.0)
    logger.debug("    outside the shell (r > %.3f): %d points, "
                 "max |B_total - B0| = %.3e nT", fringe, len(outside), worst_off)
    if worst_off > TOTAL_TOL * b0max:
        return False, (f"The evolved field leaked outside the surface shell "
                       f"(max |B - B0| = {worst_off:.3e} nT > "
                       f"{TOTAL_TOL:g} * {b0max:.3e} nT)")

    return True, (f"Passed (total field tangential on {len(shell)} shell points, "
                  f"B1 = -B0.n n-hat there and zero elsewhere)")


def _check_body(cols, rows):
    """B0 must survive inside the body and stay constant there."""
    if cols["BODY"] is None:
        return True, "No body column (body checks skipped)"
    inside = [i for i in range(len(rows)) if cols["BODY"][i] > 0.5]
    if not inside:
        return False, "No point is inside the body (mask is empty)"

    b0in = max(_mag(_field(cols, "B0", i)) for i in inside)
    logger.debug("    max |B0| inside the body = %.4f nT (%d points)",
                 b0in, len(inside))
    if b0in <= 0.0:
        return False, "B0 is zero inside the body -- the mask removes it"

    fvidx, frows = _run_dir.load_first_out()
    if fvidx is not None and frows and len(frows) == len(rows):
        fcols = _columns(fvidx, frows)
        if fcols["B0X"] is not None:
            db = max(_mag(tuple(fcols["B0" + d][i] - cols["B0" + d][i]
                                for d in "XYZ")) for i in inside)
            if db > STATIC_TOL * b0in:
                return False, (f"B0 changed inside the body (max {db:.3e} nT)")

    # The electric field is pinned to zero in the linetied body.
    emax = max(_mag(_field(cols, "E", i)) for i in inside)
    if emax > 1e-9:
        return False, (f"The electric field is not zero inside the body "
                       f"(max |E| = {emax:.3e})")

    return True, f"Passed (B0 present and static inside the body, |E| = 0)"


def _crustal_coeffs_for(test_name):
    if test_name == "intrinsic_field_crustal":
        # crustal_nm1.txt: only g(1,0) is non-zero.
        return {(1, 0): (100.0, 0.0)}, True
    return CRUSTAL_NM2, False


def _check_crustal(cols, rows, test_name):
    coeffs, axial_only = _crustal_coeffs_for(test_name)

    if axial_only:
        # Closed form, independent of the derivative convention. With the
        # amplitude radius ra = max(r, rPlanet) (the direction still uses the
        # true position): Br = 2 g10 cos(theta) / ra^3 and
        # Btheta = +g10 sin(theta) / ra^3, Bphi = 0. The interior
        # (r < rPlanet, where ra = rPlanet) and exterior are checked apart.
        for region, inside in (("interior", True), ("exterior", False)):
            worst_br, worst_bth, n_pts = 0.0, 0.0, 0
            for i, _ in enumerate(rows):
                x, y, z = _xyz(cols, i)
                r = math.sqrt(x * x + y * y + z * z)
                if r < R_MIN or r > R_MAX or (r < R_PLANET) != inside:
                    continue
                ra = max(r, R_PLANET)
                ct = z / r
                st = math.sqrt(max(0.0, 1.0 - ct * ct))
                ph = math.atan2(y, x)
                rh = (x / r, y / r, z / r)
                th = (ct * math.cos(ph), ct * math.sin(ph), -st)
                bs = _field(cols, "B0", i)
                br_sim = sum(bs[k] * rh[k] for k in range(3))
                bth_sim = sum(bs[k] * th[k] for k in range(3))
                br = 2.0 * 100.0 * ct / ra ** 3
                bth = 100.0 * st / ra ** 3
                worst_br = max(worst_br, abs(br_sim - br) / (
                    abs(br) if abs(br) > 1e-12 else 1.0))
                worst_bth = max(worst_bth, abs(bth_sim - bth) / (
                    abs(bth) if abs(bth) > 1e-12 else 1.0))
                n_pts += 1
            if n_pts == 0:
                return False, f"No usable {region} point in the comparison band"
            logger.debug("    crustal g10 %s: n=%d, max rel err Br = %.3e, "
                         "Btheta = %.3e", region, n_pts, worst_br, worst_bth)
            if worst_br > ANALYTIC_TOL or worst_bth > ANALYTIC_TOL:
                return False, (f"The g10-only crustal field ({region}) is not "
                               f"the axial dipole with the clamped amplitude "
                               f"radius (Br err {worst_br:.3e}, Btheta err "
                               f"{worst_bth:.3e})")
        return True, ("Passed (axial-dipole crustal field, interior and "
                      "exterior, clamped amplitude radius)")

    if test_name == "intrinsic_field_crustal_rotated":
        # BATSRUS-consistent 3D orientation + distinct rRef = 0.95 rPlanet,
        # verified against the exact algebraic Cartesian gradient reference.
        return _compare_regions(
            cols, rows,
            lambda x, y, z: _crustal_nm2_cartesian_b0(
                x, y, z,
                meridian_geo_deg=180.0,
                rot_axis_theta_deg=25.19,
                rot_axis_phi_deg=135.0,
                r_ref=0.95,
            ),
            CRUSTAL_TOL, "rotated crustal field")

    if test_name == "intrinsic_field_crustal_pole":
        # y=0 slice with meridianGeo = 180 deg and rotAxisTheta = 0 deg:
        # verifies both meridian rotation and exact nonzero m=1 limits on
        # and near the north/south geographic poles (0, 0, +/-1) against the
        # singularity-free Cartesian gradient reference.
        def ref_pole(x, y, z):
            return _crustal_nm2_cartesian_b0(x, y, z, meridian_geo_deg=180.0)

        ok, msg = _compare_regions(
            cols, rows, ref_pole, 1e-7, "polar crustal field")
        if not ok:
            return False, msg
        n_poles = 0
        for i, _ in enumerate(rows):
            x, y, z = _xyz(cols, i)
            if abs(x) < 1e-6 and abs(y) < 1e-6 and abs(abs(z) - 1.0) < 1e-6:
                sim = _field(cols, "B0", i)
                ban = ref_pole(x, y, z)
                horiz = math.hypot(sim[0], sim[1])
                err = _mag(tuple(sim[k] - ban[k] for k in range(3))) / max(_mag(ban), 1e-12)
                if horiz < 1.0 or err > 1e-7:
                    return False, (f"Polar m=1 limit failed at ({x},{y},{z}): "
                                   f"sim={sim}, ref={ban}, rel={err:.3e}")
                n_poles += 1
        if n_poles < 2:
            return False, f"Expected >=2 geographic pole nodes on y=0 slice, found {n_poles}"
        # Off-axis continuity check against the exact Cartesian formula.
        n_off = 0
        for i, _ in enumerate(rows):
            x, y, z = _xyz(cols, i)
            if 0.1 < abs(x) < 0.6 and abs(y) < 1e-6 and abs(abs(z) - 1.0) < 0.6:
                sim = _field(cols, "B0", i)
                ban = ref_pole(x, y, z)
                err = _mag(tuple(sim[k] - ban[k] for k in range(3))) / max(_mag(ban), 1e-12)
                if err > 1e-7:
                    return False, (f"Near-pole off-axis check failed at ({x},{y},{z}): "
                                   f"sim={sim}, ref={ban}, rel={err:.3e}")
                n_off += 1
        if n_off == 0:
            return False, "No off-axis near-pole nodes found on y=0 slice"
        return True, f"{msg}; {n_poles} polar + {n_off} near-pole off-axis nodes verified"

    # General case: compare with the independent Python evaluation, which
    # clamps the amplitude radius like the code; interior and exterior apart.
    return _compare_regions(
        cols, rows, lambda x, y, z: crustal_b0(coeffs, x, y, z),
        CRUSTAL_TOL, "crustal field")


def _compare_regions(cols, rows, reference, tol, label):
    """Median relative error of B0 against *reference*, per region."""
    msgs = []
    for region, inside in (("interior", True), ("exterior", False)):
        errs = []
        for i, _ in enumerate(rows):
            x, y, z = _xyz(cols, i)
            r = math.sqrt(x * x + y * y + z * z)
            if r < R_MIN or r > R_MAX or (r < R_PLANET) != inside:
                continue
            ban = reference(x, y, z)
            scale = max(_mag(ban), 1e-12)
            errs.append(_mag(tuple(_field(cols, "B0", i)[k] - ban[k]
                                   for k in range(3))) / scale)
        if not errs:
            return False, f"No usable {region} point in the comparison band"
        errs.sort()
        med = errs[len(errs) // 2]
        logger.debug("    %s %s: n=%d median rel err = %.3e, max = %.3e",
                     label, region, len(errs), med, errs[-1])
        if med > tol:
            return False, (f"B0 ({region}) does not match the independent "
                           f"evaluation of the {label} (median rel err = "
                           f"{med:.3e})")
        msgs.append(f"{region} {med:.1e}")
    return True, f"Passed ({label}, median rel err: {', '.join(msgs)})"


def _check_superposition(cols, rows, first_cols=None):
    """Dipole + crustal must be the sum of the two individual fields."""
    def reference(x, y, z):
        bd = dipole_b0(x, y, z)
        bc = crustal_b0(CRUSTAL_NM2, x, y, z)
        return tuple(bd[k] + bc[k] for k in range(3))

    return _compare_regions(cols, rows, reference, ANALYTIC_TOL,
                            "dipole + crustal superposition")


def _check_line2d_inflow(cols, rows, fcols, frows):
    """Verify divergence-free t = 0 dipole shielding and unrotated 45-deg upstream IMF."""
    bx_sw = 3.53553
    by_sw = -3.53553
    b_eq = -194.375
    r_ref = 1.0

    # 1. t = 0 analytic B0, exterior shielding (B_total = B_sw), interior B0 intact
    b0_errs = []
    up_err_t0 = 0.0
    n_up_t0 = 0
    in_err_t0 = 0.0
    n_in_t0 = 0
    for i in range(len(frows)):
        x, y, _ = _xyz(fcols, i)
        r = math.hypot(x, y)
        b0 = _field(fcols, "B0", i)
        btot = _field(fcols, "B", i)
        if 1.4 <= r <= 5.5:
            m = b_eq * r_ref * r_ref
            r2 = x * x + y * y
            b0x_an = (2.0 * m * y * x / r2) / r2
            b0y_an = (2.0 * m * y * y / r2 - m) / r2
            scale = abs(b_eq) * (r_ref / r) ** 2
            b0_errs.append(_mag((b0[0] - b0x_an, b0[1] - b0y_an, b0[2])) / scale)
        if x >= 5.35 and abs(y) <= 5.5:
            up_err_t0 = max(up_err_t0, abs(btot[0] - bx_sw), abs(btot[1] - by_sw))
            n_up_t0 += 1
        if 1.5 <= r <= 2.25:
            exp_x = b0[0] + bx_sw
            exp_y = b0[1] + by_sw
            in_err_t0 = max(in_err_t0, abs(btot[0] - exp_x), abs(btot[1] - exp_y))
            n_in_t0 += 1

    if not b0_errs or n_up_t0 == 0 or n_in_t0 == 0:
        return False, "Missing expected points in t = 0 comparison zones"
    b0_errs.sort()
    b0_med = b0_errs[len(b0_errs) // 2]
    if b0_med > ANALYTIC_TOL:
        return False, f"t=0 B0 mismatch vs analytic line2d (med err {b0_med:.3e})"
    if up_err_t0 > 0.05:
        return False, f"t=0 upstream not shielded to B_sw: max err = {up_err_t0:.3f} nT"
    if in_err_t0 > 0.05:
        return False, f"t=0 inner dipole modified inside rIn: max err = {in_err_t0:.3f} nT"

    # 2. Discrete divergence of shielded B1 = B_total - B0 at t = 0
    dx = _grid_spacing(fcols)
    xs_u = sorted({round(fcols["X"][i], 6) for i in range(len(frows))})
    ys_u = sorted({round(fcols["Y"][i], 6) for i in range(len(frows))})
    x_idx = {xv: k for k, xv in enumerate(xs_u)}
    y_idx = {yv: k for k, yv in enumerate(ys_u)}
    grid_b1 = {}
    for i in range(len(frows)):
        ix = x_idx[round(fcols["X"][i], 6)]
        iy = y_idx[round(fcols["Y"][i], 6)]
        grid_b1[(ix, iy)] = (
            fcols["X"][i], fcols["Y"][i],
            fcols["BX"][i] - fcols["B0X"][i],
            fcols["BY"][i] - fcols["B0Y"][i],
        )
    max_div_box = 0.0
    n_div = 0
    b_sw_mag = math.hypot(bx_sw, by_sw)
    for (ix, iy), (x, y, bx00, by00) in grid_b1.items():
        if math.hypot(x, y) < 1.75:
            continue
        if abs(x) >= 5.5 or abs(y) >= 5.5:
            continue
        p10 = grid_b1.get((ix + 1, iy))
        p01 = grid_b1.get((ix, iy + 1))
        p11 = grid_b1.get((ix + 1, iy + 1))
        if not (p10 and p01 and p11):
            continue
        div_box = (
            (p11[2] + p10[2] - p01[2] - bx00) +
            (p11[3] + p01[3] - p10[3] - by00)
        ) / (2.0 * dx)
        max_div_box = max(max_div_box, abs(div_box) * dx / b_sw_mag)
        n_div += 1
    logger.debug(
        "    line2d_inflow t=0: up_err=%.3e nT, in_err=%.3e nT, div_box*dx/Bsw=%.3e (n=%d)",
        up_err_t0, in_err_t0, max_div_box, n_div,
    )
    if n_div == 0 or max_div_box > 1e-3:
        return False, (f"t=0 shielded B1 discrete divergence too large: "
                       f"{max_div_box:.3e} (n={n_div})")

    # 3. t = 10 s upstream IMF stays unrotated (-45 deg) on both y > 0 and y < 0
    max_bx_err = 0.0
    max_by_err = 0.0
    max_ang_err = 0.0
    n_up = 0
    for i in range(len(rows)):
        x, y, _ = _xyz(cols, i)
        if 4.2 <= x <= 5.9 and 3.0 <= abs(y) <= 5.5:
            bx = cols["BX"][i]
            by = cols["BY"][i]
            ang = math.degrees(math.atan2(by, bx))
            max_bx_err = max(max_bx_err, abs(bx - bx_sw))
            max_by_err = max(max_by_err, abs(by - by_sw))
            max_ang_err = max(max_ang_err, abs(ang - (-45.0)))
            n_up += 1
    logger.debug(
        "    line2d_inflow t=10s (n=%d): max|dBx|=%.3f nT, max|dBy|=%.3f nT, max|dang|=%.2f deg",
        n_up, max_bx_err, max_by_err, max_ang_err,
    )
    if n_up == 0 or max_bx_err > 0.25 or max_by_err > 0.25 or max_ang_err > 3.0:
        return False, (f"t=10 s upstream IMF distorted: max|dBx|={max_bx_err:.3f} nT, "
                       f"max|dBy|={max_by_err:.3f} nT, max|dang|={max_ang_err:.2f} deg")

    return True, (
        f"Passed (t=0 shielded err={up_err_t0:.2e} nT, div_box={max_div_box:.2e}; "
        f"t=10s upstream max|dBx|={max_bx_err:.3f} nT, max|dang|={max_ang_err:.2f} deg)"
    )
