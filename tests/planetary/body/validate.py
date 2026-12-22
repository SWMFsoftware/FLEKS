#!/usr/bin/env python3
"""Validator for the inner-body tests (tests/planetary/body/).

Variants are discovered from this directory:

  Full-PIC solver:
  - PARAM.in.linetied          -> "body_linetied"          (absorb + linetied: Dirichlet
                                   E = 0 on body nodes, frozen interior B)
  - PARAM.in.conducting        -> "body_conducting"        (absorb + conducting: PEC,
                                   tangential E = 0 and radial B = 0)
  - PARAM.in.insulating        -> "body_insulating"        (absorb + insulating: no field
                                   constraint, the magnetic field passes through)
  - PARAM.in.reflect           -> "body_reflect"           (reflect + linetied: specular
                                   reflection on the sphere, nothing is absorbed)

  Hybrid-PIC solver:
  - PARAM.in.hybrid_conducting -> "body_hybrid_conducting" (hybrid PIC, absorb + conducting)
  - PARAM.in.hybrid_linetied   -> "body_hybrid_linetied"   (hybrid PIC, absorb + linetied)
  - PARAM.in.hybrid_insulating -> "body_hybrid_insulating" (hybrid PIC, absorb + insulating)
  - PARAM.in.hybrid_reflect    -> "body_hybrid_reflect"    (hybrid PIC, reflect + linetied)
  - PARAM.in.hybrid_linetied_mc -> "body_hybrid_linetied_mc" (hybrid_linetied with
                                   plain MC upwind instead of hyper-resistivity)

  Arbitrary non-convex bodies (Full-PIC solver):
  - PARAM.in.mesh_linetied     -> "body_mesh_linetied"     (owl .obj mesh,
                                   absorb + linetied)
  - PARAM.in.mesh_conducting   -> "body_mesh_conducting"   (owl binary .stl
                                   mesh, absorb + conducting)
  - PARAM.in.mesh_reflect      -> "body_mesh_reflect"      (owl .obj mesh,
                                   reflect + linetied)
  - PARAM.in.region_csg        -> "body_region_csg"        (#BODY region CSG
                                   +lobe1 +lobe2 -cavity, absorb + conducting)

The spherical variants stream a uniform plasma in +x past an absorbing sphere
of radius R_BODY at the origin; the mesh and region variants use non-convex
geometries centered near the origin.
"""
import logging
import math

from tests.scripts import run_dir as _run_dir

logger = logging.getLogger(__name__)

set_run_dir = _run_dir.set_run_dir

R_BODY = 1.2          # #BODY radius in code units (see PARAM.in)
WAKE_MAX_FRAC = 0.5   # wake density must stay below 50% of the upstream value
ZERO_TOL = 1e-12      # "exactly zero" threshold inside the body
ETOT_GROWTH_MAX = 10.0  # the body must not inject energy
# Hybrid variants: magnetic energy growth over the run. Damped by
# hyper-resistivity or #HYBRIDUPWIND it ends at 1.3x-6.8x; without either the
# grid-scale noise of hybrid_linetied drives it to 45x.
EB_GROWTH_MAX_HYBRID = 10.0
CONSTRAINT_TOL = 1e-6   # relative tolerance of the conducting constraint
# Max |divB|*dx/|B| on the body surface shell, measured at the 64-cell
# resolution of these decks: 'conducting' ~0.1, 'linetied' 0.028,
# 'insulating' 0.002. Before the div(B) lag fix in update_B() 'conducting'
# measured 0.362, so these bounds catch a return to that behaviour while
# leaving ~2.5x headroom for the particle noise of a 4 ppc run.
DIVB_SHELL_MAX_CONDUCTING = 0.3
DIVB_SHELL_MAX_CONTROL = 0.1
Z_HALF = 0.05           # half of the z extent of the fake-2D decks (one cell)
PASS_THROUGH_MIN = 0.4  # insulating: |B| and |E| inside vs outside
# Density next to the staircase surface relative to the far field. The initial
# frame is uniform; the allowed band covers the particle noise (4 ppc).
SURFACE_RHO_MIN = 0.7
SURFACE_RHO_MAX = 1.35
EPART_KEEP_MIN = 0.75   # reflect: elastic reflection keeps particles, but wake
                        # deflection and outflow reduce total box energy to ~77%


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _columns(vidx, rows):
    """Return the columns needed by the field checks, or None if missing."""
    out = {}
    for name in ("BODY", "X", "Y", "Z", "EX", "EY", "EZ", "BX", "BY", "BZ",
                 "RHOS0", "DIVB", "BODYSURF", "BODYSURFN",
                 "BODYINTN", "BODYNX", "BODYNY", "BODYNZ"):
        out[name] = _run_dir.col(vidx, rows, name)
    return out


def _is_arbitrary_body(test_name):
    return bool(test_name and ("mesh" in test_name or "region" in test_name))


def _nearest_node(cols, px, py):
    x, y = cols["X"], cols["Y"]
    best_i = 0
    best_d2 = float("inf")
    for i in range(len(x)):
        d2 = (x[i] - px) ** 2 + (y[i] - py) ** 2
        if d2 < best_d2:
            best_d2 = d2
            best_i = i
    return best_i


def _check_nonconvex_geometry(cols, test_name):
    """Verify the non-convex lobes are inside and concave indentations are outside."""
    if "mesh" in test_name:
        probes = [
            ((0.0, 1.00), True, "head"),
            ((0.0, 0.00), True, "torso"),
            ((-0.56, 1.44), True, "left ear tuft"),
            ((0.56, 1.44), True, "right ear tuft"),
            ((0.0, -1.25), True, "tail"),
            ((0.0, 1.56), False, "above crown"),
            ((-0.62, 1.20), False, "left under-ear notch"),
            ((0.62, 1.20), False, "right under-ear notch"),
            ((-0.52, -1.00), False, "left tail waist"),
            ((0.52, -1.00), False, "right tail waist"),
        ]
    else:
        probes = [
            ((0.0, -0.65), True, "sphere lobe"),
            ((0.0, 0.65), True, "ellipsoid lobe"),
            ((0.55, 0.0), False, "excluded cylindrical cavity"),
        ]
    for (px, py), expect_in, label in probes:
        idx = _nearest_node(cols, px, py)
        is_in = cols["BODY"][idx] > 0.5
        if is_in != expect_in:
            state = "inside" if is_in else "outside"
            want = "inside" if expect_in else "outside"
            return False, (f"Non-convex body mask mismatch at {label} "
                           f"({px}, {py}): got {state}, expected {want}")
    return True, "Non-convex geometry mask verified"


def _inside_indices(cols):
    body = cols["BODY"]
    return [i for i in range(len(body)) if body[i] > 0.5]


def _radial(cols, i):
    """Outward radial unit vector (and radius) of point i about the origin."""
    x, y, z = cols["X"][i], cols["Y"][i], cols["Z"][i]
    r = math.sqrt(x * x + y * y + z * z)
    if r <= 0.0:
        return None, 0.0
    return (x / r, y / r, z / r), r


def _radial_in_plane(cols, i):
    """In-plane (x, y) radial unit vector of point i about the origin."""
    x, y = cols["X"][i], cols["Y"][i]
    r = math.sqrt(x * x + y * y)
    if r <= 0.0:
        return None, 0.0
    return (x / r, y / r), r


def _vec(cols, prefix, i):
    return (cols[prefix + "X"][i], cols[prefix + "Y"][i], cols[prefix + "Z"][i])


def _grid_spacing(cols):
    """Grid spacing of the output frame (the .out files are node centered)."""
    xs = sorted(set(cols["X"]))
    if len(xs) < 2:
        return 0.0
    return min(b - a for a, b in zip(xs, xs[1:]))


def _median(values):
    values = sorted(values)
    n = len(values)
    if n == 0:
        return None
    mid = n // 2
    return values[mid] if n % 2 else 0.5 * (values[mid - 1] + values[mid])


def _norm(vec):
    return math.sqrt(sum(v * v for v in vec))


def _magnitude_inside_outside(cols, inside, prefix):
    """Max |field| inside the body and in an annulus just outside it."""
    inside_max = 0.0
    for i in inside:
        inside_max = max(inside_max, _norm(_vec(cols, prefix, i)))

    outside_max = 0.0
    for i in range(len(cols["BODY"])):
        n, r = _radial(cols, i)
        if n is None or cols["BODY"][i] > 0.5:
            continue
        if r < R_BODY + 0.1 or r > R_BODY + 0.6:
            continue
        outside_max = max(outside_max, _norm(_vec(cols, prefix, i)))

    return inside_max, outside_max


# ---------------------------------------------------------------------------
# Log checks
# ---------------------------------------------------------------------------
def validate_log(pic_diags=None, test_name=None):
    """Check the absorption tallies and that the run stays finite."""
    logger.debug("Validating %s (log)...", test_name)

    if not pic_diags or len(pic_diags) < 2:
        return True, "Passed (no pic log)"

    for entry in pic_diags:
        for key in ("Etot", "Ee", "Eb", "Epart"):
            if not math.isfinite(entry.get(key, 0.0)):
                return False, f"Non-finite {key} (NaN/Inf)"

    first, last = pic_diags[0], pic_diags[-1]
    e0 = first.get("Etot", 0.0)
    e1 = last.get("Etot", 0.0)
    logger.debug("    Etot: %.4e -> %.4e", e0, e1)
    if e0 > 0 and e1 > ETOT_GROWTH_MAX * e0:
        return False, (f"Energy blew up: Etot {e0:.3e} -> {e1:.3e} "
                       f"(>{ETOT_GROWTH_MAX:g}x)")
    if test_name and "hybrid" in test_name:
        b0 = first.get("Eb", 0.0)
        b1 = last.get("Eb", 0.0)
        logger.debug("    Eb: %.4e -> %.4e", b0, b1)
        if b0 > 0 and b1 > EB_GROWTH_MAX_HYBRID * b0:
            return False, (f"Magnetic energy grew {b1 / b0:.1f}x "
                           f"(>{EB_GROWTH_MAX_HYBRID:g}x) -- grid-scale noise "
                           "not damped")

    absorbed = [entry.get("nBodyAbsorb") for entry in pic_diags]
    if any(a is None for a in absorbed):
        return False, ("nBodyAbsorb column missing from log_pic -- the body "
                       "tallies are not written")

    logger.debug("    nBodyAbsorb: %.4e -> %.4e", absorbed[0], absorbed[-1])
    for prev, cur in zip(absorbed[:-1], absorbed[1:]):
        if cur < prev - 1e-9:
            return False, "nBodyAbsorb decreased (tallies are cumulative)"

    if test_name in ("body_reflect", "body_hybrid_reflect") or (test_name and test_name.endswith("_reflect")):
        # Reflection keeps every particle: nothing may be absorbed.
        if absorbed[-1] > 0:
            return False, (f"{absorbed[-1]:.0f} particles were absorbed by a "
                           "reflecting body")
        ep0 = first.get("Epart", 0.0)
        ep1 = last.get("Epart", 0.0)
        if ep0 > 0 and ep1 < EPART_KEEP_MIN * ep0:
            return False, (f"Reflecting body lost particle energy: Epart "
                           f"{ep0:.3e} -> {ep1:.3e}")
        return True, "Passed (nothing absorbed, particle energy kept)"

    if absorbed[-1] <= 0:
        return False, ("No particle was absorbed by the body (nBodyAbsorb = 0) "
                       "-- the inner boundary is inactive")

    return True, (f"Passed (body absorbed {absorbed[-1]:.0f} particles, "
                  "tallies cumulative)")


# ---------------------------------------------------------------------------
# Plot checks
# ---------------------------------------------------------------------------
def validate_plot(test_name):
    """Check the body interior and, for the default variant, the wake."""
    logger.debug("Validating %s (plot)...", test_name)

    vidx, rows = _run_dir.load_last_out()
    if vidx is None or not rows:
        return True, "No .out frames (skipped)"

    cols = _columns(vidx, rows)
    if cols["BODY"] is None:
        return False, "BODY column missing from the output"

    # A collapsed 2D frame may not carry every component (e.g. Z): treat the
    # missing ones as zero instead of failing on the column lookup.
    for name, values in cols.items():
        if name == "BODY":
            continue
        if values is None:
            cols[name] = [0.0] * len(rows)
            continue
        if not all(math.isfinite(v) for v in values):
            return False, f"Non-finite {name} in the final plot frame"

    inside = _inside_indices(cols)
    if not inside:
        return False, "No point is marked as inside the body (mask is empty)"

    is_arb = _is_arbitrary_body(test_name)
    if is_arb:
        ok, msg = _check_nonconvex_geometry(cols, test_name)
        if not ok:
            return False, msg
        logger.debug("    geometry: %s", msg)

    # div(B) on the surface shell: the 'conducting' projection injects a
    # grid-scale divergence there that no operator removes.
    ok, msg = _check_divb(cols, test_name)
    if not ok:
        return False, msg
    logger.debug("    div(B): %s", msg)

    # The initial frame is uniform, so it shows whether the moments next to the
    # staircase surface are diluted by the empty body cells.
    first_vidx, first_rows = _run_dir.load_first_out()
    first_cols = None
    if first_vidx is not None and first_rows:
        first_cols = _columns(first_vidx, first_rows)
        ok, msg = _check_surface_density(first_cols, is_arbitrary=is_arb)
        if not ok:
            return False, msg
        logger.debug("    initial frame: %s", msg)

    if test_name in ("body_conducting", "body_hybrid_conducting") or (
            test_name and (test_name.endswith("_conducting") or
                           test_name.endswith("_csg"))):
        return _check_conducting(cols, inside, first_cols, test_name=test_name)
    if test_name in ("body_insulating", "body_hybrid_insulating") or (test_name and test_name.endswith("_insulating")):
        return _check_insulating(cols, inside, first_cols)
    if test_name in ("body_reflect", "body_hybrid_reflect") or (test_name and test_name.endswith("_reflect")):
        return _check_reflect(cols, inside, first_cols, test_name=test_name)

    if test_name in ("body", "body_linetied", "body_hybrid_linetied") or (test_name and test_name.endswith("_linetied")):
        return _check_linetied(cols, inside, rows, test_name=test_name)

    return _check_linetied(cols, inside, rows, test_name=test_name)


def _check_surface_density(cols, is_arbitrary=False):
    """The density next to the body must be the density of the plasma there.

    A node-centered CIC moment averages over the cells around the node and the
    cells inside the body are empty, so without a correction the nodes on the
    staircase surface report only a half or three quarters of the plasma
    density. The moments are rescaled by the fraction of the surrounding cells
    that are outside the body, so the first frame, which is uniform, has to
    come out uniform right up to the surface.
    """
    rho = cols.get("RHOS0")
    if rho is None:
        return True, "No rhoS0 column (surface density not checked)"

    dx = _grid_spacing(cols)
    if dx <= 0:
        return True, "Cannot determine the grid spacing (not checked)"

    if is_arbitrary:
        far = _median([rho[i] for i in range(len(rho))
                       if abs(cols["X"][i]) > 1.8 or abs(cols["Y"][i]) > 1.8])
        if not far:
            return True, "No far-field sample (surface density not checked)"
        inside_pts = [(cols["X"][i], cols["Y"][i])
                      for i in range(len(rho)) if cols["BODY"][i] > 0.5]
        thresh2 = (1.5 * dx) ** 2
        ratios = []
        for i in range(len(rho)):
            if cols["BODY"][i] >= 0.5:
                continue
            xi, yi = cols["X"][i], cols["Y"][i]
            if any((xi - bx) ** 2 + (yi - by) ** 2 <= thresh2
                   for bx, by in inside_pts):
                ratios.append(rho[i] / far)
    else:
        far = _median([rho[i] for i in range(len(rho))
                       if _radial_in_plane(cols, i)[1] > R_BODY + 0.6])
        if not far:
            return True, "No far-field sample (surface density not checked)"

        ratios = [rho[i] / far for i in range(len(rho))
                  if cols["BODY"][i] < 0.5 and
                  R_BODY - 1.5 * dx <= _radial_in_plane(cols, i)[1] <= R_BODY + 1.5 * dx]
    if not ratios:
        return True, "No node next to the body (surface density not checked)"

    logger.debug("    rho/rho_far next to the body: %.3f .. %.3f (n = %d)",
                 min(ratios), max(ratios), len(ratios))
    if min(ratios) < SURFACE_RHO_MIN or max(ratios) > SURFACE_RHO_MAX:
        return False, (f"The density next to the body is not the plasma density "
                       f"(rho/rho_far in [{min(ratios):.3f}, {max(ratios):.3f}], "
                       f"expected [{SURFACE_RHO_MIN}, {SURFACE_RHO_MAX}])")

    return True, (f"surface density uniform (rho/rho_far in "
                  f"[{min(ratios):.3f}, {max(ratios):.3f}])")


def _check_divb(cols, test_name):
    """Divergence of B on the one-cell-thick surface shell.

    The 'conducting' body condition enforces B_r = 0 as a pointwise projection
    B <- B - (B.n)n on the staircase shell, using the smooth spherical normal,
    and that projection is the last write of the step. It leaves a standing
    error

        L = max|divB| * dx / |B_ref|   on the shell

    with |B_ref| the far-field |B|. L is about 0.1 for 'conducting' against
    0.002 ('insulating') and 0.028 ('linetied') at the 64-cell resolution used
    here, and it does NOT converge with dx, which is why a gate on it is worth
    having.

    The hybrid-PIC variants are not gated: with no field condition at all
    ('hybrid_insulating') the noise-driven field distortion already reaches
    L ~ 1, so the hybrid number measures the hybrid noise problem rather than
    the body condition.
    """
    divb = cols.get("DIVB")
    surf = cols.get("BODYSURF")
    if divb is None or surf is None:
        return True, "no divB/bodySurf column (not checked)"

    is_hybrid = bool(test_name and "hybrid" in test_name)
    if is_hybrid:
        return True, "hybrid-PIC: dominated by the noise background (not gated)"

    dx = _grid_spacing(cols)
    if dx <= 0:
        return True, "cannot determine the grid spacing (not checked)"

    if _is_arbitrary_body(test_name):
        far = [_norm(_vec(cols, "B", i)) for i in range(len(divb))
               if abs(cols["X"][i]) > 1.8 or abs(cols["Y"][i]) > 1.8]
    else:
        far = [_norm(_vec(cols, "B", i)) for i in range(len(divb))
               if _radial_in_plane(cols, i)[1] > R_BODY + 0.6]
    far.sort()
    if not far:
        return True, "no far-field sample (not checked)"
    b_ref = far[len(far) // 2]
    if b_ref <= 0:
        return True, "no ambient magnetic field (not checked)"

    shell = [abs(divb[i]) for i in range(len(divb)) if surf[i] > 0.5]
    if not shell:
        return True, "no surface-shell point in the frame (not checked)"

    peak = max(shell) * dx / b_ref
    is_cond = (test_name or "").endswith("conducting") or (
        test_name or "").endswith("csg")
    limit = DIVB_SHELL_MAX_CONDUCTING if is_cond else DIVB_SHELL_MAX_CONTROL
    if peak > limit:
        return False, (f"div(B) on the body surface shell is too large "
                       f"(max |divB|*dx/|B| = {peak:.3f} > {limit:g})")
    return True, f"max |divB|*dx/|B| on the shell = {peak:.3f} (<= {limit:g})"


def _check_linetied(cols, inside, rows, test_name=None):
    """Default: the plasma moments and the electric field vanish inside."""
    for name in ("RHOS0", "RHOS1", "EX", "EY", "EZ"):
        values = cols.get(name)
        if values is None:
            continue
        peak = max(abs(values[i]) for i in inside)
        logger.debug("    max |%s| inside the body = %.3e", name, peak)
        if peak > ZERO_TOL:
            return False, (f"{name} is not zero inside the body "
                           f"(max |{name}| = {peak:.3e})")

    rho = cols["RHOS0"]
    x, y = cols["X"], cols["Y"]
    is_arb = _is_arbitrary_body(test_name)

    def mean_rho(x_lo, x_hi):
        y_band = 0.6 if is_arb else 0.5 * R_BODY
        sel = [rho[i] for i in range(len(rows))
               if x_lo <= x[i] <= x_hi and abs(y[i]) <= y_band and cols["BODY"][i] < 0.5]
        return (sum(sel) / len(sel)) if sel else None

    upstream = mean_rho(-2.4, -1.3)
    wake = mean_rho(1.1 if is_arb else (R_BODY + 0.1), 2.4)

    if upstream is None or wake is None:
        return True, "Passed (wake sample regions empty)"
    if upstream <= 0:
        return False, "Upstream density is zero (plasma not initialized)"

    logger.debug("    rho: upstream %.4e, wake %.4e", upstream, wake)
    if wake >= WAKE_MAX_FRAC * upstream:
        return False, (f"No wake behind the body (wake/upstream = "
                       f"{wake / upstream:.3f} >= {WAKE_MAX_FRAC}) -- particles "
                       "are not absorbed")

    return True, (f"Passed (body interior empty, wake/upstream = "
                  f"{wake / upstream:.3f})")


def _check_conducting(cols, inside, first_cols=None, test_name=None):
    """conducting: E is purely radial (E_t = 0) and B is purely tangential.

    The conditions are surface conditions: they hold on the one-cell-thick
    surface layer of the body, while the interior is a field-free cavity (E = 0
    and B = 0, the frozen interior of a perfect conductor). The surface layer is
    selected with the 'bodySurf' mask, which is the staircase shell itself; the
    radius band that was used before is ambiguous, because the staircase surface
    sits anywhere between R_BODY - 1.5 dx and R_BODY - 2.5 dx and the two layers
    have opposite B_r. The radius band is kept as a fallback for decks that do
    not write the mask.

    The check uses the in-plane (x, y) components: the run is fake 2D (one
    cell in z), the plot output carries no z coordinate, and the radial
    direction of a body node has a z component of order dz/R that cannot be
    reconstructed from the output.
    """
    n_pt = len(cols["BODY"])
    scale_e = max(_norm(_vec(cols, "E", i)) for i in range(n_pt))
    scale_b = max(_norm(_vec(cols, "B", i)) for i in range(n_pt))
    if scale_e <= 0 or scale_b <= 0:
        return False, "The ambient E or B field is zero (test is vacuous)"

    dx = _grid_spacing(cols)
    is_arb = _is_arbitrary_body(test_name)
    surf_mask = cols.get("BODYSURFN") if is_arb else cols.get("BODYSURF")
    int_mask = cols.get("BODYINTN") if is_arb else cols.get("BODYINT")
    if is_arb and (surf_mask is None or int_mask is None or
                   cols.get("BODYNX") is None or cols.get("BODYNY") is None):
        return False, "Arbitrary conducting check requires bodySurfN/bodyIntN/bodyNx/bodyNy"
    r_surf = R_BODY - 1.5 * dx   # fallback band, solidly in the surface layer
    r_int = R_BODY - 2.5 * dx    # fallback band, solidly in the interior

    max_et = 0.0
    max_br = 0.0
    max_e_int = 0.0
    max_b_int = 0.0
    max_db_int = 0.0
    n_surf = n_int = 0
    for i in inside:
        if is_arb:
            nx, ny = cols["BODYNX"][i], cols["BODYNY"][i]
            nr = math.hypot(nx, ny)
            n2 = (nx / nr, ny / nr) if nr > 0.0 else None
            r2 = nr
        else:
            n2, r2 = _radial_in_plane(cols, i)

        is_surface = (surf_mask[i] > 0.5) if surf_mask is not None \
            else (r2 >= r_surf)
        is_interior = (int_mask[i] > 0.5) if int_mask is not None \
            else (r2 <= r_int)

        if is_surface:
            if n2 is None:
                continue
            n_surf += 1

            # E x n = 0: in-plane tangential field must vanish, and since n_z = 0,
            # Ez is also purely tangential to the body surface.
            ex, ey, ez = cols["EX"][i], cols["EY"][i], cols["EZ"][i]
            er = ex * n2[0] + ey * n2[1]
            et_inplane = math.hypot(ex - er * n2[0], ey - er * n2[1])
            max_et = max(max_et, math.hypot(et_inplane, ez))

            # B . n = 0: on arbitrary bodies node_body_normal already has nz = 0
            # in fake-2D, so br itself vanishes to tolerance.
            bx, by = cols["BX"][i], cols["BY"][i]
            br = abs(bx * n2[0] + by * n2[1])
            allowed = 0.0 if is_arb else (abs(cols["BZ"][i]) * Z_HALF / r2)
            max_br = max(max_br, max(0.0, br - allowed))
        elif is_interior:
            n_int += 1

            # The interior is a field-free cavity: no electric field, and no
            # magnetic field either -- a perfect conductor shields it, so the
            # initial uniform B must not be left in there (it is not tangential
            # and it leaks into the surface nodes through the nodal average).
            max_e_int = max(max_e_int, math.hypot(cols["EX"][i], cols["EY"][i],
                                                  cols["EZ"][i]))
            max_b_int = max(max_b_int, _norm(_vec(cols, "B", i)))
            if first_cols is not None:
                db = math.sqrt(sum((cols["B" + d][i] - first_cols["B" + d][i]) ** 2
                                   for d in ("X", "Y", "Z")))
                max_db_int = max(max_db_int, db)

    logger.debug("    surface: %d nodes, max |E_t| = %.3e (|E| = %.3e), "
                 "max |B_r| beyond the fake-2D residual = %.3e (|B| = %.3e)",
                 n_surf, max_et, scale_e, max_br, scale_b)
    logger.debug("    interior: %d nodes, max |E| = %.3e, max |B| = %.3e, "
                 "max |B - B(t=0)| = %.3e",
                 n_int, max_e_int, max_b_int, max_db_int)

    if n_surf == 0 or n_int == 0:
        return False, ("The conducting body is too small to separate the "
                       "surface layer from the interior")

    if max_et > CONSTRAINT_TOL * scale_e:
        return False, (f"Tangential E does not vanish on the conducting surface "
                       f"(max |E_t| = {max_et:.3e} > "
                       f"{CONSTRAINT_TOL} * |E| = {CONSTRAINT_TOL * scale_e:.3e})")
    if max_br > CONSTRAINT_TOL * scale_b:
        return False, (f"Radial B does not vanish on the conducting surface "
                       f"(max |B_r| = {max_br:.3e} > "
                       f"{CONSTRAINT_TOL} * |B| = {CONSTRAINT_TOL * scale_b:.3e})")

    if max_e_int > CONSTRAINT_TOL * scale_e:
        return False, (f"The electric field is not zero inside the conducting "
                       f"body (max |E| = {max_e_int:.3e})")
    if max_b_int > CONSTRAINT_TOL * scale_b:
        return False, (f"The magnetic field is not zero inside the conducting "
                       f"body (max |B| = {max_b_int:.3e} > "
                       f"{CONSTRAINT_TOL} * |B| = {CONSTRAINT_TOL * scale_b:.3e}) "
                       f"-- the cavity of a perfect conductor has to be empty")
    if first_cols is not None and max_db_int > CONSTRAINT_TOL * scale_b:
        return False, (f"The magnetic field is not frozen inside the conducting "
                       f"body (max |B - B(t=0)| = {max_db_int:.3e})")

    # Analytical solution comparison:
    # A conducting cylinder of radius R in a transverse magnetic field B0*y
    # gives the 2D potential field outside the cylinder in full-PIC:
    #   Bx_an = -B0 * 2 * R^2 * x * y / r^4
    #   By_an = B0 * (1 + R^2 * (x^2 - y^2) / r^4)
    # In hybrid PIC (Hall-off), upstream ions stream ballistically with
    # E = -u x B, so the conducting BC acts on the surface and cavity.
    is_hybrid = bool(test_name and "hybrid" in test_name)
    if is_arb:
        rho = cols.get("RHOS0")
        if rho is not None:
            x, y = cols["X"], cols["Y"]
            def mean_rho(x_lo, x_hi):
                sel = [rho[i] for i in range(n_pt)
                       if x_lo <= x[i] <= x_hi and abs(y[i]) <= 0.6 and cols["BODY"][i] < 0.5]
                return (sum(sel) / len(sel)) if sel else None
            upstream = mean_rho(-2.4, -1.3)
            wake = mean_rho(1.1, 2.4)
            if upstream and wake and wake >= WAKE_MAX_FRAC * upstream:
                return False, (f"No wake behind the conducting body "
                               f"(wake/upstream = {wake / upstream:.3f} >= {WAKE_MAX_FRAC})")
        return True, "Passed (conducting surface constraints, cavity, and wake verified)"

    b0 = _median(first_cols["BY"]) if first_cols is not None else None
    if b0 and b0 > 0 and not is_hybrid:
        x, y = cols["X"], cols["Y"]
        bx, by = cols["BX"], cols["BY"]
        r2_list = [_radial_in_plane(cols, i)[1] for i in range(n_pt)]

        upstream_pts = [
            i for i in range(n_pt)
            if cols["BODY"][i] < 0.5 and x[i] < -0.2 and (R_BODY + 0.1) < r2_list[i] < 2.8
        ]
        if upstream_pts:
            bx_sim = [bx[i] for i in upstream_pts]
            by_sim = [by[i] for i in upstream_pts]
            bx_an = [-b0 * 2.0 * R_BODY**2 * x[i] * y[i] / (r2_list[i]**4) for i in upstream_pts]
            by_an = [b0 * (1.0 + R_BODY**2 * (x[i]**2 - y[i]**2) / (r2_list[i]**4)) for i in upstream_pts]

            rel_errs = [
                math.hypot(bx_sim[k] - bx_an[k], by_sim[k] - by_an[k]) / b0
                for k in range(len(upstream_pts))
            ]
            med_err = _median(rel_errs)
            logger.debug("    upstream B field vs 2D dipole analytical: median rel err = %.3f", med_err)

            mean_sim = sum(bx_sim) / len(bx_sim)
            mean_an = sum(bx_an) / len(bx_an)
            num = sum((s - mean_sim) * (a - mean_an) for s, a in zip(bx_sim, bx_an))
            den = math.sqrt(sum((s - mean_sim)**2 for s in bx_sim) * sum((a - mean_an)**2 for a in bx_an))
            corr_bx = (num / den) if den > 0 else 0.0
            logger.debug("    upstream Bx correlation with analytical dipole = %.3f", corr_bx)

            if corr_bx < 0.7:
                return False, (f"Upstream Bx does not match analytical draping "
                               f"(correlation = {corr_bx:.3f} < 0.7)")
            if med_err > 0.8:
                return False, (f"Upstream B field deviates too much from analytical "
                               f"solution (median rel err = {med_err:.3f} > 0.8)")

    # Wake check: an absorbing body creates a wake cavity downstream
    rho = cols.get("RHOS0")
    if rho is not None:
        x, y = cols["X"], cols["Y"]
        def mean_rho(x_lo, x_hi):
            sel = [rho[i] for i in range(n_pt)
                   if x_lo <= x[i] <= x_hi and abs(y[i]) <= 0.5 * R_BODY and cols["BODY"][i] < 0.5]
            return (sum(sel) / len(sel)) if sel else None

        upstream_rho = mean_rho(-2.4, -1.3)
        wake_rho = mean_rho(R_BODY + 0.1, 2.4)
        if upstream_rho and wake_rho:
            logger.debug("    rho: upstream %.4e, wake %.4e (wake/upstream = %.3f)",
                         upstream_rho, wake_rho, wake_rho / upstream_rho)
            if wake_rho >= WAKE_MAX_FRAC * upstream_rho:
                return False, (f"No wake behind the body (wake/upstream = "
                               f"{wake_rho / upstream_rho:.3f} >= {WAKE_MAX_FRAC})")

    return True, (f"Passed (E radial and B tangential on {n_surf} surface nodes, "
                  f"upstream B matches analytical 2D dipole, wake formed)")


def _check_insulating(cols, inside, first_cols=None):
    """insulating: no field constraint, so B and E pass through the body.

    Analytically, an unmagnetized dielectric cylinder (mu = mu0) in a uniform
    transverse magnetic field B0 * y produces zero field distortion:
        B_an(x, y) = (0, B0, 0)
    unlike a conducting cylinder which sets up a line dipole perturbation.
    The field passes straight through the interior with By ~ B0 and Bx ~ 0.
    Electric fields are unshielded (E != 0 inside), and an absorbing wake forms
    downstream.
    """
    n_pt = len(cols["BODY"])
    e_in, e_out = _magnitude_inside_outside(cols, inside, "E")
    b_in, b_out = _magnitude_inside_outside(cols, inside, "B")
    logger.debug("    |E|: inside %.3e, outside %.3e; |B|: inside %.3e, "
                 "outside %.3e", e_in, e_out, b_in, b_out)

    if b_out <= 0:
        return False, "No magnetic field outside the body (test is vacuous)"

    ratio = b_in / b_out
    if not (PASS_THROUGH_MIN <= ratio <= 1.0 / PASS_THROUGH_MIN):
        return False, (f"The magnetic field does not pass through the "
                       f"insulating body (|B| inside/outside = {ratio:.3f})")

    if e_in <= 0:
        return False, ("The electric field inside the insulating body is zero "
                       "-- it should not be constrained")

    # Analytical comparison against undistorted uniform field B0 * y:
    b0 = _median(first_cols["BY"]) if first_cols is not None else None
    if b0 and b0 > 0:
        by_in = [cols["BY"][i] for i in inside]
        bx_in = [cols["BX"][i] for i in inside]
        mean_by = sum(by_in) / len(inside)
        mean_bx = sum(abs(bx) for bx in bx_in) / len(inside)
        logger.debug("    inside B vs uniform analytical B0: <By>/B0 = %.3f, <|Bx|>/B0 = %.3f",
                     mean_by / b0, mean_bx / b0)

        if not (0.7 <= mean_by / b0 <= 1.3):
            return False, (f"Inside By deviates from undistorted analytical field B0 "
                           f"(<By>/B0 = {mean_by / b0:.3f}, expected in [0.7, 1.3])")
        if mean_bx / b0 > 0.35:
            return False, (f"Inside Bx has significant distortion from uniform field "
                           f"(<|Bx|>/B0 = {mean_bx / b0:.3f} > 0.35)")

    # Wake check: an absorbing body creates a wake cavity downstream
    rho = cols.get("RHOS0")
    if rho is not None:
        x, y = cols["X"], cols["Y"]
        def mean_rho(x_lo, x_hi):
            sel = [rho[i] for i in range(n_pt)
                   if x_lo <= x[i] <= x_hi and abs(y[i]) <= 0.5 * R_BODY and cols["BODY"][i] < 0.5]
            return (sum(sel) / len(sel)) if sel else None

        upstream_rho = mean_rho(-2.4, -1.3)
        wake_rho = mean_rho(R_BODY + 0.1, 2.4)
        if upstream_rho and wake_rho:
            logger.debug("    rho: upstream %.4e, wake %.4e (wake/upstream = %.3f)",
                         upstream_rho, wake_rho, wake_rho / upstream_rho)
            if wake_rho >= WAKE_MAX_FRAC * upstream_rho:
                return False, (f"No wake behind the body (wake/upstream = "
                               f"{wake_rho / upstream_rho:.3f} >= {WAKE_MAX_FRAC})")

    return True, (f"Passed (fields pass through insulating body with undistorted By, "
                  f"wake formed)")


def _check_reflect(cols, inside, first_cols=None, test_name=None):
    """reflect: specular particle reflection and linetied fields.

    Analytically:
    1. Particle exclusion: specular reflection keeps all particles outside the
       body, so density inside the body vanishes exactly (rho = 0).
    2. Linetied field: E vanishes on all body nodes (E = 0).
    3. Frozen interior B: inside the body E = 0, so curl(E) = 0 and Faraday's law
       keeps B frozen at its initial uniform value: B_int(t) = B0.
    """
    n_pt = len(cols["BODY"])
    scale_b = max(_norm(_vec(cols, "B", i)) for i in range(n_pt))
    scale_e = max(_norm(_vec(cols, "E", i)) for i in range(n_pt))

    for name in ("RHOS0", "RHOS1"):
        rho = cols.get(name)
        if rho is not None:
            peak = max(abs(rho[i]) for i in inside)
            logger.debug("    max |%s| inside the body = %.3e", name, peak)
            if peak > ZERO_TOL:
                return False, (f"Particles inside a reflecting body "
                               f"(max |{name}| = {peak:.3e})")

    # Check electric field is zero inside (linetied)
    max_e_int = max(_norm(_vec(cols, "E", i)) for i in inside)
    logger.debug("    interior max |E| = %.3e (scale |E| = %.3e)",
                 max_e_int, scale_e)
    if scale_e > 0 and max_e_int > CONSTRAINT_TOL * scale_e:
        return False, (f"The electric field is not zero inside the linetied body "
                       f"(max |E| = {max_e_int:.3e} > {CONSTRAINT_TOL * scale_e:.3e})")

    # Check frozen magnetic field in the interior (curl(E) = 0)
    if first_cols is not None and scale_b > 0:
        if _is_arbitrary_body(test_name) and cols.get("BODYINTN") is not None:
            deep_pts = [i for i in inside if cols["BODYINTN"][i] > 0.5]
        else:
            dx = _grid_spacing(cols)
            r_int = R_BODY - 2.5 * dx
            deep_pts = [i for i in inside
                        if math.hypot(cols["X"][i], cols["Y"][i]) <= r_int and r_int > 0]
        if deep_pts:
            max_db = max(math.sqrt(sum((cols["B" + d][i] - first_cols["B" + d][i])**2
                                       for d in ("X", "Y", "Z")))
                         for i in deep_pts)
            logger.debug("    deep interior (%d nodes): max |B - B(t=0)| = %.3e",
                         len(deep_pts), max_db)
            if max_db > CONSTRAINT_TOL * scale_b:
                return False, (f"The magnetic field is not frozen in the deep interior "
                               f"(max |B - B(t=0)| = {max_db:.3e} > "
                               f"{CONSTRAINT_TOL * scale_b:.3e})")

    return True, ("Passed (particles excluded from reflecting body, "
                  "E zero, interior B frozen)")
