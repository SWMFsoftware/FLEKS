"""Static PIC-fluid interface: field response and charge correction (Phase 2).

Run with python3 check_interface.py [response|scatter|energy|charge ...]. Needs
NumPy only and takes some seconds. No particle crosses the interface.

Units: dx = 1, 4*pi is absorbed into charge and fields. Cells (i, j) hold fluid
moments and charge, node (i, j) is the lower left corner of cell (i, j). The
grid is periodic. The stencils are those of FLEKS: bilinear weights between
particles and nodes for E and J, bilinear weights between particles and cell
centers for the charge, and the mean over the corners of a cell for the fluid.
"""

import sys

import numpy as np

EYE = np.eye(3)


# ----------------------------------------------------------------- materials
def weights(x, shape):
    """Bilinear weights of positions x (2, p): index (4, p), w, dw/dx, dw/dy."""
    lo = np.floor(x).astype(int)
    a, b = x - lo
    i, j = lo
    n, m = shape
    index = np.stack(
        [((i + di) % n) * m + (j + dj) % m for di in (0, 1) for dj in (0, 1)]
    )
    w = np.stack([(1 - a) * (1 - b), (1 - a) * b, a * (1 - b), a * b])
    dx = np.stack([-(1 - b), -b, 1 - b, b])
    dy = np.stack([-(1 - a), 1 - a, -a, a])
    return index, w, dx, dy


def assemble(index, left, right, size):
    out = np.zeros(size * size)
    for r in range(4):
        for s in range(4):
            np.add.at(out, index[r] * size + index[s], left[r] * right[s])
    return out.reshape(size, size)


def sample(mask, ppc, rng, regular=False):
    """Positions of ppc particles in each PIC cell and their charge."""
    cells = np.argwhere(mask).T
    if regular:
        m = int(round(ppc**0.5))
        sub = (np.stack(np.meshgrid(np.arange(m), np.arange(m))) + 0.5) / m
        sub = np.tile(sub.reshape(2, -1), cells.shape[1])
    else:
        sub = rng.random((2, ppc * cells.shape[1]))
    return np.repeat(cells, ppc, axis=1) + sub, 1.0 / ppc


def pic_matrix(x, q, shape):
    index, w, _, _ = weights(x, shape)
    return assemble(index, q * w, w, shape[0] * shape[1])


def corner_average(shape):
    """W: nodes to cells."""
    centers = np.argwhere(np.ones(shape, bool)).T + 0.5
    index, w, _, _ = weights(centers, shape)
    size = shape[0] * shape[1]
    out = np.zeros((size, size))
    for r in range(4):
        np.add.at(out, (np.arange(size), index[r]), w[r])
    return out


def rotation(b):
    """Velocity response of a rotation by the vector b = h*q*B/(2*m)."""
    x, y, z = b
    spin = np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]])
    return (EYE + spin + np.outer(b, b)) / (1 + b @ b)


# ------------------------------------------------------------------ response
def check_response():
    """Response to E = exp(ikx) of a homogeneous plasma, half of it PIC."""
    shape = (48, 12)
    mask = np.zeros(shape, bool)
    mask[12:36] = True
    w = corner_average(shape)
    fluid_all = w.T @ w
    fluid = w.T @ (w * (~mask).ravel()[:, None])
    grid_x = np.repeat(np.arange(shape[0]), shape[1])
    near = np.isin(grid_x, [12, 36])
    inside = (grid_x > 12) & (grid_x < 36)
    rng = np.random.default_rng(1)

    fine, q = sample(mask, 1024, rng, regular=True)
    mixed = fluid + pic_matrix(fine, q, shape)
    fine, q = sample(mask | True, 1024, rng, regular=True)
    pic_all = pic_matrix(fine, q, shape)
    print("Response to exp(ikx), relative to a uniform field, without noise")
    print("  cells/wave    PIC  fluid  jump   interface node - mean of both")
    for cells in (48, 24, 16, 12, 8, 4):
        mode = np.exp(2j * np.pi * grid_x / cells)
        a, b, c = ((m @ mode / mode) for m in (pic_all, fluid_all, mixed))
        gap = np.abs(c[near] - (a[near] + b[near]) / 2).max()
        print(
            f"  {cells:10d}  {a[0].real:.4f} {b[0].real:.4f} "
            f"{(a[0] - b[0]).real:.4f}  {gap:.1e}"
        )
        assert np.abs(c[inside] - a[inside]).max() < 1e-12
    gap = np.abs(mixed @ np.ones(mixed.shape[0]) - 1).max()
    print(f"  uniform field: largest error of the mixed response {gap:.1e}")
    assert gap < 1e-12

    print("Sampling noise: rms error of the response to a uniform field")
    print("  particles/cell   PIC interior  interface  expected ratio 0.71")
    ones = np.ones(mixed.shape[0])
    for ppc in (6, 16, 64, 100):
        err = []
        for _ in range(20):
            x, q = sample(mask, ppc, rng)
            err.append((fluid + pic_matrix(x, q, shape)) @ ones - 1)
        rms = np.sqrt(np.mean(np.square(err), axis=0))
        inner, edge = (np.sqrt(np.mean(rms[s] ** 2)) for s in (inside, near))
        print(f"  {ppc:14d}   {inner:.4f}        {edge:.4f}     {edge / inner:.2f}")

    # Work: the loss of field energy and the gain of both materials.
    x, q = sample(mask, 100, rng)
    scalar = fluid + pic_matrix(x, q, shape)
    r = rotation(np.array([0.7, -0.4, 1.3]))
    e = rng.standard_normal((3, scalar.shape[0]))
    field = np.sum(e * (r @ e @ scalar))
    index, wp, _, _ = weights(x, shape)
    ep = np.sum(e[:, index] * wp, axis=1)
    ec = e @ w.T
    gain = q * np.sum(ep * (r @ ep))
    gain += np.sum((ec * (r @ ec))[:, (~mask).ravel()])
    print(f"Work of the field and of both materials differ by {field / gain - 1:.1e}")
    low = np.linalg.eigvalsh(scalar)
    low_fluid = np.linalg.eigvalsh(fluid_all)
    print(
        f"Smallest eigenvalue of the response: mixed {low[0]:.1e}, "
        f"fluid {low_fluid[0]:.1e}, PIC {np.linalg.eigvalsh(pic_all)[0]:.1e}"
    )
    assert abs(field / gain - 1) < 1e-12 and low[0] > -1e-12


# --------------------------------------------------------------- reflections
PIC_CELL = np.array([[1 / 3, 1 / 6], [1 / 6, 1 / 3]])
FLUID_CELL = np.full((2, 2), 0.25)


def susceptibility(w, gyro, ratio, side):
    """Sum of wp_s^2 w/(w - Omega_s) in units of the electron wp^2."""
    if gyro == 0:
        return 1 + 1 / ratio
    return w / (w - side * gyro) + w / (w + side * gyro / ratio) / ratio


def frequency(k, light2, gyro, ratio, side, branch):
    """w of a transverse wave along B in the PIC grid, in units of wpe."""
    s = 2 / 3 + np.cos(k) / 3
    curl = light2 * 4 * np.sin(k / 2) ** 2
    if gyro == 0:
        return np.sqrt(curl + s * (1 + 1 / ratio))
    a, b = side * gyro, side * gyro / ratio
    # (w^2 - curl)(w - a)(w + b) = s w [(w + b) + (w - a)/ratio]
    poly = np.polymul([1, 0, -curl], np.polymul([1, -a], [1, b]))
    poly = np.polysub(poly, s * np.array([1 + 1 / ratio, b - a / ratio, 0]))
    roots = np.roots(poly)
    roots = np.sort(roots[np.abs(roots.imag) < 1e-9].real)
    roots = roots[roots > 1e-12]
    return roots[branch]


def scatter(w, light2, g, cells):
    """Reflection of a wave from PIC on the left into fluid or PIC cells.

    cells: list of 2x2 element matrices between two uniform half spaces. The
    first and the last element also fill the half spaces.
    """
    n = len(cells)
    a = np.zeros((n + 1, n + 1), complex)
    curl = light2 * np.array([[1, -1], [-1, 1]])
    lump = -(w**2) / 2 * np.eye(2)

    def element(s):
        return curl + g * s + lump

    for i, s in enumerate(cells):
        a[i : i + 2, i : i + 2] += element(s)

    def bloch(s):
        m = element(s)
        cos = -(m[0, 0] + m[1, 1]) / (2 * m[0, 1])
        k = np.arccos(cos + 0j)
        # Outgoing energy: the discrete flux is Im(conj(E_i) m01 E_{i+1}).
        z = np.exp(1j * k)
        flux = -m[0, 1] * z.imag
        return (z if flux > 0 else 1 / z), m, abs(flux)

    z1, m1, f1 = bloch(cells[0])
    z2, m2, f2 = bloch(cells[-1])
    rhs = np.zeros(n + 1, complex)
    # Left: E_-1 = 1/z + R z with E_0 = 1 + R.
    a[0, 0] += m1[1, 1] + m1[1, 0] * z1
    rhs[0] = -m1[1, 0] * (1 / z1 - z1)
    a[n, n] += m2[0, 0] + m2[0, 1] * z2
    e = np.linalg.solve(a, rhs)
    r, t = e[0] - 1, e[-1]
    return r, abs(r) ** 2 + abs(t) ** 2 * f2 / f1


def random_cells(n, ppc, rng):
    x = rng.random((n, ppc))
    w = np.stack([1 - x, x])
    return list(np.einsum("anp,bnp->nab", w, w) / ppc)


def check_scatter():
    """Reflected amplitude of transverse waves along B, cold plasma, 1D.

    The wave number refers to the PIC side. Frequencies are those of the time
    step, w = 2 tan(omega h/2)/h, so the result holds for any time step.
    """
    ratio, gyro = 25, 0.25
    waves = [
        ("light, B = 0", 0.0, 1, 0),
        ("whistler", gyro, 1, 0),
        ("ion cyclotron", gyro, -1, 0),
    ]
    print("Largest reflected amplitude over incident amplitude in %")
    rng = np.random.default_rng(2)
    worst = 0
    for skin in (1.0, 0.3, 3.0):
        print(f"  electron inertial length = {skin:g} cells")
        print(
            "    wave            cells/wave  mismatch  "
            "noise, 100/cell: PIC  mixed;  6/cell: PIC  mixed"
        )
        for name, b, side, branch in waves:
            for cells in (50, 26, 16, 8):
                k = 2 * np.pi / cells
                w = frequency(k, skin**2, b, ratio, side, branch)
                g = susceptibility(w, b, ratio, side)
                r, total = scatter(w, skin**2, g, [PIC_CELL] * 3 + [FLUID_CELL] * 3)
                assert abs(total - 1) < 1e-6, (name, cells, total)
                row = [100 * abs(r)]
                for ppc in (100, 6):
                    for end in (PIC_CELL, FLUID_CELL):
                        amp = []
                        for _ in range(100):
                            slab = random_cells(50, ppc, rng)
                            slab = [PIC_CELL] + slab + [end]
                            amp.append(abs(scatter(w, skin**2, g, slab)[0]) ** 2)
                        row.append(100 * np.sqrt(np.mean(amp)))
                if cells >= 26 and b > 0:
                    worst = max(worst, row[0])
                print(
                    f"    {name:16s} {cells:6d}  {row[0]:10.3f}"
                    f"{row[1]:18.2f}{row[2]:8.2f}{row[3]:14.2f}{row[4]:8.2f}"
                )
    # The light wave does not count: the two stencils change its speed by an
    # amount that does not vanish for long waves, c^2 - wpe^2/6 or - wpe^2/4.
    print(f"  Largest mismatch, B > 0, 26 or more cells per wave: {worst:.2f}%")
    assert worst < 2


# --------------------------------------------------------------- time advance
def curl_matrix(shape):
    """Curl from nodes to cells, (3 cells, 3 nodes). FLEKS uses its transpose
    for the curl of B."""
    n, m = shape
    size = n * m
    cells = np.argwhere(np.ones(shape, bool)).T
    dx, dy = np.zeros((size, size)), np.zeros((size, size))
    for di in (0, 1):
        for dj in (0, 1):
            node = ((cells[0] + di) % n) * m + (cells[1] + dj) % m
            np.add.at(dx, (np.arange(size), node), (2 * di - 1) / 2)
            np.add.at(dy, (np.arange(size), node), (2 * dj - 1) / 2)
    zero = np.zeros((size, size))
    return np.block([[zero, zero, dy], [zero, zero, -dx], [-dy, dx, zero]])


def check_energy():
    """Cold plasma that does not move through the grid, with a frozen mask.

    Both materials take the field of the same solve. The total energy must stay
    constant for any mask, particle number and time step.
    """
    print("Energy of fields and both materials over 1000 steps, fixed positions")
    print("  wpe*h  wce*h  c*h/dx  particles/cell  drift of the energy  PIC share")
    shape, light = (12, 10), 10.0
    size = shape[0] * shape[1]
    curl = light * curl_matrix(shape)
    average = corner_average(shape)
    b = np.array([0.6, 0.48, 0.64])
    for wp, wc, ppc in ((1, 0.2, 6), (10, 2, 16), (100, 20, 6)):
        rng = np.random.default_rng(3)
        mask = np.zeros(shape, bool)
        mask[3:8, 2:7] = True
        x, _ = sample(mask, ppc, rng)
        index, w, _, _ = weights(x, shape)
        gather = np.zeros((x.shape[1], size))
        for r in range(4):
            np.add.at(gather, (np.arange(x.shape[1]), index[r]), w[r])
        # Rows: particles and fluid cells of one species, with their mass.
        gather = np.vstack([gather, average[(~mask).ravel()]])
        mass = np.r_[np.full(x.shape[1], 1 / ppc), np.ones((~mask).sum())]
        species = [(-wp, -wc, mass), (wp / 25, wc / 25, 25 * mass)]
        rot = [rotation(q / 2 * b) for _, q, _ in species]
        # The electric field matrix for theta = 1/2 and h = 1.
        matrix = np.eye(3 * size) + curl.T @ curl / 4
        stencil = gather.T @ (mass[:, None] * gather)
        for (a, _, m), r in zip(species, rot):
            matrix += np.kron(r, stencil) * a**2 / 4 * m[0] / mass[0]
        inverse = np.linalg.inv(matrix)
        e = np.zeros((3, size))
        bf = np.zeros((3, size))
        v = [1e-2 * rng.standard_normal((3, mass.size)) for _ in species]

        def energy():
            kin = [np.sum(m * u**2, axis=0) for (_, _, m), u in zip(species, v)]
            return np.sum(e**2) + np.sum(bf**2) + np.sum(kin), kin

        start, kin = energy()
        history = []
        for _ in range(1000):
            rhs = e + (curl.T @ bf.ravel()).reshape(3, -1) / 2
            hat = [r @ u for r, u in zip(rot, v)]
            for (a, _, m), u in zip(species, hat):
                rhs -= a / 2 * (m * u) @ gather
            mid = (inverse @ rhs.ravel()).reshape(3, -1)
            at = mid @ gather.T
            for s, (a, _, _) in enumerate(species):
                v[s] = 2 * (hat[s] + a / 2 * rot[s] @ at) - v[s]
            e = 2 * mid - e
            bf -= (curl @ mid.ravel()).reshape(3, -1)
            history.append(energy()[0])
        gap = np.abs(np.array(history) / start - 1).max()
        total, kin = energy()
        share = sum(k[: x.shape[1]].sum() for k in kin) / total
        print(
            f"  {wp:5g}  {wc:5g}  {light:6g}  {ppc:14d}  {gap:19.1e}  {share:9.2f}"
        )
        assert gap < 1e-9


# --------------------------------------------------------- charge correction
CLAMP = 0.1  # largest shift of a particle in cells, as in FLEKS


class Charge:
    """Electrons and ions in PIC cells and in fluid cells, charge at centers.

    A potential phi shifts PIC particles by -/+ grad(phi), as in FLEKS. In the
    fluid it moves charge through the faces, if the option allows it:
      pic    only particles move
      both   also fluid through faces between two fluid cells
      cross  also fluid through faces between a fluid and a PIC cell. The PIC
             cell then receives charge without a carrier, so this only shows
             what an exchange across the interface would change.
    """

    def __init__(self, mask, ppc, rng, option, density=None):
        self.mask, self.shape, self.option = mask, mask.shape, option
        rho = np.ones(mask.shape) if density is None else density
        self.x, self.q = [], []
        x, q = sample(mask, ppc, rng)
        cell = np.floor(x).astype(int)
        q = q * rho[cell[0], cell[1]]
        for _ in range(2):  # both species start at the same positions
            self.x.append(x.copy())
            self.q.append(q)
        self.rho = [np.where(mask, 0.0, rho) for _ in range(2)]
        self.start = [r.copy() for r in self.rho]
        self.clamped = 0.0
        self.largest = 0.0

    def cic(self, x, q):
        index, w, _, _ = weights(x - 0.5, self.shape)
        size = self.mask.size
        return sum(np.bincount(index[r], q * w[r], size) for r in range(4))

    def net(self):
        out = (self.rho[1] - self.rho[0]).ravel()
        for sign, x, q in zip((-1, 1), self.x, self.q):
            out = out + sign * self.cic(x, q)
        return out

    def faces(self, axis):
        """Carrier density on the faces above each cell where fluid can move."""
        fluid = ~self.mask
        other = np.roll(fluid, -1, axis)
        if self.option == "pic":
            return np.zeros(self.shape)
        open_face = (fluid & other) if self.option == "both" else (fluid | other)
        total = self.rho[0] + self.rho[1]
        up = np.roll(total, -1, axis)
        # The smaller side limits the face, so that empty cells stay empty.
        both = np.where(fluid & other, np.minimum(total, up), total + up)
        return np.where(open_face, both, 0.0)

    def matrix(self):
        size = self.mask.size
        out = np.zeros((size, size))
        for x, q in zip(self.x, self.q):
            index, _, dx, dy = weights(x - 0.5, self.shape)
            out += assemble(index, q * dx, dx, size)
            out += assemble(index, q * dy, dy, size)
        number = np.arange(size).reshape(self.shape)
        for axis in (0, 1):
            f = self.faces(axis).ravel()
            up = np.roll(number, -1, axis).ravel()
            low = number.ravel()
            np.add.at(out, (low, low), f)
            np.add.at(out, (up, up), f)
            np.add.at(out, (low, up), -f)
            np.add.at(out, (up, low), -f)
        return out

    def move(self, phi):
        """Shift material so that the net charge changes by about A phi."""
        for sign, x, q in zip((-1, 1), self.x, self.q):
            index, _, dx, dy = weights(x - 0.5, self.shape)
            step = sign * np.stack(
                [np.sum(phi[index] * dx, 0), np.sum(phi[index] * dy, 0)]
            )
            top = np.abs(step).max(0)
            self.largest = max(self.largest, top.max(initial=0))
            self.clamped += np.mean(top > CLAMP) / 2 if top.size else 0
            length = np.maximum(np.sqrt(np.sum(step**2, 0)), 1e-300)
            step *= np.where(top > CLAMP, CLAMP / length, 1.0)
            x += step
        p = phi.reshape(self.shape)
        flux = [self.faces(a) * (np.roll(p, -1, a) - p) / 2 for a in (0, 1)]
        for a in (0, 1):
            out = flux[a] - np.roll(flux[a], 1, a)
            # Both species carry half of the charge, in opposite directions.
            self.rho[1] = self.rho[1] - out
            self.rho[0] = self.rho[0] + out


def solve(a, rhs):
    """Least squares solution and the singular values that are not zero."""
    u, s, vt = np.linalg.svd(a)
    good = s > 1e-11 * s[0]
    return vt[good].T @ ((u.T @ rhs)[good] / s[good]), s, good


def charge_case(name, mask, source, option, density, patches, ppc=16, seed=4):
    rng = np.random.default_rng(seed)
    c = Charge(mask, ppc, rng, option, density)
    target = source(c, rng)  # div(E) - fixed during the correction
    target = target - (target - c.net()).mean()
    error = [target - c.net()]
    for _ in range(3):  # default number of iterations in FLEKS
        a = c.matrix()
        phi, s, good = solve(a, error[-1])
        if len(error) == 1:
            null = int((~good).sum())
            # Cells that no material reaches, and a constant for each region
            # that nothing leaves. The PIC particles reach one cell into the
            # fluid, so fluid that moves joins all patches to one region.
            expected = int((np.abs(a).max(1) == 0).sum())
            expected += patches if option == "pic" else 1
            assert null == expected, (name, option, null, expected)
            cond = s[good][0] / s[good][-1]
            defect = np.abs(a - a.T).max() / np.abs(a).max()
            left = np.linalg.norm(a @ phi - error[0]) / np.linalg.norm(error[0])
        c.move(phi)
        error.append(target - c.net())
    size = [np.sqrt(np.mean(e**2)) for e in error]
    lost = sum(r.sum() - r0.sum() for r, r0 in zip(c.rho, c.start))
    fluid = ~mask
    ratio = [r[fluid] / r0[fluid] for r, r0 in zip(c.rho, c.start)]
    change = max(np.abs(r - 1).max(initial=0) for r in ratio)
    print(
        f"  {name:26s} {option:6s}{null:5d} {defect:8.0e} {cond:8.1e} "
        f"{left:9.1e} {size[0]:9.1e} {size[1] / size[0]:8.1e} "
        f"{size[-1] / size[0]:8.1e} {c.largest:8.1e} {c.clamped / 3:7.1%} "
        f"{change:7.1%}"
    )
    assert abs(lost) < 1e-10 and defect < 1e-13
    return dict(null=null, cond=cond, left=left, end=size[-1] / size[0])


def jitter(size):
    """Charge error of particles that moved by a random distance."""

    def source(c, rng):
        x = [a + size * rng.standard_normal(a.shape) for a in c.x]
        # Keep them in PIC, because nothing may cross the interface.
        for a, old in zip(x, c.x):
            cell = np.floor(a).astype(int)
            out = ~c.mask[cell[0] % c.shape[0], cell[1] % c.shape[1]]
            a[:, out] = old[:, out]
        out = (c.rho[1] - c.rho[0]).ravel()
        for sign, a, q in zip((-1, 1), x, c.q):
            out = out + sign * c.cic(a, q)
        return out

    return source


def edge_error(c, rng):
    """Neutral error in the cells on both sides of the interface."""
    near = np.zeros(c.shape, bool)
    for axis in (0, 1):
        for shift in (-1, 1):
            near |= np.roll(c.mask, shift, axis) != c.mask
    e = np.where(near, 0.02 * rng.standard_normal(c.shape), 0.0)
    e[near] -= e[near].mean()
    return c.net() + e.ravel()


def fluid_error(c, rng):
    e = np.where(c.mask, 0.0, 0.02 * rng.standard_normal(c.shape))
    e[~c.mask] -= e[~c.mask].mean()
    return c.net() + e.ravel()


def opposite_means(c, rng):
    e = np.where(c.mask, 0.01, 0.0)
    e[~c.mask] = -e.sum() / (~c.mask).sum()
    return c.net() + e.ravel()


def patch_means(c, rng):
    """Two patches with opposite charge. The fluid stays neutral."""
    e = np.zeros(c.shape)
    e[: c.shape[0] // 2] = np.where(c.mask, 0.01, 0)[: c.shape[0] // 2]
    e[c.shape[0] // 2 :] = -np.where(c.mask, 0.01, 0)[c.shape[0] // 2 :]
    return c.net() + e.ravel()


def check_charge():
    shape = (20, 14)
    one = np.zeros(shape, bool)
    one[5:14, 3:10] = True
    two = np.zeros(shape, bool)
    two[2:7, 3:10] = two[12:17, 3:10] = True
    empty = np.ones(shape)
    empty[8:11, 5:8] = 1e-4
    empty[0:3, 11:13] = 1e-4
    print("Charge correction in three iterations, 16 particles per cell")
    print(
        "  error in                   moves   null  asymm.  condit.  unsolved"
        " rms start  after 1  after 3    shift  clamped  fluid"
    )
    out = {}
    cases = [
        ("none (all PIC)", np.ones(shape, bool), jitter(0.05), None, ["pic"]),
        ("PIC cells", one, jitter(0.05), None, ["pic", "both", "cross"]),
        ("cells at the interface", one, edge_error, None, ["pic", "both", "cross"]),
        ("fluid cells", one, fluid_error, None, ["pic", "both"]),
        ("mean of PIC and fluid", one, opposite_means, None, ["pic", "both", "cross"]),
        ("mean of two patches", two, patch_means, None, ["pic", "both", "cross"]),
        ("PIC, nearly empty cells", one, jitter(0.05), empty, ["pic", "both"]),
    ]
    for name, mask, source, density, options in cases:
        for option in options:
            patches = 2 if mask is two else 1
            out[name, option] = charge_case(
                name, mask, source, option, density, patches
            )
    # Moving particles alone removes every error that particles can cause while
    # none of them crosses the interface. It cannot remove an error in the fluid
    # or a net charge of a patch. Moving the fluid too, but nothing through the
    # interface, removes all errors.
    for (name, option), r in out.items():
        if option != "pic":
            assert r["end"] < 1e-6, (name, option)
    for name in ("PIC cells", "cells at the interface", "PIC, nearly empty cells"):
        assert out[name, "pic"]["end"] < 1e-6, name
    for name in ("fluid cells", "mean of PIC and fluid", "mean of two patches"):
        assert out[name, "pic"]["end"] > 0.5, name


TESTS = {
    "response": check_response,
    "scatter": check_scatter,
    "energy": check_energy,
    "charge": check_charge,
}

if __name__ == "__main__":
    for test in sys.argv[1:] or TESTS:
        TESTS[test]()
        print()
