#!/usr/bin/env python3
"""Geometry of the Keppler, Bercesi and Toth (2026) board in grain diameters (d = 2 mm = 1), no I/O.

J. Eng. Mech. 152(4), 04026003 (2026). The dimensions are those printed on the plan of the board (their Fig. 2) and, where none is printed, positions read off
the drawing, a raster image (uncertainty 0.1 to 0.3 d; marked below). Frame (that of the obstacle file): x from the inner face of the left side wall
(0 <= x <= LX), y up with the centre of the LAST pin row at y = 0. make_inputs.py turns these data into the obstacle file and the static-shapes file.
"""
import math

# ---- dimensions printed on the plan (Fig. 2) -------------------------------------------------------------------------------------
R_PIN = 0.6              # pin radius (R0.6)
PITCH = 4.8              # pin pitch in a row, and pitch of the bins
OFFSET = 2.4             # offset of consecutive rows (half the pitch)
ROW_DY = 3.6             # vertical pitch of the rows
COUNTS = (1, 4, 7, 8, 9, 10, 11, 12, 13, 14)       # pins per row from the top: 89 in all (counted on the plan)
BIN_CLEAR = 3.8          # clear width of a bin (3.8)
WALL_T = 1.0             # thickness of the bin dividers (1); taken for every wall (measured 1.2 +- 0.1 on the V walls)
N_BINS = 16
LX = (N_BINS - 1) * PITCH + BIN_CLEAR      # 75.8 (dimension 75.8 of the plan: first bin face to last bin face)
XC = LX / 2.0                              # axis of the board
LAST_ROW_TO_TIPS = 3.0   # from the centre of the last pin row to the top of the dividers (3)
BIN_HEIGHT = 46.0        # from the top of the dividers to the floor of the bins (46)
ORIFICE = 5.1            # clear opening of the neck of the hopper (5.1)
TOP_PIN_TO_NECK = 6.4    # from the centre of the top pin to the neck (6.4)
# ---- read off the drawing (x from the axis, Y up from the centre of the top pin; +-0.2 d) -------------------------------------------
# Face of the left wall that the grains see: sharp polyline T -> V -> K -> E (V is rounded to a fillet, see below)
T_REL = (-LX / 2.0, 24.35)       # where the V wall meets the side wall (top corner of the hopper)
V_REL = (0.45, 6.25)             # sharp vertex of the neck (rounded: the fillet leaves the orifice of 5.1)
K_REL = (-15.05, 0.45)           # kink between the shallow and the steep lower walls
E_REL = (-LX / 2.0, -28.15)      # where the steep lower wall meets the side wall
N_ARC = 16                       # capsules of the fillet arc
FLOOR_T = 1.0                    # thickness of the floor (measured 1.2)
GATE_R = 0.3                     # radius of the capsule that closes the orifice while the hopper is filled (not part of the board)
# ---- sensitivity to the geometry of the edge bins ------------------------------------------------------------------------------------
# Two dimensions read off the drawing are moved together, by twice their uncertainty u, so as to narrow or widen the channel at the sides of the board. Base values: STEEP_END_Y = 4.25 d (end of the
# steep wall on the side wall, above the last pin row; E_REL) and BIN_CLEAR = 3.8 d (clear width of bins 1 and 16, as the interior ones).
U_STEEP_END = 0.1821             # u of the end of the steep wall, d
U_OUTER_BIN = 0.1514             # u of the clear width of bins 1 and 16, d
EDGE_VARIANTS = {                  # name -> (steep_end_dy, outer_bin_dw): shift of the end of the steep wall (+ up), change of the clear width of bins 1 and 16
    "base": (0.0, 0.0),
    "narrow": (-2.0 * U_STEEP_END, -2.0 * U_OUTER_BIN),   # steep wall ends lower (4.25 - 0.364) and outer bins 3.8 - 0.303: narrower side channel
    "wide": (2.0 * U_STEEP_END, 2.0 * U_OUTER_BIN),       # steep wall ends higher (4.25 + 0.364) and outer bins 3.8 + 0.303: wider side channel
}

TOP_PIN_Y = (len(COUNTS) - 1) * ROW_DY           # 32.4: Y = 0 of the readings above is y = TOP_PIN_Y of the file


def pins():
    """The 89 pin centres (x, y), top row first."""
    out = []
    for k, n in enumerate(COUNTS):
        y = (len(COUNTS) - 1 - k) * ROW_DY
        for j in range(n):
            out.append((XC + (j - (n - 1) / 2.0) * PITCH, y))
    return out


def divider_xs(outer_bin_dw=0.0):
    """Abscissae of the 15 divider axes (centre of the 1 d wall between bins).

    outer_bin_dw (edge variants; default 0, the base): change of the clear width of bins 1 and 16. Dividers 1 and 15 move by it towards the
    axis of the board (+: wider outer bins), the side walls stay at x = 0 and Lx; the clear width of bins 2 and 15 changes by -outer_bin_dw.
    """
    xs = [BIN_CLEAR + WALL_T / 2.0 + j * PITCH for j in range(N_BINS - 1)]
    if outer_bin_dw != 0.0:
        xs[0] += outer_bin_dw
        xs[-1] -= outer_bin_dw
    return xs


def tip_y():
    """y of the top of the dividers."""
    return -LAST_ROW_TO_TIPS


def floor_y():
    """y of the top surface of the floor of the bins."""
    return tip_y() - BIN_HEIGHT


def _to_file(p):
    return (XC + p[0], TOP_PIN_Y + p[1])


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def _unit(a):
    n = math.hypot(*a)
    return (a[0] / n, a[1] / n)


def _intersect(p1, d1, p2, d2):
    """Intersection of the lines p1 + s d1 and p2 + u d2."""
    det = d1[0] * (-d2[1]) - d1[1] * (-d2[0])
    s = ((p2[0] - p1[0]) * (-d2[1]) - (p2[1] - p1[1]) * (-d2[0])) / det
    return (p1[0] + s * d1[0], p1[1] + s * d1[1])


def left_wall(steep_end_dy=0.0):
    """Centre line of the left V wall as capsule centres, and the numbers derived on the way.

    steep_end_dy (edge variants; default 0, the base): shift in y (+ up) of the point E where the steep lower wall meets the side wall; the
    kink K stays where it is, so the steep wall pivots about K (its slope changes by < 0.4 degrees for a shift of 0.364 d).

    The wall is the face B (what the grains see) shifted by half the thickness towards the back, as a chain of capsules of radius
    WALL_T/2; the sharp vertex of the neck is replaced by a circular fillet (outer radius rho_B, chosen so that the clear opening
    of the neck is ORIFICE). Returns (points, info): the polyline of capsule centres from the side wall to the side wall, and a
    dict with rho_B, the fillet centre and the neck level.
    """
    T, V, K, E = (_to_file(p) for p in (T_REL, V_REL, K_REL, (E_REL[0], E_REL[1] + steep_end_dy)))
    h = WALL_T / 2.0
    dirs = [_unit(_sub(V, T)), _unit(_sub(K, V)), _unit(_sub(E, K))]
    # back normal of the path T -> V -> K -> E: (dy, -dx) (towards the outside of the board for the left wall)
    back = [(d[1], -d[0]) for d in dirs]
    off = [((a[0] + h * n[0], a[1] + h * n[1])) for a, n in zip((T, V, K), back)]   # a point on each offset line
    Vc = _intersect(off[0], dirs[0], off[1], dirs[1])      # sharp vertices of the centre line
    Kc = _intersect(off[1], dirs[1], off[2], dirs[2])
    # fillet at V: half-angle alpha of the wedge, bisector b pointing into the wedge (towards the back of the wall)
    u1, u2 = _unit(_sub(T, V)), _unit(_sub(K, V))
    b = _unit((u1[0] + u2[0], u1[1] + u2[1]))
    alpha = 0.5 * math.acos(max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1])))
    sa = math.sin(alpha)
    # rightmost point of the face B on the arc: C.x + rho_B = XC - ORIFICE/2, with C = Vc + (rho_c / sin a) b, rho_c = rho_B - h
    num = (XC - ORIFICE / 2.0) - Vc[0] + h * b[0] / sa
    rho_B = num / (1.0 + b[0] / sa)
    rho_c = rho_B - h
    if not (rho_c > 0.0):
        raise ValueError("the fillet of the neck would have a non-positive centre-line radius")
    C = (Vc[0] + rho_c / sa * b[0], Vc[1] + rho_c / sa * b[1])
    L = rho_c / math.tan(alpha)
    P1 = (Vc[0] + L * u1[0], Vc[1] + L * u1[1])      # tangent points of the centre-line fillet (u1, u2 are the same directions from Vc)
    P2 = (Vc[0] + L * u2[0], Vc[1] + L * u2[1])
    a1 = math.atan2(P1[1] - C[1], P1[0] - C[0])
    a2 = math.atan2(P2[1] - C[1], P2[0] - C[0])
    amid = math.atan2(-b[1], -b[0])                  # the arc is the part facing the axis (away from the wedge)
    # sweep from a1 to a2 through amid
    def wrap(a):
        while a < -math.pi:
            a += 2 * math.pi
        while a >= math.pi:
            a -= 2 * math.pi
        return a
    sweep = wrap(a2 - a1)
    if abs(wrap(amid - a1)) > abs(sweep) or wrap(amid - a1) * sweep < 0:
        sweep = sweep - math.copysign(2 * math.pi, sweep)
    arc = [(C[0] + rho_c * math.cos(a1 + sweep * i / N_ARC), C[1] + rho_c * math.sin(a1 + sweep * i / N_ARC)) for i in range(N_ARC + 1)]
    # ends: the first and the last offset lines extended to x = -1 (inside the side wall)
    s0 = _intersect(off[0], dirs[0], (-1.0, 0.0), (0.0, 1.0))
    e0 = _intersect(off[2], dirs[2], (-1.0, 0.0), (0.0, 1.0))
    pts = [s0] + arc + [Kc, e0]
    ext = max(arc, key=lambda q: q[0])    # (not exactly the extreme of face B, which is rho_B from C; reported for the neck level)
    info = {"rho_B": rho_B, "rho_c": rho_c, "C": C, "alpha_deg": math.degrees(alpha), "neck_y": C[1], "Vc": Vc, "Kc": Kc,
            "arc_extreme_x": C[0] + rho_B, "ext": ext}
    return pts, info


def mirror(pts):
    return [(LX - x, y) for x, y in pts]


def edge_params(name):
    """(steep_end_dy, outer_bin_dw) of an edge variant: 'base', 'narrow' or 'wide'."""
    if name not in EDGE_VARIANTS:
        raise ValueError(f"unknown edge variant {name!r} (one of {', '.join(EDGE_VARIANTS)})")
    return EDGE_VARIANTS[name]


def shapes(steep_end_dy=0.0, outer_bin_dw=0.0, gate=True):
    """All the static shapes: list of ('capsule', tag, (x1, y1, x2, y2, r)), ('polygon', tag, [(x, y), ...]).

    steep_end_dy, outer_bin_dw: the edge variants (see left_wall and divider_xs); the defaults are the base. gate=False leaves out the capsule that
    closes the orifice (loading by pouring with the orifice open).
    """
    out = []
    h = WALL_T / 2.0
    pts, info = left_wall(steep_end_dy)
    for chain in (pts, mirror(pts)):
        for a, b in zip(chain[:-1], chain[1:]):
            out.append(("capsule", "wall", (a[0], a[1], b[0], b[1], h)))
    # dividers: a capsule of radius WALL_T / 2 from the centre of the round tip to the floor (its round foot is inside the floor)
    for x in divider_xs(outer_bin_dw):
        out.append(("capsule", "wall", (x, tip_y() - h, x, floor_y(), h)))
    f = floor_y()
    out.append(("polygon", "wall", [(-0.5, f - FLOOR_T), (LX + 0.5, f - FLOOR_T), (LX + 0.5, f), (-0.5, f)]))
    # gate: closes the orifice at the neck level (the top of the capsule at the level of the extreme point of the fillet)
    if gate:
        gy = info["neck_y"] - GATE_R
        out.append(("capsule", "gate", (XC - ORIFICE / 2.0 - 0.25, gy, XC + ORIFICE / 2.0 + 0.25, gy, GATE_R)))
    return out, info


def top_of_v():
    """y of the top corners of the hopper (where the V wall meets the side walls)."""
    return _to_file(T_REL)[1]


if __name__ == "__main__":
    p = pins()
    s, info = shapes()
    print(f"pins {len(p)}, shapes {len(s)}, Lx {LX}, V top y {top_of_v():.3f}, rho_B {info['rho_B']:.3f}, "
          f"neck centre y {info['neck_y']:.3f} (top pin at {TOP_PIN_Y}: neck above the top pin {info['neck_y'] - TOP_PIN_Y:.2f}), "
          f"fillet extreme x {info['arc_extreme_x']:.3f} (axis {XC}, half orifice {ORIFICE / 2})")
