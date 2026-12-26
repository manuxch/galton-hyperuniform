#!/usr/bin/env python3
"""Writes the input files of a run of the Keppler, Bercesi and Toth (2026) board with hyperGalton2D: the obstacle file (89 pins),
the static-shapes file (hopper walls, bin dividers, floor, gate) and the parameter file (hopper fill and discharge of 1000 grains).

Usage: make_inputs.py OUTDIR [--seed 1] [--n 1000] [--e-pin 0.61] [--e-wall 0.61] [--e-grain 0.7] [--mu 0.3] [--feed 20]
                          [--settle 30] [--fill-height 8] [--rest-window 20] [--rest-speed 0.02] [--max-time 3000]
                          [--load gate|pour] [--edge base|narrow|wide]

The defaults are the base configuration. Variants:
  --load pour   no gate and no hopper_fill; the 1000 grains rain over the width at --feed grains per tau (nominal, over the whole
                width; the paper uses 2 and 20) and leave through the open orifice while they are loaded; no re-injection; the run ends by
                `rest` after the last grain was fed. --settle does not apply.
  --edge narrow|wide   the end of the steep wall on the side wall (4.25 d above the last pin row) and the clear width of bins
                1 and 16 (3.8 d) moved by -2u / +2u (geometry.py, EDGE_VARIANTS); the two files of shapes carry their own sha256_body.

Geometry: geometry.py. Loading (declared, not published by the paper): the
gate closes the orifice; the grains rain from the top of the box over the width of the hopper at `--feed` grains per tau (nominal,
over the whole width), settle for `--settle` after the last one, the gate is removed and they discharge with no further feed. The side walls
of the simulator (walls_x, x = 0 and Lx) continue the V upwards by `--fill-height` d above its top corners, as a reservoir that
holds the 1000 grains (the V alone holds ~700). Stop: all grains slower than rest-speed (0.02 d/tau: a lone disc rolls on a floor for ever at ~3e-3 d/tau, there is no rolling resistance) for rest-window. Contact parameters of the base run: restitution 0.61 against pins, walls and shapes,
0.7 between grains (assumed in the paper), friction 0.3 everywhere (not published).
"""
import argparse
import hashlib
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import geometry as G  # noqa: E402

BAND_MARGIN = 1.0      # d between the bottom of the floor and the absorbing line y = 0
CREATED = "2026-12-05"


def fmt(v):
    return repr(float(v)) if not float(v).is_integer() else str(int(v))


def write_obstacles(path):
    pts = G.pins()
    ly = G.TOP_PIN_Y + G.ROW_DY                      # the obstacle file needs y < Ly
    body = "".join(f"{fmt(round(x, 10))} {fmt(round(y, 10))}\n" for x, y in pts)
    dmin = min(math.hypot(a[0] - b[0], a[1] - b[1]) for i, a in enumerate(pts) for b in pts[i + 1:])
    rho = len(pts) / (G.LX * ly)
    hdr = ("# format: 1\n# generator: scripts/keppler/make_inputs.py\n# generator_version: 0.1.0\n# mode: continuum\n# class: lattice\n"
           f"# Lx: {fmt(G.LX)}\n# Ly: {fmt(ly)}\n# boundary: walls_x\n# n_obstacles: {len(pts)}\n# rho_O: {rho!r}\n# R: {G.R_PIN}\n"
           f"# d_min: {dmin!r}\n# seed: 0\n# created: {CREATED}\n# sha256_body: {hashlib.sha256(body.encode()).hexdigest()}\n# columns: x y\n"
           "# lattice_constant: 0.1\n# notes: Keppler et al. 2026 board, 89 pins (rows 1, 4, 7, 8, ..., 14), pitch 4.8 d, row spacing 3.6 d\n")
    path.write_text(hdr + body)
    return ly, rho


def write_shapes(path, edge="base", gate=True):
    dy, dw = G.edge_params(edge)
    shp, info = G.shapes(dy, dw, gate)
    lines = []
    for kind, tag, v in shp:
        if kind == "capsule":
            lines.append("capsule " + tag + " " + " ".join(fmt(round(x, 9)) for x in v))
        else:
            lines.append(f"polygon {tag} {len(v)} " + " ".join(f"{fmt(round(x, 9))} {fmt(round(y, 9))}" for x, y in v))
    body = "\n".join(lines) + "\n"
    edges = " ".join(fmt(round(x, 9)) for x in G.divider_xs(dw))
    variant = "" if (edge == "base" and gate) else (
        f"# variant: edge={edge} (steep_end_dy {dy!r}, outer_bin_dw {dw!r}); load={'gate' if gate else 'pour (no gate)'}\n")
    hdr = ("# format: 1\n# kind: static_shapes\n# generator: scripts/keppler/make_inputs.py\n# generator_version: 0.1.0\n"
           f"# created: {CREATED}\n# Lx: {fmt(G.LX)}\n# n_shapes: {len(shp)}\n# sha256_body: {hashlib.sha256(body.encode()).hexdigest()}\n"
           f"# bin_edges: {edges}\n# count_line_y: {fmt(G.tip_y())}\n{variant}"
           "# notes: Keppler et al. 2026 hopper walls (V and lower walls, thickness 1 d), 15 bin dividers (round tip), floor and "
           + ("the gate of the loading\n" if gate else "no gate (loading by pouring)\n"))
    path.write_text(hdr + body)
    return len(shp), info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--e-pin", type=float, default=0.61)
    ap.add_argument("--e-wall", type=float, default=None, help="restitution against walls and shapes (default: --e-pin)")
    ap.add_argument("--e-grain", type=float, default=0.7)
    ap.add_argument("--mu", type=float, default=0.3)
    ap.add_argument("--feed", type=float, default=20.0, help="nominal feed of the filling, grains per tau over the whole width")
    ap.add_argument("--settle", type=float, default=None, help="tau between the last injection and the removal of the gate (default 30; only with --load gate)")
    ap.add_argument("--fill-height", type=float, default=8.0, help="d of reservoir above the top corners of the V")
    ap.add_argument("--rest-window", type=float, default=20.0)
    ap.add_argument("--rest-speed", type=float, default=0.02, help="speed below which a grain is at rest (a lone disc rolls for ever at ~3e-3)")
    ap.add_argument("--max-time", type=float, default=3000.0)
    ap.add_argument("--frame-interval", type=int, default=0)
    ap.add_argument("--load", choices=("gate", "pour"), default="gate",
                    help="gate: base (gate closed while loading, removed after --settle); pour: no gate, the grains leave while they are loaded")
    ap.add_argument("--edge", choices=tuple(G.EDGE_VARIANTS), default="base", help="geometry of the outer bins")
    a = ap.parse_args()
    if a.load == "pour" and a.settle is not None:
        ap.error("--settle needs --load gate (the pour has no gate to remove)")
    gate = a.load == "gate"
    settle = 30.0 if a.settle is None else a.settle
    out = pathlib.Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    ly, rho = write_obstacles(out / "keppler_board.obs")
    nshp, info = write_shapes(out / "keppler_shapes.shapes", a.edge, gate)
    spacing = 1.0 / math.sqrt(rho)
    band_bottom = -(G.floor_y() - G.FLOOR_T) + BAND_MARGIN       # world y = file y + band_bottom; the floor's bottom is at BAND_MARGIN
    top_file = G.top_of_v() + a.fill_height                      # world top (injection level + 0.5) in the file frame
    exit_zone = band_bottom / spacing
    entry_zone = (top_file - ly) / spacing
    e_wall = a.e_pin if a.e_wall is None else a.e_wall
    if gate:
        head = f"""# Keppler et al. (2026) board, hopper fill and discharge (scripts/keppler/make_inputs.py). Reduced units d = 2 mm = 1, g = 1.
obstacle_file: keppler_board.obs
shapes_file: keppler_shapes.shapes
hopper_fill: true
hopper_settle_time: {settle}
"""
    else:
        head = """# Keppler et al. (2026) board, grains poured with the orifice open, no gate (scripts/keppler/make_inputs.py --load pour). Reduced units d = 2 mm = 1, g = 1.
obstacle_file: keppler_board.obs
shapes_file: keppler_shapes.shapes
"""
    txt = head + f"""mode: dense
n_grains: {a.n}
n_live: {a.n}
seed: {a.seed}
max_time: {a.max_time}
entry_zone: {entry_zone:.8f}
exit_zone: {exit_zone:.8f}
injection_x: {G.XC}
injection_spread: {G.XC - 0.6:.4f}
feed_rate: {a.feed / G.LX:.8f}
rest_window: {a.rest_window}
rest_speed: {a.rest_speed}
sample_depths: 5 10 20 30
restitution_obstacle: {a.e_pin}
friction_obstacle: {a.mu}
restitution_wall: {e_wall}
friction_wall: {a.mu}
restitution_grain: {a.e_grain}
friction_grain: {a.mu}
time_step: 0.001
sub_steps: 4
restitution_threshold: 0.01
length_units_per_meter: 0.1
restitution_iterations: 2
contact_hertz: 30
contact_damping_ratio: 10
contact_speed: 3
maximum_linear_speed: 400
continuous: true
workers: 1
output_dir: .
trajectory_file: trajectories.dat
state_file: state.dat
bins_file: bins.dat
frame_interval: {a.frame_interval}
"""
    (out / "params.in").write_text(txt)
    print(f"{out}: pins {len(G.pins())}, shapes {nshp} ({'1 gate' if gate else 'no gate, pour'}{'' if a.edge == 'base' else ', edge ' + a.edge}), Lx {G.LX}, Ly {ly}, rho_O {rho:.6f}, a {spacing:.4f}, band_bottom {band_bottom:.3f}, "
          f"exit_zone {exit_zone:.5f}, entry_zone {entry_zone:.5f}, fillet rho_B {info['rho_B']:.3f}")


if __name__ == "__main__":
    main()
