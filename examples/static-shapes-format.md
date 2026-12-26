# Static-shapes file, format version 1

Extra fixed shapes for the simulator (hopper walls, bin dividers, floors), optional and off by default. The obstacle file format
(`obstacles-format.pdf`, a list of equal circles) is frozen and is not changed by this one. Reader and validator: `src/static_shapes.cpp`.
Parameters that use it: `shapes_file`, `hopper_fill`, `hopper_settle_time`, `bins_file` (README, "Static shapes and hopper discharge").

## Frame and units

Reduced units, grain diameter d = 1. The coordinates are in the **frame of the obstacle file**: x from 0 to `Lx`, y up, the same origin as
the pins. The simulator adds the bottom of the obstacle band to y, as it does for the pins, and requires every shape, after that shift, to lie
inside x in [-3, `Lx` + 3], y in [0, top of the world] (a shape below y = 0 would be in the absorbing zone). The obstacle file must declare
`boundary: walls_x`.

## Header

Lines `# key: value` at the top; lines `#` without a colon are comments. Keys are not repeated. Line endings are LF.

| key | meaning |
|---|---|
| `format` | `1` |
| `kind` | `static_shapes` |
| `generator`, `generator_version`, `created` | provenance (free text) |
| `Lx` | width of the box; must equal the obstacle file's `Lx` (checked at load) |
| `n_shapes` | number of body records (checked) |
| `sha256_body` | SHA-256 of the body bytes, no normalisation (checked). It covers the body only: the header (`bin_edges`, `count_line_y`, `Lx`) is outside the digest, so a change of the bin edges or of the counting line does not change `sha256_body`. Both are validated at load and written, with the digest, in the header of every output file |
| `bin_edges` | optional: interior bin edges, a list of reals strictly increasing in (0, `Lx`); n edges give n + 1 bins, bin *i* is [edge *i* - 1, edge *i*) with -inf and +inf at the ends |
| `count_line_y` | optional, required with `bin_edges` and not allowed without: height of the counting line (grains whose centre crosses it downwards enter a bin) |

Other keys are kept and ignored.

## Body

One shape per line, whitespace separated, no blank lines and no comments:

```
circle  TAG x y r
capsule TAG x1 y1 x2 y2 r
polygon TAG n x1 y1 ... xn yn
```

`TAG` is `wall` (permanent) or `gate` (exists until the hopper is released, `hopper_fill`). A capsule is the set of points at distance <= `r` of the
segment from (x1, y1) to (x2, y2): a wall of thickness 2r with round ends, as the printed dividers of the Keppler board. A polygon has 3 to 8 vertices,
counter-clockwise, strictly convex, no edge shorter than 0.01.

## Checks (the reader verifies, it does not trust)

1. `format: 1`, `kind: static_shapes`, every required key present.
2. No CR characters; the number of records equals `n_shapes`.
3. The digest of the body equals `sha256_body`.
4. Every record is well formed: known kind and tag, finite numbers (|value| <= 1e4), radius >= 0.01, capsule centres at least 0.01 apart, polygons convex, counter-clockwise and simple (the exterior angles add up to one turn: a pentagram, whose turns are all to the left, is rejected).
5. `bin_edges` strictly increasing inside (0, `Lx`); `count_line_y` and `bin_edges` appear together.
6. Against the obstacle file: same `Lx`, boundary `walls_x`, and no shape overlapping a pin (distance from the pin centre to the shape at least R).
7. Against the world: every shape inside the box (above), and `count_line_y` (shifted by the bottom of the band) inside the open interval between the absorbing line (world y = 0) and the injection height.
8. `hopper_fill` needs at least one `gate`, and a `gate` needs `hopper_fill`; `bins_file` needs `bin_edges`. Rules 6 to 8 are applied by the run and by `hyperGalton2D --check` alike (`--check` builds the world and discards it).

## Example

```
# format: 1
# kind: static_shapes
# generator: by hand
# generator_version: 0
# created: 2026-12-05
# Lx: 20
# n_shapes: 3
# sha256_body: <digest of the three lines below>
# bin_edges: 10
# count_line_y: -4.5
capsule wall 10 -5 10 -15 0.5
polygon wall 4 -0.5 -16 20.5 -16 20.5 -15 -0.5 -15
capsule gate 7 14 13 14 0.3
```
