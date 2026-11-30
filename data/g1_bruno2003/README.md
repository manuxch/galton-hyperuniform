# Tables of the single-particle test against Bruno et al. (2003)

The `g1_*.dat` files are results of this repository's simulations (`scripts/g1_bruno2003.sh` and the
`scripts/g1_*.py` analyses). Some columns compare them with the published experiment of

> L. Bruno, A. Calvo and I. Ippolito, *Dispersive flow of disks through a two-dimensional Galton
> board*, Eur. Phys. J. E **11**, 131 (2003).

The points read from the figures of that paper are third-party data and are **not distributed here**.
Scripts that need them (`scripts/g1_transient.py`; the supplementary figure of the paper) read them from
this directory, or from `$HG_BRUNO_DATA`. To reproduce them, digitise the figures yourself, for
instance from the vector paths of the publisher's PDF, and write one text file per figure, with `#`
comment lines followed by one whitespace-separated point per line:

| File | Figure | Columns (one point per line) |
|---|---|---|
| `bruno2003_fig2.dat` | Fig. 2, main panel and inset | `kind L_cm d_cm t_s y_cm`: distance fallen `y` against mean transit time `<t>`; `kind` is `exp` (experiment) or `sim` (their event-driven simulation) |
| `bruno2003_fig3.dat` | Fig. 3 | `kind L_cm d_eff v_star`: `<v_y>/sqrt(2 g L)` against `d_eff`; `kind` is `exp`, `sim` or `curve` (the solid line; `L_cm = nan`) |
| `bruno2003_fig4.dat` | Fig. 4 inset | `kind t_s var_cm2 y_cm`: mean square lateral deviation against `<t>` for L = 5.4 cm, d = 1 cm; `kind` is `exp` or `sim` (`y_cm = nan` for `sim`) |
| `bruno2003_fig5.dat` | Fig. 5 | `kind L_cm d_eff value`: characteristic lengths over `L` against `d_eff`; `kind` is `xi`, `lx`, `model` or `lxfit` (`L_cm = nan` for the lines) |

These files are listed in `.gitignore`.
