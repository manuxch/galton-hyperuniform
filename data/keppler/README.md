# Exit distribution in the board of Keppler et al. (2026)

Results of `scripts/keppler/run.sh` and `scripts/keppler/analyze.py`: ten repetitions of 1000 grains in a board with the geometry published by

> I. Keppler, G. Bércesi and J. Tóth, *Galton Board as Colliding Static Mixer*, J. Eng. Mech. **152**(4), 04026003 (2026),
> doi:10.1061/jenmdt.emeng-8256

- `profile.tsv`: percentage of grains per bin, mean and standard error over the repetitions, for the experiment, the base configuration and
  four variants (`narrow`, `wide`: geometry of the outer bins at the limits of its uncertainty; `pour2`, `pour20`: hopper filled with the outlet open, at
  2 and 20 grains per unit of time).
- `comparison.txt`: moments, test of the whole profile and differences in bins 2 to 15.

The table with the pile heights of the ten repetitions of the experiment is not distributed here; only the mean profile that is drawn in Fig. S2 is
kept. To repeat the comparison, copy Table 1 of the paper to `keppler2026_table1.dat` in this directory (or in `$HG_KEPPLER_DATA`): one line per
bin, with the number of the bin and the height in mm in each of the ten repetitions. Without it, `analyze.py` recomputes the simulated columns and keeps
the experimental ones. That file is listed in `.gitignore`.
