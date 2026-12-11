# TODO: 3_printmasterplot.py

Open improvements for the student script. The supervisor version
`reduction_scripts_supervisors/n1/3_printmasterplot_supervisors.py` is
generated from this script (`make_3_printmasterplot_supervisors.py` in
that repository), so rerun the generator after changes. Points that are
automated only in the supervisor version are listed in
`reduction_scripts_supervisors/n1/TODO.md`.

## Data quality

- **Hydrogen equivalent widths**: without `balmer_wing_width`, the
  normalization removes part of the Balmer wings of hot stars, so the
  equivalent widths in the line table are too small (H beta in Cor Caroli:
  4.3 Å without, 6.5 Å with a 50 Å mask). In cool stars, the integration
  window contains metal lines. The supervisor version sets the mask
  automatically.
- **Broad lines and the comparison positions**: the ion detection
  compares the depth at a line with positions 2.5-15 Å away. For fast
  rotators (Alkaid), the inner comparison positions are still within the
  line, so single broad lines are hardly significant (Mg II 4481 in Alkaid:
  0.6 sigma). In Cor Caroli (Ap star), Mg II 4481 reaches 4.6 sigma and is
  just not marked. Possibly scale the comparison offsets with the typical
  line width.
- **Remove `norm_individual`** (deprecated, specutils): after the next
  lab course term, if nobody needs it.

## Tests

- Regression and unit tests are in
  `reduction_scripts_supervisors/n1/tests` until the spectroscopy repository
  exists (`python -m pytest tests` in `n1`). Extend them with every change.
