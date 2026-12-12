# TODO: 3_printmasterplot.py

Open improvements for the student script. The supervisor version
`reduction_scripts_supervisors/n1/3_printmasterplot_supervisors.py` is
generated from this script (`make_3_printmasterplot_supervisors.py` in
that repository), so rerun the generator after changes. Points that are
automated only in the supervisor version are listed in
`reduction_scripts_supervisors/n1/TODO.md`.

## Data quality

- **Hydrogen equivalent widths of hot stars**: without
  `balmer_wing_width`, the normalization removes part of the Balmer wings
  of hot stars, so the equivalent widths in the line table are too small
  (H beta in Cor Caroli: 4.3 Å without, 6.5 Å with a 50 Å mask). The
  supervisor version sets the mask automatically. (Metal lines in the
  wings are replaced by a Voigt fit since 2026-12.)
- **Ion detection for fast rotators**: Mg II 4481 is not found in Alkaid
  (0.6 sigma) and just not in Cor Caroli (4.6 sigma). Scaling the
  comparison positions with the line width (estimated from the
  autocorrelation of the spectrum) was tested in 2026-12: no improvement
  for Alkaid (0.7-1.4 sigma) and more false suggestions, so it was not
  implemented. Probably the strong He I line 4471, 10 Å away, increases the
  scatter of the comparison positions.
- **Remove `norm_individual`** (deprecated, specutils): after the next
  lab course term, if nobody needs it.

## Tests

- Regression and unit tests are in
  `reduction_scripts_supervisors/n1/tests` until the spectroscopy repository
  exists (`python -m pytest tests` in `n1`). Extend them with every change.
