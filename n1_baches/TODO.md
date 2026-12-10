# TODO: 3_printmasterplot.py

Open improvements for the student script. The supervisor version
`reduction_scripts_supervisors/n1/3_printmasterplot_supervisors.py` is
generated from this script (`make_3_printmasterplot_supervisors.py` in
that repository), so rerun the generator after changes. Points that are
automated only in the supervisor version are listed in
`reduction_scripts_supervisors/n1/TODO.md`.

## Data quality

- **Weak lines in the line table**: the equivalent widths of weak lines
  change by 5-25 % if the typical line width of the spectrum changes
  slightly (e.g. Cor Caroli with and without spike removal), since the fit
  window and the allowed widths follow from it. Possible improvements:
  fit window per line from the measured width of the strong lines nearby,
  or a direct integration as a second value.
- **Extreme blue end**: below about 4110 Å, the spectra are so noisy that
  the spike removal does not take effect there (OST 179). Possibly cut the
  spectrum where the S/N drops below a limit.
- **Hydrogen equivalent widths**: without `balmer_wing_width`, the
  normalization removes part of the Balmer wings of hot stars, so the
  equivalent widths in the line table are too small. In cool stars, the
  integration window contains metal lines.
- **Remove `norm_individual`** (deprecated, specutils): after the next
  lab course term, if nobody needs it.

## Tests

- Regression and unit tests are in
  `reduction_scripts_supervisors/n1/tests` until the spectroscopy repository
  exists (`python -m pytest tests` in `n1`). Extend them with every change.

## Plot layout

- **Staggered labels**: place neighboring labels at alternating heights
  instead of dropping labels (`MAX_LINES_SAME_WINDOW`).
