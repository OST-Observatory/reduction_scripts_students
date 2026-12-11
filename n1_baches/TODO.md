# TODO: 3_printmasterplot.py

Open improvements for the student script. The supervisor version
`reduction_scripts_supervisors/n1/3_printmasterplot_supervisors.py` is
generated from this script (`make_3_printmasterplot_supervisors.py` in
that repository), so rerun the generator after changes. Points that are
automated only in the supervisor version are listed in
`reduction_scripts_supervisors/n1/TODO.md`.

## Data quality

- **Lines at the detection limit**: since 2026-12, the line widths are
  fitted with a prior (typical width +- the scatter of the strong lines),
  which reduced the scatter of the equivalent widths of weak lines by
  15-35 % in simulations. Lines with an equivalent width below about three
  times its error are still biased high (the depth cannot be negative);
  possibly mark them in the table or give an upper limit.
- **Extreme blue end**: below about 4110 Å, the spectra are so noisy that
  the spike removal does not take effect there (OST 179). Possibly cut the
  spectrum where the S/N drops below a limit.
- **Hydrogen equivalent widths**: without `balmer_wing_width`, the
  normalization removes part of the Balmer wings of hot stars, so the
  equivalent widths in the line table are too small (H beta in Cor Caroli:
  4.3 Å without, 6.5 Å with a 50 Å mask). In cool stars, the integration
  window contains metal lines. The supervisor version sets the mask
  automatically.
- **Remove `norm_individual`** (deprecated, specutils): after the next
  lab course term, if nobody needs it.

## Tests

- Regression and unit tests are in
  `reduction_scripts_supervisors/n1/tests` until the spectroscopy repository
  exists (`python -m pytest tests` in `n1`). Extend them with every change.
