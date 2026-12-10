# TODO: 3_printmasterplot.py

Open improvements for the student script. The supervisor version
`reduction_scripts_supervisors/n1/3_printmasterplot_supervisors.py` is
generated from this script (`make_3_printmasterplot_supervisors.py` in
that repository), so rerun the generator after changes. Points that are
automated only in the supervisor version are listed in
`reduction_scripts_supervisors/n1/TODO.md`.

## Data quality

- **Spikes in the spectra**: the raw orders contain single pixels with
  extreme values (up to +-6e5 ADU, mainly at the order edges), and the
  normalized MIDAS spectrum of OST 179 still has about 100 pixels with
  negative flux. The line identification and the line table are robust
  against them, but the plots still show them. A despiking step before the
  normalization could clean up the plots.
- **Hydrogen equivalent widths**: without `balmer_wing_width`, the
  normalization removes part of the Balmer wings of hot stars, so the
  equivalent widths in the line table are too small. In cool stars, the
  integration window contains metal lines.
- **Remove `norm_individual`** (deprecated, specutils): after the next
  lab course term, if nobody needs it.

## Code structure

- **Regression test**: a small test with reference spectra (e.g. OST 179,
  Deneb, Alkaid, Star 3), which checks the detected ions, the number of
  marked lines and the line widths and velocity offsets in the line table.
  A test harness exists outside the repository so far. Open question:
  where to keep the test spectra (several MB).

## Plot layout

- **Staggered labels**: place neighboring labels at alternating heights
  instead of dropping labels (`MAX_LINES_SAME_WINDOW`).
