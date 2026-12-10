# TODO: 3_printmasterplot.py

Open improvements for the student script. The supervisor version
`reduction_scripts_supervisors/n1/3_printmasterplot_supervisors.py` is
generated from this script (`make_3_printmasterplot_supervisors.py` in
that repository), so rerun the generator after changes. Points that are
automated only in the supervisor version are listed in
`reduction_scripts_supervisors/n1/TODO.md`.

## Analysis output

- **Line table**: write the marked lines as a CSV (ion, laboratory
  wavelength, observed depth, equivalent width, significance, blend
  partners). To be decided: is measuring the lines part of the students'
  task (then only in the supervisor version)?
- **S/N per panel**: estimate the S/N from the continuum scatter and
  print it in each panel. This helps to judge which lines are reliable.

## Data quality

- **Spikes in the spectra**: the raw orders contain single pixels with
  extreme values (up to +-6e5 ADU, mainly at the order edges), and the
  normalized MIDAS spectrum of OST 179 still has about 100 pixels with
  negative flux. The line identification is robust against them
  (interpolation of pixels with flux <= 0, limited contribution of a single
  line), but the plots still show them. A despiking step before the
  normalization could clean up the plots.
- **Normalization of the individual orders** (`norm_individual = True`,
  specutils): clearly worse than merging first (OST 179: FeI 2 sigma
  instead of 6 sigma). Check whether the option is still needed.

## Code structure

- **Regression test**: a small test with reference spectra (e.g. OST 179,
  Deneb, Alkaid), which checks the detected ions and the number of marked
  lines. A test harness exists outside the repository so far.

## Plot layout

- **Staggered labels**: place neighboring labels at alternating heights
  instead of dropping labels (`MAX_LINES_SAME_WINDOW`).
- **Wavelength-based panels**: panels with a fixed wavelength range
  (e.g. 50 Å) and a small overlap instead of a fixed number of panels, so
  that lines at panel edges are not cut.
