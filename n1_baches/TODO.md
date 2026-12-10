# TODO: 3_printmasterplot.py

Open improvements for the student script. They apply equally to the
supervisor version `reduction_scripts_supervisors/n1/3_printmasterplot_supervisors.py`
(make changes to the common parts in both scripts). Points that are deliberately
automated only in the supervisor version are listed in
`reduction_scripts_supervisors/n1/TODO.md`.

Done in v2.2 (points 1-5 of the review): barycentric correction bug fixes,
PDF page order (PdfPages instead of PyPDF2), merging of `manual_lines`, line
selection within the spectral range (incl. H delta), percentile-based
continuum with optional Balmer exclusion.

## Data reduction

- **Order merging (PYTHON branch, `individual_orders = True`)**
  - The merged spectrum should be resampled onto a uniform wavelength grid.
  - Use linear instead of cubic interpolation (`interp1d(kind='cubic')`),
    which overshoots at spikes and order edges.
  - Make the hard-coded trim of the first order (`wave_cleaned[600:]`) a
    configuration option or determine it from the data.

- **Minor items**
  - Unknown `norm_version` in the PYTHON branch: `continuum` is not
    defined (NameError) and `merged_wave`/`merged_flux` remain astropy
    quantities. Set `continuum = None` and convert to `.value` as in the
    MIDAS branch, or reject unknown values at the start.
  - `check_file_name` only swaps `.fit`/`.FIT` and continues even if the
    file does not exist. Abort with a clear message instead.
  - `fits.open` without closing the file in the read functions
    (`read_baches` and `read_baches_merged`). Use `with fits.open(...)`.
  - Typo in the plot title: "sodium 5589 duplett" should be "sodium D
    doublet (5890/5896 Å)".

## Analysis output

- **Line table**: write the marked lines as a CSV (ion, laboratory
  wavelength, observed depth, equivalent width, significance, blend
  partners), which the students can use for their protocol.
- **Telluric bands**: shade the O2/H2O bands (`TELLURIC_BANDS`) in the
  panel plots, so that they are not mistaken for stellar lines.
- **S/N per panel**: estimate the S/N from the continuum scatter and
  print it in each panel. This helps to judge which lines are reliable.

## Code structure

- **MIDAS/PYTHON branches**: the main program duplicates normalization,
  RV correction, plotting and line identification. Move this into a common
  function `process_spectrum(...)`.
- **Remove legacy code**: `panel_version = 'old'`, `plot_panels` and
  `add_idents` are no longer needed.
- **specutils**: import only when `norm_version = 'specutils_continuum'`
  is used. In specutils 2, `Spectrum1D` is renamed to `Spectrum` (columba
  currently has 1.19), so support both names.
- **Regression test**: a small test with a reference spectrum (e.g. OST179,
  Deneb), which checks the detected ions and the number of marked lines.

## Plot layout

- **Staggered labels**: place neighboring labels at alternating heights
  instead of dropping labels (`MAX_LINES_SAME_WINDOW`).
- **Wavelength-based panels**: panels with a fixed wavelength range
  (e.g. 50 Å) and a small overlap instead of a fixed number of panels, so
  that lines at panel edges are not cut.
