#! /usr/bin/python3
# -*- coding: utf-8 -*-

############################################################################
#             Configuration: modify the file in this section               #
############################################################################

#   Name of file with individual orders
file_with_orders: str = "master_spectrum_wr.fit"

#   Name of file with merged spectrum
file_with_merged_spectrum: str = "master_spectrum_wrm.fit"

#   Name of the object
object_name: str = "star"

###
#   Radial velocity [km/s]
#       The specification of the radial velocity is necessary for the
#       line identification to work correctly (see below).
radial_velocity: float = 0.

###
#   Line identifications
#
#   Ions for which line markers are to be drawn.
#   Example: ["HI", "FeI", ...]
ions: list[str] = []

#   Add lines that are not in the line file
#   Format: {"Element descriptor": [[wavelength, alignment parameter]]}
#           alignment parameter: no longer used (labels are placed
#           automatically), "center" for example
manual_lines: dict[str, list[list[float | str]]] = {"Example Element": [[0., "center"]]}

#   Percent the line flux must be lower than the continuum
percentage_line_flux_must_be_below_continuum: float = 3.

#   Only ions whose lines are found in the spectrum are marked. This is the
#   required significance (in sigma) of the detection. Hydrogen is always
#   marked. With 0, all requested ions are considered, but each marked line
#   must still be visible in the spectrum.
ion_detection_threshold: float = 5.

############################################################################
#                Additional options: only edit if necessary                #
############################################################################

###
#   Extract individual orders and merge by means of PYTHON
#   Possibilities: True or False
#
individual_orders: bool = False

###
#   Panel plots
#
#   Number of panels on each page/plot
n_panels_per_page: int = 5

#   Number of panels into which the spectrum should be split
n_panels: int = 20

###
#   Remove spikes (cosmic rays, bad pixels) from the merged spectra?
#   Only features of 1-2 pixels that are much narrower than the spectral
#   lines are replaced by the median of their neighbors.
#   Possibilities: True or False
remove_spikes: bool = True

###
#   Normalization ?
#   Possibilities: True or False
#
# normalize: bool = False
normalize: bool = True

#   Normalization version
#   Possibilities: `median_max_window` or `specutils_continuum`
#   Default is `median_max_window`
# norm_version: str = 'specutils_continuum'
norm_version: str = 'median_max_window'

#   Normalize before merging of the orders
#   Possibilities: True or False
#   If `False` the orders will be merged first and the merged spectrum will
#   be normalized afterward.
#   DEPRECATED: normalizing the individual orders gives clearly worse results
#   than merging first and will be removed. Requires specutils.
norm_individual: bool = False
# norm_individual: bool = True

#   Width [Å] around the hydrogen lines that is excluded from the continuum
#   estimate (norm_version = median_max_window). Hot stars (O to early F)
#   have Balmer wings of several 10 Å that would otherwise be partly
#   normalized away; for those, a value of about 50 is suitable (also needed
#   for meaningful equivalent widths of the hydrogen lines in the line
#   table). For cooler stars, use 0, since the continuum interpolated over
#   the excluded range is less accurate there.
balmer_wing_width: float = 0.

#   Order of the polynomial used to normalize the spectra
#   (norm_version = specutils_continuum)
porder: int = 5

#   Wavelength window used to estimate continuum points
#   (norm_version = specutils_continuum)
median_window: int = 61

#   Number of wavelength bins that should be removed from the beginning
#   of the orders to improve flux normalization between the orders
#   (individual_orders = True). The first order usually needs a larger value.
trim_value_start_first_order: int = 600
trim_value_start_order: int = 0
# trim_value_start_order: int = 400


###
#   Line identifications
#
#   File containing the line data (tab separated, columns: element,
#   wave_A, loggf, lower_state_eV)
line_file: str = "/home/pollux/projects/reduction_scripts_students/n1_baches/atomic_lines.tsv"

###
#   Debug options
#
#   Debug plot: Creates a plot that can be used check order merging
#   Possibilities: True or False
debug_plot: bool = False
# debug_plot: bool = True


############################################################################
#                               Libraries                                  #
############################################################################

import os
import itertools
import math

from scipy import optimize

import numpy as np

import pandas as pd

import matplotlib.pyplot as plt

from astropy.io import fits
from astropy.modeling import models, fitting
from astropy.stats import sigma_clip, mad_std
import astropy.units as u

from scipy.ndimage import (
    median_filter,
    minimum_filter1d,
    percentile_filter,
    uniform_filter1d,
)
from scipy.constants import c
from scipy.special import voigt_profile

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MultipleLocator


############################################################################
#                               Functions                                  #
############################################################################

class Bcolors:
    HEADER = '\033[95m'
    OKBLUE = '\033[94m'
    OKGREEN = '\033[92m'
    WARNING = '\033[93m'
    FAIL = '\033[91m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'
    UNDERLINE = '\033[4m'


#   Plot style shared by all plots: closed frame, thin spectrum line,
#   recessive grey axes, the spectrum in blue and the hydrogen lines in orange
#   (blue/orange are distinguishable with color vision deficiencies)
COLOR_TEXT = "#191919"
COLOR_TEXT_SECONDARY = "#666666"
COLOR_FRAME = "#666666"
COLOR_GRID = "#d9d9d9"
COLOR_SPECTRUM = "#257de0"
COLOR_SPECTRUM_LIGHT = "#9dc8f7"
COLOR_HYDROGEN = "#f47230"
COLOR_TELLURIC = "#ececec"
#   Background of labels within the panels (readable on top of the spectrum)
LABEL_BACKGROUND = dict(
    facecolor="white", edgecolor="none", alpha=0.75, boxstyle="square,pad=0.15",
)
PLOT_STYLE = {
    "pdf.fonttype": 42,
    "font.size": 9,
    "text.color": COLOR_TEXT,
    "axes.edgecolor": COLOR_FRAME,
    "axes.linewidth": 0.8,
    "axes.labelcolor": COLOR_TEXT_SECONDARY,
    "axes.labelsize": 9,
    "axes.axisbelow": True,
    "xtick.color": COLOR_FRAME,
    "ytick.color": COLOR_FRAME,
    "xtick.labelcolor": COLOR_TEXT_SECONDARY,
    "ytick.labelcolor": COLOR_TEXT_SECONDARY,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "xtick.minor.visible": True,
    "xtick.minor.size": 1.5,
    "legend.frameon": False,
    "legend.fontsize": 8,
}
plt.rcParams.update(PLOT_STYLE)

font = {'family': 'serif',
        'color': 'red',
        'weight': 'normal',
        'size': 12,
        }


def consecutive(data, step_size=1):
    """
        Find consecutive elements in a numpy array

        Idee       : stackoverflow.com/questions/7352684/how-to-find-the-groups-of-consecutive-elements-in-a-numpy-array
        ----

        Parameters
        ----------
        data       : `numpy.ndarray`
            Data array

        step_size  : `integer`, optional
            Step size between the consecutive elements
    """
    return np.split(data, np.where(np.diff(data) != step_size)[0] + 1)


#   Wavelengths [Å] of the sodium D lines (D2, D1)
SODIUM_D_LINES = (5889.95, 5895.92)


def correct_for_radial_velocity(wave_length, flux, radial_velocity, name_obj,
                                plot=False, merge_type=None, normalize=True):
    """
        Correct wave length array for radial velocity

        Parameters
        ----------
        wave_length         : `numpy.ndarray`
            Wavelength data

        flux                : `numpy.ndarray`
            Flux data

        radial_velocity     : `float`
            Radial velocity

        name_obj            : `string`
            Name of the object

        plot                : `boolean`, optional
            If `True` the plot will be shown
            Default is ``False``.

        merge_type          : `string`, optional
            String characterizing the merging procedure. It will be part of
             the filename.
            Default is ``None``.

        normalize           : `boolean`, optional
            If `True`, it is assumed that the flux is normalized.
            Default is ``True``.

        Returns
        -------
        corr_wl             : `numpy.ndarray`
            Redial velocity corrected wavelength
    """
    #   Correct wave length data
    if radial_velocity:
        corrected_wave_length = wave_length / (np.sqrt(
            (c + radial_velocity * 1000) / (c - radial_velocity * 1000)
        ))
    else:
        corrected_wave_length = wave_length

    #   Plot the vicinity of the sodium D lines (margin of 20 Å)
    x_limit = (SODIUM_D_LINES[0] - 20., SODIUM_D_LINES[1] + 20.)
    in_range = ((corrected_wave_length > x_limit[0])
                & (corrected_wave_length < x_limit[1]))
    figure, axis = plt.subplots(figsize=(6.5, 4.6))
    #   Room for the header and the (vertical) labels above the plot
    figure.subplots_adjust(
        left=0.12, right=0.96, top=1. - 1.45 / 4.6, bottom=0.12,
    )
    if radial_velocity:
        subtitle = f"Corrected for the radial velocity ({radial_velocity:+.2f} km/s)"
    else:
        subtitle = "Not corrected for the radial velocity"
    add_plot_header(
        figure, f"{name_obj.replace('_', ' ')} · sodium D doublet", subtitle,
    )
    axis.step(
        corrected_wave_length[in_range], flux[in_range], where="mid",
        color=COLOR_SPECTRUM, linewidth=0.8, zorder=3,
    )
    axis.set_xlim(x_limit)
    axis.set_xlabel("Wavelength [Å]")
    if np.any(in_range):
        if normalize:
            axis.set_ylim(
                0., max(1.35, np.nanpercentile(flux[in_range], 99.5) * 1.15),
            )
            axis.axhline(1., color=COLOR_GRID, linewidth=0.8, zorder=1)
        else:
            axis.set_ylim(0., np.nanmax(flux[in_range]) * 1.2)
    axis.set_ylabel("Normalized flux" if normalize else "Relative flux")
    add_line_labels(
        {
            "Na I D$_2$": [[SODIUM_D_LINES[0], "center"]],
            "Na I D$_1$": [[SODIUM_D_LINES[1], "center"]],
        },
        x_limit,
        axis,
    )
    if plot:
        plt.show()
    if merge_type is not None:
        figure.savefig(f"output/Vicinity_sodium_{name_obj}_{merge_type}.pdf")
    else:
        figure.savefig(f"output/Vicinity_sodium_{name_obj}.pdf")
    plt.close(figure)

    return corrected_wave_length


def count_matching_points(scaling_factors, flux_1, flux_2):
    """
        Number of points where the flux of two spectra differs by less than
        2 % of the median flux of the first spectrum, for each scaling
        factor of the second spectrum

        Parameters
        ----------
        scaling_factors : `numpy.ndarray`
            Scaling factors of the second spectrum

        flux_1          : `numpy.ndarray`
            Flux of spectrum 1

        flux_2          : `numpy.ndarray`
            Flux of spectrum 2

        Returns
        -------
                        : `numpy.ndarray`
            Number of matching points for each factor
    """
    limit = np.abs(0.02 * np.nanmedian(flux_1))
    overlap = np.isfinite(flux_1) & np.isfinite(flux_2)
    flux_1, flux_2 = flux_1[overlap], flux_2[overlap]
    return np.array([
        np.sum(np.abs(flux_1 - factor * flux_2) < limit)
        for factor in scaling_factors
    ])


def make_spectrum(wave_length, flux):
    """
        Create a specutils spectrum object

        specutils is only needed for ``norm_version = 'specutils_continuum'``
        and is therefore imported here. In specutils 2, ``Spectrum1D`` was
        renamed to ``Spectrum``.

        Parameters
        ----------
        wave_length         : `astropy.units.Quantity`
            Wavelength data

        flux                : `astropy.units.Quantity`
            Flux data

        Returns
        -------
                            : `specutils.Spectrum` or `specutils.Spectrum`
            Spectrum object
    """
    try:
        from specutils import Spectrum
    except ImportError:
        from specutils import Spectrum1D as Spectrum
    return Spectrum(spectral_axis=wave_length, flux=flux)


def normalize_spectrum_interval(wave_length, flux, median_window,
                                normalization_order):
    """
        Normalize a spectrum. If the normalization is not sufficient, the
        spectrum will be split in segments and the normalization will
        be repeated for those segments. The segments will be merged afterward.

        Parameters
        ----------
        wave_length         : `numpy.ndarray`
            Array with wavelength data

        flux                : `numpy.ndarray`
            Array with flux data

        median_window       : `integer`
            Window in Pixel used in median smoothing

        normalization_order : `integer`
            Order of the polynomial that is used for normalization

        Returns
        -------
        wave_length         : `numpy.ndarray`
            Array with normalized wavelength data

        flux                : `numpy.ndarray`
            Array with normalized  flux data
    """
    #   Create spectrum object
    spectrum_1d = make_spectrum(wave_length, flux)

    #   Normalize the merged spectrum
    spectrum_1d, std = normalize_spectrum(
        spectrum_1d,
        median_window=median_window,
        normalization_order=normalization_order,
    )
    if std <= 0.05:
        return spectrum_1d.spectral_axis, spectrum_1d.flux

    #   Standard deviation too high: normalize overlapping segments
    #   separately (the overlap allows the normalization afterburner to
    #   take effect) and merge them
    n_segments = 10
    n_points = len(wave_length)
    boundaries = np.linspace(0, n_points, n_segments + 1).astype(int)
    overlap = int(n_points / n_segments * 0.15)
    segments = []
    for segment_start, segment_end in zip(boundaries[:-1], boundaries[1:]):
        first = max(segment_start - overlap, 0)
        last = min(segment_end + overlap, n_points)
        segments.append(
            make_spectrum(wave_length[first:last], flux[first:last])
        )

    return normalize_and_merge_spectra(
        segments,
        median_window=median_window,
        normalization_order=normalization_order,
    )


def normalize_spectrum(spectrum_1d, median_window=61, normalization_order=9):
    """
        Normalize a spectrum

        Parameters
        ----------
        spectrum_1d             : `specutils.Spectrum`
            Spectrum to normalize

        median_window           : `int`, optional
            Window in Pixel used in median smoothing
            Default is ``61``.

        normalization_order     : `int`, optional
            Order of the polynomial used to find the continuum
            Default is ``9``.

        Returns
        -------
        normalized_spectrum_1d  : `specutils.Spectrum`
            Normalized spectrum
    """
    from specutils import SpectralRegion
    from specutils.fitting import fit_generic_continuum

    #   Regions that should not be used for continuum estimation,
    #   such as broad atmospheric absorption bands
    excluded_regions = [
        SpectralRegion(4295. * u.AA, 4315. * u.AA),
        # SpectralRegion(6860.* u.AA, 6880.* u.AA),
        SpectralRegion(6860. * u.AA, 6910. * u.AA),
        # SpectralRegion(7590.* u.AA, 7650.* u.AA),
        SpectralRegion(7590. * u.AA, 7680. * u.AA),
        SpectralRegion(9260. * u.AA, 9420. * u.AA),
        # SpectralRegion(11100.* u.AA, 11450.* u.AA),
        # SpectralRegion(13300.* u.AA, 14500.* u.AA),
        SpectralRegion(4080. * u.AA, 4120. * u.AA),
        SpectralRegion(4320. * u.AA, 4360. * u.AA),
        SpectralRegion(4825. * u.AA, 4885. * u.AA),
        SpectralRegion(6530. * u.AA, 6600. * u.AA),
    ]

    #   First estimate of the continuum
    #   -> will be two for late type stars because of the many absorption lines
    #   -> to limit execution time use simple LinearLSQFitter()
    #       -> reduces normalization accuracy
    _continuum = fit_generic_continuum(
        spectrum_1d,
        model=models.Chebyshev1D(normalization_order),
        fitter=fitting.LinearLSQFitter(),
        median_window=median_window,
        exclude_regions=excluded_regions,
    )(spectrum_1d.spectral_axis)

    #   Normalize spectrum
    normalized_spectrum_1d = spectrum_1d / _continuum

    #   Sigma clip the normalized spectrum to rm spectral lines
    clipped_flux = sigma_clip(
        normalized_spectrum_1d.flux.value,
        sigma_lower=1.25,
        sigma_upper=3.,
        # sigma_upper=4.,
        axis=0,
        grow=1.,
    )

    #   Calculate mask
    mask = np.invert(clipped_flux.recordmask)

    #   Make new spectrum
    masked_spectrum_1d = make_spectrum(
        spectrum_1d.spectral_axis[mask],
        spectrum_1d.flux[mask],
    )

    # Determine new continuum
    _continuum = fit_generic_continuum(
        masked_spectrum_1d,
        model=models.Chebyshev1D(normalization_order),
        fitter=fitting.LinearLSQFitter(),
        median_window=median_window,
        exclude_regions=excluded_regions,
    )(spectrum_1d.spectral_axis)

    #   Normalize spectrum again
    normalized_spectrum_1d = spectrum_1d / _continuum

    return normalized_spectrum_1d, mad_std(normalized_spectrum_1d.flux)


def normalize_and_merge_spectra(spectra_list, median_window=61, normalization_order=9):
    """
        Normalize spectra and merge them afterward

        Parameters
        ----------
        spectra_list        : `list` of `specutils.Spectrum`
            Spectra to normalize and merge

        median_window       : `int`, optional
            Window in Pixel used in median smoothing
            Default is ``61``.

        normalization_order : `int`, optional
            Polynomial order used for normalization
            Default is ``9``.

        Returns
        -------
                            : `list` of `specutils.Spectrum`
            Normalized and merged spectrum
    """
    #   Normalize spectra
    normalized_spectra_list = []
    for spec in spectra_list:
        normalized_spectra_list.append(
            normalize_spectrum(
                spec,
                median_window=median_window,
                normalization_order=normalization_order
            )[0]
        )

    #   Merge spectra
    return merge_normalized_spectra(normalized_spectra_list)


def common_wavelength_grid(wave_length_list):
    """
        Uniform wavelength grid that covers all spectra/orders

        The step size is the smallest median step size of the spectra, so
        that the resolution is not degraded.

        Parameters
        ----------
        wave_length_list    : `list` of `astropy.units.Quantity`
            Wavelength data of the spectra

        Returns
        -------
                            : `astropy.units.Quantity`
            Common wavelength grid
    """
    unit = wave_length_list[0].unit
    values = [
        np.sort(wave_length.to_value(unit)) for wave_length in wave_length_list
        if len(wave_length) > 1
    ]
    step = min(np.median(np.diff(wave_length)) for wave_length in values)
    start = min(wave_length[0] for wave_length in values)
    end = max(wave_length[-1] for wave_length in values)
    n_points = int(np.floor((end - start) / step + 1e-6)) + 1
    return (start + step * np.arange(n_points)) * unit


def resample(wave_length, flux, new_wave_length):
    """
        Interpolate a spectrum linearly onto a new wavelength grid. Outside
        the wavelength range of the spectrum, the flux is NaN.

        Linear interpolation is used, since cubic interpolation overshoots
        at spikes and at the edges of the orders.

        Parameters
        ----------
        wave_length         : `astropy.units.Quantity`
            Wavelength data

        flux                : `astropy.units.Quantity` or `numpy.ndarray`
            Flux data

        new_wave_length     : `astropy.units.Quantity`
            New wavelength grid

        Returns
        -------
                            : `numpy.ndarray`
            Flux on the new wavelength grid (without unit)
    """
    unit = new_wave_length.unit
    wave_length = wave_length.to_value(unit)
    flux = np.asarray(getattr(flux, 'value', flux), dtype=float)
    wave_length, indices = np.unique(wave_length, return_index=True)
    return np.interp(
        new_wave_length.value,
        wave_length,
        flux[indices],
        left=np.nan,
        right=np.nan,
    )


def median_of_covered_points(wave_length, flux_list):
    """
        Median of several spectra on the same wavelength grid. Wavelength
        points without data in any of the spectra are removed.

        Parameters
        ----------
        wave_length         : `astropy.units.Quantity`
            Common wavelength grid

        flux_list           : `list` of `numpy.ndarray`
            Flux of the spectra on the common grid (NaN outside the spectra)

        Returns
        -------
        wave_length         : `astropy.units.Quantity`
            Wavelength points covered by at least one spectrum

        median_flux         : `numpy.ndarray`
            Median flux at these points
    """
    flux_array = np.array(flux_list, dtype=float)
    covered = np.any(np.isfinite(flux_array), axis=0)
    return wave_length[covered], np.nanmedian(flux_array[:, covered], axis=0)


def merge_normalized_spectra(spectra_list):
    """
        Merge normalized spectra

        Parameters
        ----------
        spectra_list            : `list` of `specutils.Spectrum`
            List with normalized spectra

        Returns
        -------
        resampled_wavelength    : `list` of `float`
            Common wave length scale

        median_merged_flux      : `list` of `float`
            Merged flux data

    """
    #   Extract wavelength and flux data
    wave_length = []
    flux = []
    for spec in spectra_list:
        wave_length.append(spec.spectral_axis)
        flux.append(spec.flux)

    #   Build common wave length scale
    resampled_wavelength = common_wavelength_grid(wave_length)

    #   Get flux unit
    flux_unit = flux[0].unit

    #   Interpolate flux on new wavelength grid
    resampled_flux = [
        resample(wave_length_element, flux_element, resampled_wavelength)
        for wave_length_element, flux_element in zip(wave_length, flux)
    ]

    #   Normalization afterburner
    #   -> attempts to improve normalization in the overlap regions
    resampled_flux = normalization_afterburner(resampled_flux)

    #   Merge flux (only where at least one spectrum has data)
    resampled_wavelength, median_merged_flux = median_of_covered_points(
        resampled_wavelength,
        resampled_flux,
    )

    return resampled_wavelength, median_merged_flux * flux_unit


def normalization_afterburner(flux_list):
    """
        Afterburner that attempts to correct spectra (especially echelle
        orders) that are not well normalized before merging.
            -> only works if there is an overlap region
            -> assumes that there are only two spectra/orders that overlap
            -> assumes that one of the spectra is well normalized

        Parameters
        ----------
        flux_list       : `list` of `numpy.ndarray`
            Flux of the spectra to normalize

        Returns
        -------
        flux_list       : `list` of `numpy.ndarray`
            Normalized flux
    """

    for i in range(1, len(flux_list)):
        #   Calculate flux difference
        flux_difference = flux_list[i - 1] - flux_list[i]

        #   Check if overlap region exists
        #   -> if not, do nothing
        if ~np.all(np.isnan(flux_difference)):
            #   Determine where flux is negative
            negative_flux_difference_bins = np.argwhere(
                flux_difference < -0.01
            )

            #   Find consecutive elements -> build groups
            negative_flux_difference_ranges = consecutive(
                negative_flux_difference_bins.flatten()
            )

            #   Loop over negative groups
            for negative_difference in negative_flux_difference_ranges:
                #   Restrict to groups with more than 5 elements
                if len(negative_difference) > 5:
                    #   Check if flux of the first spectrum
                    #   is negative in this area
                    #   -> if yes replace
                    #   -> otherwise replace flux in the second spectrum
                    if (np.nanmedian(flux_list[i - 1][negative_difference] - 1)
                            < -0.05):
                        flux_list[i - 1][negative_difference] = flux_list[i][negative_difference]
                    else:
                        flux_list[i][negative_difference] = flux_list[i - 1][negative_difference]

            #   Determine where flux is positive
            positive_flux_difference_bins = np.argwhere(flux_difference > 0.01)

            #   Find consecutive elements -> build groups
            positive_flux_difference_ranges = consecutive(
                positive_flux_difference_bins.flatten()
            )

            #   Loop over positive groups
            for positive_difference in positive_flux_difference_ranges:
                #   Restrict to groups with more than 5 elements
                if len(positive_difference) > 5:
                    #   Check if flux of the second spectrum
                    #   is negative in this area
                    #   -> if yes replace
                    #   -> otherwise replace flux in the first spectrum
                    if (np.nanmedian(flux_list[i][positive_difference] - 1)
                            < -0.05):
                        flux_list[i][positive_difference] = flux_list[i - 1][positive_difference]
                    else:
                        flux_list[i - 1][positive_difference] = flux_list[i][positive_difference]

    return flux_list


def adjust_intersected_spectra(flux_1, flux_2, debug_plot=False, wave_length=None,
                               id_intersection=None):
    """
        Combines two spectra whose flux intersects

        Goal        : Tries to avoid or at least reduce jumps, while merging
        ----

        Parameters
        ----------
        flux_1          : `numpy.ndarray`
            Flux of the first spectrum

        flux_2          : `numpy.ndarray`
            Flux of the second spectrum

        debug_plot      : `boolean`, optional
            If ``True`` the intersection range will be marked on the
            debug plot
            Default is ``False``.

        wave_length     : `numpy.ndarray`, optional
            Wavelength array
            Default is ``None``.

        id_intersection : `integer`, optional
            ID of the current "intersection"
            Default is ``None``.

        Returns
        -------
        flux_1          : `numpy.ndarray`
            Modified flux of the first spectrum

        flux_2          : `numpy.ndarray`
            Modified flux of the second spectrum
    """
    #   Calculate flux difference
    flux_difference = flux_1 - flux_2

    #   Check if overlap exists?
    if ~np.all(np.isnan(flux_difference)):
        #   Calculate range where the flux difference < 10% of maximum of
        #   the flux difference to identify the range where flux intersects
        absolute_flux_difference = np.absolute(flux_difference)
        ids_overlap_region = np.argwhere(
            absolute_flux_difference / np.nanmax(absolute_flux_difference) <= 0.1
        )

        #   Return is no intersection was identified
        if len(ids_overlap_region) == 0:
            return flux_1, flux_2

        #   Find and restrict to center of intersection region
        length_overlap_region = len(ids_overlap_region)
        center_overlap_region = ids_overlap_region[
            int(length_overlap_region / 2.)
        ][0]

        #   Median flux around 10% of intersection region
        #   (plus 1 to ensure that range is not 0)
        intersection_region = int(length_overlap_region * 0.05) + 1
        intersection_region_start = center_overlap_region - intersection_region
        intersection_region_end = center_overlap_region + intersection_region
        median_flux_1_intersection_region = np.median(
            flux_1[intersection_region_start:intersection_region_end]
        )
        if median_flux_1_intersection_region == 0.:
            median_flux_1_intersection_region = 1.

        #   Cut flux range to the overlap range
        flux_difference_overlap = flux_difference[~np.isnan(flux_difference)]

        #   First and last flux point
        start_value_flux_difference_overlap = flux_difference_overlap[0]
        end_value_flux_difference_overlap = flux_difference_overlap[-1]

        #   Find index of the above
        id_start_overlap = np.nanargmin(
            np.absolute(flux_difference - start_value_flux_difference_overlap)
        )
        id_end_overlap = np.nanargmin(
            np.absolute(flux_difference - end_value_flux_difference_overlap)
        )

        #   Plot markers for overlapping region
        if debug_plot:
            plt.plot(
                [
                    wave_length[id_start_overlap].value,
                    wave_length[id_start_overlap].value
                ],
                [
                    0.9 * flux_1[id_start_overlap],
                    1.1 * flux_1[id_start_overlap]
                ],
                color='b',
                linestyle='--',
            )
            plt.plot(
                [
                    wave_length[id_end_overlap].value,
                    wave_length[id_end_overlap].value
                ],
                [
                    0.9 * flux_1[id_end_overlap],
                    1.1 * flux_1[id_end_overlap]
                ],
                color='b',
                linestyle='--',
            )
            plt.plot(
                [
                    wave_length[center_overlap_region].value,
                    wave_length[center_overlap_region].value
                ],
                [
                    0.9 * flux_1[center_overlap_region],
                    1.1 * flux_1[center_overlap_region]
                ],
                color='r',
                linestyle='--',
            )
            plt.text(
                wave_length[center_overlap_region].value,
                1.2 * flux_1[center_overlap_region],
                ' ' + str(id_intersection) + ' ',
                # rotation=90,
                ha='center',
                va='top',
                fontdict=font,
            )

        #   Calculate 3% of the length of the overlap range
        overlap_range_3_percent = int(len(flux_difference_overlap) * 0.03)

        #   Ensure that the above is at least 1
        if overlap_range_3_percent == 0:
            overlap_range_3_percent = 1

        #   Median flux of the first and last 3% in terms of bins
        median_flux_difference_overlap_start = np.median(
            flux_difference_overlap[0:overlap_range_3_percent]
        )
        median_flux_difference_overlap_end = np.median(
            flux_difference_overlap[overlap_range_3_percent * -1:]
        )

        #   If the flux difference is larger than 3% at one edge of the overlap
        #   region, remove the overlapping flux ranges, since the following
        #   merging process would in this case lead to jumps in the merged spectrum
        first_edge_evaluation = np.abs(
            median_flux_difference_overlap_start / median_flux_1_intersection_region
        )
        second_edge_evaluation = np.abs(
            median_flux_difference_overlap_end / median_flux_1_intersection_region
        )
        if first_edge_evaluation > 0.03 or second_edge_evaluation > 0.03:
            flux_2[id_start_overlap:center_overlap_region] = np.nan
            flux_1[center_overlap_region:id_end_overlap] = np.nan

    return flux_1, flux_2


#   Search range (factor) around the median flux ratio and step (relative)
#   for the scaling of neighboring orders, see `match_two_spectra`
MATCH_FACTOR_RANGE = 2.
MATCH_FACTOR_STEP = 0.001


def match_two_spectra(flux_1, flux_2, initial_normalization_factor):
    """
        Normalize and adjust flux of two spectra

        Parameters
        ----------
        flux_1                          : `numpy.ndarray`
            Flux of first spectrum

        flux_2                          : `numpy.ndarray`
            Flux of second spectrum

        initial_normalization_factor    : `float`
            Factor used if the spectra do not overlap or the flux ratio is
            not defined. Usually the
            normalization factor of previous iteration/order

        Returns
        -------
                                        : `numpy.ndarray`
            Flux of second spectrum (`flux_2`) scaled to the first
            one (`flux_1`)

        norm_factor                     : `float`
            Scaling factor of `flux_2`

        Idea: https://stackoverflow.com/questions/13846213/create-composite-spectrum-from-two-unnormalized-spectra
    """

    #   Scaling factor that maximizes the number of overlapping points with
    #   a flux difference below 2 % (see `count_matching_points`). This
    #   number is a step function of the factor, so a grid around the
    #   median flux ratio is searched (``MATCH_FACTOR_RANGE``,
    #   ``MATCH_FACTOR_STEP``); the center of the best factors is used. The
    #   result is reproducible (a random search such as basinhopping gives
    #   a different factor within the plateau in each run).
    overlap = (np.isfinite(flux_1) & np.isfinite(flux_2)
               & (np.asarray(flux_2) != 0.))
    if np.sum(overlap) < 10:
        norm_factor = initial_normalization_factor
    else:
        ratio = np.median(np.asarray(flux_1)[overlap] / np.asarray(flux_2)[overlap])
        if not (np.isfinite(ratio) and ratio > 0.):
            ratio = initial_normalization_factor
        factors = ratio * np.exp(np.arange(
            -np.log(MATCH_FACTOR_RANGE), np.log(MATCH_FACTOR_RANGE),
            MATCH_FACTOR_STEP,
        ))
        n_matching = count_matching_points(factors, flux_1, flux_2)
        norm_factor = float(np.median(factors[n_matching == n_matching.max()]))

    #   Adjust flux and return
    return flux_2 * norm_factor, norm_factor


def merge_spectra(wave_length, flux, trim_value_start_order=400,
                  trim_value_start_first_order=600, debug_plot=False):
    """
        Resample spectra on a common wavelength scale and merge those

        Parameters
        ----------
        wave_length             : `list` of `numpy.ndarray`'s
            List of the wavelength ranges

        flux                    : `list` of `numpy.ndarray`'s
            List of the flux ranges corresponding to the wavelength ranges
            in `wave` that should be merged

        trim_value_start_order  : `integer`, optional
            The number of wavelength bins that should be removed from the start
            of the orders.
            Default is ``400``.

        trim_value_start_first_order    : `integer`, optional
            The number of wavelength bins that should be removed from the start
            of the first order.
            Default is ``600``.

        debug_plot              : `boolean`, optional
            If ``True`` the intersection range will be marked on the
            debug plot
            Default is ``False``.

        Returns
        -------
                                : `numpy.ndarray`
            The resampled wavelength scale and the merged flux

                                : `numpy.ndarray`
            The resampled and merged flux
    """
    #   Build common wavelength scale
    resampled_wavelength = common_wavelength_grid(wave_length)

    #   Prepare list for flux
    resampled_flux = []

    #   Initial normalization factor
    initial_normalization_factor = 1.

    #   Get flux unit
    flux_unit = flux[0].unit

    print(f"{Bcolors.BOLD}   Match order fluxes ...{Bcolors.ENDC}")
    for i, wave in enumerate(wave_length):
        #   Calculate positions where flux is 0. and rm those
        index_null_flux = np.argwhere(flux[i] == 0.)

        wave_cleaned = np.delete(wave, index_null_flux)
        flux_cleaned = np.delete(flux[i], index_null_flux)

        #   Trim start of the spectral ranges to improve normalization
        #   This proves to be useful in some cases and does not do harm in
        #   the other.
        trim = trim_value_start_first_order if i == 0 else trim_value_start_order
        wave_cleaned = wave_cleaned[trim:]
        flux_cleaned = flux_cleaned[trim:]

        #   Interpolate flux on common wavelength scale
        resampled_flux.append(
            resample(wave_cleaned, flux_cleaned, resampled_wavelength)
        )

        if i > 0:
            print(f"   Adjust flux of order {i} to {i + 1}\r", end="")
            #   Adjust flux of the individual spectra
            resampled_flux[i], initial_normalization_factor = match_two_spectra(
                resampled_flux[i - 1],
                resampled_flux[i],
                initial_normalization_factor,
            )
        if debug_plot:
            plt.step(resampled_wavelength, resampled_flux[i])

    #   Improve overlapping edges before merging
    for i, wave in enumerate(wave_length):
        if i > 0:
            print(
                f"   Improve overlapping edges for order {i} and {i + 1}\r",
                end=""
            )
            #   Manipulate spectra if they "intersect"
            resampled_flux[i - 1], resampled_flux[i] = adjust_intersected_spectra(
                resampled_flux[i - 1],
                resampled_flux[i],
                debug_plot=debug_plot,
                wave_length=resampled_wavelength,
                id_intersection=i,
            )
    print("                                                        \r", end="")

    #   Merge flux (only where at least one order has data)
    print(f"{Bcolors.BOLD}   Merge orders... {Bcolors.ENDC}")
    resampled_wavelength, median_merged_flux = median_of_covered_points(
        resampled_wavelength,
        resampled_flux,
    )

    return resampled_wavelength, median_merged_flux * flux_unit


def normalize_spectrum_median_max_window(wave_length, flux, object_name="",
                                         lines_to_skip=None,
                                         range_to_skip_around_lines_to_skip=None,
                                         continuum_percentile=95.):
    """
        Normalize a spectrum to its continuum

        The continuum is a high percentile of the median filtered flux in a
        running window, smoothed over the same window. A percentile is used
        instead of the maximum, because a single cosmic ray or emission
        spike would otherwise lift the continuum over the whole window.

        Parameters
        ----------
        wave_length                         : `numpy.ndarray`
            Wavelength data

        flux                                : `numpy.ndarray`
            Flux data

        object_name                         : `string`, optional
            Name of the object
            Default is an empty string.

        lines_to_skip                       : `list` or None, optional
            Line wavelength that should be skipped during continuum
            determination
            Default is ``None``.

        range_to_skip_around_lines_to_skip  : `list` or `None`, optional
            Wavelength limits that should be applied around each line that
            should be skipped
            Default is ``None``.

        continuum_percentile                : `float`, optional
            Percentile of the flux in the running window used as continuum
            Default is ``95``.

        Returns
        -------
        normalized_flux                     : `numpy.ndarray`
            Normalized flux data

        continuum                           : `numpy.ndarray`
            Continuum data points
    """
    #   Sanitize variables
    if lines_to_skip is None:
        lines_to_skip = []
    if range_to_skip_around_lines_to_skip is None:
        range_to_skip_around_lines_to_skip = []

    #   Calculate median of the step size between wavelength points
    wave_length_step = np.median(np.diff(wave_length))

    medium_window_size = 0.5
    max_window_size = 12
    #   Calculate number of elements in the maximum and median window
    elements_in_medium_window = math.floor(
        medium_window_size / wave_length_step
    )
    elements_in_max_window = math.floor(max_window_size / wave_length_step)

    if elements_in_max_window == 0 or elements_in_medium_window == 0:
        raise ValueError(
            "Medium/Maximum window sizes need to be bigger than a "
            "wavelength step!"
        )

    #   Apply median and percentile filter with the corresponding window
    #   sizes
    flux_for_interpolation = median_filter(
        flux,
        size=elements_in_medium_window,
    )
    flux_for_interpolation = percentile_filter(
        flux_for_interpolation,
        continuum_percentile,
        size=elements_in_max_window,
    )

    #   Cut spectral lines that would spoil the continuum fit such as broad
    #   hydrogen lines
    spectral_lines_mask = np.ones(np.shape(wave_length), dtype=bool)
    for i, line_wave_length in enumerate(lines_to_skip):
        line_mask = np.logical_or(
            wave_length > line_wave_length + range_to_skip_around_lines_to_skip[i],
            wave_length < line_wave_length - range_to_skip_around_lines_to_skip[i]
        )
        spectral_lines_mask = np.logical_and(
            spectral_lines_mask,
            line_mask
        )

    flux_for_interpolation = flux_for_interpolation[spectral_lines_mask]
    wave_length_for_interpol = wave_length[spectral_lines_mask]

    #   Interpolate linearly over the skipped ranges and smooth (an
    #   interpolating spline overshoots at the edges of the skipped ranges)
    continuum = uniform_filter1d(
        np.interp(wave_length, wave_length_for_interpol, flux_for_interpolation),
        elements_in_max_window,
        mode='nearest',
    )

    #   Normalize spectrum
    normalized_flux = flux / continuum

    if object_name != "":
        np.savetxt(
            f"flux_normalized_{object_name}.csv",
            np.transpose((wave_length, normalized_flux)),
            delimiter=",",
        )

    return normalized_flux, continuum


#   Spike removal: minimum deviation from the median of the neighboring
#   pixels (in units of the local noise), minimum fraction of the deviation
#   from the local continuum (about 0.25 for resolved absorption lines and
#   about 1 for spikes), width [pixel] of the median filter, width [pixel]
#   of the window for the local noise, and minimum noise (fraction of the
#   continuum; very smooth spectra would otherwise give false spikes)
SPIKE_SIGMA = 5.
SPIKE_FRACTION = 0.5
SPIKE_MEDIAN_WIDTH = 5
SPIKE_NOISE_WIDTH = 201
SPIKE_MIN_NOISE = 1e-3


def find_spikes(wave_length, flux):
    """
        Find spikes (cosmic rays, bad pixels): pixels that deviate strongly
        from the median of their neighbors, where this deviation is most of
        the deviation from the local continuum. Spikes upwards must also be
        clearly above the continuum. Spectral lines are resolved
        (spread over at least 3 pixels), so that their central pixel
        deviates from the median of the neighbors only by about a quarter
        of the line depth.

        Parameters
        ----------
        wave_length         : `numpy.ndarray`
            Wavelength data (sorted)

        flux                : `numpy.ndarray`
            Flux data

        Returns
        -------
        spikes              : `numpy.ndarray` of `bool`
            Mask of the spike pixels

        median_flux         : `numpy.ndarray`
            Median filtered flux (replacement values)
    """
    flux = np.asarray(flux, dtype=float)
    median_flux = median_filter(flux, size=SPIKE_MEDIAN_WIDTH, mode='nearest')
    residual = flux - median_flux

    #   Local noise from the differences between pixels two pixels apart
    #   (DER_SNR, see `signal_to_noise_ratio`). The scatter of ``residual``
    #   is not suitable, since it is 0 whenever the pixel is the median.
    padded = np.pad(flux, 2, mode='edge')
    second_differences = np.abs(2. * flux - padded[:-4] - padded[4:])
    noise = 1.482602 / np.sqrt(6.) * median_filter(
        second_differences, size=SPIKE_NOISE_WIDTH, mode='mirror',
    )

    step = np.median(np.diff(wave_length))
    n_continuum = max(int(25. / step), 3)
    continuum = percentile_filter(
        median_flux, 90, size=n_continuum, mode='nearest',
    )
    deviation = flux - continuum
    noise = np.maximum(noise, SPIKE_MIN_NOISE * np.abs(continuum))

    #   Positive deviations must also be clearly above the continuum (the
    #   flux between two close lines is a local maximum close to the
    #   continuum)
    spikes = ((np.abs(residual) > SPIKE_SIGMA * noise)
              & (np.abs(residual) > SPIKE_FRACTION * np.abs(deviation))
              & ((residual < 0.) | (deviation > SPIKE_SIGMA * noise)))
    return spikes, median_flux


def remove_spikes_from_spectrum(wave_length, flux):
    """
        Replace spikes by the median of the neighboring pixels, see
        `find_spikes`

        Parameters
        ----------
        wave_length         : `astropy.units.Quantity` or `numpy.ndarray`
            Wavelength data

        flux                : `astropy.units.Quantity` or `numpy.ndarray`
            Flux data

        Returns
        -------
                            : same type as ``flux``
            Flux without spikes
    """
    unit = getattr(flux, "unit", None)
    values = np.array(getattr(flux, "value", flux), dtype=float)
    spikes, median_flux = find_spikes(
        np.asarray(getattr(wave_length, "value", wave_length), dtype=float),
        values,
    )
    values[spikes] = median_flux[spikes]
    print(f"      Removed {np.sum(spikes)} spike pixel(s)")
    return values * unit if unit is not None else values


def balmer_lines_to_skip(width):
    """
        Keyword arguments for `normalize_spectrum_median_max_window` that exclude the
        hydrogen lines (``BALMER_LINES``) with +/- ``width`` Å from the
        continuum estimate. Nothing is excluded for ``width <= 0``.
    """
    if width <= 0.:
        return {}
    return {
        "lines_to_skip": BALMER_LINES,
        "range_to_skip_around_lines_to_skip": [width] * len(BALMER_LINES),
    }


def read_baches(file_name):
    """
        Read baches FITS files with individual orders created by MIDAS

        Parameters
        ----------
        file_name           : `string`
            Name of the file to read

        Returns
        -------
        wave_length_list    : `list of `numpy.ndarray`
            List with the wavelength data of the individual orders

        flux_list           : `list of `numpy.ndarray`
            List with the flux data of the individual orders
    """
    with fits.open(file_name) as hdu_list:
        file_data = np.array(hdu_list[0].data, dtype=float)
        file_header = hdu_list[0].header.copy()

    history = file_header['HISTORY']
    # ref_pixel        = FileHeader['CRPIX1']
    # coord_ref_pixel  = FileHeader['CRVAL1']
    wave_per_pixel = file_header['CDELT1']

    #   Extract start points from HISTORY section of the FITS Header
    k = 1
    start_points = []
    for line in history:
        line_list = line.split()
        if not line_list:
            k = 1
            continue
        if k == 0:
            start_points = start_points + line_list
        if k == 1:
            if 'WSTART' not in line_list[0]:
                continue
            else:
                k = 0
    start_points = np.array(start_points, dtype=float)

    #   Convert fluxes to numpy array and calculate wavelength points for
    #   all flux values
    flux_array = np.array(file_data, dtype=float)
    wave_length = (np.ones(flux_array.shape) *
                   np.arange(0, flux_array.shape[1]) * wave_per_pixel)
    wave_length = wave_length + start_points.reshape(start_points.size, 1)

    #   Limit to flux values != 0
    wave_length_list = []
    flux_list = []
    for i, flux in enumerate(flux_array):
        mask_zero_flux = np.nonzero(flux)
        wave_length_list.append(wave_length[i, mask_zero_flux][0] * u.AA)
        flux_list.append(flux[mask_zero_flux] * u.adu)

    return wave_length_list, flux_list


def read_baches_merged(file_name):
    """
        Read baches FITS file with spectrum merged by MIDAS

        Parameters
        ----------
        file_name           : `string`
            Name of the file to read

        Returns
        -------
        wave_length_merged  : `numpy.ndarray`
            Wavelength data of the spectrum merged by MIDAS

        flux_merged         : `numpy.ndarray`
            Flux data of the spectrum merged by MIDAS
    """
    with fits.open(file_name) as hdu_list:
        file_data_merged = np.array(hdu_list[0].data, dtype=float)
        file_header_merged = hdu_list[0].header.copy()

    # ref_pixel_merged       = FileHeader_merged['CRPIX1']
    reference_pixel_merged = file_header_merged['CRVAL1']
    wave_per_pixel_merged = file_header_merged['CDELT1']

    #   Number of lines in the file
    file_data_lines_merged = len(file_data_merged)

    wave_length_merged = []
    for i in range(0, file_data_lines_merged):
        wave_length_merged.append(
            reference_pixel_merged + i * wave_per_pixel_merged
        )

    start_cut = 200
    end_cut = 200
    wave_length_merged = wave_length_merged[start_cut:-end_cut]
    flux_merged = file_data_merged[start_cut:-end_cut]


    wave = np.array(wave_length_merged, dtype=float) * u.AA
    flux = np.array(flux_merged, dtype=float) * u.adu
    return wave, flux


def check_file_name(file_name):
    """
        Check that the file exists. If not, the other spelling of the file
        extension (``.fit``/``.FIT``) is tried.

        Parameters
        ----------
        file_name            : `string`
            Path to the file

        Returns
        -------
        file_name            : `string`
            Path to the existing file

        Raises
        ------
        SystemExit
            If neither spelling of the file name exists
    """
    if os.path.isfile(file_name):
        return file_name

    root, extension = os.path.splitext(file_name)
    alternatives = {".fit": ".FIT", ".FIT": ".fit"}
    if extension in alternatives:
        alternative_name = root + alternatives[extension]
        if os.path.isfile(alternative_name):
            print(f"      Use {alternative_name} instead of {file_name}")
            return alternative_name

    raise SystemExit(
        f"{Bcolors.FAIL}File {file_name} not found. Check the file name and "
        f"the path in the configuration section.{Bcolors.ENDC}"
    )


#   Line labels above the panels: the text is rotated by 90 degrees, so
#   that all labels have the same width (the height of a line of text).
#   Labels are moved sideways as little as possible, so that they keep a gap
#   of ``LABEL_GAP`` points. The connector from the line to the label is
#   vertical (``LABEL_STEM`` points), slanted (``LABEL_SLANT`` points high)
#   and vertical again (``LABEL_FOOT`` points). In the panel, the line is
#   marked by a short tick (from ``LABEL_TICK_START`` to the upper edge, in
#   units of the panel height), so that the spectrum stays visible. Blends
#   get one line per ion (``Fe I/`` and ``Cr I``), so that all labels fit
#   into the space between the panels.
LABEL_GAP = 1.5
LABEL_STEM = 3.
LABEL_SLANT = 9.
LABEL_FOOT = 2.
LABEL_TICK_START = 0.86
LABEL_FONT_SIZE = 7.5

ROMAN_NUMERALS = ["I", "II", "III", "IV", "V"]


def spectroscopic_label(identifier, wave_length=None):
    """
        Ion name in the usual notation of spectroscopy, e.g. ``FeII`` ->
        ``Fe II``, ``FeI/CrI`` -> ``Fe I/Cr I``; hydrogen lines of the Balmer
        series get their names (H alpha, H beta, ...)

        Parameters
        ----------
        identifier          : `string`
            Ion identifier as in the line file (e.g. ``FeII``)

        wave_length         : `float`, optional
            Wavelength [Å] of the line (for the names of the Balmer lines)
            Default is ``None``.

        Returns
        -------
                            : `string`
            Label (with matplotlib math text for Greek letters)
    """
    if identifier == "HI" and wave_length is not None:
        for balmer_wave_length, name in zip(BALMER_LINES, BALMER_NAMES):
            if abs(balmer_wave_length - wave_length) < 2.:
                return name
    ions = []
    for ion in identifier.split("/"):
        for numeral in sorted(ROMAN_NUMERALS, key=len, reverse=True):
            element = ion[:-len(numeral)]
            if (ion.endswith(numeral) and element.isalpha()
                    and element[0].isupper()
                    and element[1:] in ("", element[1:].lower())):
                ion = f"{element} {numeral}"
                break
        ions.append(ion)
    return "/".join(ions)


def add_plot_header(figure, title, subtitle=""):
    """
        Title (bold) and subtitle (grey) at the upper left of the figure, at a
        fixed distance from the upper edge

        Parameters
        ----------
        figure              : `matplotlib.figure.Figure`
            Figure

        title               : `string`
            Title

        subtitle            : `string`, optional
            Subtitle, e.g. the note on the velocity correction
            Default is ``""``.
    """
    height = figure.get_figheight()
    figure.text(
        0.06, 1. - 0.25 / height, title,
        fontsize=14, fontweight="bold", va="top",
    )
    if subtitle:
        figure.text(
            0.06, 1. - 0.52 / height, subtitle,
            fontsize=9, color=COLOR_TEXT_SECONDARY, va="top",
            linespacing=1.5,
        )


def merge_text(merge_type):
    """
        Note on the merging procedure for the plot subtitles, e.g.
        ``Orders merged with Python``
    """
    if not merge_type:
        return ""
    return f"Orders merged with {MERGE_TYPE_NAMES.get(merge_type, merge_type)}"


MERGE_TYPE_NAMES = {"PYTHON": "Python", "MIDAS": "MIDAS"}


def shade_telluric_bands(axis, x_limits):
    """
        Shade the telluric absorption bands (``TELLURIC_BANDS``) and label
        them at the bottom of the panel

        Parameters
        ----------
        axis                : `matplotlib.axes.Axes`
            Panel

        x_limits            : `tuple` of `float`
            Wavelength range of the panel
    """
    for (band_start, band_end), name in zip(TELLURIC_BANDS, TELLURIC_BAND_NAMES):
        if band_start < x_limits[1] and band_end > x_limits[0]:
            start = max(band_start, x_limits[0])
            end = min(band_end, x_limits[1])
            axis.axvspan(start, end, color=COLOR_TELLURIC, linewidth=0, zorder=0)
            axis.text(
                (start + end) / 2., 0.03, name,
                transform=axis.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=7,
                color=COLOR_TEXT_SECONDARY, zorder=6, bbox=LABEL_BACKGROUND,
            )


def spread_labels(targets, widths, lower, upper):
    """
        Positions of labels on a line (e.g. the x-axis), as close as possible
        to the target positions (least squares) without overlapping and
        within the limits. The order of the labels is kept.

        Packed labels have fixed distances to each other, so the problem is
        an isotonic regression of ``targets - distance to the first label``,
        solved with the pool adjacent violators algorithm: neighbouring
        labels that would overlap are merged into a group, which is centered
        on the mean target position of its members.

        Parameters
        ----------
        targets                 : `numpy.ndarray`
            Target positions (centers), sorted in ascending order

        widths                  : `numpy.ndarray`
            Widths of the labels including the gap

        lower                   : `float`
            Lower limit for the left edge of the first label

        upper                   : `float`
            Upper limit for the right edge of the last label

        Returns
        -------
                                : `numpy.ndarray`
            Positions (centers) of the labels
    """
    targets = np.asarray(targets, dtype=float)
    widths = np.asarray(widths, dtype=float)
    if len(targets) == 0:
        return targets

    #   If the labels do not fit, they are made narrower (overlap)
    total_width = np.sum(widths)
    if total_width > upper - lower:
        widths = widths * (upper - lower) / total_width

    #   Distance of the label centers to the first center, if packed
    offsets = np.concatenate(
        [[0.], np.cumsum(0.5 * (widths[:-1] + widths[1:]))]
    )

    #   Pool adjacent violators: groups of [mean, number of labels]
    groups = []
    for value in targets - offsets:
        groups.append([value, 1])
        while len(groups) > 1 and groups[-2][0] > groups[-1][0]:
            mean, count = groups.pop()
            groups[-1] = [
                (groups[-1][0] * groups[-1][1] + mean * count)
                / (groups[-1][1] + count),
                groups[-1][1] + count,
            ]
    positions = np.repeat(
        [group[0] for group in groups], [group[1] for group in groups]
    )

    #   Limits: for the first and the last label (the others follow)
    positions = np.clip(
        positions,
        lower + 0.5 * widths[0],
        upper - 0.5 * widths[-1] - offsets[-1],
    )
    return positions + offsets


def add_line_labels(lines_dict, x_plotting_limits, current_subplot):
    """
        Add idents to the plot: a short tick at the top of the panel and a
        label (rotated by 90 degrees, one line per ion of a blend) above
        the panel. Labels that would
        overlap are moved sideways (see `spread_labels`) and connected to
        the line by a vertical, a slanted and again a vertical line.
        Hydrogen lines are orange.

        Parameters
        ----------
        lines_dict                   : `dictionary`
            Line information: key=line identifier, value[0]=wavelength,
                                                   value[1]=alignment parameter
                                                   (no longer used)

        x_plotting_limits            : `tuple`
            Limits for the plot in X direction

        current_subplot              : `matplotlib.pyplot.subplots`
            Plot to which the idents should be added.
    """
    labels = sorted(
        (float(location[0]), identifier)
        for identifier, locations in lines_dict.items()
        for location in locations
        if x_plotting_limits[0] < float(location[0]) < x_plotting_limits[1]
    )
    if not labels:
        return

    figure = current_subplot.figure
    renderer = figure.canvas.get_renderer()
    points = figure.dpi / 72.
    x_axis_transform = current_subplot.get_xaxis_transform()
    to_data = current_subplot.transData.inverted()
    axis_box = current_subplot.get_window_extent(renderer)

    #   Heights above the panel (units of the panel height)
    stem = 1. + LABEL_STEM * points / axis_box.height
    slant = stem + LABEL_SLANT * points / axis_box.height
    foot = slant + LABEL_FOOT * points / axis_box.height

    texts = [
        current_subplot.annotate(
            spectroscopic_label(identifier, line_wave_length).replace(
                "/", "/\n"
            ),
            xy=(line_wave_length, foot),
            xycoords=x_axis_transform,
            rotation=90,
            ha="center",
            va="bottom",
            multialignment="left",
            linespacing=1.1,
            fontsize=LABEL_FONT_SIZE,
            annotation_clip=False,
        )
        for line_wave_length, identifier in labels
    ]

    #   Positions of the labels (display coordinates)
    line_positions = current_subplot.transData.transform(
        [(line_wave_length, 0.) for line_wave_length, _ in labels]
    )[:, 0]
    widths = np.array(
        [text.get_window_extent(renderer).width for text in texts]
    ) + LABEL_GAP * points
    label_positions = spread_labels(
        line_positions, widths, axis_box.x0, axis_box.x1,
    )

    for (line_wave_length, identifier), text, label_position in zip(
            labels, texts, label_positions):
        label_wave_length = to_data.transform((label_position, 0.))[0]
        #   ``xyann`` is the position of the text (``xy`` only the anchor)
        text.xy = (label_wave_length, foot)
        text.xyann = text.xy

        #   Tick at the top of the panel and connector to the label
        hydrogen = identifier == "HI"
        current_subplot.plot(
            [line_wave_length, line_wave_length, label_wave_length,
             label_wave_length],
            [LABEL_TICK_START, stem, slant, foot],
            transform=x_axis_transform,
            color=COLOR_HYDROGEN if hydrogen else COLOR_TEXT_SECONDARY,
            linewidth=1.2 if hydrogen else 0.8,
            solid_capstyle="butt",
            solid_joinstyle="round",
            clip_on=False,
            zorder=6,
        )


#   Width [Å] of the running median in the plot of the total spectrum
TOTAL_SPECTRUM_MEDIAN_WIDTH = 3.


def plot_merged(wave_length_merged, flux_merged, object_name, normalize,
                merge_type=''):
    """
        Plot merged spectrum

        Parameters
        ----------
        wave_length_merged      : `numpy.ndarray`
            Wavelength data

        flux_merged             : `numpy.ndarray`
            Flux data

        object_name             : `string`
            Name of the object

        normalize               : `boolean`
            If `True`, it is assumed that the flux is normalized.

        merge_type              : `string`, optional
            String characterizing the merging procedure. It will be part of
             the filename.
            Default is ``''``.

    """
    print(
        f'      Plot total spectrum:{Bcolors.OKBLUE} {object_name}'
        f'{Bcolors.ENDC}'
    )

    #   Figure with a fixed layout (room for the header and the labels)
    figure, axis = plt.subplots(figsize=(11.69, 4.6))
    figure.subplots_adjust(left=0.06, right=0.98, top=0.76, bottom=0.12)
    add_plot_header(
        figure,
        f"{object_name.replace('_', ' ')} · BACHES spectrum, all orders",
        merge_text(merge_type),
    )

    #   Measured spectrum (light) and its running median over
    #   ``TOTAL_SPECTRUM_MEDIAN_WIDTH`` Å, which shows the broad features
    wave_length_merged = np.asarray(wave_length_merged, dtype=float)
    flux_merged = np.asarray(flux_merged, dtype=float)
    step = np.nanmedian(np.diff(wave_length_merged))
    median_size = int(TOTAL_SPECTRUM_MEDIAN_WIDTH / step) | 1
    flux_median = median_filter(flux_merged, size=median_size, mode="nearest")
    axis.plot(
        wave_length_merged, flux_merged, color=COLOR_SPECTRUM_LIGHT,
        linewidth=0.3, zorder=2, label="Measured",
    )
    axis.plot(
        wave_length_merged, flux_median, color=COLOR_SPECTRUM, linewidth=0.9,
        zorder=3, label=f"Median over {TOTAL_SPECTRUM_MEDIAN_WIDTH:g} Å",
    )

    #   Ranges and labels
    x_limit = (np.nanmin(wave_length_merged), np.nanmax(wave_length_merged))
    axis.set_xlim(x_limit)
    axis.set_xlabel("Wavelength [Å]")
    if normalize:
        axis.set_ylim(0., 1.6)
        axis.yaxis.set_major_locator(MultipleLocator(0.5))
        axis.axhline(1., color=COLOR_GRID, linewidth=0.8, zorder=1)
        axis.set_ylabel("Normalized flux")
    else:
        axis.set_ylim(
            max(np.nanmin(flux_median) * 0.9, 0.),
            np.nanpercentile(flux_merged, 99.5) * 1.2,
        )
        axis.set_ylabel("Relative flux")
    shade_telluric_bands(axis, x_limit)

    #   Mark the Balmer lines
    add_line_labels(
        {"HI": [[balmer_line, "center"] for balmer_line in BALMER_LINES]},
        x_limit,
        axis,
    )
    legend = axis.legend(
        loc="lower right", bbox_to_anchor=(1., 1.12), ncol=2,
        borderaxespad=0.,
    )
    #   Lines in the legend thicker than in the plot, so that they are visible
    for legend_line in legend.get_lines():
        legend_line.set_linewidth(2.)

    #   Save spectrum as PDF file
    print(
        f'      Create spectrum plot{Bcolors.OKBLUE} output/'
        f'spectrum_total_{merge_type}-merged_{object_name}.pdf {Bcolors.ENDC}'
    )
    os.makedirs("output", exist_ok=True)
    pp = PdfPages(
        f'output/spectrum_total_{merge_type}-merged_{object_name}.pdf'
    )

    pp.savefig(figure, dpi=300)
    pp.close()
    plt.close(figure)

    #   Write data to CSV file
    print(
        f'      Write data to{Bcolors.OKBLUE} output/{object_name}_'
        f'{merge_type}-merged_spectrum_total.csv {Bcolors.ENDC}'
    )

    np.savetxt(
        f"output/{object_name}_{merge_type}-merged_spectrum_total.csv",
        np.transpose((wave_length_merged, flux_merged)),
        delimiter=",",
    )
    np.savetxt(
        f"output/{object_name}_{merge_type}-merged_spectrum_total.dat",
        np.transpose((wave_length_merged, flux_merged)),
        delimiter=" ",
    )


def to_roman(number):
    """
        Convert Arabic to Roman numbers

        Parameters
        ----------
        number          : `string`
            Arabic number to convert

        Returns
        -------
                        : `string`
            Roman number
    """
    roman = {
        "1": "I",
        "2": "II",
        "3": "III",
        "4": "IV",
        "5": "V",
        "6": "VI",
        "7": "VII",
        "8": "VIII",
        "9": "IX",
        "10": "X",
        "11": "XI",
        "12": "XII",
        "13": "XIII",
        "14": "XIV",
        "15": "XV"
    }
    return roman[number]


def replace_arabic_with_roman_numbers(string):
    """
        Replaces the Arabic numbers in a string (second part, delimiter=' ')
        with Roman numbers.

        Parameters
        ----------
        string          : `string`
            String to split.

        Returns
        -------
        string          : `string`
            String with Roman numbers.
    """
    if " " in string.strip():
        string_split = string.split(" ")
        return f'{string_split[0]}{to_roman(string_split[1])}'.strip()
    else:
        return string


#   Wavelength ranges [Å] of strong telluric absorption bands (O2 and H2O).
#   Lines in these ranges are neither used to decide whether an ion is
#   present nor marked in the plot (except for hydrogen).
TELLURIC_BANDS = [(6270., 6330.), (6860., 6960.), (7160., 7340.), (7590., 7700.)]
TELLURIC_BAND_NAMES = ["O$_2$", "O$_2$ B", "H$_2$O", "O$_2$ A"]

#   Inverse excitation temperatures theta = 5040 K / T (about 25000 K to
#   3900 K) that are tried to rank the lines within one ion
THETA_GRID = [0.2, 0.4, 0.6, 0.8, 1.0, 1.3]

#   Offsets [Å] of the comparison positions around each line. The depth at
#   these positions shows how deep the spectrum is "by chance" (noise,
#   unrelated lines) close to the line.
COMPARISON_OFFSETS = np.concatenate(
    [-np.arange(2.5, 15.1, 1.25), np.arange(2.5, 15.1, 1.25)]
)

#   Hydrogen lines in the wavelength range [Å]. Their broad wings bias the
#   comparison, so lines within ``BALMER_EXCLUSION`` Å are not used to
#   decide whether another ion is present.
BALMER_LINES = [4101.73, 4340.46, 4861.32, 6562.80]
BALMER_NAMES = [r"H$\delta$", r"H$\gamma$", r"H$\beta$", r"H$\alpha$"]
BALMER_EXCLUSION = 10.

#   Half width [Å] of the window in which the line minimum is searched
#   (about half a resolution element of BACHES)
LINE_WINDOW_HALF_WIDTH = 0.2

#   Widths [Å] of the smoothing applied before the lines are measured. The
#   narrow one suits sharp lines, the broad one broad lines (pressure
#   broadening in cool stars, fast rotation) in noisy spectra. For each ion,
#   the more significant one is used.
SMOOTHING_WIDTHS = [0.3, 1.1]

#   Number of the strongest lines per ion used to test whether the ion is
#   present in the spectrum
N_LINES_ION_TEST = 30

#   Minimum distance [Å] between the lines used for this test, so that
#   each spectral feature counts only once (molecular bands have many
#   lines within a fraction of an Ångström)
MIN_SEPARATION_ION_TEST = 1.5

#   Significance (in units of the local scatter) an individual line must
#   reach to count as found in the spectrum
LINE_DETECTION_SIGMA = 2.

#   Maximum contribution of a single line (in units of the local scatter) to
#   the significance of an ion. A single artifact (cosmic ray, bad pixel)
#   close to a line can then not make an ion significant on its own.
MAX_LINE_SIGNIFICANCE = 5.

#   An ion whose strongest line is at least this much (in dex of
#   ``loggf - theta * chi_low``) stronger than all its other lines can be
#   detected with this line alone, see `dominant_line_evidence`
DOMINANT_LINE_GAP = 1.
#   Minimum ratio of the line depth (excess) with the widest and the
#   narrowest smoothing for such a line: real lines 0.6-1.0 in the test
#   spectra, artifacts of 1-3 pixels about 0.25
DOMINANT_LINE_MIN_DEPTH_RATIO = 0.4

#   Fraction of the observed line depth that a line must be expected to
#   explain to be marked. Prevents that a weak line of a present ion is
#   assigned to a deep feature caused by something else.
MIN_EXPLAINED_FRACTION = 0.3

#   A line explains a feature on its own if it is expected to cause at
#   least ``CLAIM_FRACTION`` of the observed depth. Features within
#   ``CLAIM_DISTANCE`` Å of such a line of an ion that is confirmed by
#   other lines do not count as evidence for further ions.
CLAIM_FRACTION = 0.5
CLAIM_DISTANCE = 1.

#   Maximum number of marked lines per ion
MAX_LINES_PER_ION = 50

#   Change of the expected line depth per dex of line strength. Strong
#   lines are saturated (flat part of the curve of growth), so the depth
#   grows much slower than the line strength.
CURVE_OF_GROWTH_SLOPE = 0.5

#   Lines closer than ``BLEND_DISTANCE`` Å belong to the same feature and
#   get one label. The expected depths are rough estimates. If another ion
#   is expected to contribute at least ``BLEND_FRACTION`` of the depth of
#   the strongest line, no clear decision is possible and both ions are
#   given in the label (e.g. ``FeI/MgI``), at most ``MAX_IONS_PER_LABEL``.
BLEND_DISTANCE = 1.
BLEND_FRACTION = 0.33
MAX_IONS_PER_LABEL = 3

#   At most ``MAX_LINES_SAME_WINDOW`` labels within +/- ``LABEL_WINDOW`` Å
#   (they are placed at different heights in the plot)
MAX_LINES_SAME_WINDOW = 3
LABEL_WINDOW = 4.

#   Ions that were not requested are suggested if they are found with at
#   least ``ion_detection_threshold``, but never below
#   ``MIN_SIGNIFICANCE_SUGGESTION``: about 55 species are tested without
#   any prior knowledge, and tests with shifted line lists gave about
#   9-17 false suggestions per spectrum at 2 sigma, 1-3 at 3 sigma, up to
#   1 at 4 sigma and at most 0.5 at 5 sigma. Only species commonly
#   seen in optical stellar spectra are tested; with hundreds of exotic
#   species, some would match strong lines of other ions by chance.
MIN_SIGNIFICANCE_SUGGESTION = 5.
SUGGESTION_CANDIDATES = [
    "HeI", "HeII", "CI", "CII", "NI", "NII", "OI", "OII", "NaI", "MgI",
    "MgII", "AlI", "AlII", "SiI", "SiII", "SiIII", "SI", "SII", "CaI",
    "CaII", "ScI", "ScII", "TiI", "TiII", "VI", "VII", "CrI", "CrII", "MnI",
    "MnII", "FeI", "FeII", "FeIII", "CoI", "NiI", "NiII", "CuI", "ZnI",
    "SrI", "SrII", "YI", "YII", "ZrI", "ZrII", "BaII", "LaII", "CeII",
    "NdII", "EuII", "TiO", "VO", "ZrO", "CNI", "CHI", "C2I", "MgH", "CaH",
]


def line_depth_spectrum(wave_length, flux, smoothing_width,
                        continuum_window=25.):
    """
        Depth of the spectrum below the local continuum, after smoothing
        and searching for the minimum within ``LINE_WINDOW_HALF_WIDTH``
        around each wavelength. Works with normalized and not normalized
        spectra.

        Parameters
        ----------
        wave_length         : `numpy.ndarray`
            Wavelength data (sorted)

        flux                : `numpy.ndarray`
            Flux data

        smoothing_width     : `float`
            Width [Å] of the boxcar smoothing

        continuum_window    : `float`, optional
            Width [Å] of the window used to estimate the local continuum
            Default is ``25``.

        Returns
        -------
        depth               : `numpy.ndarray`
            Depth (0 = continuum, 1 = zero flux) for each wavelength
    """
    step = np.median(np.diff(wave_length))

    #   Replace physically impossible values (flux <= 0, e.g. from bad
    #   pixels or cosmic ray residuals) by interpolation, since they would
    #   otherwise appear as very deep lines
    bad = ~(flux > 0.)
    if np.any(bad) and np.sum(~bad) > 1:
        flux = flux.copy()
        flux[bad] = np.interp(wave_length[bad], wave_length[~bad], flux[~bad])

    #   Local continuum: upper envelope of the spectrum
    n_continuum = max(int(continuum_window / step), 3)
    continuum = percentile_filter(flux, 90, size=n_continuum, mode='nearest')
    continuum = uniform_filter1d(continuum, n_continuum, mode='nearest')
    continuum[continuum <= 0.] = np.nan

    #   Minimum close to each wavelength (smoothed against noise)
    n_line = 2 * int(round(LINE_WINDOW_HALF_WIDTH / step)) + 1
    n_smooth = max(int(round(smoothing_width / step)), 1)
    smoothed = uniform_filter1d(flux, n_smooth, mode='nearest')
    return 1. - minimum_filter1d(smoothed, n_line, mode='nearest') / continuum


def line_excess(line_wave_lengths, wave_length, depth):
    """
        Compare the depth at the line positions with the depth at
        comparison positions in the vicinity of each line.

        Parameters
        ----------
        line_wave_lengths   : `numpy.ndarray`
            Wavelengths of the lines

        wave_length         : `numpy.ndarray`
            Wavelength data of the spectrum

        depth               : `numpy.ndarray`
            Depth spectrum, see `line_depth_spectrum`

        Returns
        -------
        line_depth          : `numpy.ndarray`
            Depth at the line positions

        excess              : `numpy.ndarray`
            Line depth minus mean depth at the comparison positions
            (NaN if not enough comparison positions are in the spectrum)

        scatter             : `numpy.ndarray`
            Standard deviation of the depth at the comparison positions
    """
    def depth_at(positions):
        return np.interp(
            positions, wave_length, depth, left=np.nan, right=np.nan,
        )

    line_depth = depth_at(line_wave_lengths)
    comparison = depth_at(
        line_wave_lengths[:, np.newaxis] + COMPARISON_OFFSETS[np.newaxis, :]
    )

    #   Mean and standard deviation of the comparison positions within the
    #   spectrum (computed by hand to avoid warnings at the spectrum edges)
    valid = np.isfinite(comparison)
    n_valid = np.sum(valid, axis=1)
    enough = n_valid >= len(COMPARISON_OFFSETS) // 2
    comparison = np.where(valid, comparison, 0.)
    mean = np.full(len(line_wave_lengths), np.nan)
    scatter = np.full(len(line_wave_lengths), np.nan)
    mean[enough] = np.sum(comparison[enough], axis=1) / n_valid[enough]
    deviation = np.where(
        valid[enough], comparison[enough] - mean[enough, np.newaxis], 0.
    )
    scatter[enough] = np.sqrt(
        np.sum(deviation ** 2, axis=1) / (n_valid[enough] - 1)
    )
    return line_depth, line_depth - mean, scatter


def outside_telluric_bands(line_wave_lengths):
    """
        Mask that is `True` for lines outside the telluric bands
    """
    mask = np.ones(len(line_wave_lengths), dtype=bool)
    for band_start, band_end in TELLURIC_BANDS:
        mask &= ~((line_wave_lengths > band_start) & (line_wave_lengths < band_end))
    return mask


def outside_balmer_lines(line_wave_lengths):
    """
        Mask that is `True` for lines outside the cores and inner wings of
        the hydrogen lines
    """
    mask = np.ones(len(line_wave_lengths), dtype=bool)
    for balmer_line in BALMER_LINES:
        mask &= np.abs(line_wave_lengths - balmer_line) > BALMER_EXCLUSION
    return mask


def independent_lines(line_wave_lengths, n_lines):
    """
        Indices of the first ``n_lines`` lines that are at least
        ``MIN_SEPARATION_ION_TEST`` apart from all previously selected
        lines. The lines must be sorted by decreasing strength.
    """
    selected = []
    for index, wave in enumerate(line_wave_lengths):
        if all(abs(wave - line_wave_lengths[other]) >= MIN_SEPARATION_ION_TEST
               for other in selected):
            selected.append(index)
            if len(selected) == n_lines:
                break
    return np.array(selected, dtype=int)


def strongest_lines(ion_lines, theta, n_lines):
    """
        Wavelengths and strengths (``loggf - theta * chi_low``) of the
        ``n_lines`` strongest lines of an ion, sorted by decreasing strength
    """
    strength = (
        ion_lines["loggf"] - theta * ion_lines["lower_state_eV"]
    ).to_numpy()
    order = np.argsort(strength)[::-1][:n_lines]
    return ion_lines["wave_A"].to_numpy()[order], strength[order]


def ion_evidence(ion_lines, wave_length, depths, claimed_wave_lengths):
    """
        Test whether the strongest lines of an ion are, on average, deeper
        than the spectrum around them.

        The lines are ranked by ``loggf - theta * chi_low`` (oscillator
        strength and Boltzmann factor). Since the temperature of the star is
        unknown, all theta values of ``THETA_GRID`` are tried. Since it is
        also unknown how many lines of the ion are strong enough to be
        seen, the significance is computed for the strongest 3, 4, ...,
        ``N_LINES_ION_TEST`` lines. Both smoothing widths are tried as well
        (``SMOOTHING_WIDTHS``). The most significant combination is kept.
        The contribution of a single line is limited to
        ``MAX_LINE_SIGNIFICANCE``. Ions with one dominant line are tested
        with this line alone, see `dominant_line_evidence`.
        Features explained by other ions (``claimed_wave_lengths``)
        are skipped, so that blends do not count as evidence.

        Parameters
        ----------
        ion_lines               : `pandas.DataFrame`
            Lines of the ion (columns ``wave_A``, ``loggf``,
            ``lower_state_eV``)

        wave_length             : `numpy.ndarray`
            Wavelength data of the spectrum

        depths                  : `list` of `numpy.ndarray`
            Depth spectra for the ``SMOOTHING_WIDTHS``, see
            `line_depth_spectrum`

        claimed_wave_lengths    : `numpy.ndarray`
            Wavelengths of features explained by other ions

        Returns
        -------
        significance            : `float`
            Significance of the detection (in sigma), ``-inf`` if the ion
            has not enough usable lines

        theta                   : `float` or `None`
            Theta that gives the most significant detection

        n_lines                 : `integer`
            Number of lines that give the most significant detection

        depth_index             : `integer`
            Index of the depth spectrum (smoothing width) that gives the
            most significant detection
    """
    best = (-np.inf, None, 0, 0)
    for theta, depth_index in itertools.product(
            THETA_GRID, range(len(depths))):
        line_wave_lengths, _ = strongest_lines(
            ion_lines, theta, 10 * N_LINES_ION_TEST,
        )

        #   Skip telluric bands, hydrogen lines and claimed features
        usable = (outside_telluric_bands(line_wave_lengths)
                  & outside_balmer_lines(line_wave_lengths)
                  & not_claimed(line_wave_lengths, claimed_wave_lengths))
        line_wave_lengths = line_wave_lengths[usable]

        _, excess, scatter = line_excess(
            line_wave_lengths, wave_length, depths[depth_index],
        )
        valid = np.isfinite(excess) & np.isfinite(scatter)
        selected = independent_lines(line_wave_lengths[valid], N_LINES_ION_TEST)
        scatter = scatter[valid][selected]
        excess = np.minimum(
            excess[valid][selected], MAX_LINE_SIGNIFICANCE * scatter,
        )
        if len(excess) < 3:
            continue

        #   Significance for the strongest 3, 4, ... lines (the comparison
        #   mean has an uncertainty of its own)
        significance = np.cumsum(excess) / np.sqrt(
            np.cumsum(scatter ** 2) * (1. + 1. / len(COMPARISON_OFFSETS))
        )
        n_lines = np.argmax(significance[2:]) + 3
        if significance[n_lines - 1] > best[0]:
            best = (significance[n_lines - 1], theta, n_lines, depth_index)

    #   Ions with one dominant line (e.g. Mg II 4481 in A stars)
    dominant = dominant_line_evidence(
        ion_lines, wave_length, depths, claimed_wave_lengths,
    )
    if dominant[0] > best[0]:
        best = dominant
    return best


def not_claimed(line_wave_lengths, claimed_wave_lengths):
    """
        Mask that is `True` for lines that are not close to features
        explained by other ions (see ``CLAIM_DISTANCE``)
    """
    if not claimed_wave_lengths.size:
        return np.ones(len(line_wave_lengths), dtype=bool)
    distance = np.min(np.abs(
        line_wave_lengths[:, np.newaxis] - claimed_wave_lengths[np.newaxis, :]
    ), axis=1)
    return distance > CLAIM_DISTANCE


def dominant_line_evidence(ion_lines, wave_length, depths,
                           claimed_wave_lengths):
    """
        Significance of an ion from its strongest line alone, if this line
        is at least ``DOMINANT_LINE_GAP`` dex stronger than all other lines
        of the ion (e.g. Mg II 4481, Sr II 4216, Li I 6708). Such ions show
        only this one line, so the test with several lines in `ion_evidence`
        cannot detect them.

        The significance of the line is not limited to
        ``MAX_LINE_SIGNIFICANCE`` here, but it must be reached with both
        smoothing widths (the smaller value counts), and the line must be
        resolved (``DOMINANT_LINE_MIN_DEPTH_RATIO``), so that a narrow
        artifact does not count. The line must not be explained by another
        ion.

        Parameters
        ----------
        ion_lines               : `pandas.DataFrame`
            Lines of the ion

        wave_length             : `numpy.ndarray`
            Wavelength data of the spectrum

        depths                  : `list` of `numpy.ndarray`
            Depth spectra for the ``SMOOTHING_WIDTHS``

        claimed_wave_lengths    : `numpy.ndarray`
            Wavelengths of features explained by other ions

        Returns
        -------
            See `ion_evidence` (number of lines: 1)
    """
    best = (-np.inf, None, 0, 0)
    for theta in THETA_GRID:
        line_wave_lengths, strength = strongest_lines(
            ion_lines, theta, 10 * N_LINES_ION_TEST,
        )
        usable = (outside_telluric_bands(line_wave_lengths)
                  & outside_balmer_lines(line_wave_lengths))
        line_wave_lengths, strength = line_wave_lengths[usable], strength[usable]
        selected = independent_lines(line_wave_lengths, 2)
        if len(selected) == 0:
            continue
        dominant = selected[0]
        if (len(selected) > 1
                and strength[dominant] - strength[selected[1]] < DOMINANT_LINE_GAP):
            continue
        line = line_wave_lengths[dominant:dominant + 1]
        if not not_claimed(line, claimed_wave_lengths)[0]:
            continue

        excesses, significances = [], []
        for depth in depths:
            _, excess, scatter = line_excess(line, wave_length, depth)
            excesses.append(excess[0])
            significances.append(excess[0] / scatter[0])
        if not np.all(np.isfinite(significances)):
            continue
        #   Resolved line: loses less depth with the wide smoothing than a
        #   narrow artifact
        if not excesses[-1] >= DOMINANT_LINE_MIN_DEPTH_RATIO * excesses[0]:
            continue
        depth_index = int(np.argmin(significances))
        significance = significances[depth_index]
        if significance > best[0]:
            best = (significance, theta, 1, depth_index)
    return best


def ion_line_table(ion_lines, theta, n_reference, wave_length, depth):
    """
        Measured and expected depths of the strongest lines of an ion.

        The expected depth is derived from the spectrum itself: the mean
        excess depth of the ``n_reference`` strongest lines of the ion
        (those that gave the detection, see `ion_evidence`), scaled with the
        line strength according to ``CURVE_OF_GROWTH_SLOPE`` (at most by a
        factor of 3 for lines stronger than the reference). This makes
        the lines of different ions comparable without knowing the
        temperature or the abundances.

        Parameters
        ----------
        ion_lines           : `pandas.DataFrame`
            Lines of the ion

        theta               : `float`
            Theta of the ion, see `ion_evidence`

        n_reference         : `integer`
            Number of lines used as reference, see `ion_evidence`

        wave_length         : `numpy.ndarray`
            Wavelength data of the spectrum

        depth               : `numpy.ndarray`
            Depth spectrum, see `line_depth_spectrum`

        Returns
        -------
                            : `dict` of `numpy.ndarray`
            ``wave``, ``depth``, ``excess``, ``expected`` and ``found``
            (line significantly deeper than its vicinity) for each line
    """
    line_wave_lengths, strength = strongest_lines(
        ion_lines, theta, 20 * N_LINES_ION_TEST,
    )
    keep = outside_telluric_bands(line_wave_lengths)
    line_wave_lengths, strength = line_wave_lengths[keep], strength[keep]

    line_depth, excess, scatter = line_excess(
        line_wave_lengths, wave_length, depth,
    )
    valid = np.isfinite(excess) & np.isfinite(scatter)
    line_wave_lengths, strength = line_wave_lengths[valid], strength[valid]
    line_depth, excess, scatter = line_depth[valid], excess[valid], scatter[valid]

    #   Reference: the strongest independent lines outside the hydrogen lines
    expected = np.zeros(len(line_wave_lengths))
    outside_balmer = np.flatnonzero(outside_balmer_lines(line_wave_lengths))
    #   (for a detection with one dominant line: only this line)
    n_reference_lines = 1 if n_reference == 1 else max(n_reference, 3)
    reference = outside_balmer[
        independent_lines(line_wave_lengths[outside_balmer], n_reference_lines)
    ]
    if len(reference):
        reference_excess = max(np.mean(excess[reference]), 0.)
        reference_strength = np.mean(strength[reference])
        expected = reference_excess * 10 ** np.minimum(
            CURVE_OF_GROWTH_SLOPE * (strength - reference_strength), 0.5,
        )

    return {
        "wave": line_wave_lengths,
        "depth": line_depth,
        "excess": excess,
        "expected": expected,
        "found": excess > LINE_DETECTION_SIGMA * scatter,
    }


def explained_features(table):
    """
        Wavelengths of the found lines that explain the observed feature on
        their own, see ``CLAIM_FRACTION``
    """
    explains = table["found"] & (
        table["expected"] >= CLAIM_FRACTION * table["excess"]
    )
    return table["wave"][explains]


def detect_ions(ion_list, line_data, wave_length, depths, threshold):
    """
        Decide which of the requested ions are present in the spectrum.

        The result does not depend on the order of the ions:

        1. Each ion is tested on its own, see `ion_evidence`.
        2. An ion is confirmed if it is still significant without the
           features that the other significant ions can explain.
        3. Ions that are significant but not confirmed in this way are only
           seen in blends. They are accepted if they are still significant
           without the features explained by the confirmed ions (the blend
           partners are then unconfirmed as well, so both are marked).
           Otherwise, their lines are explained by the confirmed ions.

        Hydrogen is always accepted, since its broad lines do not fit this
        test.

        Parameters
        ----------
        ion_list            : `list` of `string`
            Ions requested by the user

        line_data           : `pandas.DataFrame`
            Line data of the requested ions

        wave_length         : `numpy.ndarray`
            Wavelength data of the spectrum

        depths              : `list` of `numpy.ndarray`
            Depth spectra for the ``SMOOTHING_WIDTHS``, see
            `line_depth_spectrum`

        threshold           : `float`
            Minimum significance (in sigma) to accept an ion. With ``0``,
            all ions with usable lines are accepted.

        Returns
        -------
        accepted            : `dict`
            Accepted ions: key=ion, value=(significance, theta, number of
            lines that gave the detection, index of the depth spectrum),
            see `ion_evidence`

        rejected            : `dict`
            Rejected ions: key=ion, value=significance

        claimed             : `numpy.ndarray`
            Wavelengths of features explained by the accepted ions
    """
    lines_of_ion = {
        ion: line_data.loc[line_data["element"] == ion]
        for ion in ion_list if ion != "HI"
    }

    def is_significant(significance):
        return threshold <= 0. or significance >= threshold

    #   1. Each ion on its own
    evidence = {
        ion: ion_evidence(lines, wave_length, depths, np.empty(0))
        for ion, lines in lines_of_ion.items()
    }
    candidates = [
        ion for ion, (significance, theta, _, _) in evidence.items()
        if theta is not None and is_significant(significance)
    ]
    explained = {}
    for ion in candidates:
        _, theta, n_reference, depth_index = evidence[ion]
        table = ion_line_table(
            lines_of_ion[ion], theta, n_reference,
            wave_length, depths[depth_index],
        )
        explained[ion] = explained_features(table)

    def significance_without(ion, other_ions):
        claimed = np.concatenate(
            [np.empty(0)] + [explained[other] for other in other_ions]
        )
        return ion_evidence(lines_of_ion[ion], wave_length, depths, claimed)[0]

    #   2. Confirmed ions: significant without the features of all others
    significance = {ion: value[0] for ion, value in evidence.items()}
    confirmed = []
    for ion in candidates:
        significance_alone = significance_without(
            ion, [other for other in candidates if other != ion],
        )
        if is_significant(significance_alone):
            confirmed.append(ion)
            significance[ion] = significance_alone

    #   3. Ions seen in blends only
    accepted_ions = list(confirmed)
    for ion in candidates:
        if ion in confirmed:
            continue
        significance[ion] = significance_without(ion, confirmed)
        if is_significant(significance[ion]):
            accepted_ions.append(ion)

    accepted = {"HI": (np.inf, None, 0, 0)} if "HI" in ion_list else {}
    for ion in accepted_ions:
        accepted[ion] = (significance[ion], *evidence[ion][1:])
    rejected = {
        ion: significance[ion] for ion in lines_of_ion
        if ion not in accepted
    }
    claimed = np.concatenate(
        [np.empty(0)] + [explained[ion] for ion in accepted_ions]
    )
    return accepted, rejected, claimed


def suggest_ions(line_data, ion_list, wave_length, depths, claimed,
                 threshold):
    """
        Ions that were not requested, but whose lines are clearly found in
        the spectrum (features explained by the accepted ions excluded).
        Only ``SUGGESTION_CANDIDATES`` are tested.

        Parameters
        ----------
        line_data           : `pandas.DataFrame`
            Line data of all ions

        ion_list            : `list` of `string`
            Ions requested by the user

        wave_length         : `numpy.ndarray`
            Wavelength data of the spectrum

        depths              : `list` of `numpy.ndarray`
            Depth spectra for the ``SMOOTHING_WIDTHS``, see
            `line_depth_spectrum`

        claimed             : `numpy.ndarray`
            Wavelengths of features explained by the accepted ions

        threshold           : `float`
            Minimum significance (in sigma) for a suggestion

        Returns
        -------
                            : `dict`
            key=ion, value=significance, sorted by decreasing significance
    """
    suggestions = {}
    candidates = line_data.loc[
        line_data["element"].isin(SUGGESTION_CANDIDATES)
        & ~line_data["element"].isin(ion_list)
    ]
    for ion, ion_lines in candidates.groupby("element"):
        significance = ion_evidence(
            ion_lines, wave_length, depths, claimed,
        )[0]
        if significance >= threshold:
            suggestions[ion] = significance
    return dict(sorted(suggestions.items(), key=lambda item: -item[1]))


def candidate_lines(ion, ion_lines, theta, n_reference, wave_length, depth,
                    minimum_depth):
    """
        Lines of an accepted ion that are found in the spectrum, together
        with their expected depth (see `ion_line_table`).

        Parameters
        ----------
        ion                 : `string`
            Ion identifier

        ion_lines           : `pandas.DataFrame`
            Lines of the ion

        theta               : `float` or `None`
            Theta of the ion, see `ion_evidence`. `None` for hydrogen.

        n_reference         : `integer`
            Number of lines used as reference, see `ion_line_table`

        wave_length         : `numpy.ndarray`
            Wavelength data of the spectrum

        depth               : `numpy.ndarray`
            Depth spectrum, see `line_depth_spectrum`

        minimum_depth       : `float`
            Minimum depth of a line below the continuum

        Returns
        -------
                            : `list` of `tuple`
            (wavelength, ion, expected depth) for each line, strongest
            first
    """
    #   Hydrogen: always mark the lines, highest priority
    if ion == "HI":
        line_wave_lengths = ion_lines["wave_A"].to_numpy()
        in_spectrum = ((line_wave_lengths > wave_length[0])
                       & (line_wave_lengths < wave_length[-1]))
        return [(wave, ion, np.inf) for wave in line_wave_lengths[in_spectrum]]

    table = ion_line_table(ion_lines, theta, n_reference, wave_length, depth)
    marked = (
        table["found"]
        & (table["depth"] > minimum_depth)
        & (table["expected"] >= MIN_EXPLAINED_FRACTION * table["excess"])
    )
    candidates = sorted(
        zip(table["wave"][marked], [ion] * np.sum(marked), table["expected"][marked]),
        key=lambda candidate: -candidate[2],
    )
    return candidates[:MAX_LINES_PER_ION]


def generate_lines_from_file(wave_length_array, flux, ion_list,
                             line_file="atomic_lines.tsv",
                             percentage_line_flux_must_be_below_continuum=3.,
                             ion_detection_threshold=5.,
                             add_suggested_ions=False):
    """
        Read line file and select the lines of the requested ions that
        should be marked in the plot.

        The temperature of the star is not known. Therefore, the observed
        spectrum itself is used to decide which ions are present and which
        line is the most likely one at a given position:

        1. For each ion, the strongest lines are tested for being deeper
           than the spectrum around them, see `detect_ions`. Ions without
           significant detection are not marked (hydrogen is always
           marked).
        2. For the detected ions, lines are marked that are found in the
           spectrum. If lines of several ions coincide, the one with the
           largest expected depth is marked. If the expected depths are
           comparable, all of them are marked (e.g. ``FeI/MgI``).
        3. The number of labels is reduced so that the plot stays readable.

        Parameters
        ----------
        wave_length_array                               : `numpy.ndarray`
            Wavelength data (corrected for the radial velocity)

        flux                                            : `numpy.ndarray`
            Flux data

        ion_list                                        : `list` of `string`
            Ions whose lines are to be extracted from the file.

        line_file                                       : `string`, optional
            Name/Path to the file with spectral line data
            Default is ``atomic_lines.tsv``.

        percentage_line_flux_must_be_below_continuum    : `float`, optional
            Percent the line flux must be lower than the continuum
            Default is ``3``.

        ion_detection_threshold                         : `float`, optional
            Significance (in sigma) the lines of an ion must reach together
            for the ion to be marked. ``0`` considers all requested ions.
            Default is ``5``.

        add_suggested_ions                              : `boolean`, optional
            If ``True``, the ions found in the spectrum that were not
            requested (see `suggest_ions`) are marked as well. Hydrogen is
            then always marked.
            Default is ``False``.

        Returns
        -------
        line_dict                                       : `dict`
            Line information: key=ion identifier,
            value=list of [wavelength, alignment parameter]
    """
    #   Read line file
    try:
        line_data = pd.read_csv(
            line_file,
            delimiter="\t",
            usecols=["element", "wave_A", "loggf", "lower_state_eV"],
        )
    except (OSError, ValueError):
        print(
            f"{Bcolors.WARNING}   Line file not found or not readable. Check "
            f"variable 'line_file'. Specified was {line_file}. {Bcolors.ENDC}"
        )
        return {}

    #   Sorted spectrum without invalid values
    wave_length_array = np.asarray(wave_length_array, dtype=float)
    flux = np.asarray(flux, dtype=float)
    sort_index = np.argsort(wave_length_array)
    wave_length_array, flux = wave_length_array[sort_index], flux[sort_index]
    finite = np.isfinite(wave_length_array) & np.isfinite(flux)
    wave_length_array, flux = wave_length_array[finite], flux[finite]

    #   Restrict line data to the wavelength range of the spectrum
    line_data = line_data.loc[
        (line_data["wave_A"] > wave_length_array[0])
        & (line_data["wave_A"] < wave_length_array[-1])
        ]

    #   Replace Arabic numbers with Roman numbers
    #   (molecules such as ``TiO `` carry trailing whitespace in the file)
    line_data['element'] = line_data['element'].apply(
        replace_arabic_with_roman_numbers
    ).str.strip()

    #   Depth of the spectrum below the local continuum
    depths = [
        line_depth_spectrum(wave_length_array, flux, smoothing_width)
        for smoothing_width in SMOOTHING_WIDTHS
    ]

    #   Which ions are present?
    known_ions = set(line_data['element'])
    unknown = [ion for ion in ion_list if ion not in known_ions]
    requested = [ion for ion in ion_list if ion in known_ions]
    requested_line_data = line_data.loc[line_data['element'].isin(requested)]
    accepted, rejected, claimed = detect_ions(
        requested,
        requested_line_data,
        wave_length_array,
        depths,
        ion_detection_threshold,
    )

    #   Further ions that are clearly present
    suggestions = suggest_ions(
        line_data, ion_list, wave_length_array, depths, claimed,
        max(ion_detection_threshold, MIN_SIGNIFICANCE_SUGGESTION),
    )
    added_ions = []
    if add_suggested_ions:
        added_ions = list(suggestions)
        if "HI" not in ion_list and "HI" in known_ions:
            added_ions.insert(0, "HI")
        ion_list = list(ion_list) + added_ions
        requested = requested + added_ions
        requested_line_data = line_data.loc[line_data['element'].isin(requested)]
        accepted, rejected, claimed = detect_ions(
            requested,
            requested_line_data,
            wave_length_array,
            depths,
            ion_detection_threshold,
        )
        suggestions = {}

    #   Candidate lines of all accepted ions
    candidates = []
    for ion, (_, theta, n_reference, depth_index) in accepted.items():
        candidates += candidate_lines(
            ion,
            requested_line_data.loc[requested_line_data["element"] == ion],
            theta,
            n_reference,
            wave_length_array,
            depths[depth_index],
            percentage_line_flux_must_be_below_continuum / 100.,
        )

    #   One label per feature (strongest expected line first). Further ions
    #   with comparable expected depth are added, since the decision would
    #   be arbitrary.
    candidates.sort(key=lambda candidate: -candidate[2])
    labels = []
    for wave, ion, expected_depth in candidates:
        close_labels = [
            label for label in labels
            if abs(label["wave"] - wave) < BLEND_DISTANCE
        ]
        if not close_labels:
            labels.append(
                {"wave": wave, "ions": [ion], "expected": expected_depth}
            )
            continue
        label = min(close_labels, key=lambda other: abs(other["wave"] - wave))
        if (ion not in label["ions"]
                and len(label["ions"]) < MAX_IONS_PER_LABEL
                and expected_depth >= BLEND_FRACTION * label["expected"]):
            label["ions"].append(ion)

    #   Limit the number of labels close to each other (strongest first)
    selected = []
    for label in labels:
        n_close = sum(
            abs(other["wave"] - label["wave"]) < LABEL_WINDOW
            for other in selected
        )
        if n_close < MAX_LINES_SAME_WINDOW:
            selected.append(label)

    #   Report
    n_marked = {ion: 0 for ion in ion_list}
    for label in selected:
        for ion in label["ions"]:
            n_marked[ion] += 1
    print(
        f"{Bcolors.BOLD}   Line identification (significance of the "
        f"detection in the spectrum):{Bcolors.ENDC}"
    )
    for ion in ion_list:
        if ion in unknown:
            message = (f"{Bcolors.WARNING}no lines in the line file within "
                       f"the spectral range")
        elif ion == "HI":
            message = f"always marked, {n_marked[ion]} line(s) marked"
        elif ion in accepted:
            message = f"{accepted[ion][0]:4.1f} sigma, "
            if n_marked[ion]:
                message += f"{n_marked[ion]} line(s) marked"
            else:
                message += (f"{Bcolors.WARNING}no single line clearly visible"
                            f" -> not marked")
        elif np.isfinite(rejected[ion]):
            message = (f"{rejected[ion]:4.1f} sigma, {Bcolors.WARNING}not "
                       f"found in the spectrum -> not marked")
        else:
            message = (f"{Bcolors.WARNING}no usable lines in the spectral "
                       f"range -> not marked")
        if ion in added_ions:
            message += " (added automatically)"
        print(f"      {ion:<8}: {message}{Bcolors.ENDC}")
    if rejected:
        print(
            "      Ions not found are only marked if "
            "'ion_detection_threshold' is lowered (or use 'manual_lines')."
        )

    #   Suggest further ions that are clearly present
    if suggestions:
        print(
            f"{Bcolors.OKBLUE}   Further ions found in the spectrum (not "
            f"requested): "
            + ", ".join(f"{ion} ({value:.1f} sigma)"
                        for ion, value in suggestions.items())
            + f"{Bcolors.ENDC}"
        )

    #   Labels are centered on the lines (overlapping labels are moved
    #   sideways in the plot, see `add_line_labels`)
    selected.sort(key=lambda label: label["wave"])
    line_dict = {}
    for label in selected:
        identifier = "/".join(label["ions"])
        line_dict.setdefault(identifier, []).append([label["wave"], "center"])

    return line_dict


def merge_line_dicts(automatic_lines, manual_lines):
    """
        Combine automatically identified and manually added lines. Lines
        with the same identifier are added to each other, not replaced.

        Parameters
        ----------
        automatic_lines     : `dict`
            Lines from `generate_lines_from_file`

        manual_lines        : `dict`
            Lines added by the user (same format)

        Returns
        -------
        merged_lines        : `dict`
            Combined line information
    """
    merged_lines = {
        identifier: list(lines) for identifier, lines in automatic_lines.items()
    }
    for identifier, lines in manual_lines.items():
        merged_lines.setdefault(identifier, []).extend(lines)
    return merged_lines


#   Line measurements for the line table. The typical line width of the
#   spectrum is determined first from fits with a free width: window +- the
#   first value [Å] of ``FIT_FIRST_PASSES``, Gaussian sigma up to the second
#   value [Å]. If the typical width reaches this limit (broad lines, e.g.
#   fast rotators), the next pass is used. Then each line is fitted with a
#   sigma within ``FIT_SIGMA_FACTORS`` times the typical sigma and a window
#   of +-``FIT_WINDOW_SIGMAS`` typical sigmas (at least
#   ``FIT_MIN_HALF_WIDTH`` [Å]). The window is always clearly larger than
#   the largest allowed sigma, since the local continuum level is fitted as
#   well. The fitted center may deviate by ``FIT_CENTER_TOLERANCE`` [Å] from
#   the laboratory wavelength. Hydrogen lines are integrated over
#   +-``HYDROGEN_HALF_WIDTH`` [Å], metal lines in their wings are replaced
#   by a fitted Voigt profile (see `hydrogen_equivalent_width`).
#
#   The width of weak lines is poorly determined by the data, and the
#   equivalent width is proportional to it. Therefore, all lines are fitted
#   with a prior on the width: the typical sigma with the relative scatter
#   of the widths of the strong lines (depth at least
#   ``WIDTH_SCATTER_MIN_SIGNIFICANCE`` times its uncertainty; at least
#   ``WIDTH_SCATTER_LIMITS[0]``, ``WIDTH_SCATTER_LIMITS[1]`` if there are
#   too few strong lines). Strong lines keep their measured width, weak lines
#   get about the typical width. In simulated spectra, this reduces the
#   scatter of the equivalent widths of weak lines by 15-35 %.
FIT_FIRST_PASSES = [(1.5, 0.6), (6., 2.4)]
FIT_MIN_SIGMA = 0.05
FIT_SIGMA_FACTORS = (0.3, 1.5)
FIT_WINDOW_SIGMAS = 4.
FIT_MIN_HALF_WIDTH = 0.6
FIT_CENTER_TOLERANCE = 0.4
WIDTH_SCATTER_MIN_SIGNIFICANCE = 20.
WIDTH_SCATTER_MIN_LINES = 5
WIDTH_SCATTER_LIMITS = (0.1, 0.3)
HYDROGEN_HALF_WIDTH = 10.
#   Lines with an equivalent width below this multiple of its error are
#   not significantly detected: upper limit in the line table
EQUIVALENT_WIDTH_DETECTION_LIMIT = 3.


def gaussian_absorption(wave_length, continuum, depth, center, sigma):
    """
        Gaussian absorption line on a constant continuum (``depth`` relative
        to the continuum)
    """
    return continuum * (
        1. - depth * np.exp(-0.5 * ((wave_length - center) / sigma) ** 2)
    )


def fit_line(wave_length, normalized_flux, line_wave_length, half_width,
             sigma_range, sigma_prior=None):
    """
        Fit a Gaussian absorption line on a constant local continuum to the
        normalized spectrum

        Parameters
        ----------
        wave_length         : `numpy.ndarray`
            Wavelength data

        normalized_flux     : `numpy.ndarray`
            Normalized flux data (continuum = 1)

        line_wave_length    : `float`
            Laboratory wavelength of the line

        half_width          : `float`
            Half width [Å] of the fit window

        sigma_range         : `tuple` of `float`
            Allowed range of the Gaussian sigma [Å]

        sigma_prior         : `tuple` of `float` or `None`, optional
            Expected sigma [Å] and its relative scatter: the fit is a
            compromise between the width measured in the window and the
            expected width, weighted by their uncertainties. If `None`, the
            width is free within ``sigma_range``.
            Default is ``None``.

        Returns
        -------
                            : `dict` or `None`
            ``center``, ``depth`` (relative to the local continuum),
            ``depth_error``, ``sigma``, ``sigma_error``, ``fwhm``,
            ``equivalent_width`` and ``equivalent_width_error`` (all in Å,
            except the depth), `None` if the fit failed
    """
    window = ((np.abs(wave_length - line_wave_length) < half_width)
              & np.isfinite(normalized_flux))
    number_points = np.sum(window)
    if number_points < 5:
        return None
    x = wave_length[window]
    y = normalized_flux[window]
    continuum = float(np.clip(np.percentile(y, 80), 0.5, 1.5))
    start = [
        continuum,
        float(np.clip(1. - np.min(y) / continuum, 0.01, 0.99)),
        line_wave_length,
        float(np.sqrt(sigma_range[0] * sigma_range[1])),
    ]
    bounds = (
        [0.5, 0., line_wave_length - FIT_CENTER_TOLERANCE, sigma_range[0]],
        [1.5, 1., line_wave_length + FIT_CENTER_TOLERANCE, sigma_range[1]],
    )

    def residuals(parameters):
        return gaussian_absorption(x, *parameters) - y

    try:
        result = optimize.least_squares(residuals, start, bounds=bounds)
        #   Noise from the residuals of the fit with a free width
        noise = max(
            np.sqrt(np.sum(result.fun ** 2) / max(number_points - 4, 1)),
            1e-4,
        )
        if sigma_prior is not None:
            expected_sigma, scatter = sigma_prior

            def residuals_with_prior(parameters):
                return np.append(
                    residuals(parameters) / noise,
                    (parameters[3] - expected_sigma) / (scatter * expected_sigma),
                )

            start = result.x.copy()
            start[3] = np.clip(expected_sigma, *sigma_range)
            result = optimize.least_squares(
                residuals_with_prior, start, bounds=bounds,
            )
            jacobian = result.jac
        else:
            jacobian = result.jac / noise
        covariance = np.linalg.inv(jacobian.T @ jacobian)
    except (ValueError, np.linalg.LinAlgError):
        return None

    _, depth, center, sigma = result.x
    factor = np.sqrt(2. * np.pi)
    variance = factor ** 2 * (
        sigma ** 2 * covariance[1, 1] + depth ** 2 * covariance[3, 3]
        + 2. * depth * sigma * covariance[1, 3]
    )
    return {
        "center": center,
        "depth": depth,
        "depth_error": np.sqrt(max(covariance[1, 1], 0.)),
        "sigma": sigma,
        "sigma_error": np.sqrt(max(covariance[3, 3], 0.)),
        "fwhm": 2. * np.sqrt(2. * np.log(2.)) * sigma,
        "equivalent_width": factor * depth * sigma,
        "equivalent_width_error": (
            np.sqrt(variance) if np.isfinite(variance) and variance >= 0.
            else np.nan
        ),
    }


def typical_line_sigma(wave_length, normalized_flux, line_wave_lengths):
    """
        Typical Gaussian sigma [Å] of the lines in the spectrum: median of
        the fits with a free width of the lines that are clearly detected
        (depth at least 3 times its uncertainty), see ``FIT_FIRST_PASSES``

        Returns
        -------
                            : `float` or `None`
            Typical sigma, `None` if less than 3 lines could be fitted
    """
    typical_sigma = None
    for half_width, maximum_sigma in FIT_FIRST_PASSES:
        sigmas = []
        for line_wave_length in line_wave_lengths:
            fit = fit_line(
                wave_length, normalized_flux, line_wave_length,
                half_width, (FIT_MIN_SIGMA, maximum_sigma),
            )
            if fit is not None and fit["depth"] > 3. * fit["depth_error"]:
                sigmas.append(fit["sigma"])
        if len(sigmas) < 3:
            return typical_sigma
        typical_sigma = float(np.median(sigmas))
        if typical_sigma < 0.9 * maximum_sigma:
            break
    return typical_sigma


def line_width_scatter(wave_length, normalized_flux, line_wave_lengths,
                       half_width, sigma_range):
    """
        Relative scatter (normalized median absolute deviation) of the
        widths of the strong lines, see ``WIDTH_SCATTER_MIN_SIGNIFICANCE``
        and ``WIDTH_SCATTER_LIMITS``

        Returns
        -------
                            : `float`
            Relative scatter of the Gaussian sigma
    """
    sigmas = []
    for line_wave_length in line_wave_lengths:
        fit = fit_line(
            wave_length, normalized_flux, line_wave_length, half_width,
            sigma_range,
        )
        if (fit is not None and fit["depth"]
                > WIDTH_SCATTER_MIN_SIGNIFICANCE * fit["depth_error"]):
            sigmas.append(fit["sigma"])
    if len(sigmas) < WIDTH_SCATTER_MIN_LINES:
        return WIDTH_SCATTER_LIMITS[1]
    median = np.median(sigmas)
    scatter = 1.4826 * np.median(np.abs(np.array(sigmas) - median)) / median
    return float(max(scatter, WIDTH_SCATTER_LIMITS[0]))


def integrated_equivalent_width(wave_length, normalized_flux,
                                line_wave_length, half_width):
    """
        Equivalent width [Å] from the integration of the flux over
        +-``half_width`` around the line (for broad lines such as the
        hydrogen lines). The local continuum level is the 80th percentile of
        the flux between ``half_width`` and ``2 * half_width`` from the line.
        In cool stars, metal lines within the window are included.
    """
    valid = np.isfinite(normalized_flux)
    distance = np.abs(wave_length - line_wave_length)
    window = valid & (distance < half_width)
    outside = valid & (distance >= half_width) & (distance < 2. * half_width)
    if np.sum(window) < 5 or np.sum(outside) < 5:
        return np.nan
    continuum = np.percentile(normalized_flux[outside], 80)
    x = wave_length[window]
    y = 1. - normalized_flux[window] / continuum
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


#   Hydrogen lines: pixels more than ``HYDROGEN_CLIP_SIGMA`` times the noise
#   below the fitted Voigt profile (metal lines in the wings) are excluded,
#   at most ``HYDROGEN_FIT_ITERATIONS`` iterations. In simulated cool star
#   spectra with many metal lines around H beta, the direct integration
#   gave equivalent widths that were 70-95 % too large, this method 7-8 %
#   (S/N 100) and 26 % (S/N 33). Without metal lines, both are the same.
HYDROGEN_CLIP_SIGMA = 2.5
HYDROGEN_FIT_ITERATIONS = 6
HYDROGEN_CORE_HALF_WIDTH = 1.5


def voigt_absorption(wave_length, depth, center, sigma, gamma):
    """
        Absorption line with a Voigt profile (``depth`` at the center) on a
        continuum of 1
    """
    return 1. - depth * (
        voigt_profile(wave_length - center, sigma, gamma)
        / voigt_profile(0., sigma, gamma)
    )


def hydrogen_equivalent_width(wave_length, normalized_flux, line_wave_length,
                              half_width):
    """
        Equivalent width [Å] of a hydrogen line within +-``half_width``:
        integral of the spectrum, where the pixels of metal lines in the
        wings are replaced by a Voigt profile fitted to the hydrogen line
        (see ``HYDROGEN_CLIP_SIGMA``). Without metal lines, the result is
        the same as with `integrated_equivalent_width`. The local
        continuum level is the 80th percentile of the flux between
        ``half_width`` and ``2 * half_width`` from the line, as in
        `integrated_equivalent_width`.

        Returns
        -------
                            : `float`
            Equivalent width, NaN if the fit failed
    """
    valid = np.isfinite(normalized_flux)
    distance = np.abs(wave_length - line_wave_length)
    window = valid & (distance < half_width)
    outside = valid & (distance >= half_width) & (distance < 2. * half_width)
    if np.sum(window) < 20 or np.sum(outside) < 5:
        return np.nan
    continuum = np.percentile(normalized_flux[outside], 80)
    if not continuum > 0.:
        return np.nan
    x = wave_length[window]
    y = normalized_flux[window] / continuum

    parameters = [
        float(np.clip(1. - np.min(y), 0.05, 0.95)), line_wave_length, 0.5, 0.5,
    ]
    bounds = (
        [0., line_wave_length - 1., 0.05, 0.],
        [1., line_wave_length + 1., half_width, half_width],
    )
    #   Noise of the spectrum (from the differences between pixels two
    #   pixels apart, see `signal_to_noise_ratio`) for the robust fit, which
    #   reduces the weight of the metal lines from the start
    noise_estimate = max(1.482602 / np.sqrt(6.) * np.median(
        np.abs(2. * y[2:-2] - y[:-4] - y[4:])
    ), 1e-3)
    use = np.ones(len(x), dtype=bool)
    try:
        for _ in range(HYDROGEN_FIT_ITERATIONS):
            result = optimize.least_squares(
                lambda p: voigt_absorption(x[use], *p) - y[use],
                parameters, bounds=bounds, loss="cauchy",
                f_scale=2. * noise_estimate,
            )
            parameters = result.x
            model = voigt_absorption(x, *parameters)
            residual = y - model
            noise = 1.4826 * np.median(
                np.abs(residual[use] - np.median(residual[use]))
            )
            #   The core of the hydrogen line (within the half width of the
            #   fitted profile, at most ``HYDROGEN_CORE_HALF_WIDTH``) is
            #   never excluded: it is often narrower and deeper than a single
            #   Voigt profile (e.g. A stars)
            core = (((1. - model) > 0.5 * parameters[0])
                    & (np.abs(x - parameters[1]) < HYDROGEN_CORE_HALF_WIDTH))
            new_use = core | (residual > -HYDROGEN_CLIP_SIGMA * noise)
            if np.array_equal(new_use, use) or np.sum(new_use) < 20:
                break
            use = new_use
    except (RuntimeError, ValueError):
        return np.nan

    #   Integrate the data; the excluded pixels (metal lines) are replaced
    #   by the fitted profile
    cleaned = np.where(use, y, voigt_absorption(x, *parameters))
    depth = 1. - cleaned
    return float(np.sum(0.5 * (depth[1:] + depth[:-1]) * np.diff(x)))


def line_table(wave_length, flux, lines_dict, normalize):
    """
        Measure the marked lines: fitted center, velocity offset, depth,
        FWHM, equivalent width and significance of the line

        The equivalent widths refer to the normalized spectrum. Lines that
        are blended with other lines (identifier with ``/`` or close
        neighbors) have less reliable values. For lines whose equivalent
        width is less than ``EQUIVALENT_WIDTH_DETECTION_LIMIT`` times its
        error, the fitted value is biased high (the depth cannot be negative),
        and an upper limit (``EQUIVALENT_WIDTH_DETECTION_LIMIT`` times the
        error) is given in addition.

        Parameters
        ----------
        wave_length         : `numpy.ndarray`
            Wavelength data (corrected for the radial velocity)

        flux                : `numpy.ndarray`
            Flux data

        lines_dict          : `dict`
            Marked lines: key=identifier, value=list of [wavelength,
            alignment parameter]

        normalize           : `boolean`
            If ``False``, the spectrum is normalized for the measurement.

        Returns
        -------
                            : `pandas.DataFrame`
            One row per line, sorted by wavelength
    """
    wave_length = np.asarray(wave_length, dtype=float)
    normalized_flux = np.asarray(flux, dtype=float)
    if not normalize:
        normalized_flux, _ = normalize_spectrum_median_max_window(
            wave_length, normalized_flux,
        )
    depth_spectrum = line_depth_spectrum(
        wave_length, normalized_flux, SMOOTHING_WIDTHS[0],
    )

    #   Typical line width of the spectrum (metal lines)
    metal_lines = [
        float(location[0])
        for identifier, locations in lines_dict.items() if identifier != "HI"
        for location in locations
        if wave_length[0] < float(location[0]) < wave_length[-1]
    ]
    typical_sigma = typical_line_sigma(
        wave_length, normalized_flux, metal_lines,
    )
    if typical_sigma is None:
        fit_half_width, maximum_sigma = FIT_FIRST_PASSES[0]
        sigma_range = (FIT_MIN_SIGMA, maximum_sigma)
        sigma_prior = None
    else:
        fit_half_width = max(
            FIT_WINDOW_SIGMAS * typical_sigma, FIT_MIN_HALF_WIDTH,
        )
        sigma_range = (
            max(FIT_SIGMA_FACTORS[0] * typical_sigma, FIT_MIN_SIGMA),
            FIT_SIGMA_FACTORS[1] * typical_sigma,
        )
        sigma_prior = (typical_sigma, line_width_scatter(
            wave_length, normalized_flux, metal_lines, fit_half_width,
            sigma_range,
        ))

    rows = []
    for identifier, locations in lines_dict.items():
        for location in locations:
            line_wave_length = float(location[0])
            if not wave_length[0] < line_wave_length < wave_length[-1]:
                continue
            _, excess, scatter = line_excess(
                np.array([line_wave_length]), wave_length, depth_spectrum,
            )
            row = {
                "identifier": identifier,
                "wavelength_lab_A": line_wave_length,
                "wavelength_fit_A": np.nan,
                "velocity_offset_km_s": np.nan,
                "depth": np.nan,
                "fwhm_A": np.nan,
                "equivalent_width_mA": np.nan,
                "equivalent_width_error_mA": np.nan,
                "equivalent_width_upper_limit_mA": np.nan,
                "significance_sigma": excess[0] / scatter[0],
                "method": "",
            }
            if identifier == "HI":
                equivalent_width = hydrogen_equivalent_width(
                    wave_length, normalized_flux, line_wave_length,
                    HYDROGEN_HALF_WIDTH,
                )
                if np.isfinite(equivalent_width):
                    row["method"] = (
                        f"integrated +-{HYDROGEN_HALF_WIDTH:g} A, metal "
                        f"lines replaced by a Voigt fit"
                    )
                else:
                    equivalent_width = integrated_equivalent_width(
                        wave_length, normalized_flux, line_wave_length,
                        HYDROGEN_HALF_WIDTH,
                    )
                    row["method"] = f"integrated +-{HYDROGEN_HALF_WIDTH:g} A"
                row["equivalent_width_mA"] = 1000. * equivalent_width
            else:
                fit = fit_line(
                    wave_length, normalized_flux, line_wave_length,
                    fit_half_width, sigma_range, sigma_prior,
                )
                if fit is None:
                    row["method"] = "fit failed"
                else:
                    row.update({
                        "wavelength_fit_A": fit["center"],
                        "velocity_offset_km_s": (
                            (fit["center"] - line_wave_length)
                            / line_wave_length * c / 1000.
                        ),
                        "depth": fit["depth"],
                        "fwhm_A": fit["fwhm"],
                        "equivalent_width_mA": 1000. * fit["equivalent_width"],
                        "equivalent_width_error_mA": (
                            1000. * fit["equivalent_width_error"]
                        ),
                        "method": (
                            "Gaussian fit" if sigma_prior is None else
                            f"Gaussian fit, width prior "
                            f"{sigma_prior[0]:.3f} A +-{100. * sigma_prior[1]:.0f} %"
                        ),
                    })
            error = row["equivalent_width_error_mA"]
            if (np.isfinite(error) and row["equivalent_width_mA"]
                    < EQUIVALENT_WIDTH_DETECTION_LIMIT * error):
                row["equivalent_width_upper_limit_mA"] = (
                    EQUIVALENT_WIDTH_DETECTION_LIMIT * error
                )
            rows.append(row)

    table = pd.DataFrame(rows, columns=[
        "identifier", "wavelength_lab_A", "wavelength_fit_A",
        "velocity_offset_km_s", "depth", "fwhm_A", "equivalent_width_mA",
        "equivalent_width_error_mA", "equivalent_width_upper_limit_mA",
        "significance_sigma", "method",
    ])
    return table.sort_values("wavelength_lab_A", ignore_index=True)


#   Decimal places of the columns in the line table file
LINE_TABLE_DECIMALS = {
    "wavelength_lab_A": 3,
    "wavelength_fit_A": 3,
    "velocity_offset_km_s": 1,
    "depth": 3,
    "fwhm_A": 3,
    "equivalent_width_mA": 1,
    "equivalent_width_error_mA": 1,
    "equivalent_width_upper_limit_mA": 1,
    "significance_sigma": 2,
}


def write_line_table(table, file_path):
    """
        Write the line table as CSV file

        Parameters
        ----------
        table               : `pandas.DataFrame`
            Line table, see `line_table`

        file_path           : `string`
            Path to the CSV file
    """
    print(f"      Write line table{Bcolors.OKBLUE} {file_path} {Bcolors.ENDC}")
    n_limits = int(table["equivalent_width_upper_limit_mA"].notna().sum())
    if n_limits:
        print(
            f"      {n_limits} of {len(table)} lines are not significantly "
            f"detected (equivalent width < "
            f"{EQUIVALENT_WIDTH_DETECTION_LIMIT:g} x error): see column "
            f"equivalent_width_upper_limit_mA"
        )
    table.round(LINE_TABLE_DECIMALS).to_csv(file_path, index=False)


#   Overlap of neighboring panels (fraction of the panel width)
PANEL_OVERLAP = 0.02

#   Height [inch] of the pages with the panels (A4)
PAGE_HEIGHT = 11.6


def signal_to_noise_ratio(flux):
    """
        Signal-to-noise ratio of a spectrum with the DER_SNR algorithm
        (Stoehr et al. 2008): median flux divided by the noise estimated
        from the differences between pixels two pixels apart, which is
        robust against the correlation of neighboring pixels after
        rebinning. Only continuum regions are used (median filtered flux
        above its median), since resolved absorption lines would otherwise
        count as noise. The selection uses the filtered flux, so that it
        does not bias the noise.

        Parameters
        ----------
        flux                : `numpy.ndarray`
            Flux data

        Returns
        -------
                            : `float`
            Signal-to-noise ratio (NaN for less than 20 valid points)
    """
    flux = np.asarray(flux, dtype=float)
    flux = flux[np.isfinite(flux)]
    if len(flux) < 20:
        return np.nan
    smoothed = median_filter(flux, size=7, mode='nearest')
    continuum_region = (smoothed >= np.median(smoothed))[2:-2]
    second_differences = np.abs(2. * flux[2:-2] - flux[:-4] - flux[4:])
    noise = 1.482602 / np.sqrt(6.) * np.median(
        second_differences[continuum_region]
    )
    if noise <= 0.:
        return np.nan
    return np.median(flux[2:-2][continuum_region]) / noise


def plot_panels(wave_length, flux, object_name, normalize,
                lines_to_mark, n_panels=21, merge_type='',
                continuum=None, n_panels_per_page=5,
                velocity_text=""):
    """
        Plot merged data in individual panels and create PDFs

        Parameters
        ----------
        wave_length             : `numpy.ndarray`
            Wavelength data

        flux                    : `numpy.ndarray`
            Flux data

        object_name             : `string`
            Name of the object

        normalize               : `boolean`
            If `True`, it is assumed that the flux is normalized.

        lines_to_mark           : `dictionary`
            Line information: key=line identifier, value[0]=wavelength,
                                                   value[1]=alignment parameter

        n_panels                : `integer`, optional
            Number of panels that should be used to display the spectrum
            Default is ``21``.

        merge_type              : `string`, optional
            String characterizing the merging procedure. It will be part of
             the filename.
            Default is ``''``.

        continuum               : `numpy.ndarray`
            Flux data of the continuum

        n_panels_per_page       : `integer`, optional
            Number of panels on each page/plot.
            Default is ``5``.

        velocity_text           : `string`, optional
            Note on the velocity correction shown above the first panel of
            each page
            Default is ``""``.
    """
    print(
        f"      Plot individual panels:{Bcolors.OKBLUE} {object_name}"
        f"{Bcolors.ENDC}"
    )

    #   All pages go into one multi-page PDF file
    file_path = f"output/spectrum_panels_{merge_type}-merged_{object_name}.pdf"
    pdf_file = PdfPages(file_path)

    #   Split data into ``n_panels`` ranges, which overlap by
    #   ``PANEL_OVERLAP`` on both sides, so that lines at the panel edges are
    #   completely visible in at least one panel
    boundaries = np.linspace(0, len(flux), n_panels + 1).astype(int)
    overlap = int(PANEL_OVERLAP * len(flux) / n_panels)
    panel_slices = [
        slice(max(start - overlap, 0), min(end + overlap, len(flux)))
        for start, end in zip(boundaries[:-1], boundaries[1:])
    ]
    wave_split = [wave_length[panel] for panel in panel_slices]
    flux_split = [flux[panel] for panel in panel_slices]
    if continuum is not None:
        cont_split = [continuum[panel] for panel in panel_slices]
    else:
        cont_split = [0 for _ in wave_split]

    n_pages = math.ceil(n_panels / n_panels_per_page)
    title = f"{object_name.replace('_', ' ')} · BACHES spectrum"
    for page in range(n_pages):
        figure, axes = plt.subplots(
            n_panels_per_page, 1, figsize=(8.2, PAGE_HEIGHT), squeeze=False,
        )
        axes = axes[:, 0]
        #   Fixed layout (instead of ``tight_layout``), so that the label
        #   positions computed in `add_line_labels` stay valid
        figure.subplots_adjust(
            left=0.09, right=0.97, top=1. - 1.6 / PAGE_HEIGHT, bottom=0.05,
            hspace=0.6,
        )
        #   The note on the velocity correction gets its own line (long in
        #   the supervisor version)
        subtitle = " · ".join(part for part in [
            merge_text(merge_type), f"page {page + 1} of {n_pages}",
        ] if part)
        if velocity_text:
            subtitle += f"\n{velocity_text}"
        add_plot_header(figure, title, subtitle)

        for axis_index, axis in enumerate(axes):
            panel = page * n_panels_per_page + axis_index
            if panel >= n_panels:
                axis.set_visible(False)
                continue
            plot_panel(
                axis, wave_split[panel], flux_split[panel], cont_split[panel],
                normalize, continuum is not None and not normalize,
                lines_to_mark,
            )
            axis.set_xlabel("Wavelength [Å]" if panel == n_panels - 1
                            or axis_index == n_panels_per_page - 1 else "")

        pdf_file.savefig(figure)
        plt.close(figure)

    pdf_file.close()
    print(f"      Create{Bcolors.OKBLUE} {file_path} {Bcolors.ENDC}")


def plot_panel(axis, wave_length, flux, continuum, normalize, show_continuum,
               lines_to_mark):
    """
        Plot one panel of the spectrum, see `plot_panels`

        Parameters
        ----------
        axis                    : `matplotlib.axes.Axes`
            Panel

        wave_length             : `numpy.ndarray`
            Wavelength data of the panel

        flux                    : `numpy.ndarray`
            Flux data of the panel

        continuum               : `numpy.ndarray` or `integer`
            Continuum of the panel

        normalize               : `boolean`
            If `True`, it is assumed that the flux is normalized.

        show_continuum          : `boolean`
            If `True`, the continuum is plotted as well.

        lines_to_mark           : `dictionary`
            Line information, see `add_line_labels`
    """
    axis.step(
        wave_length, flux, where="mid", color=COLOR_SPECTRUM, linewidth=0.7,
        zorder=3, label="Measured",
    )
    if show_continuum:
        axis.plot(
            wave_length, continuum, color=COLOR_TEXT, linewidth=0.8, zorder=4,
            label="Continuum",
        )
        axis.legend(loc="lower right")

    #   Ranges: room above the spectrum for the line ticks
    x_limit = (np.amin(wave_length), np.amax(wave_length))
    axis.set_xlim(x_limit)
    if normalize:
        max_flux = min(max(1.3, np.nanpercentile(flux, 99.5) * 1.12), 1.8)
        axis.set_ylim(0., max_flux)
        axis.yaxis.set_major_locator(MultipleLocator(0.5))
        axis.axhline(1., color=COLOR_GRID, linewidth=0.8, zorder=1)
        axis.set_ylabel("Normalized flux")
    else:
        axis.set_ylim(
            max(np.nanmin(flux) * 0.94, 0.), np.nanpercentile(flux, 99.5) * 1.2,
        )
        axis.set_ylabel("Relative flux")

    shade_telluric_bands(axis, x_limit)

    #   Signal-to-noise ratio of the panel
    signal_to_noise = signal_to_noise_ratio(flux)
    if np.isfinite(signal_to_noise):
        axis.text(
            0.006, 0.05, f"S/N ≈ {signal_to_noise:.0f}",
            transform=axis.transAxes, fontsize=7.5,
            color=COLOR_TEXT_SECONDARY, zorder=6, bbox=LABEL_BACKGROUND,
        )

    #   Line identifications
    add_line_labels(lines_to_mark, x_limit, axis)


def normalize_merged_spectrum(wave_length, flux, normalize, norm_version,
                              object_name, median_window=61, porder=5,
                              balmer_wing_width=0., remove_spikes=False):
    """
        Remove spikes and normalize a merged spectrum (if requested) and
        strip the units

        Parameters
        ----------
        wave_length         : `astropy.units.Quantity`
            Wavelength data

        flux                : `astropy.units.Quantity`
            Flux data

        normalize           : `boolean`
            If ``False``, the spectrum is returned unchanged (without units).

        norm_version        : `string`
            ``median_max_window`` or ``specutils_continuum``

        object_name         : `string`
            Name of the object

        median_window       : `integer`, optional
            Window in pixel used in median smoothing
            (``specutils_continuum``)
            Default is ``61``.

        porder              : `integer`, optional
            Order of the polynomial used for the continuum
            (``specutils_continuum``)
            Default is ``5``.

        balmer_wing_width   : `float`, optional
            Width [Å] around the hydrogen lines that is excluded from the
            continuum estimate (``median_max_window``)
            Default is ``0``.

        remove_spikes       : `boolean`, optional
            If ``True``, spikes are removed, see `find_spikes`.
            Default is ``False``.

        Returns
        -------
        wave_length         : `numpy.ndarray`
            Wavelength data

        flux                : `numpy.ndarray`
            (Normalized) flux data

        continuum           : `numpy.ndarray` or `None`
            Continuum (``median_max_window`` only)
    """
    if remove_spikes:
        flux = remove_spikes_from_spectrum(wave_length, flux)

    if not normalize:
        return wave_length.value, flux.value, None

    if norm_version == 'specutils_continuum':
        wave_length, flux = normalize_spectrum_interval(
            wave_length,
            flux,
            median_window,
            porder,
        )
        return wave_length.value, flux.value, None

    wave_length = wave_length.value
    flux, continuum = normalize_spectrum_median_max_window(
        wave_length,
        flux.value,
        object_name=object_name,
        **balmer_lines_to_skip(balmer_wing_width),
    )
    return wave_length, flux, continuum


#   The ends of the spectrum are removed in windows of ``EDGE_WINDOW`` Å as
#   long as the S/N in the window is below ``EDGE_MIN_SIGNAL_TO_NOISE``
#   (only windows connected to the ends). The S/N estimate is too low in
#   regions with many lines (e.g. the blue part of cool stars, about 6-8 in
#   Star 3 with an actual S/N of several tens), so the limit is low.
EDGE_WINDOW = 20.
EDGE_MIN_SIGNAL_TO_NOISE = 3.


def trim_noisy_edges(wave_length, flux, continuum=None):
    """
        Remove the ends of the spectrum where the S/N is very low (see
        ``EDGE_MIN_SIGNAL_TO_NOISE``)

        Parameters
        ----------
        wave_length             : `numpy.ndarray`
            Wavelength data

        flux                    : `numpy.ndarray`
            Flux data

        continuum               : `numpy.ndarray` or `None`, optional
            Continuum, trimmed in the same way
            Default is ``None``.

        Returns
        -------
        wave_length, flux, continuum
            Trimmed data
    """
    wave_values = np.asarray(wave_length, dtype=float)
    edges = np.arange(wave_values[0], wave_values[-1], EDGE_WINDOW)

    def noisy(start):
        window = (wave_values >= start) & (wave_values < start + EDGE_WINDOW)
        if np.sum(window) < 20:
            return True
        signal_to_noise = signal_to_noise_ratio(np.asarray(flux)[window])
        return not signal_to_noise >= EDGE_MIN_SIGNAL_TO_NOISE

    first = 0
    while first < len(edges) and noisy(edges[first]):
        first += 1
    last = len(edges) - 1
    while last > first and noisy(edges[last]):
        last -= 1
    if first >= len(edges):
        print(
            f"{Bcolors.WARNING}      The S/N of the whole spectrum is below "
            f"{EDGE_MIN_SIGNAL_TO_NOISE:g}, nothing is removed.{Bcolors.ENDC}"
        )
        return wave_length, flux, continuum

    keep = ((wave_values >= edges[first])
            & (wave_values < edges[last] + EDGE_WINDOW))
    if np.all(keep):
        return wave_length, flux, continuum
    print(
        f"      Remove the noisy ends (S/N < {EDGE_MIN_SIGNAL_TO_NOISE:g}): "
        f"keep {wave_values[keep][0]:.0f}-{wave_values[keep][-1]:.0f} Å of "
        f"{wave_values[0]:.0f}-{wave_values[-1]:.0f} Å"
    )
    if continuum is not None and np.ndim(continuum):
        continuum = continuum[keep]
    return wave_length[keep], flux[keep], continuum


def process_spectrum(wave_length, flux, continuum, merge_type, object_name,
                     normalize, velocity_correction, ion_list, line_file,
                     manual_lines, percentage_line_flux_must_be_below_continuum,
                     ion_detection_threshold, n_panels, n_panels_per_page,
                     velocity_text="", add_suggested_ions=False):
    """
        Correct a merged spectrum for the radial velocity, identify the lines
        and create the plots

        Parameters
        ----------
        wave_length                                     : `numpy.ndarray`
            Wavelength data

        flux                                            : `numpy.ndarray`
            Flux data

        continuum                                       : `numpy.ndarray` or `None`
            Continuum

        merge_type                                      : `string`
            ``MIDAS`` or ``PYTHON``, part of the file names

        object_name                                     : `string`
            Name of the object

        normalize                                       : `boolean`
            If ``True``, it is assumed that the flux is normalized.

        velocity_correction                             : `float`
            Velocity [km/s] the spectrum is corrected for

        ion_list                                        : `list` of `string`
            Ions whose lines are to be marked

        line_file                                       : `string`
            Path to the file with the line data

        manual_lines                                    : `dict`
            Lines added by the user

        percentage_line_flux_must_be_below_continuum    : `float`
            Percent the line flux must be lower than the continuum

        ion_detection_threshold                         : `float`
            Required significance of the ion detection

        n_panels                                        : `integer`
            Number of panels

        n_panels_per_page                               : `integer`
            Number of panels on each page

        velocity_text                                   : `string`, optional
            Note on the velocity correction shown in the panel plots
            Default is ``""``.

        add_suggested_ions                              : `boolean`, optional
            Mark also the ions found in the spectrum that were not requested
            Default is ``False``.
    """
    #   Remove the noisy ends of the spectrum
    wave_length, flux, continuum = trim_noisy_edges(
        wave_length, flux, continuum,
    )

    #   Correct for radial velocity
    wave_length = correct_for_radial_velocity(
        wave_length,
        flux,
        velocity_correction,
        object_name,
        merge_type=merge_type,
        normalize=normalize,
    )

    #   Plot merged data in one plot
    print(f"{Bcolors.BOLD}   Plot spectra{Bcolors.ENDC}")
    plot_merged(
        wave_length,
        flux,
        object_name,
        normalize,
        merge_type=merge_type,
    )

    #   Identify lines
    lines = generate_lines_from_file(
        wave_length,
        flux,
        ion_list,
        line_file=line_file,
        percentage_line_flux_must_be_below_continuum=percentage_line_flux_must_be_below_continuum,
        ion_detection_threshold=ion_detection_threshold,
        add_suggested_ions=add_suggested_ions,
    )

    lines = merge_line_dicts(lines, manual_lines)

    #   Measure the marked lines
    table = line_table(wave_length, flux, lines, normalize)
    write_line_table(
        table,
        f"output/lines_{merge_type}-merged_{object_name}.csv",
    )

    #   Plot merged data in individual panels
    plot_panels(
        wave_length,
        flux,
        object_name,
        normalize,
        lines,
        n_panels=n_panels,
        merge_type=merge_type,
        continuum=continuum,
        n_panels_per_page=n_panels_per_page,
        velocity_text=velocity_text,
    )


def check_configuration(normalize, norm_version, individual_orders,
                        norm_individual):
    """
        Check the configuration before the data are processed

        Raises
        ------
        SystemExit
            If an option has an unknown value or specutils is required but
            not installed
    """
    known_versions = ('median_max_window', 'specutils_continuum')
    if norm_version not in known_versions:
        raise SystemExit(
            f"{Bcolors.FAIL}Unknown normalization version "
            f"norm_version = '{norm_version}'. Possibilities: "
            f"{', '.join(known_versions)}{Bcolors.ENDC}"
        )

    needs_specutils = normalize and (
        norm_version == 'specutils_continuum'
        or (individual_orders and norm_individual)
    )
    if needs_specutils:
        try:
            import specutils  # noqa: F401
        except ImportError:
            raise SystemExit(
                f"{Bcolors.FAIL}The normalization with specutils "
                f"(norm_version = 'specutils_continuum' or norm_individual = "
                f"True) requires the package specutils, which is not "
                f"installed. Use norm_version = 'median_max_window' or install "
                f"specutils.{Bcolors.ENDC}"
            )


############################################################################
#                                  Main                                    #
############################################################################

if __name__ == '__main__':
    ###
    #   Prepare stuff
    #
    check_configuration(normalize, norm_version, individual_orders,
                        norm_individual)

    #  Sanitize object name
    object_name = object_name.replace(' ', '_')

    #  Create output directory
    os.makedirs("output", exist_ok=True)

    #   Velocity the spectra are corrected for
    velocity_correction = radial_velocity
    velocity_text = (
        f"Corrected for radial velocity "
        fr"$v_{{\mathrm{{rad}}}}={round(radial_velocity, 2)}$ km/s"
    )

    #   Options that are the same for both merging procedures
    processing_options = dict(
        object_name=object_name,
        normalize=normalize,
        velocity_correction=velocity_correction,
        ion_list=ions,
        line_file=line_file,
        manual_lines=manual_lines,
        percentage_line_flux_must_be_below_continuum=percentage_line_flux_must_be_below_continuum,
        ion_detection_threshold=ion_detection_threshold,
        n_panels=n_panels,
        n_panels_per_page=n_panels_per_page,
        velocity_text=velocity_text,
    )
    normalization_options = dict(
        normalize=normalize,
        norm_version=norm_version,
        object_name=object_name,
        median_window=median_window,
        porder=porder,
        balmer_wing_width=balmer_wing_width,
        remove_spikes=remove_spikes,
    )

    ########################################################################
    #                         MIDAS merged spectrum                        #
    ########################################################################
    print(
        f"{Bcolors.BOLD}Processing spectrum merged by MIDAS{Bcolors.ENDC}"
    )

    #   Read the spectrum
    file_with_merged_spectrum = check_file_name(file_with_merged_spectrum)
    print(f"{Bcolors.BOLD}   Read files ...{Bcolors.ENDC}")
    wave_merged, flux_merged = read_baches_merged(file_with_merged_spectrum)

    #   Normalize flux
    if normalize:
        print(
            f"{Bcolors.BOLD}   Normalize merged MIDAS spectrum{Bcolors.ENDC}"
        )
    wave_merged, flux_merged, continuum = normalize_merged_spectrum(
        wave_merged,
        flux_merged,
        **normalization_options,
    )

    #   Line identification and plots
    process_spectrum(
        wave_merged,
        flux_merged,
        continuum,
        'MIDAS',
        **processing_options,
    )

    ########################################################################
    #                           Individual orders                          #
    ########################################################################
    if individual_orders:
        print(f"{Bcolors.BOLD}Processing individual orders{Bcolors.ENDC}")

        #   Read the orders
        file_with_orders = check_file_name(file_with_orders)
        print(f"{Bcolors.BOLD}   Read files ...{Bcolors.ENDC}")
        wave_list, flux_list = read_baches(file_with_orders)

        if normalize and norm_individual:
            print(
                f"{Bcolors.WARNING}   'norm_individual = True' is deprecated "
                f"and will be removed: normalizing the individual orders gives "
                f"clearly worse results than merging first.{Bcolors.ENDC}"
            )
            ###
            #   Normalize individual orders and merge afterwards
            #
            print(
                f"{Bcolors.BOLD}   Normalize individual "
                f"orders...{Bcolors.ENDC}"
            )
            orders = [
                make_spectrum(wave, flux)
                for wave, flux in zip(wave_list, flux_list)
            ]
            merged_wave, merged_flux = normalize_and_merge_spectra(
                orders,
                median_window=median_window,
                normalization_order=porder,
            )
            merged_wave, merged_flux, continuum = (
                merged_wave.value, merged_flux.value, None
            )
        else:
            ###
            #   Merge orders and normalize the merged spectrum
            #
            if debug_plot:
                #   Prepare plot
                fig = plt.figure(figsize=(18, 9))
                plt.xlabel(r'Wavelength $\lambda\,[\AA]$')
                plt.ylabel('Relative flux')
                plt.grid(visible=True, axis='y')

            merged_wave, merged_flux = merge_spectra(
                wave_list,
                flux_list,
                trim_value_start_order=trim_value_start_order,
                trim_value_start_first_order=trim_value_start_first_order,
                debug_plot=debug_plot,
            )

            if debug_plot:
                #   Plot merged spectrum
                plt.step(merged_wave, merged_flux, ls='--')
                plt.show()
                plt.close()

            if normalize:
                print(
                    f"{Bcolors.BOLD}   Normalize merged spectrum{Bcolors.ENDC}"
                )
            merged_wave, merged_flux, continuum = normalize_merged_spectrum(
                merged_wave,
                merged_flux,
                **normalization_options,
            )

        #   Line identification and plots
        process_spectrum(
            merged_wave,
            merged_flux,
            continuum,
            'PYTHON',
            **processing_options,
        )

    print(f'{Bcolors.OKGREEN}DONE{Bcolors.ENDC}')
