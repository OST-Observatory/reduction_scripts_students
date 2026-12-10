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

#   Add lines that ar not in the line file
#   Format: {"Element descriptor": [[wavelength, alignment parameter]]}
#           alignment parameter possibilities: "center", "left", "right"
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
#   Panel plot version
#   Possibilities: `old` or `default`
#
panel_version: str = 'default'
# panel_version: str = 'old'

#   Wavelength range (in Angstrom) for the panels in the plots
#   (panel_version=old)
panel_wave_range: float = 500.

#   Number of panels on each page/plot
#   (panel_version=default)
n_panels_per_page: int = 5

#   Number of panels into which the spectrum should be split
#   (panel_version=default)
n_panels: int = 20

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
#   (norm_version = specutils_continuum)
norm_individual: bool = False
# norm_individual: bool = True

#   Width [Å] around the hydrogen lines that is excluded from the continuum
#   estimate (norm_version = median_max_window). Hot stars (O to early F)
#   have Balmer wings of several 10 Å that would otherwise be partly
#   normalized away; for those, a value of about 50 is suitable. For cooler
#   stars, use 0, since the continuum interpolated over the excluded range
#   is less accurate there.
balmer_wing_width: float = 0.

#   Order of the polynomial used to normalize the spectra
#   (norm_version = specutils_continuum)
porder: int = 5

#   Wavelength window used to estimate continuum points
#   (norm_version = specutils_continuum)
median_window: int = 61

#   Number of wavelength bins that should be removed from the beginning
#   of the orders to improve flux normalization between the orders
trim_value_start_order: int = 0
# trim_value_start_order: int = 400


###
#   Line identifications
#
#   File containing line identifications
# line_file: str = ""
# line_file: str = "absorption_lines.dat"
line_file: str = "/home/pollux/projects/reduction_scripts_students/n1_baches/atomic_lines.tsv"

###
#   Apply barycentric correction?
#
correct_bary: bool = False

###
#   Debug options
#
#   Debug plot: Creates a plot that can be used check order merging
#   Possibilities: True or False
debug_plot: bool = False
# debug_plot: bool = True


############################################################################
#                           Version history                                #
############################################################################

# v2.2 10.12.2026
#  - line identification: ions are only marked if their lines are found in
#    the spectrum (option `ion_detection_threshold`), blends are labeled
#    with all contributing ions, suggestions for further ions
#  - lines from the line file are selected within the spectral range
#  - `manual_lines` are added to the identified lines of the same ion
#  - normalization: continuum from a percentile filter (robust against
#    spikes), optional exclusion of the Balmer wings (`balmer_wing_width`)
#  - barycentric correction: bug fixes, mid-exposure time, value is shown
#    in the plots
#  - multipage PDFs with correct page order without PyPDF2

# v2.1 19.01.2023
#  - new panel version (Fabian)
#  - improved normalization (Fabian)
#  - improved spectral line markers (Fabian)
#  - Bug fix in reading individual orders

# v2.0 08.11.2022
#  - complete rewrite

# v1.3 08.11.2020
#  - added option to set maximum plot height for the subplots

# v1.2 30.07.2019
#  - fixed scaling if the flux is negative
#  - improved scaling of the multiplets
#  - improved overall scaling
#  - continuum determination: improved treatment of the boundary values

# v1.1 18.12.2018
#  - Bugfix with ident plot line numbers
#  - switched from PdfPages to pdfunite
#  - individual orders are no also individual files
#  - enhanced output
#  - shifted normalize option out of user input

# v1.0 python3


############################################################################
#                               Libraries                                  #
############################################################################

import os
import copy
import itertools


from scipy import interpolate, optimize

import math

import numpy as np

import pandas as pd

import matplotlib.pyplot as plt

from astropy.io import fits
from astropy.modeling import models, fitting
from astropy.stats import sigma_clip, mad_std
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
import astropy.units as u

from scipy.ndimage import (
    median_filter,
    minimum_filter1d,
    percentile_filter,
    uniform_filter1d,
)
from scipy.constants import c

from matplotlib.backends.backend_pdf import PdfPages

from specutils import Spectrum1D
from specutils.fitting import fit_generic_continuum
from specutils.spectra import SpectralRegion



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


plt.rcParams['pdf.fonttype'] = 42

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


def bary_correction(fits_file):
    """
        Calculate barycentric velocity correction

        Parameters
        ----------
        fits_file           : `string`
            Name of the file to read

        Returns
        -------
        bvc                 : `float`
            Barycentric velocity correction in km/s

        Raises
        ------
        KeyError
            If the header lacks the coordinates (``OBJCTRA``, ``OBJCTDEC``)
            or the time of the observation (``JD``, ``DATE-OBS``)
    """
    #   Get Header
    with fits.open(fits_file) as hdu_list:
        header = hdu_list[0].header

    #   Time of the middle of the exposure (JD and DATE-OBS give the start)
    if 'JD' in header:
        observation_time = Time(header['JD'], format='jd', scale='utc')
    else:
        observation_time = Time(header['DATE-OBS'], format='fits', scale='utc')
    observation_time += header.get('EXPTIME', 0.) / 2. * u.s

    ra = header['OBJCTRA']
    dec = header['OBJCTDEC']
    observatory_latitude = header.get('SITELAT', 52.4)
    observatory_longitude = header.get('SITELONG', 12.96)
    observatory_height_above_msl = header.get('SITEHIGH', 40.)

    #   Define Location
    observation_site = EarthLocation(
        lat=observatory_latitude,
        lon=observatory_longitude,
        height=observatory_height_above_msl,
    )

    #   Calculate barycentric velocity correction with the help of a
    #   SkyCoord object
    observation_coordinates = SkyCoord(
        ra=ra,
        dec=dec,
        unit=(u.hourangle, u.deg),
        frame='icrs',
        obstime=observation_time,
        location=observation_site
    )

    bvc_value = observation_coordinates.radial_velocity_correction(kind='barycentric').to(u.km / u.s).value

    return bvc_value


def correct_for_radial_velocity(wave_length, flux, radial_velocity, name_obj,
                                plot=False, merge_type=None):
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

    #   Get plot limits -> use line wavelength + a margin of 20AA
    id_x_min = np.argmin(np.abs(corrected_wave_length - (5889.95 - 20)))
    id_x_max = np.argmin(np.abs(corrected_wave_length - (5895.92 + 20)))

    plt.plot(
        corrected_wave_length[id_x_min:id_x_max],
        flux[id_x_min:id_x_max],
        label="Measured Flux",
        zorder=5,
        color="navy",
    )
    plt.title(f"Vicinity of the sodium 5589 duplett for star {name_obj}")
    plt.axvline(5889.95, color="grey", linestyle="--", zorder=3)
    plt.axvline(5895.92, color="grey", linestyle="--", zorder=3)
    plt.tight_layout()
    if plot:
        plt.show()
    if merge_type is not None:
        plt.savefig(f"output/Vicinity_sodium_{name_obj}_{merge_type}.pdf")
    else:
        plt.savefig(f"output/Vicinity_sodium_{name_obj}.pdf")
    plt.close()

    return corrected_wave_length


def evaluate_flux_difference(scaling_factor, flux_1, flux_2):
    """
        Calculates the number of wavelength points for which the
        flux difference is below a certain threshold, so this can
        be maximized by an external function.

        Parameters
        ----------
        scaling_factor  : `float`
            Initial value for the flux scaling between spectra

        flux_1          : `numpy.ndarray`
            Flux of spectrum 1

        flux_2          : `numpy.ndarray`
            Flux of spectrum 2

        Returns
        -------
                        : `float`
            Inverse of number of flux values below threshold
    """
    #   Set flux threshold
    limit = np.abs(0.02 * np.nanmedian(flux_1))

    #   Calculate points where flux differences is below the threshold
    good_points = (np.abs(flux_1 - flux_2 * scaling_factor) < limit).sum()

    #   Sanitize number of points, since we will return the inverse
    if not good_points:
        good_points = 0.00001

    return 1. / good_points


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
    #   Create Spectrum1D objects
    spectrum_1d = Spectrum1D(spectral_axis=wave_length, flux=flux)

    #   Normalize the merged spectrum
    spectrum_1d, std = normalize_spectrum(spectrum_1d, normalization_order=normalization_order)

    #   Split spectrum in segments, if standard deviation is too high
    if std > 0.05:
        n_segments = 10
        n_wavelength_points = len(wave_length)
        step_size = int(n_wavelength_points / n_segments)
        segments = []

        #   Loop over segments
        i_old = 0
        for i in range(step_size, step_size * n_segments, step_size):
            #   Cut segments and add overlay range to the
            #   segments, so that the normalization afterburner
            #   can take effect
            overlap = int(step_size * 0.15)
            if i == step_size:
                flux_segment = flux[i_old:i + overlap]
                wave_length_segment = wave_length[i_old:i + overlap]
            elif i == n_segments - 1:
                flux_segment = flux[i_old - overlap:]
                wave_length_segment = wave_length[i_old - overlap:]
            else:
                flux_segment = flux[i_old - overlap:i + overlap]
                wave_length_segment = wave_length[i_old - overlap:i + overlap]
            i_old = i

            #   Create Spectrum1D objects for the segments
            segments.append(Spectrum1D(
                spectral_axis=wave_length_segment,
                flux=flux_segment,
            ))

        #   Normalize & merge spectra
        wave_length, flux = normalize_and_merge_spectra(
            segments,
            median_window=median_window,
            normalization_order=normalization_order,
        )

    return wave_length, flux


def normalize_spectrum(spectrum_1d, median_window=61, normalization_order=9):
    """
        Normalize a spectrum

        Parameters
        ----------
        spectrum_1d             : `specutils.Spectrum1D`
            Spectrum to normalize

        median_window           : `int`, optional
            Window in Pixel used in median smoothing
            Default is ``61``.

        normalization_order     : `int`, optional
            Order of the polynomial used to find the continuum
            Default is ``9``.

        Returns
        -------
        normalized_spectrum_1d  : `specutils.Spectrum1D`
            Normalized spectrum
    """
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
    masked_spectrum_1d = Spectrum1D(
        spectral_axis=spectrum_1d.spectral_axis[mask],
        flux=spectrum_1d.flux[mask],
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
        spectra_list        : `list` of `specutils.Spectrum1D`
            Spectra to normalize and merge

        median_window       : `int`, optional
            Window in Pixel used in median smoothing
            Default is ``61``.

        normalization_order : `int`, optional
            Polynomial order used for normalization
            Default is ``9``.

        Returns
        -------
                            : `list` of `specutils.Spectrum1D`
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


def merge_normalized_spectra(spectra_list):
    """
        Merge normalized spectra

        Parameters
        ----------
        spectra_list            : `list` of `specutils.Spectrum1D`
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
    resampled_wavelength = np.sort(np.concatenate(wave_length))

    #   Prepare list for flux
    resampled_flux = []

    #   Get flux unit
    flux_unit = flux[0].unit

    #   Loop over all spectra
    for i, wave_length_element in enumerate(wave_length):
        #   Remove wavelength duplicates from the input arrays
        _, indices = np.unique(wave_length_element, return_index=True)
        wave_length_element = wave_length_element[indices]
        flux[i] = flux[i][indices]

        #   Interpolate flux on new wavelength grid
        interpolation_object = interpolate.interp1d(
            wave_length_element,
            flux[i],
            kind='cubic',
            bounds_error=False,
        )
        resampled_flux.append(interpolation_object(resampled_wavelength))

    #   Normalization afterburner
    #   -> attempts to improve normalization in the overlap regions
    resampled_flux = normalization_afterburner(resampled_flux)

    #   Merge flux
    median_merged_flux = np.nanmedian(resampled_flux, axis=0)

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
            Initial value for the minimization algorithm used to estimate
            the flux difference between `flux_1` and `flux_2`. Usually the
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

    #   Calculate normalization factor between `flux_1` and `flux_2`, using
    #   scipy.optimize and a normalization function `evaluate_flux_difference`
    optimization_result = optimize.basinhopping(
        evaluate_flux_difference,
        initial_normalization_factor,
        1000,
        minimizer_kwargs={'args': (flux_1, flux_2)}
        # )
    )
    #   If the minimization algorithm fails, use the normalization factor of
    #   previous order
    if optimization_result.success:
        norm_factor = optimization_result.x
    else:
        norm_factor = initial_normalization_factor

    #   Adjust flux and return
    return flux_2 * norm_factor, norm_factor


def merge_spectra(wave_length, flux, trim_value_start_order=400,
                  debug_plot=False):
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
    resampled_wavelength = np.unique(np.sort(np.concatenate(wave_length)))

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
        if i == 0:
            wave_cleaned = wave_cleaned[600:]
            flux_cleaned = flux_cleaned[600:]
        if i > 0:
            wave_cleaned = wave_cleaned[trim_value_start_order:]
            flux_cleaned = flux_cleaned[trim_value_start_order:]

        #   Interpolate flux on common wavelength scale
        interpolation_object = interpolate.interp1d(
            wave_cleaned,
            flux_cleaned,
            kind='cubic',
            bounds_error=False,
        )
        resampled_flux.append(interpolation_object(resampled_wavelength))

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

    #   Merge flux and remove residuals NANS
    print(f"{Bcolors.BOLD}   Merge orders... {Bcolors.ENDC}")
    median_merged_flux = np.nanmedian(resampled_flux, axis=0)
    index_nan_flux = np.argwhere(np.isnan(median_merged_flux))

    return (np.delete(resampled_wavelength, index_nan_flux),
            np.delete(median_merged_flux, index_nan_flux) * flux_unit)


def normalize_spectrum_fabian(wave_length, flux, object_name="",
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


def balmer_lines_to_skip(width):
    """
        Keyword arguments for `normalize_spectrum_fabian` that exclude the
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
    file = fits.open(file_name)
    file_data = file[0].data

    file_header = file[0].header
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
    file_merged = fits.open(file_name)
    file_data_merged = file_merged[0].data

    file_header_merged = file_merged[0].header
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
        Check that the file has the correct ending

        Parameters
        ----------
        file_name            : `string`
            Path to the file

        Returns
        -------
        file_name            : `string`
            Modified path to the file
    """
    if os.path.isfile(file_name) is False:
        if file_name.find(".fit") > 0:
            file_name = file_name.replace(".fit", ".FIT")
            print(f"change .fit to .FIT in {file_name}")
        elif ".FIT" in file_name:
            file_name = file_name.replace(".FIT", ".fit")
            print(f"change .FIT to .fit in {file_name}")
        else:
            print(
                f"{Bcolors.FAIL}!!!!! Check the right spelling of the file "
                f"extension and the filepath !!!!!{Bcolors.ENDC}"
            )

    return file_name


def add_idents(wave_length, flux, line_file, min_flux=None, max_flux=None):
    """
        Add idents to the plot

        Parameters
        ----------
        wave_length      : `numpy.ndarray`
            Wavelength array

        flux             : `numpy.ndarray`
            Flux array

        line_file        : `string`
            Name of the ident file

        min_flux         : `float`, optional
            Minimum plot range on the Y axis
            Default is ``None``.

        max_flux         : `float`, optional
            Maximum plot range on the Y axis
            Default is ``None``.
    """
    #   Defining plot range
    if min_flux is None:
        min_flux = min(flux)
        min_flux = max(0, min_flux)
    if max_flux is None:
        max_flux = max(flux)

    flux_offset = (max_flux - min_flux) * 0.01
    # x_offset = (max(wave_length) - min(wave_length)) * 0.01

    plot_minimum_y = min_flux - flux_offset
    plot_maximum_y = max_flux + flux_offset

    #   Setting plot positions for ident lines
    plot_height = plot_maximum_y - plot_minimum_y
    plot_middle_y = (plot_minimum_y + plot_maximum_y) / 2.0
    plot_upper_y = plot_minimum_y + 0.90 * plot_height
    plot_lower_y = plot_minimum_y + 0.10 * plot_height
    plot_upper_y_cut_1 = plot_minimum_y + 0.80 * plot_height
    plot_lower_y_cut_1 = plot_minimum_y + 0.20 * plot_height
    plot_upper_y_cut_2 = plot_minimum_y + 0.78 * plot_height
    plot_lower_y_cut_2 = plot_minimum_y + 0.22 * plot_height

    #   Interpolate on data to find point for ident
    flux_interpolation_fit = interpolate.interp1d(wave_length, flux)

    #   Open ident file
    try:
        lines = open(line_file, "r")
    except RuntimeError as e:
        print(
            f"{Bcolors.FAIL}   Line file not found. Check variable "
            f"'lineFile'. Specified was {line_file}. {Bcolors.ENDC}"
        )
        raise e

    #   Plot idents to figure
    for line in lines:
        line_list = line.split()

        if len(line_list) == 1:
            print(
                f"{Bcolors.WARNING}   [WARNING] Broken identification found "
                f"as '{line}', must consist of [wavelength(s) + name]. I will "
                f"skip this one.{Bcolors.ENDC}"
            )
            continue
        try:
            float(line_list[0])
        except ValueError:
            print(
                f"{Bcolors.WARNING}   [WARNING] Broken identification found "
                f"as '{line}', first entry not a number. I will skip this "
                f"one.{Bcolors.ENDC}"
            )
            continue

        #   Single ident
        if len(line_list) == 2:
            ident_line = line_list

            #   Only plot if in range
            if min(wave_length) <= float(ident_line[0]) <= max(wave_length):
                #   Plot ident point in upper or lower half of figure
                if flux_interpolation_fit(ident_line[0]) >= plot_middle_y:
                    plt.plot(
                        [float(ident_line[0]), float(ident_line[0])],
                        [
                            flux_interpolation_fit(float(ident_line[0])),
                            plot_lower_y_cut_2
                        ],
                        color='r',
                        linestyle='-',
                    )
                    plt.text(
                        float(ident_line[0]),
                        plot_lower_y_cut_2,
                        ' ' + ident_line[1] + ' ',
                        rotation=90,
                        ha='center',
                        va='top',
                        fontdict=font,
                    )
                else:
                    plt.plot(
                        [float(ident_line[0]), float(ident_line[0])],
                        [
                            plot_upper_y_cut_2,
                            flux_interpolation_fit(float(ident_line[0]))
                        ],
                        color='r',
                        linestyle='-',
                    )
                    plt.text(
                        float(ident_line[0]),
                        plot_upper_y_cut_2,
                        ' ' + ident_line[1] + ' ',
                        rotation=90,
                        ha='center',
                        va='bottom',
                        fontdict=font,
                    )

        #   Multi ident
        if len(line_list) > 2:
            wave_length_line_elements = []
            flux_line_elements = []
            for wave_length_line_element in line_list[:-1]:
                wave_length_line_elements.append(
                    float(wave_length_line_element)
                )
            wave_length_line_center = (sum(wave_length_line_elements) /
                                       float(len(wave_length_line_elements))
                                       )
            ident_name = str(line_list[-1:])
            if (max(wave_length_line_elements) <= max(wave_length) and
                    min(wave_length_line_elements) >= min(wave_length)):
                for wave_length_line_element in line_list[:-1]:
                    flux_line_elements.append(
                        flux_interpolation_fit(float(wave_length_line_element))
                    )
                flux_center = (sum(flux_line_elements) /
                               float(len(wave_length_line_elements))
                               )

                if flux_center <= plot_middle_y:
                    plt.plot(
                        [wave_length_line_center, wave_length_line_center],
                        [plot_upper_y, plot_upper_y_cut_1],
                        color='r',
                        linestyle='-',
                        linewidth=1.5,
                    )
                    plt.text(
                        wave_length_line_center,
                        plot_upper_y,
                        ' ' + ident_name[2:-2] + ' ',
                        rotation=90,
                        ha='center',
                        va='bottom',
                        fontdict=font,
                    )
                    for element in wave_length_line_elements:
                        plt.plot(
                            [element, element],
                            [
                                flux_interpolation_fit(element), 
                                plot_upper_y_cut_2
                            ],
                            color='r',
                            linestyle='-',
                            linewidth=1.0,
                        )
                        plt.plot(
                            [wave_length_line_center, element],
                            [plot_upper_y_cut_1, plot_upper_y_cut_2],
                            color='r',
                            linestyle='-',
                            linewidth=1.0,
                        )

                if flux_center > plot_middle_y:
                    plt.plot(
                        [
                            wave_length_line_center, 
                            wave_length_line_center
                        ],
                        [plot_lower_y, plot_lower_y_cut_1],
                        color='r',
                        linestyle='-',
                        linewidth=1.5,
                    )
                    plt.text(
                        wave_length_line_center,
                        plot_lower_y,
                        ' ' + ident_name[2:-2] + ' ',
                        rotation=90,
                        ha='center',
                        va='top',
                        fontdict=font,
                    )
                    for element in wave_length_line_elements:
                        plt.plot(
                            [element, element],
                            [
                                flux_interpolation_fit(element), 
                                plot_lower_y_cut_2
                            ],
                            color='r',
                            linestyle='-',
                            linewidth=1.0,
                        )
                        plt.plot(
                            [wave_length_line_center, element],
                            [plot_lower_y_cut_1, plot_lower_y_cut_2],
                            color='r',
                            linestyle='-',
                            linewidth=1.0,
                        )
    lines.close()


def add_idents_fabian(lines_dict, x_plotting_limits, current_subplot):
    """
        Add idents to the plot

        Parameters
        ----------
        lines_dict                   : `dictionary`
            Line information: key=line identifier, value[0]=wavelength,
                                                   value[1]=alignment parameter

        x_plotting_limits            : `tuple`
            Limits for the plot in X direction

        current_subplot              : `matplotlib.pyplot.subplots`
            Plot to which the idents should be added.
    """
    for line_identifier, line_locations in lines_dict.items():
        line_wave_lengths = [location[0] for location in line_locations]
        #   Restrict to line within plot range
        mask = np.logical_and(
            line_wave_lengths > x_plotting_limits[0],
            line_wave_lengths < x_plotting_limits[1]
        )
        if sum(mask) != 0:
            for location in line_locations:
                #   Align parameter
                align_parameter = location[1]
                #   Wave length
                line_wave_length = location[0]

                if not x_plotting_limits[0] < line_wave_length < x_plotting_limits[1]:
                    continue

                #   Plot identifier
                x_axis_transform = current_subplot.get_xaxis_transform()
                current_subplot.annotate(
                    line_identifier,
                    xy=(line_wave_length, 1.05),
                    xycoords=x_axis_transform,
                    ha=align_parameter,
                )
                current_subplot.axvline(
                    line_wave_length,
                    color="lightgrey",
                    linestyle="--",
                    zorder=1,
                )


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

    #   Define figure
    figure = plt.figure(figsize=(10, 5))

    #   Set plot range
    flux_offset = (max(flux_merged) - min(flux_merged)) * 0.02
    plt.ylim([min(flux_merged) - flux_offset, max(flux_merged) + flux_offset])
    wave_length_offset = (max(wave_length_merged) - min(wave_length_merged)) * 0.02
    plt.xlim([
        min(wave_length_merged) - wave_length_offset,
        max(wave_length_merged) + wave_length_offset
    ])

    #   Set title and label etc.
    plt.suptitle(
        f"{object_name.replace('_', ' ')} (orders merged by {merge_type})"
    )
    plt.xlabel(r'Wavelength $\lambda\,[\AA]$')
    if normalize:
        plt.ylabel('Normalized flux')

        #   Set plot range
        min_flux = np.max([np.min(flux_merged) * 0.94, 0])
        max_flux = np.min([np.max(flux_merged) * 1.06, 2])
        plt.ylim([min_flux, max_flux])
    else:
        plt.ylabel('Relative flux')
        min_flux = np.max([np.min(flux_merged) * 0.94, 0])
        max_flux = np.max(flux_merged) * 1.06
        plt.ylim([min_flux, max_flux])

    plt.tick_params(top=True, right=True, which='both', direction='in')
    plt.minorticks_on()

    #   Plot spectrum
    plt.plot(wave_length_merged, flux_merged, 'b-', linewidth=0.5)

    #   Save spectrum as PDF file
    print(
        f'      Create spectrum plot{Bcolors.OKBLUE} output/'
        f'spectrum_total_{merge_type}-merged_{object_name}.pdf {Bcolors.ENDC}'
    )
    os.makedirs("output", exist_ok=True)
    pp = PdfPages(
        f'output/spectrum_total_{merge_type}-merged_{object_name}.pdf'
    )

    pp.savefig(figure, dpi=300, transparent=True)
    pp.close()
    plt.clf()
    plt.close()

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
MAX_LINES_SAME_WINDOW = 2
LABEL_WINDOW = 4.

#   Ions that were not requested are suggested if they are found with at
#   least ``ion_detection_threshold``, but never below
#   ``MIN_SIGNIFICANCE_SUGGESTION``: about 55 species are tested without
#   any prior knowledge, and tests with shifted line lists gave about
#   10-17 false suggestions per spectrum at 2 sigma, 2-6 at 3 sigma, up to
#   2 at 4 sigma and practically none at 5 sigma. Only species commonly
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
                  & outside_balmer_lines(line_wave_lengths))
        if claimed_wave_lengths.size:
            distance = np.min(np.abs(
                line_wave_lengths[:, np.newaxis]
                - claimed_wave_lengths[np.newaxis, :]
            ), axis=1)
            usable &= distance > CLAIM_DISTANCE
        line_wave_lengths = line_wave_lengths[usable]

        _, excess, scatter = line_excess(
            line_wave_lengths, wave_length, depths[depth_index],
        )
        valid = np.isfinite(excess) & np.isfinite(scatter)
        selected = independent_lines(line_wave_lengths[valid], N_LINES_ION_TEST)
        excess = excess[valid][selected]
        scatter = scatter[valid][selected]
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
    reference = outside_balmer[
        independent_lines(line_wave_lengths[outside_balmer], max(n_reference, 3))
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
                             ion_detection_threshold=5.):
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
        print(f"      {ion:<8}: {message}{Bcolors.ENDC}")
    if rejected:
        print(
            "      Ions not found are only marked if "
            "'ion_detection_threshold' is lowered (or use 'manual_lines')."
        )

    #   Suggest further ions that are clearly present
    suggestions = suggest_ions(
        line_data, ion_list, wave_length_array, depths, claimed,
        max(ion_detection_threshold, MIN_SIGNIFICANCE_SUGGESTION),
    )
    if suggestions:
        print(
            f"{Bcolors.OKBLUE}   Further ions found in the spectrum (not "
            f"requested): "
            + ", ".join(f"{ion} ({value:.1f} sigma)"
                        for ion, value in suggestions.items())
            + f"{Bcolors.ENDC}"
        )

    #   Set horizontal alignment of the label: point away from the closest
    #   neighbouring label
    selected.sort(key=lambda label: label["wave"])
    line_dict = {}
    for index, label in enumerate(selected):
        distance_left = (label["wave"] - selected[index - 1]["wave"]
                         if index > 0 else np.inf)
        distance_right = (selected[index + 1]["wave"] - label["wave"]
                          if index < len(selected) - 1 else np.inf)
        if min(distance_left, distance_right) > 10.:
            alignment = "center"
        elif distance_right < distance_left:
            alignment = "right"
        else:
            alignment = "left"

        identifier = "/".join(label["ions"])
        line_dict.setdefault(identifier, []).append(
            [label["wave"], alignment]
        )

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


def plot_panels(wave_length_merged, flux_merged, object_name, normalize,
                line_file, panel_wave_length_range, merge_type=''):
    """
        Plot merged data in individual panels and create PDFs

        Parameters
        ----------
        wave_length_merged             : `numpy.ndarray`
            Wavelength data

        flux_merged             : `numpy.ndarray`
            Flux data

        object_name                : `string`
            Name of the object

        normalize               : `boolean`
            If `True`, it is assumed that the flux is normalized.

        line_file               : `string`
            Path to the file with the line identifications

        panel_wave_length_range        : `float` or `integer`
            Wavelength range for the individual panels

        merge_type              : `string`, optional
            String characterizing the merging procedure. It will be part of
             the filename.
            Default is ``''``.
    """
    print(
        f"      Plot individual panels:{Bcolors.OKBLUE} {object_name}"
        f"{Bcolors.ENDC}"
    )

    #   All panels go into one multi-page PDF file
    file_path = f"output/spectrum_panels_{merge_type}-merged_{object_name}.pdf"
    pdf_file = PdfPages(file_path)

    n_wave_length_steps = len(wave_length_merged)
    i = 1
    start_wave_length_range = 0
    for j in range(0, n_wave_length_steps):
        if (wave_length_merged[j] >= wave_length_merged[0] + panel_wave_length_range * i
                or j + 1 == n_wave_length_steps):

            #   Set wave and flux range
            wave_length_range = wave_length_merged[start_wave_length_range:j]
            flux_range = flux_merged[start_wave_length_range:j]

            #   Define figure and set labels etc.
            plt.figure(figsize=(12, 6))
            plt.suptitle(
                f"{object_name.replace('_', ' ')} ({int(wave_length_range[0])}"
                fr" - {int(wave_length_range[-1])}$\,\AA$, orders merged by {merge_type})"
            )
            plt.xlabel(r'Wavelength $\lambda\,[\AA]$')
            if normalize:
                plt.ylabel('Normalized flux')

                #   Set plot range
                min_flux = np.max([np.min(flux_range) * 0.94, 0])
                max_flux = np.min([np.max(flux_range) * 1.06, 2])
                plt.ylim([min_flux, max_flux])
            else:
                plt.ylabel('Relative flux')
                min_flux = np.max([np.min(flux_range) * 0.94, 0])
                max_flux = np.max(flux_range) * 1.06
                plt.ylim([min_flux, max_flux])

            plt.tick_params(top=True, right=True, which='both', direction='in')
            plt.minorticks_on()

            #   Plot idents
            add_idents(
                wave_length_range, 
                flux_range, 
                line_file, 
                min_flux, 
                max_flux,
            )

            #   Plot spectrum
            plt.step(wave_length_range, flux_range, 'b-', linewidth=0.5)

            #   Save panel as page of the PDF file
            pdf_file.savefig(bbox_inches='tight')
            plt.close()

            #   Write data to CSV file
            print(
                f'      Write data to{Bcolors.OKBLUE} output/{object_name}_'
                f'{merge_type}-merged_spectrum_{i}.csv {Bcolors.ENDC}'
            )
            np.savetxt(
                f"output/{object_name}_{merge_type}-merged_spectrum_{i}.csv",
                np.transpose((wave_length_range, flux_range)),
                delimiter=",",
            )

            i += 1
            start_wave_length_range = copy.deepcopy(j)

    pdf_file.close()
    print(f"      Create{Bcolors.OKBLUE} {file_path} {Bcolors.ENDC}")


def plot_panels_fabian(wave_length, flux, object_name, normalize,
                       lines_to_mark, n_panels=21, merge_type='',
                       radial_velocity=0., continuum=None,
                       n_panels_per_page=5, barycentric_correction=None):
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

        radial_velocity         : `float`, optional
            Radial velocity

        continuum               : `numpy.ndarray`
            Flux data of the continuum

        n_panels_per_page       : `integer`, optional
            Number of panels on each page/plot.
            Default is ``5``.

        barycentric_correction  : `float` or `None`, optional
            Barycentric velocity correction that was applied in km/s.
            ``None`` if no correction was applied.
            Default is ``None``.
    """
    print(
        f"      Plot individual panels:{Bcolors.OKBLUE} {object_name}"
        f"{Bcolors.ENDC}"
    )

    #   All pages go into one multi-page PDF file
    file_path = f"output/spectrum_panels_{merge_type}-merged_{object_name}.pdf"
    pdf_file = PdfPages(file_path)

    #   Limit to a range which can be divided by ``n_panels``
    while len(flux) % n_panels != 0:
        wave_length = wave_length[:-1]
        flux = flux[:-1]
        if continuum is not None:
            continuum = continuum[:-1]

    #   Split data into ``n_panels`` ranges
    wave_split = np.split(wave_length, n_panels)
    flux_split = np.split(flux, n_panels)
    if continuum is not None:
        cont_split = np.split(continuum, n_panels)
    else:
        cont_split = [0 for _ in wave_split]

    #   Initialize plot
    figure, axes = plt.subplots(n_panels_per_page, 1, figsize=(8.2, 11.6))

    for i, [wave_length_element, flux_element, continuum_element] in (
            enumerate(zip(wave_split, flux_split, cont_split))):
        #   Axis index
        axis_index = i
        while axis_index >= 0:
            axis_index -= n_panels_per_page
        i += 1

        # plt.tick_params(top=True, right=True, which='both', direction='in')
        # plt.minorticks_on()

        #   Plot data
        axes[axis_index].step(
            wave_length_element,
            flux_element,
            color='#0066ff',
            zorder=5,
        )

        #   Plot continuum
        if continuum is not None:
            axes[axis_index].plot(
                wave_length_element,
                continuum_element,
                color='red',
                zorder=5,
            )

        #   Set ranges
        x_limit = (np.amin(wave_length_element), np.amax(wave_length_element))
        axes[axis_index].set_xlim(x_limit)
        if normalize:
            # min_flux = np.max([np.amin(flux_element) * 0.94, 0])
            min_flux = 0.
            max_flux = np.min([np.amax(flux_element) * 1.06, 2])
            axes[axis_index].set_ylim([min_flux, max_flux])
            axes[axis_index].set_ylabel('Normalized flux')
            axes[axis_index].legend(["Measured"], loc="lower right")
            axes[axis_index].axline(
                (x_limit[0], 1.0),
                xy2=(x_limit[1], 1.0),
                color="darkgrey",
                linestyle="-",
                linewidth=0.5,
                zorder=1,
            )
        else:
            min_flux = np.max([np.amin(flux_element) * 0.94, 0])
            max_flux = np.amax(flux_element) * 1.06
            axes[axis_index].set_ylim([min_flux, max_flux])
            axes[axis_index].set_ylabel('Relative flux')
            if continuum is not None:
                axes[axis_index].legend(
                    ["Measured", "Continuum"],
                    loc="lower right"
                )
            else:
                axes[axis_index].legend(["Measured"], loc="lower right")

        #   Set plot title, labels, etc.
        figure.suptitle(
            f"Spectrum of {object_name} ({merge_type}) - Page "
            f"[{math.ceil(i / n_panels_per_page)}/"
            f"{math.ceil(n_panels / n_panels_per_page)}]",
            fontsize=15,
        )

        axes[n_panels_per_page - 1].set_xlabel(r"$\lambda$ [Å]")

        if ((i - 1) % n_panels_per_page) == 0:
            velocity_text = (
                f"Corrected for radial velocity "
                fr"$v_{{\mathrm{{rad}}}}={round(radial_velocity, 2)}$ km/s"
            )
            if barycentric_correction is not None:
                velocity_text += (
                    f" and barycentric correction "
                    fr"$v_{{\mathrm{{bary}}}}={round(barycentric_correction, 2)}$"
                    f" km/s"
                )
            axes[axis_index].annotate(
                velocity_text,
                xy=(axes[axis_index].get_xlim()[0], 1.125),
                xycoords=axes[axis_index].get_xaxis_transform(),
                ha="left",
                fontsize=10,
            )

        #   Plot line identifier
        add_idents_fabian(lines_to_mark, x_limit, axes[axis_index])

        #   Save plot
        if i % n_panels_per_page == 0 or i == n_panels:
            figure.tight_layout()
            pdf_file.savefig(figure)
            plt.close(figure)
            figure, axes = plt.subplots(
                n_panels_per_page,
                1,
                figsize=(8.2, 11.6),
            )

            # #   Write data to CSV file
            # print(
            # '         Write data to{} output/{}_{}-merged_spectrum'
            # '_{}.csv {}'.format(
            # bcolors.OKBLUE,
            # objectname,
            # mtype,
            # i,
            # bcolors.ENDC,
            # )
            # )
            # np.savetxt(
            # f"output/{objectname}_{mtype}-merged_spectrum_{i}.csv",
            # np.transpose((wave_range, flux_range)),
            # delimiter=",",
            # )
    plt.close(figure)
    pdf_file.close()
    print(f"      Create{Bcolors.OKBLUE} {file_path} {Bcolors.ENDC}")


############################################################################
#                                  Main                                    #
############################################################################

if __name__ == '__main__':
    ###
    #   Prepare stuff
    #
    #  Sanitize object name
    object_name = object_name.replace(' ', '_')

    #  Create output directory
    os.makedirs("output", exist_ok=True)

    ########################################################################
    #                         MIDAS merged spectrum                        #
    ########################################################################
    print(
        f"{Bcolors.BOLD}Processing spectrum merged by MIDAS{Bcolors.ENDC}"
    )

    ###
    #   Load spectra
    #
    #   Select FIT or fit
    file_with_merged_spectrum = check_file_name(file_with_merged_spectrum)

    #   Open fits file and read the data section and header section into a
    #   2-dimensional array
    print(f"{Bcolors.BOLD}   Read files ...{Bcolors.ENDC}")
    wave_merged, flux_merged = read_baches_merged(file_with_merged_spectrum)

    ###
    #   Normalize flux
    #
    if normalize:
        print(
            f"{Bcolors.BOLD}   Normalize merged MIDAS spectrum{Bcolors.ENDC}"
        )
        if norm_version == 'specutils_continuum':
            wave_merged, flux_merged = normalize_spectrum_interval(
                wave_merged,
                flux_merged,
                median_window,
                porder,
            )
            wave_merged = wave_merged.value
            flux_merged = flux_merged.value
            continuum = None
        elif norm_version == 'median_max_window':
            wave_merged = wave_merged.value
            flux_merged = flux_merged.value
            flux_merged, continuum = normalize_spectrum_fabian(
                wave_merged,
                flux_merged,
                object_name=object_name,
                **balmer_lines_to_skip(balmer_wing_width),
            )
        else:
            print(
                f"{Bcolors.FAIL}   Normalize method not known. Check variable:"
                f" 'norm_version'. Skipping normalization!{Bcolors.ENDC}"
            )
            continuum = None
    else:
        wave_merged = wave_merged.value
        flux_merged = flux_merged.value
        continuum = None

    ###
    #   Correct for radial velocity -> 1) calculate barycentric velocity
    #                                     correction
    #                                  2) add radial velocity
    #
    velocity_correction = radial_velocity
    bvc = None
    if correct_bary:
        try:
            bvc = bary_correction(file_with_merged_spectrum)
            print(
                f"{Bcolors.BOLD}   Barycentric velocity correction: "
                f"{bvc:.2f} km/s{Bcolors.ENDC}"
            )
        except (KeyError, ValueError, RuntimeError) as error:
            print(
                f"{Bcolors.WARNING}   Barycentric velocity correction could "
                f"not be determined ({error}). Assume 0 km/s.{Bcolors.ENDC}"
            )
            bvc = 0.
        velocity_correction = radial_velocity - bvc

    wave_merged = correct_for_radial_velocity(
        wave_merged,
        flux_merged,
        velocity_correction,
        object_name,
        # plot=True,
        merge_type='MIDAS',
    )

    ###
    #   Plot merged data in one plot
    #
    print(f"{Bcolors.BOLD}   Plot spectra{Bcolors.ENDC}")
    plot_merged(
        wave_merged,
        flux_merged,
        object_name,
        normalize,
        merge_type='MIDAS',
    )

    ###
    #   Plot merged data in individual panels
    #
    if panel_version == 'old':
        plot_panels(
            wave_merged,
            flux_merged,
            object_name,
            normalize,
            line_file,
            panel_wave_range,
            merge_type='MIDAS',
        )
    elif panel_version == 'default':
        #   Generate ident lines
        lines = generate_lines_from_file(
            wave_merged,
            flux_merged,
            ions,
            line_file=line_file,
            percentage_line_flux_must_be_below_continuum=percentage_line_flux_must_be_below_continuum,
            ion_detection_threshold=ion_detection_threshold,
        )

        plot_panels_fabian(
            wave_merged,
            flux_merged,
            object_name,
            normalize,
            merge_line_dicts(lines, manual_lines),
            n_panels=n_panels,
            merge_type='MIDAS',
            radial_velocity=radial_velocity,
            continuum=continuum,
            n_panels_per_page=n_panels_per_page,
            barycentric_correction=bvc,
        )
    else:
        print(
            f"{Bcolors.FAIL}   Version for panel version not known. Check "
            f"variable: 'panel_version'. Skipping panel plot!{Bcolors.ENDC}"
        )

    ########################################################################
    #                           Individual orders                          #
    ########################################################################
    if individual_orders:
        print(f"{Bcolors.BOLD}Processing individual orders{Bcolors.ENDC}")

        ###
        #   Load spectra
        #
        #   Select FIT or fit
        file_with_orders = check_file_name(file_with_orders)

        #   Open fits file and read the data and header section
        print(f"{Bcolors.BOLD}   Read files ...{Bcolors.ENDC}.")
        wave_list, flux_list = read_baches(file_with_orders)

        if normalize and norm_individual:
            ###
            #   Normalize individual orders and merge afterwards
            #
            print(
                f"{Bcolors.BOLD}   Normalize individual "
                f"orders...{Bcolors.ENDC}"
            )

            orders = []
            for i, wave in enumerate(wave_list):
                orders.append(
                    Spectrum1D(spectral_axis=wave, flux=flux_list[i])
                )

            #   Normalize & merge spectra
            merged_wave, merged_flux = normalize_and_merge_spectra(
                orders,
                median_window=median_window,
                normalization_order=porder,
            )
        else:
            ###
            #   Merge orders
            #
            if debug_plot:
                #   Prepare plot
                fig = plt.figure(figsize=(18, 9))
                plt.xlabel(r'Wavelength $\lambda\,[\AA]$')
                plt.ylabel('Relative flux')
                plt.grid(visible=True, axis='y')

            #   Process each order
            merged_wave, merged_flux = merge_spectra(
                wave_list,
                flux_list,
                trim_value_start_order=trim_value_start_order,
                debug_plot=debug_plot,
            )

            if debug_plot:
                #   Plot merged spectrum
                plt.step(merged_wave, merged_flux, ls='--')

                plt.show()
                plt.close()

        ###
        #   Normalize merged spectrum
        #
        if normalize and not norm_individual:
            print(
                f"{Bcolors.BOLD}   Normalize merged spectrum{Bcolors.ENDC}"
            )
            if norm_version == 'specutils_continuum':
                merged_wave, merged_flux = normalize_spectrum_interval(
                    merged_wave,
                    merged_flux,
                    median_window,
                    porder,
                )
                merged_wave = merged_wave.value
                merged_flux = merged_flux.value
                continuum = None
            elif norm_version == 'median_max_window':
                merged_wave = merged_wave.value
                merged_flux = merged_flux.value
                merged_flux, continuum = normalize_spectrum_fabian(
                    merged_wave,
                    merged_flux,
                    object_name=object_name,
                    **balmer_lines_to_skip(balmer_wing_width),
                )
            else:
                print(
                    f"{Bcolors.FAIL}   Normalize method not known. "
                    f"Check variable: 'norm_version'. Skipping "
                    f"normalization!{Bcolors.ENDC}"
                )
        else:
            merged_wave = merged_wave.value
            merged_flux = merged_flux.value
            continuum = None

        ###
        #   Correct for radial velocity
        #
        merged_wave = correct_for_radial_velocity(
            merged_wave,
            merged_flux,
            velocity_correction,
            object_name,
            # plot=True,
            merge_type='PYTHON',
        )

        ###
        #   Plot merged data in one plot
        #
        print(f"{Bcolors.BOLD}   Plot spectra{Bcolors.ENDC}")
        plot_merged(
            merged_wave,
            merged_flux,
            object_name,
            normalize,
            merge_type='PYTHON',
        )

        ###
        #   Plot merged data in individual panels
        #
        if panel_version == 'old':
            plot_panels(
                merged_wave,
                merged_flux,
                object_name,
                normalize,
                line_file,
                panel_wave_range,
                merge_type='PYTHON',
            )
        elif panel_version == 'default':
            #   Generate ident lines
            lines = generate_lines_from_file(
                merged_wave,
                merged_flux,
                ions,
                line_file=line_file,
                percentage_line_flux_must_be_below_continuum=percentage_line_flux_must_be_below_continuum,
            ion_detection_threshold=ion_detection_threshold,
            )

            plot_panels_fabian(
                merged_wave,
                merged_flux,
                object_name,
                normalize,
                merge_line_dicts(lines, manual_lines),
                n_panels=n_panels,
                merge_type='PYTHON',
                radial_velocity=radial_velocity,
                continuum=continuum,
                n_panels_per_page=n_panels_per_page,
                barycentric_correction=bvc,
            )
        else:
            print(
                f"{Bcolors.FAIL}   Version for panel version not known. "
                f"Check variable: 'panel_version'. Skipping panel "
                f"plot!{Bcolors.ENDC}"
            )

    print(f'{Bcolors.OKGREEN}DONE{Bcolors.ENDC}')
