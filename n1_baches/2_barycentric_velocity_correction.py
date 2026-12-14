#! /usr/bin/python3

"""
    Barycentric velocity correction for an observation: the velocity of the
    observer (rotation of the Earth and its motion around the barycenter of
    the solar system) in the direction of the object.
"""

############################################################################
#             Configuration: modify the file in this section               #
############################################################################

###
#   Object coordinates (ICRS, e.g. from SIMBAD)
#
#   Right ascension: hours, minutes, seconds, e.g. "05h 55m 10.3s"
right_ascension: str = "?h ?m ?s"

#   Declination: degrees, arc minutes, arc seconds, e.g. "+07d 24m 25s"
declination: str = "+?d ?m ?s"


###
#   Time of the observation (middle of the observation, an accuracy of a
#   few minutes is sufficient)
#
#   Format: "YYYY-MM-DD HH:MM:SS" or "YYYY-MM-DD HH:MM"
#   Be careful to enter the correct day if the observation was made after
#   midnight!
observation_date: str = "????-??-?? ??:??:??"

#   Time zone of ``observation_date``:
#       "Europe/Berlin": local time in Potsdam (daylight saving time is
#                        taken into account automatically)
#       "UTC":           e.g. the time from the FITS header (DATE-OBS)
#       or the offset from UTC in hours, e.g. 1 (CET) or 2 (CEST)
time_zone: str | float = "Europe/Berlin"


###
#   Observatory (default: OST in Potsdam-Golm)
#
#   Latitude [degrees], north is positive
observatory_latitude: float = 52.409184

#   Longitude [degrees], east is positive
observatory_longitude: float = 12.973185

#   Height above mean sea level [m]
observatory_height: float = 39.


############################################################################
#                               Libraries                                  #
############################################################################

import warnings
from datetime import UTC, datetime, timedelta, timezone
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
from astropy.time import Time

############################################################################
#                           Auxiliary functions                            #
############################################################################

class Bcolors:
    """Color codes for the terminal output"""
    HEADER = "\033[95m"
    OKBLUE = "\033[94m"
    OKGREEN = "\033[92m"
    WARNING = "\033[93m"
    FAIL = "\033[91m"
    ENDC = "\033[0m"
    BOLD = "\033[1m"
    UNDERLINE = "\033[4m"


def fail(message):
    """Stop the script with an error message"""
    raise SystemExit(f"{Bcolors.FAIL}[ERROR] {message}{Bcolors.ENDC}")


def warn(message):
    """Print a warning"""
    print(f"{Bcolors.WARNING}[WARNING] {message}{Bcolors.ENDC}")


def check_parameters_entered():
    """Stop if parameters still contain the placeholder ``?``"""
    missing = [
        name for name, value in [
            ("right_ascension", right_ascension),
            ("declination", declination),
            ("observation_date", observation_date),
            ("time_zone", time_zone),
            ("observatory_latitude", observatory_latitude),
            ("observatory_longitude", observatory_longitude),
            ("observatory_height", observatory_height),
        ]
        if "?" in str(value)
    ]
    if missing:
        fail(
            "Replace the question marks in the configuration section: "
            + ", ".join(missing)
        )


def observation_time_utc(date, zone):
    """
        Time of the observation in UTC

        Parameters
        ----------
        date                : `string`
            Date and time, ``YYYY-MM-DD HH:MM:SS`` or ``YYYY-MM-DD HH:MM``

        zone                : `string` or `float`
            Time zone: name (e.g. ``Europe/Berlin``, ``UTC``) or offset from
            UTC in hours

        Returns
        -------
        time                : `astropy.time.Time`
            Time of the observation (UTC)

        zone_name           : `string`
            Name of the time zone for the output, e.g. ``CET``
    """
    try:
        local_time = datetime.fromisoformat(date.strip())
    except ValueError:
        fail(
            f"The observation date '{date}' could not be read. Use the "
            f"format 'YYYY-MM-DD HH:MM:SS' or 'YYYY-MM-DD HH:MM'."
        )
    if local_time.tzinfo is not None:
        fail(
            f"Enter the observation date '{date}' without a time zone and "
            f"set the parameter time_zone instead."
        )

    #   Offset from UTC in hours (also as string, e.g. "+1")
    try:
        offset = float(zone)
    except (TypeError, ValueError):
        offset = None
    if offset is not None:
        tz_info = timezone(timedelta(hours=offset))
    else:
        try:
            tz_info = ZoneInfo(str(zone).strip())
        except (ZoneInfoNotFoundError, ValueError):
            fail(
                f"Unknown time zone '{zone}'. Use e.g. 'Europe/Berlin', "
                f"'UTC' or the offset from UTC in hours (1 for CET, 2 for "
                f"CEST)."
            )
    local_time = local_time.replace(tzinfo=tz_info)

    zone_name = {0.: "UTC", 1.: "CET", 2.: "CEST"}.get(offset, local_time.tzname())
    utc_time = local_time.astimezone(UTC).replace(tzinfo=None)
    return Time(utc_time, scale="utc"), zone_name


def observatory_location(latitude, longitude, height):
    """Location of the observatory as `astropy.coordinates.EarthLocation`"""
    try:
        return EarthLocation(
            lat=float(latitude) * u.deg,
            lon=float(longitude) * u.deg,
            height=float(height) * u.m,
        )
    except (TypeError, ValueError, u.UnitsError) as error:
        fail(
            f"The location of the observatory could not be read ({error}). "
            f"Enter the latitude and longitude in degrees and the height in "
            f"meters."
        )


def object_coordinates(ra, dec, time, location):
    """Coordinates of the object as `astropy.coordinates.SkyCoord`"""
    try:
        return SkyCoord(
            ra=ra,
            dec=dec,
            unit=(u.hourangle, u.deg),
            frame="icrs",
            obstime=time,
            location=location,
        )
    except (TypeError, ValueError, u.UnitsError) as error:
        fail(
            f"The coordinates could not be read ({error}). You entered:\n"
            f"    right ascension: {ra}\n"
            f"    declination:     {dec}\n"
            f"Use a format like '05h 55m 10.3s' for the right ascension and "
            f"'+07d 24m 25s' for the declination."
        )


def coordinates_text(coordinates):
    """Coordinates as text, e.g. ``05h55m10.3s +07d24m25.0s``"""
    #   astropy (via ``numpy.vectorize``) gives a harmless RuntimeWarning
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return coordinates.to_string("hmsdms", precision=1)


def altitudes(coordinates, time, location):
    """
        Altitudes of the object and the Sun at the time of the observation

        Returns
        -------
        altitude            : `astropy.coordinates.Latitude`
            Altitude of the object

        sun_altitude        : `astropy.coordinates.Latitude`
            Altitude of the Sun
    """
    frame = AltAz(obstime=time, location=location)
    return (
        coordinates.transform_to(frame).alt,
        get_sun(time).transform_to(frame).alt,
    )


def check_visibility(altitude, sun_altitude):
    """
        Warn if the object was below the horizon or the Sun above -12 degrees
        (typical errors: wrong day after midnight, wrong time zone, 12-hour
        time)
    """
    if altitude < 0. * u.deg:
        warn(
            f"The object was {-altitude.deg:.1f} deg below the horizon at "
            f"this time. Check the coordinates, the date (observation after "
            f"midnight?) and the time zone."
        )
    if sun_altitude > -12. * u.deg:
        warn(
            f"The Sun was {sun_altitude.deg:+.1f} deg above the horizon at "
            f"this time (night: below -12 deg). Check the date, the time "
            f"(24-hour format) and the time zone."
        )


############################################################################
#                               Main program                               #
############################################################################

if __name__ == "__main__":
    check_parameters_entered()

    obs_time, zone_name = observation_time_utc(observation_date, time_zone)
    obs_site = observatory_location(
        observatory_latitude, observatory_longitude, observatory_height,
    )
    obs_coordinates = object_coordinates(
        right_ascension, declination, obs_time, obs_site,
    )

    print(f"\n{Bcolors.BOLD}Parameters{Bcolors.ENDC}")
    print(
        f"   Time of the observation: {Bcolors.OKBLUE}"
        f"{observation_date.strip()} {zone_name}{Bcolors.ENDC} "
        f"= {obs_time.iso[:19]} UTC (JD {obs_time.jd:.4f})"
    )
    print(
        f"   Coordinates (ICRS):      {Bcolors.OKBLUE}"
        f"{coordinates_text(obs_coordinates)}{Bcolors.ENDC}"
    )
    print(
        f"   Constellation:           {Bcolors.OKBLUE}"
        f"{obs_coordinates.get_constellation()}{Bcolors.ENDC}"
    )

    altitude, sun_altitude = altitudes(obs_coordinates, obs_time, obs_site)
    print(
        f"   Altitude of the object:  {Bcolors.OKBLUE}{altitude.deg:.1f} deg"
        f"{Bcolors.ENDC}"
    )
    print(
        f"   Altitude of the Sun:     {Bcolors.OKBLUE}"
        f"{sun_altitude.deg:.1f} deg{Bcolors.ENDC}\n"
    )
    check_visibility(altitude, sun_altitude)

    bvc = obs_coordinates.radial_velocity_correction(
        kind="barycentric"
    ).to(u.km / u.s).value

    print("=" * 60)
    print(
        f"Barycentric velocity correction: v_bvc = {Bcolors.OKGREEN}"
        f"{bvc:+.2f} km/s{Bcolors.ENDC}"
    )
    print("=" * 60)
    print(
        "Radial velocity relative to the barycenter of the solar system\n"
        "(v_measured: velocity measured in the spectrum):\n"
        "   v_rad = v_measured + v_bvc\n"
    )
