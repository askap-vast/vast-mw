import numpy as np
from astropy import units as u, constants as c
from astropy.table import Table, Column
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy.coordinates import solar_system_ephemeris, EarthLocation
from astropy.coordinates import get_body_barycentric, get_body
from astroquery.gaia import Gaia
from astroquery.simbad import Simbad
from astroquery.casda import Casda
from astroquery.vizier import Vizier
import pyvo as vo
import psrqpy
from loguru import logger as log
import sys
from typing import Dict, List
import requests
import urllib
import warnings
import argparse

logformat = "<level>{level: <8}</level>: <level>{message}</level>"
log.add(sys.stderr, format=logformat, level="WARNING")

# Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"
Gaia.MAIN_GAIA_TABLE = "gaiadr4.gaia_source"
_scraper_url = "https://pulsar.cgca-hub.org/api"
# use the mirror server as the CDS one seems to be down
# _simbad_url = "https://simbad.u-strasbg.fr/simbad/sim-id"
_simbad_url = "https://simbad.cfa.harvard.edu/simbad/sim-id"
_gaia_url = "https://gaia.ari.uni-heidelberg.de/singlesource.html"
_vizier_url = "https://vizier.cds.unistra.fr/viz-bin/VizieR-5"
# use the mirror server as the CDS one seems to be down
cSimbad = Simbad(simbad_server="simbad.harvard.edu")
cSimbad.add_votable_fields("pmra", "pmdec")


services = {
    "Gaia": ["check_gaia", "gaia_url"],
    "Simbad": ["check_simbad", "simbad_url"],
    "Pulsar Survey Scraper": ["check_pulsarscraper", None],
    "ATNF Pulsar Catalog": ["check_atnf", None],
    "Planets": ["check_planets", None],
    "TGSS": ["check_tgss", "vizier_url"],
    "FIRST": ["check_first", "vizier_url"],
    "NVSS": ["check_nvss", "vizier_url"],
    "Million Quasar": ["check_milliquas", "vizier_url"],
    "WISEAGN": ["check_wiseagn", "vizier_url"],
    "Large Quasar Astrometric Catalog": ["check_lqac", "vizier_url"],
    "SDSS Quasar": ["check_sdssqso", "vizier_url"],
    "VLASS": ["check_vlass", "vizier_url"],
}


def table_to_dict(table: Table) -> Dict:
    """Convert an astropy Table to a dictionary of lists
    Parameters
    ----------
    table : Table
        Astropy Table to convert
    Returns
    -------
    dict
        Dictionary of lists
    """
    out = {}
    for row in table:
        # Select first column as key
        key_column = table.colnames[0]
        key = row[key_column]
        # Create a dict of all columns except the key column and replace obs_coords with coords
        row_dict = {
            ("coords" if col == "obs_coords" else col): row[col]
            for col in table.colnames
            if col != key_column
        }
        out[key] = row_dict
    return out


# Function to parse output and create a ds9 region file
def create_regfile(results, radius, filename):
    """Function to create a ds9 region file from the results of a catalog check.
    Parameters
    ----------
    results : dict
        Dictionary of results from a catalog check function
    radius : int
        Radius of circle to draw in arcsceconds
        filename : Name of the output file (without .reg extension)
    Returns
    -------
    None
    Writes a ds9 region file named after the catalog check function
    """
    if isinstance(results, Table):
        temp_results = table_to_dict(results)
    results = temp_results if isinstance(results, Table) else results
    keys = list(results.keys())
    # Open a file to write the ds9 region data
    with open(filename + ".reg", "w") as f:
        f.write("# Region file format: DS9 version 4.1\n")
        f.write(
            'global color=green dashlist=8 3 width=1 font="helvetica 10 normal roman" select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1\n'
        )
        f.write("fk5\n")
        for k in keys:
            c = results[k]["coords"]
            f.write(
                f'circle({c.ra.to(u.deg).value},{c.dec.to(u.deg).value},{radius}") # text="{k}"\n'
            )
    f.close()


def format_radec_decimal(coord: SkyCoord) -> str:
    """Return coordinates as 'ddd.ddd, ddd.ddd'

    Parameters
    ----------
    coord: SkyCoord

    Returns
    -------
    str
    """
    return f"{coord.icrs.ra.to_string(decimal=True,precision=3)}d, {coord.icrs.dec.to_string(decimal=True, alwayssign=True, precision=3)}d"


def format_radec(coord: SkyCoord) -> str:
    """Return coordinates as 'HHhMMmSS.SSs DDdMMmSS.Ss'

    Parameters
    ----------
    coord: SkyCoord

    Returns
    -------
    str
    """
    sra = coord.icrs.ra.to_string(u.hour, decimal=False, sep="hms", precision=2)
    sdec = coord.icrs.dec.to_string(
        u.degree, decimal=False, sep="dms", precision=1, pad=True, alwayssign=True
    )
    return f"{sra}, {sdec}"


def format_name(coord: SkyCoord, prefix: str = "VAST") -> str:
    """Return coordinates as 'VAST JHHMM.M+DDMM'

    Parameters
    ----------
    coord: SkyCoord
    prefix: str, optional
        Name for output

    Returns
    -------
    str
    """
    hms = coord.ra.hms
    return f"{prefix} J{int(hms[0]):02d}{int(hms[1]):02d}.{int(10*hms[2]/60)}{coord.dec.to_string(u.deg,alwayssign=True,sep='',fields=2,pad=True)}"


def _parse_input(
    args: argparse.Namespace, require_time: bool = False
) -> [List[SkyCoord], List[str]]:
    """Parse input arguments

    Parameters
    ----------
    args : argparse.Namespace
    require_time: bool, optional
        Whether or not a time must be specified

    Returns
    -------
    sources : list of SkyCoord objects
    names : list of str objects (or None if not specified)

    """
    if require_time and args.time is None:
        log.error("Must supply observation time")
        return None, None
    if args.xml is not None:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=u.UnitsWarning)
            data = Table.read(args.xml)
        if args.key != "all":
            data = data[data["src"] == args.key]
        sources = SkyCoord(
            data["ra_deg"] * u.deg, data["dec_deg"] * u.deg, obstime=data["scan_start"]
        )
        names = data["src"]
        log.debug(f"Found {len(sources)} sources in '{args.xml}'")
    else:
        t = None
        if args.coord is not None:
            ra, dec = args.coord.split(",")
        elif args.ra is not None and args.dec is not None:
            ra, dec = args.ra, args.dec

        ra_units = "hour" if any(x in ra for x in [" ", ":", "h"]) else "deg"
        dec_units = "deg"
        if hasattr(args, "time"):
            time_format = "iso" if "-" in args.time else "decimalyear"
            if time_format == "decimalyear":
                args.time = float(args.time)
                if args.time > 50000:
                    time_format = "mjd"
            try:
                t = Time(args.time, format=time_format)
            except ValueError:
                log.error(
                    f"Cannot parse input time '{args.time}' with input format '{time_format}'"
                )
                return None, None
            log.debug(f"Input time is '{t.iso}'")
        try:
            source = SkyCoord(ra, dec, unit=(ra_units, dec_units), obstime=t)
        except:
            log.error(
                f"Cannot parse input coordinates '{ra}, {dec}' with input units '{ra_units}, {dec_units}'"
            )
            sys.exit(1)
        sources = [source]
        names = [None]
    return sources, names


def check_gaia(
    source: SkyCoord, t: Time = None, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against Gaia, correcting for proper motion
    https://www.cosmos.esa.int/web/gaia/dr3-papers
    https://ui.adsabs.harvard.edu/abs/2023A%26A...674A...1G/abstract
    Gaia Collaboration et al. 2023, A&A, 674, 1

    Parameters
    ----------
    source : SkyCoord
    t : Time, optional
        Will override ``source.obstime`` is supplied, or if ``source.obstime`` is not supplied
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of Gaia identifier and angular separation
    """
    if t is None:
        if source.obstime is None:
            log.error(
                "Must supply either SkyCoord with obstime or separate time for coordinate check"
            )
            return {}
        t = source.obstime
    q = Gaia.cone_search(coordinate=source, radius=radius)
    r = q.get_results()
    results = {}
    if len(r) > 0:
        designation = "DESIGNATION" if "DESIGNATION" in r.colnames else "designation"
    for i in range(len(r)):
        gaia_source = SkyCoord(
            r[i]["ra"] * u.deg,
            r[i]["dec"] * u.deg,
            pm_ra_cosdec=r[i]["pmra"] * u.mas / u.yr,
            pm_dec=r[i]["pmdec"] * u.mas / u.yr,
            distance=(
                (r[i]["parallax"] * u.mas).to(u.kpc, equivalencies=u.parallax())
                if r[i]["parallax"] > 0
                else 1 * u.kpc
            ),
            obstime=Time(r[0]["ref_epoch"], format="decimalyear"),
        )
        results[r[i][designation]] = {
            "coords": gaia_source,
            "separation": gaia_source.apply_space_motion(t).separation(source).arcsec
            * u.arcsec,
        }
    return results


def check_pulsarscraper(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against the Pulsar survey scraper
    https://pulsar.cgca-hub.org
    https://ui.adsabs.harvard.edu/abs/2022ascl.soft10001K/abstract
    Kaplan 2022, ASCL, 2210.001


    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of pulsar identifier and angular separation
    """
    response = requests.get(
        _scraper_url,
        params={
            "type": "search",
            "ra": source.ra.deg,
            "dec": source.dec.deg,
            "radius": radius.to_value(u.deg),
        },
    )
    if not response.ok:
        log.error(
            f"Unable to query pulsarsurveyscraper: received code={response.status_code} ({response.reason})"
        )
        return {}
    out = {}
    data = response.json()
    for k in data:
        if k.startswith("search") or k.startswith("nmatches"):
            continue
        entry = data[k]
        ra = entry["ra"]["value"] * u.deg
        dec = entry["dec"]["value"] * u.deg
        pulsar_coord = SkyCoord(ra, dec, frame="icrs")
        sep = pulsar_coord.separation(source).to(u.arcsec)
        out[f"{k}[{data[k]['survey']['value']}]"] = {
            "coords": pulsar_coord,
            "separation": sep,
        }
    return out


def gaia_url(name: str) -> str:
    """Return the single-source Gaia URL for an object

    Parameters
    ----------
    name : str

    Returns
    -------
    str

    """
    if " " in name:
        name = name.split()[-1]
    return f"{_gaia_url}#{urllib.parse.urlencode({'gaiadr3_id': name})}"


def simbad_url(name: str) -> str:
    """Return the single-source Simbad URL for an object

    Parameters
    ----------
    name : str

    Returns
    -------
    str

    """
    return f"{_simbad_url}?{urllib.parse.urlencode({'Ident': name, 'submit': 'SIMBAD search','NbIdent': 1})}"


def vizier_url(catalog: str, idname: str, sourcename: str) -> str:
    return f"{_vizier_url}?{urllib.parse.urlencode({'-source': catalog, idname: sourcename})}"


def check_simbad(
    source: SkyCoord, t: Time = None, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against Simbad, correcting for proper motion
    https://ui.adsabs.harvard.edu/abs/2000A%26AS..143....9W/abstract
    Wenger et al. 2000, A&AS, 143, 9

    Parameters
    ----------
    source : SkyCoord
    t : Time, optional
        Will override ``source.obstime`` is supplied, or if ``source.obstime`` is not supplied
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of Simbad identifier and angular separation
    """
    if t is None:
        if source.obstime is None:
            log.error(
                "Must supply either SkyCoord with obstime or separate time for coordinate check"
            )
            return {}
        t = source.obstime
    # do the query at the requested time although that doesn't seem to work
    # but still need to update positions to get real separations
    # r = cSimbad.query_criteria(
    #     f"region(CIRCLE, ICRS, J{t.jyear}, {t.jyear}, {source.ra.deg} {source.dec.deg},{radius.to_value(u.arcmin)})"
    # )
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        r = cSimbad.query_region(source, radius=radius)
    if r is None:
        return {}
    ra_col, dec_col, pmra_col, pmdec_col = "RA", "DEC", "PMRA", "PMDEC"
    if "RA" not in r.colnames:
        ra_col, dec_col, pmra_col, pmdec_col = "ra", "dec", "pmra", "pmdec"
    if "MAIN_ID" not in r.colnames:
        ind = "main_id"
    else:
        ind = "MAIN_ID"
    results = {}
    for i in range(len(r)):
        # simbad gives positions in epoch 2000
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            simbad_source = SkyCoord(
                r[i][ra_col],
                r[i][dec_col],
                unit=("hour", "deg"),
                pm_ra_cosdec=r[i][pmra_col] * u.mas / u.yr,
                pm_dec=r[i][pmdec_col] * u.mas / u.yr,
                obstime=Time(2000, format="decimalyear"),
            )
            results[r[i][ind]] = {
                "coords": simbad_source,
                "separation": simbad_source.apply_space_motion(t)
                .separation(source)
                .arcsec
                * u.arcsec,
            }
    return results


def check_atnf(
    source: SkyCoord, t: Time = None, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against ATNF pulsar catalog, correcting for proper motion
    https://www.atnf.csiro.au/research/pulsar/psrcat/
    https://psrqpy.readthedocs.io/en/latest/
    https://ui.adsabs.harvard.edu/abs/2018JOSS....3..538P/abstract
    https://ui.adsabs.harvard.edu/abs/2005AJ....129.1993M/abstract
    Pitkin 2018, JOSS, 3, 538
    Manchester et al. 2005, AJ, 129, 1993

    Parameters
    ----------
    source : SkyCoord
    t : Time, optional
        Will override ``source.obstime`` is supplied, or if ``source.obstime`` is not supplied
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of Pulsar identifier and angular separation
    """
    if t is None:
        if source.obstime is None:
            log.error(
                "Must supply either SkyCoord with obstime or separate time for coordinate check"
            )
            return {}
        t = source.obstime
    r = psrqpy.QueryATNF(
        params=["JNAME", "RAJD", "DECJD", "POSEPOCH", "PMRA", "PMDEC"],
        circular_boundary=[
            source.ra.to_string(u.hour, decimal=False, sep="hms", precision=2),
            source.dec.to_string(
                u.degree,
                decimal=False,
                sep="dms",
                precision=1,
                pad=True,
                alwayssign=True,
            ),
            radius.to_value(u.deg),
        ],
    )
    if r is None or len(r) == 0:
        return {}
    results = {}
    for i in range(len(r)):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            atnf_source = SkyCoord(
                r.table[i]["RAJD"] * u.deg,
                r.table[i]["DECJD"] * u.deg,
                pm_ra_cosdec=r.table[i]["PMRA"] * u.mas / u.yr,
                pm_dec=r.table[i]["PMDEC"] * u.mas / u.yr,
                obstime=Time(r.table[i]["POSEPOCH"], format="mjd"),
            )
            results[r.table[i]["JNAME"]] = {
                "coords": atnf_source,
                "separation": atnf_source.apply_space_motion(t)
                .separation(source)
                .arcsec
                * u.arcsec,
            }
    return results


def check_casda(
    source: SkyCoord,
    radius: u.Quantity = 15 * u.arcsec,
    tstart: Time = None,
    tstop: Time = None,
    vastonly: bool = False,
    allcolumns: bool = False,
) -> Table:
    """Check a source against public ASKAP observations on CASDA

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search
    tstart : Time, optional
        Will only return observations >= this time if supplied
    tstop : Time, optional
        Will only return observations <= this time if supplied
    vastonly : bool, optional
        Will only return VAST observations if True
    allcolumns : bool, optional
        Will only return a subset of columns unless this is True

    Returns
    -------
    Table
        Table of matching observations
    """
    result = Casda.query_region(source, radius=radius)
    # try to filter to get only a single Stokes I entry per observation
    filter = (
        (result["dataproduct_type"] == "cube")
        & (result["pol_states"] == "/I/")
        & (result["facility_name"] == "ASKAP")
        & (result["dataproduct_subtype"] == "cont.restored.t0")
        & (
            (np.array(["conv" in x["filename"] for x in result]))
            | (np.array(["restored.fcor" in x["filename"] for x in result]))
        )
    )
    if vastonly:
        filter = filter & (result["obs_collection"] == "VAST")
    filtered_result = result[filter]
    freq = (result[filter]["em_max"].data.data * u.m).to(
        u.MHz, equivalencies=u.spectral()
    )
    filtered_result.add_column(Column(freq, name="Frequency"))
    filtered_result.add_column(
        Column(Time(filtered_result["t_min"], format="mjd").iso, name="start")
    )
    ras = filtered_result["s_ra"]
    decs = filtered_result["s_dec"]
    obs_coords = SkyCoord(ras, decs, unit="deg")

    separations = obs_coords.separation(source).to(u.arcsec)

    filtered_result.add_column(Column(obs_coords, name="obs_coords"))
    filtered_result.add_column(Column(separations, name="separation"))
    filtered_result.sort("t_min")
    if (tstart is not None) and (len(filtered_result) > 0):
        filtered_result = filtered_result[filtered_result["start"] >= tstart]
    if (tstop is not None) and (len(filtered_result) > 0):
        filtered_result = filtered_result[filtered_result["start"] <= tstop]
    if allcolumns:
        return filtered_result
    else:
        return filtered_result[
            "obs_id",
            "t_min",
            "start",
            "t_exptime",
            "Frequency",
            "obs_collection",
            "obs_coords",
            "separation",
        ]


def check_vla(
    source: SkyCoord,
    radius: u.Quantity = None,
    tstart: Time = None,
    tstop: Time = None,
    allcolumns: bool = False,
    group: bool = False,
) -> Table:
    """Check a source against VLA archive

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search.  If None, will attempt to check against actual FOV.
    tstart : Time, optional
        Will only return observations >= this time if supplied
    tstop : Time, optional
        Will only return observations <= this time if supplied
    allcolumns : bool, optional
        Will only return a subset of columns unless this is True
    group : bool, optional
        Group together individual scans within a block

    Returns
    -------
    Table
        Table of matching observations
    """
    checkfov = False
    if radius is None:
        checkfov = True
        # use a pretty large radius to start
        radius = 1.5 * (0.2 * u.m / (25 * u.m)).to(
            u.degree, equivalencies=u.dimensionless_angles()
        )
    service = vo.dal.TAPService("https://data-query.nrao.edu/tap")
    query = (
        "SELECT * FROM tap_schema.obscore WHERE CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',"
        + str(source.ra.degree)
        + ","
        + str(source.dec.degree)
        + ","
        + str(radius.value)
        + "))=1 and (instrument_name='EVLA' OR instrument_name='VLA')"
    )
    result = service.search(query)
    output = result.to_table()
    wl = ((output["freq_max"] + output["freq_min"]) / 2 * u.Hz).to(
        u.m, equivalencies=u.spectral()
    )
    # compare to https://science.nrao.edu/facilities/vla/docs/manuals/oss/performance/fov
    hpbw = 1.2 * (wl / (25 * u.m)).to(u.arcmin, equivalencies=u.dimensionless_angles())
    obs_coords = SkyCoord(ra=output["s_ra"] * u.degree, dec=output["s_dec"] * u.degree)
    output.add_column(
        Column(obs_coords, name="coords"),
        Column(source.separation(obs_coords).to(u.arcmin), name="Separation"),
    )
    good = np.ones(len(output), dtype=bool)
    if checkfov:
        good = good & (source.separation(obs_coords) < hpbw / 2)
    if tstart is not None:
        good = good & (Time(output["t_min"], format="mjd") >= tstart)
    if tstop is not None:
        good = good & (Time(output["t_max"], format="mjd") <= tstop)
    if np.any(~good):
        output = output[good]
    output.sort("t_min")
    if group:
        unique_obs = set(
            [
                (x[0], x[1], x[2])
                for x in output["obs_publisher_did", "target_name", "freq_min"]
            ]
        )
        freq_max = np.zeros(len(unique_obs))
        freq_min = np.zeros(len(unique_obs))
        t_min = np.zeros(len(unique_obs))
        t_max = np.zeros(len(unique_obs))
        t_exptime = np.zeros(len(unique_obs))
        separation = np.zeros(len(unique_obs)) * u.arcmin
        configuration = []
        obs_publisher_did = []
        target_name = []
        project_code = []
        for i, obs in enumerate(unique_obs):
            obs_publisher_did.append(obs[0])
            target_name.append(obs[1])
            match = np.where(
                (output["obs_publisher_did"] == obs[0])
                & (output["target_name"] == obs[1])
                & (output["freq_min"] == obs[2])
            )[0]
            project_code.append(list(set(output[match]["project_code"]))[0])
            freq_max[i] = output[match]["freq_max"].max()
            freq_min[i] = output[match]["freq_min"].min()
            t_min[i] = output[match]["t_min"].min()
            t_max[i] = output[match]["t_max"].max()
            t_exptime[i] = output[match]["t_exptime"].sum()
            separation[i] = output[match]["Separation"].quantity.min()
            configuration.append(set(output[match]["configuration"]))
        grouped_output = Table(
            [
                Column(obs_coords, name="coords"),
                Column(project_code, name="project_code"),
                Column(obs_publisher_did, name="obs_publisher_did"),
                Column(target_name, name="target_name"),
                Column(separation, name="Separation"),
                Column(t_min, name="t_min"),
                Column(t_max, name="t_max"),
                Column(t_exptime, name="t_exptime"),
                Column(freq_min, name="freq_min"),
                Column(freq_max, name="freq_max"),
                Column(configuration, name="configuration"),
            ]
        )
        grouped_output.sort("t_min")
        return grouped_output
    if allcolumns:
        return output
    else:
        return output[
            "project_code",
            "coords",
            "obs_publisher_did",
            "target_name",
            "Separation",
            "t_min",
            "t_max",
            "t_exptime",
            "freq_min",
            "freq_max",
            "configuration",
        ]


def check_planets(
    source: SkyCoord,
    t: Time = None,
    radius: u.Quantity = 1 * u.arcmin,
    obs: str = "mwa",
) -> Dict[str, u.Quantity]:
    """Check a source against solar system planets, correcting for proper motion

    Parameters
    ----------
    source : SkyCoord
    t : Time, optional
        Will override ``source.obstime`` is supplied, or if ``source.obstime`` is not supplied
    radius : u.Quantity, optional
        Search radius for cone search
    obs : str, optional
        Observatory name

    Returns
    -------
    dict
        Pairs of planet name and angular separation
    """
    if t is None:
        if source.obstime is None:
            log.error(
                "Must supply either SkyCoord with obstime or separate time for coordinate check"
            )
            return {}
        t = source.obstime
    loc = EarthLocation.of_site(obs)
    results = {}
    with solar_system_ephemeris.set("builtin"):
        for planet_name in solar_system_ephemeris.bodies:
            planet = get_body(planet_name, t, loc)
            if planet.separation(source) < radius:
                results[planet_name] = {
                    "coords": planet,
                    "separation": planet.separation(source).to(u.arcsec),
                }

    return results


def check_tgss(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against the TGSS ADR1
    https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/598/A78
    https://ui.adsabs.harvard.edu/abs/2017A%26A...598A..78I/abstract
    Intema et al. 2017, A&A, 598, 78

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of TGSSADR1 identifier and angular separation
    """
    result = Vizier().query_region(source, radius=radius, catalog="J/A+A/598/A78")
    out = {}
    for r in result:
        names = r["TGSSADR"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"])
        for i in range(len(r)):
            out[names[i]] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
    return out


def check_first(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against FIRST
    https://cdsarc.cds.unistra.fr/viz-bin/cat/VIII/92
    https://ui.adsabs.harvard.edu/abs/2015ApJ...801...26H/abstract
    Helfand, White, and Becker 2015, ApJ, 801, 26

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of FIRST identifier and angular separation
    """
    result = Vizier().query_region(source, radius=radius, catalog="VIII/92/first14")
    out = {}
    for r in result:
        names = r["FIRST"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"], unit=("hour", "deg"))
        for i in range(len(r)):
            out[f"{names[i]}"] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
            # out[f"{names[i]}"] = matchpos[i].separation(source).to(u.arcsec)
    return out


def check_nvss(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against NVSS
    https://cdsarc.cds.unistra.fr/viz-bin/cat/VIII/65
    https://ui.adsabs.harvard.edu/abs/1998AJ....115.1693C
    Condon et al. 1998, AJ, 115, 1693

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of NVSS identifier and angular separation
    """
    result = Vizier().query_region(source, radius=radius, catalog="VIII/65/nvss")
    out = {}
    for r in result:
        names = r["NVSS"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"], unit=("hour", "deg"))
        for i in range(len(r)):
            out[names[i]] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
    return out


def check_milliquas(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against Million Quasar catalog
    https://cdsarc.cds.unistra.fr/viz-bin/cat/VII/280
    https://ui.adsabs.harvard.edu/abs/2015PASA...32...10F/abstract
    Flesch 2015, PASA, 32, 10

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of Milliquas identifier and angular separation
    """
    result = Vizier().query_region(source, radius=radius, catalog="VII/294/catalog")
    out = {}
    for r in result:
        names = r["Name"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"], unit=("hour", "deg"))
        for i in range(len(r)):
            out[names[i]] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
    return out


def check_wiseagn(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against WISE AGN catalog (75% confidence)
    https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/234/23
    https://ui.adsabs.harvard.edu/abs/2018ApJS..234...23A/abstract
    Assef et al. 2018, ApJS, 234, 23

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of WISE AGN identifier and angular separation
    """
    result = Vizier().query_region(
        source, radius=radius, catalog=["J/ApJS/234/23/c75cat"]
    )
    out = {}
    for r in result:
        names = r["WISEA"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"], unit=("hour", "deg"))
        for i in range(len(r)):
            out[names[i]] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
    return out


def check_lqac(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against Large Quasar Astrometric catalog
    https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/624/A145
    https://ui.adsabs.harvard.edu/abs/2019A%26A...624A.145S/abstract
    Souchay et al. 2019, A&A, 624, 145

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of LQAC identifier and angular separation
    """
    result = Vizier().query_region(
        source, radius=radius, catalog=["J/A+A/624/A145/lqac5"]
    )
    out = {}
    for r in result:
        names = r["LQAC"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"], unit=("hour", "deg"))
        for i in range(len(r)):
            out[names[i]] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
    return out


def check_sdssqso(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against SDSS QSO catalog from DR16
    https://cdsarc.cds.unistra.fr/viz-bin/cat/VII/289
    https://ui.adsabs.harvard.edu/abs/2020ApJS..250....8L
    Lyke et al. 2020, ApJS, 250, 8

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of SDSS QSO identifier and angular separation
    """
    result = Vizier().query_region(source, radius=radius, catalog=["VII/289/dr16q"])
    out = {}
    for r in result:
        names = r["SDSS"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"], unit=("hour", "deg"))
        for i in range(len(r)):
            out[names[i]] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
    return out


def check_vlass(
    source: SkyCoord, radius: u.Quantity = 15 * u.arcsec
) -> Dict[str, u.Quantity]:
    """Check a source against VLASS QL epoch 1
    https://vizier.cds.unistra.fr/viz-bin/Cat?J/ApJS/255/30
    https://ui.adsabs.harvard.edu/abs/2021ApJS..255...30G/abstract
    Gordon et al. 2021, ApJS, 255, 30

    Parameters
    ----------
    source : SkyCoord
    radius : u.Quantity, optional
        Search radius for cone search

    Returns
    -------
    dict
        Pairs of VLASS identifier and angular separation
    """
    result = Vizier().query_region(source, radius=radius, catalog="J/ApJS/255/30/comp")
    out = {}
    for r in result:
        names = r["CompName"]
        matchpos = SkyCoord(r["RAJ2000"], r["DEJ2000"], unit=("hour", "deg"))
        for i in range(len(r)):
            out[names[i]] = {
                "coords": matchpos[i],
                "separation": matchpos[i].separation(source).to(u.arcsec),
            }
    return out
