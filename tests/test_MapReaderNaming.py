"""Name given to an event by the sky-map readers.

The name is the directory the schedules are written to. It comes from the
configuration when the user gives one, otherwise from what the map says about
its origin: the FITS headers and, for maps downloaded from GraceDB, the URL.
The maps are small synthetic files, nothing is downloaded.
"""

import importlib
import shutil
from types import SimpleNamespace

import healpy as hp
import numpy as np
import pytest
from astropy.io import fits

from tilepy.include.MapManagement.MapReader import (
    GaussianMapReader,
    HealpixMapReader,
    LocProbMapReader,
    create_map_reader,
)

# The package exports the class MapReader under the name of its module
map_reader_module = importlib.import_module("tilepy.include.MapManagement.MapReader")

GRACEDB_URL = (
    "https://gracedb.ligo.org/api/superevents/S240915b/files/bayestar.multiorder.fits,1"
)
GRACEDB_FLATTENED_URL = (
    "https://gracedb.ligo.org/api/superevents/S190728q/files/"
    "GW190728_064510_PublicationSamples_flattened.fits.gz,0"
)
GBM_URL = (
    "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2024/bn240612503/"
    "current/glg_healpix_all_bn240612503_v00.fit"
)

# Header cards of the HDU of the map (and of the primary HDU for Fermi-GBM),
# as found in the files distributed by each facility
LVK_CARDS = {"OBJECT": "G511905", "ORIGIN": "LIGO/Virgo/KAGRA"}
ICECUBE_CARDS = {
    "RUNID": 132707,
    "EVENTID": 69432983,
    "SENDER": "IceCube Collaboration",
}
GBM_PRIMARY_CARDS = {"TELESCOP": "GLAST", "INSTRUME": "GBM", "OBJECT": "GRB240612503"}
GBM_CARDS = {"OBJECT": "GRB240612503"}


def write_map(path, cards=None, primary_cards=None):
    """A flat HEALPix map of 12 pixels with the given header cards."""
    npix = hp.nside2npix(1)
    column = fits.Column(
        name="PROB", format="D", unit="pix-1", array=np.full(npix, 1.0 / npix)
    )
    table = fits.BinTableHDU.from_columns([column])
    table.header["PIXTYPE"] = "HEALPIX"
    table.header["ORDERING"] = "NESTED"
    table.header["COORDSYS"] = "C"
    table.header["NSIDE"] = 1
    table.header["INDXSCHM"] = "IMPLICIT"
    table.header.update(cards or {})
    primary = fits.PrimaryHDU()
    primary.header.update(primary_cards or {})
    fits.HDUList([primary, table]).writeto(path, overwrite=True)
    return str(path)


def make_obspar(skymap, event_name=None, **extra):
    return SimpleNamespace(
        skymap=skymap,
        event_name=event_name,
        mode=None,
        downloadMaxRetry=0,
        downloadWaitPeriodRetry=0,
        **extra,
    )


@pytest.fixture
def served_map(tmp_path, monkeypatch):
    """Make the readers "download" a local file instead of using the network."""
    work_dir = tmp_path / "work"
    work_dir.mkdir()
    monkeypatch.chdir(work_dir)
    requested = []

    def serve(source):
        def fake_urlretrieve(url, filename):
            requested.append(url)
            shutil.copy(source, filename)

        monkeypatch.setattr(map_reader_module, "urlretrieve", fake_urlretrieve)
        return requested

    return serve


def test_name_is_the_object_keyword(tmp_path):
    skymap = write_map(tmp_path / "map.fits", {"OBJECT": "SYNTH2D"})
    obspar = make_obspar(skymap)

    reader = HealpixMapReader(obspar)

    assert reader.getSourceName() == "SYNTH2D"
    assert reader.name_event == "SYNTH2D"
    # The name found in the map is also what the rest of the code sees
    assert obspar.event_name == "SYNTH2D"


def test_name_without_any_information_is_undefined(tmp_path):
    reader = HealpixMapReader(make_obspar(write_map(tmp_path / "map.fits")))

    assert reader.name_event == "undefined"


def test_name_given_by_the_user_is_kept(tmp_path):
    skymap = write_map(tmp_path / "map.fits", GBM_CARDS, GBM_PRIMARY_CARDS)
    obspar = make_obspar(skymap, event_name="MyEvent")

    reader = HealpixMapReader(obspar)

    assert reader.name_event == "MyEvent"
    assert obspar.event_name == "MyEvent"


def test_icecube_name_is_run_and_event_number(tmp_path):
    skymap = write_map(tmp_path / "Run132707_69432983_nside1024.fits", ICECUBE_CARDS)

    reader = HealpixMapReader(make_obspar(skymap))

    assert reader.name_event == "132707_69432983"


def test_icecube_name_replaces_the_object_keyword(tmp_path):
    cards = {"OBJECT": "IceCube-190730A", **ICECUBE_CARDS}
    skymap = write_map(tmp_path / "icecube.fits", cards)

    assert HealpixMapReader(make_obspar(skymap)).name_event == "132707_69432983"


def test_icecube_map_without_run_number_falls_back_to_object(tmp_path):
    cards = {"OBJECT": "IceCube-190730A", "SENDER": "IceCube Collaboration"}
    skymap = write_map(tmp_path / "icecube.fits", cards)

    assert HealpixMapReader(make_obspar(skymap)).name_event == "IceCube-190730A"


def test_gracedb_name_is_the_superevent_of_the_url(tmp_path, served_map):
    # OBJECT holds the identifier of the event (G...), the superevent the
    # alert is about is only in the URL
    requested = served_map(write_map(tmp_path / "source.fits", LVK_CARDS))
    obspar = make_obspar(GRACEDB_URL)

    reader = HealpixMapReader(obspar)

    assert requested == [GRACEDB_URL]
    assert reader.name_event == "S240915b"
    assert obspar.event_name == "S240915b"


@pytest.mark.parametrize(
    "url, expected",
    [
        (
            "https://gracedb.ligo.org/api/superevents/MS230522j/files/bayestar.fits.gz",
            "MS230522j",
        ),
        (GRACEDB_FLATTENED_URL, "S190728q"),
        # Not the GraceDB API: the name in the map is all there is
        ("https://dcc.ligo.org/public/0146/G1701985/001/bayestar.fits.gz", "G511905"),
        ("https://example.org/api/superevents/S240915b/files/map.fits", "G511905"),
    ],
)
def test_gracedb_name_depends_on_the_url(tmp_path, served_map, url, expected):
    served_map(write_map(tmp_path / "source.fits", LVK_CARDS))

    assert HealpixMapReader(make_obspar(url)).name_event == expected


def test_gracedb_url_is_not_used_for_maps_of_another_origin(tmp_path, served_map):
    served_map(write_map(tmp_path / "source.fits", {"OBJECT": "SYNTH2D"}))

    assert HealpixMapReader(make_obspar(GRACEDB_URL)).name_event == "SYNTH2D"


def test_local_lvk_map_keeps_the_object_keyword(tmp_path):
    skymap = write_map(tmp_path / "bayestar.multiorder.fits", LVK_CARDS)

    assert HealpixMapReader(make_obspar(skymap)).name_event == "G511905"


def test_fermi_gbm_name_is_the_burst_number(tmp_path):
    skymap = write_map(
        tmp_path / "glg_healpix_all_bn240612503_v00.fit", GBM_CARDS, GBM_PRIMARY_CARDS
    )

    assert HealpixMapReader(make_obspar(skymap)).name_event == "bn240612503"


def test_fermi_gbm_name_of_a_downloaded_map(tmp_path, served_map):
    served_map(write_map(tmp_path / "source.fit", GBM_CARDS, GBM_PRIMARY_CARDS))

    assert HealpixMapReader(make_obspar(GBM_URL)).name_event == "bn240612503"


def test_fermi_gbm_name_from_the_primary_header(tmp_path):
    # The burst name is in the primary header only
    skymap = write_map(tmp_path / "gbm.fit", None, GBM_PRIMARY_CARDS)

    assert HealpixMapReader(make_obspar(skymap)).name_event == "bn240612503"


def test_fermi_gbm_name_from_the_file_name(tmp_path):
    # No burst name in the headers: the name of the file has it
    skymap = write_map(
        tmp_path / "glg_healpix_all_bn240612503_v00.fit", None, {"TELESCOP": "GLAST"}
    )

    assert HealpixMapReader(make_obspar(skymap)).name_event == "bn240612503"


def test_fermi_gbm_map_without_a_burst_name_is_undefined(tmp_path):
    skymap = write_map(tmp_path / "gbm.fit", None, {"TELESCOP": "GLAST"})

    assert HealpixMapReader(make_obspar(skymap)).name_event == "undefined"


def test_factory_names_the_event(tmp_path):
    skymap = write_map(tmp_path / "icecube.fits", ICECUBE_CARDS)
    obspar = make_obspar(skymap)

    reader = create_map_reader(obspar)

    assert isinstance(reader, HealpixMapReader)
    assert reader.name_event == "132707_69432983"


def gaussian_obspar(**extra):
    return make_obspar(
        None, raSource=120.0, decSource=-30.0, sigmaSource=2.0, nside=16, **extra
    )


def test_gaussian_map_has_a_default_name():
    # The name is a directory name: it must be a string even if nothing is set
    assert GaussianMapReader(gaussian_obspar()).name_event == "gaussian_event"


def test_gaussian_map_keeps_the_name_given_by_the_user():
    reader = GaussianMapReader(gaussian_obspar(event_name="MyBurst"))

    assert reader.name_event == "MyBurst"


def write_locprob_image(path):
    image = fits.ImageHDU(np.ones((4, 4)))
    image.header["CTYPE1"] = "RA---TAN"
    image.header["CTYPE2"] = "DEC--TAN"
    image.header["CRPIX1"] = 2.5
    image.header["CRPIX2"] = 2.5
    image.header["CRVAL1"] = 120.0
    image.header["CRVAL2"] = -30.0
    image.header["CDELT1"] = -1.0
    image.header["CDELT2"] = 1.0
    fits.HDUList([fits.PrimaryHDU(), image]).writeto(path)
    return str(path)


def test_locprob_map_has_a_default_name(tmp_path):
    skymap = write_locprob_image(tmp_path / "glg_locprob_all_bn240612503_v00.fit")

    reader = LocProbMapReader(make_obspar(skymap, nside=8))

    assert reader.name_event == "locprob_event"


def test_locprob_map_keeps_the_name_given_by_the_user(tmp_path):
    skymap = write_locprob_image(tmp_path / "glg_locprob_all_bn240612503_v00.fit")

    reader = LocProbMapReader(make_obspar(skymap, event_name="MyBurst", nside=8))

    assert reader.name_event == "MyBurst"
