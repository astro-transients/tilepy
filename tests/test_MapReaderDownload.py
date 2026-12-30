"""Download of a sky map by the readers, with a fake server (no network)."""

import importlib
from pathlib import Path
from types import SimpleNamespace
from urllib.error import HTTPError, URLError

import pytest

from tilepy.include.MapManagement.MapReader import HealpixMapReader, MapReader

# The package exports the class MapReader under the name of its module
map_reader_module = importlib.import_module("tilepy.include.MapManagement.MapReader")

URL = "https://gracedb.ligo.org/api/superevents/S240915b/files/bayestar.fits.gz"
FILENAME = "bayestar.fits.gz"


class Reader(MapReader):
    """The download is in the base class, which cannot be instantiated."""

    def __init__(self, url=URL):
        self.url = url

    def getMap(self, mapType):
        raise NotImplementedError


def not_found(url):
    return HTTPError(url, 404, "Not Found", None, None)


class FakeServer:
    """
    Stands for ``urlretrieve``: plays one outcome per download attempt.

    An outcome is either the content of the file, or an exception; an
    exception can be preceded by the bytes received before the connection
    broke, as a tuple ``(bytes, exception)``.
    """

    def __init__(self, monkeypatch, outcomes):
        self.outcomes = list(outcomes)
        self.attempts = 0
        self.waits = []
        monkeypatch.setattr(map_reader_module, "urlretrieve", self.urlretrieve)
        monkeypatch.setattr(map_reader_module.time, "sleep", self.waits.append)

    def urlretrieve(self, url, filename):
        outcome = self.outcomes[self.attempts]
        self.attempts += 1
        if isinstance(outcome, tuple):
            received, outcome = outcome
            Path(filename).write_bytes(received)
        if isinstance(outcome, Exception):
            raise outcome
        Path(filename).write_bytes(outcome)


@pytest.fixture
def work_dir(tmp_path, monkeypatch):
    """The maps are downloaded to the working directory."""
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_download_returns_the_file(work_dir, monkeypatch):
    server = FakeServer(monkeypatch, [b"the map"])

    filename = Reader().downloadMap(download_max_nb_try=3, time_wait_retry=60)

    assert filename.endswith(FILENAME)
    assert (work_dir / filename).read_bytes() == b"the map"
    assert server.attempts == 1
    assert server.waits == []
    assert [path.name for path in work_dir.iterdir()] == [filename]


def test_download_retries_until_the_map_is_there(work_dir, monkeypatch):
    server = FakeServer(monkeypatch, [not_found(URL), not_found(URL), b"the map"])

    filename = Reader().downloadMap(download_max_nb_try=3, time_wait_retry=60)

    assert (work_dir / filename).read_bytes() == b"the map"
    assert server.attempts == 3
    assert server.waits == [60, 60]


def test_no_wait_after_the_last_attempt(work_dir, monkeypatch):
    server = FakeServer(monkeypatch, [not_found(URL)] * 3)

    with pytest.raises(OSError, match="S240915b/files/bayestar.fits.gz"):
        Reader().downloadMap(download_max_nb_try=3, time_wait_retry=60)

    assert server.attempts == 3
    # Waiting is for the next attempt: twice, not three times
    assert server.waits == [60, 60]


def test_single_attempt_does_not_wait(work_dir, monkeypatch):
    server = FakeServer(monkeypatch, [not_found(URL)])

    with pytest.raises(OSError):
        Reader().downloadMap(download_max_nb_try=1, time_wait_retry=60)

    assert server.attempts == 1
    assert server.waits == []


def test_failed_download_names_the_url_and_the_reason(work_dir, monkeypatch):
    FakeServer(monkeypatch, [not_found(URL)] * 2)

    with pytest.raises(OSError) as error:
        Reader().downloadMap(download_max_nb_try=2, time_wait_retry=0)

    message = str(error.value)
    assert URL in message
    assert "404" in message
    assert "2 attempt" in message
    assert isinstance(error.value.__cause__, HTTPError)
    assert not (work_dir / FILENAME).exists()


def test_connection_error_is_not_retried(work_dir, monkeypatch):
    # Only a map that is not on the server yet is worth waiting for
    server = FakeServer(monkeypatch, [URLError("Connection refused"), b"the map"])

    with pytest.raises(OSError, match="Connection refused") as error:
        Reader().downloadMap(download_max_nb_try=3, time_wait_retry=60)

    assert URL in str(error.value)
    assert server.attempts == 1
    assert server.waits == []


def test_interrupted_download_leaves_no_file(work_dir, monkeypatch):
    broken = (b"half of the m", URLError("Connection reset by peer"))
    FakeServer(monkeypatch, [broken])

    with pytest.raises(OSError, match="Connection reset"):
        Reader().downloadMap()

    assert list(work_dir.iterdir()) == []


def test_existing_file_is_used_when_the_download_fails(work_dir, monkeypatch, caplog):
    server = FakeServer(monkeypatch, [b"previous map", not_found(URL), not_found(URL)])
    previous = Reader().downloadMap()

    with caplog.at_level("WARNING"):
        filename = Reader().downloadMap(download_max_nb_try=2, time_wait_retry=60)

    assert filename == previous
    assert (work_dir / filename).read_bytes() == b"previous map"
    assert server.waits == [60]
    # The user is told that the map was not downloaded
    assert "earlier download" in caplog.text
    assert "404" in caplog.text


def test_existing_file_survives_an_interrupted_download(work_dir, monkeypatch):
    broken = (b"half of the m", URLError("Connection reset by peer"))
    FakeServer(monkeypatch, [b"previous map", broken])
    previous = Reader().downloadMap()

    filename = Reader().downloadMap(download_max_nb_try=2, time_wait_retry=60)

    assert filename == previous
    assert (work_dir / filename).read_bytes() == b"previous map"
    assert [path.name for path in work_dir.iterdir()] == [filename]


def test_existing_file_is_replaced_by_the_download(work_dir, monkeypatch):
    FakeServer(monkeypatch, [b"previous map", b"the map"])
    previous = Reader().downloadMap()

    filename = Reader().downloadMap()

    assert filename == previous
    assert (work_dir / filename).read_bytes() == b"the map"


def test_file_of_another_event_is_never_used(work_dir, monkeypatch):
    # Both maps are called bayestar.fits.gz on the server
    FakeServer(monkeypatch, [b"other event", not_found(URL)])
    other = Reader(URL.replace("S240915b", "S-other")).downloadMap()

    with pytest.raises(OSError, match="S240915b"):
        Reader().downloadMap()

    assert [path.name for path in work_dir.iterdir()] == [other]
    # Nor a file that only has the name of the map
    (work_dir / FILENAME).write_bytes(b"left by something else")
    FakeServer(monkeypatch, [not_found(URL)])
    with pytest.raises(OSError):
        Reader().downloadMap()


def test_distinct_events_with_same_basename(work_dir, monkeypatch):
    FakeServer(monkeypatch, [b"first", b"second", b"updated"])
    first = Reader().downloadMap()
    second = Reader(URL.replace("S240915b", "S-other")).downloadMap()
    assert Reader().downloadMap() == first
    assert (work_dir / first).read_bytes() == b"updated"
    assert (work_dir / second).read_bytes() == b"second"


def test_png_url_of_fermi_gbm_is_downloaded_as_fits(work_dir, monkeypatch):
    requested = []

    def urlretrieve(url, filename):
        requested.append(url)
        Path(filename).write_bytes(b"the map")

    monkeypatch.setattr(map_reader_module, "urlretrieve", urlretrieve)
    reader = Reader("https://example.org/quicklook/glg_locplot_all_bn240612503.png")

    reader.downloadMap()

    assert requested == [
        "https://example.org/quicklook/glg_locplot_all_bn240612503.fit"
    ]


def test_reader_reports_the_url_that_could_not_be_downloaded(work_dir, monkeypatch):
    server = FakeServer(monkeypatch, [not_found(URL)] * 3)
    obspar = SimpleNamespace(
        skymap=URL,
        event_name=None,
        mode=None,
        downloadMaxRetry=2,
        downloadWaitPeriodRetry=20,
    )

    with pytest.raises(OSError, match="S240915b/files/bayestar.fits.gz"):
        HealpixMapReader(obspar)

    assert server.attempts == 3
    assert server.waits == [20, 20]
