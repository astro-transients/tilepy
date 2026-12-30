import logging
import sys

from .version import __version__

__all__ = ["__version__"]


class _DefaultHandler(logging.StreamHandler):
    """
    Writes the messages of tilepy to the standard error stream as long as the
    application has not set up logging itself.

    Scripts and notebooks see the messages without any set-up. In an
    application that has handlers on the root logger, these receive the
    messages and this handler stays silent, so nothing is written twice.
    """

    def __init__(self):
        logging.Handler.__init__(self)

    @property
    def stream(self):
        return sys.stderr

    def emit(self, record):
        if not logging.getLogger().handlers:
            super().emit(record)


# The modules of tilepy log to children of this logger and set neither
# handlers nor levels. To see less: logging.getLogger("tilepy").setLevel(...)
_logger = logging.getLogger(__name__)
_logger.addHandler(_DefaultHandler())
if _logger.level == logging.NOTSET:
    _logger.setLevel(logging.INFO)
