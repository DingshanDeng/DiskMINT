"""Logging setup for DiskMINT.

Every module logs to a child of the ``diskmint`` logger
(``logging.getLogger(__name__)``). By default a handler is attached that writes
the plain message to the *current* ``sys.stdout`` at level INFO, so the output
looks exactly like the ``print`` output of earlier versions.

Control it with the standard ``logging`` API or the helpers below::

    import diskmint
    diskmint.set_log_level('WARNING')       # only warnings and errors
    diskmint.log_to_file('model_run.log')   # also keep a copy in a file
    diskmint.remove_default_handler()       # use your own handlers instead
"""

import logging
import sys

LOGGER_NAME = 'diskmint'


class _StdoutHandler(logging.StreamHandler):
    """StreamHandler that always writes to the current ``sys.stdout``.

    Looking up ``sys.stdout`` at emit time keeps redirection
    (``contextlib.redirect_stdout``, pytest capture, notebooks) working the
    same way it did for ``print``.
    """

    def __init__(self):
        super().__init__(stream=sys.stdout)

    @property
    def stream(self):
        return sys.stdout

    @stream.setter
    def stream(self, value):  # set by StreamHandler.__init__; ignored
        pass


def _setup_default_handler():
    """Attach the default stdout handler to the ``diskmint`` logger (once)."""
    logger = logging.getLogger(LOGGER_NAME)
    if not any(getattr(h, '_diskmint_default', False) for h in logger.handlers):
        handler = _StdoutHandler()
        handler.setFormatter(logging.Formatter('%(message)s'))
        handler._diskmint_default = True
        logger.addHandler(handler)
    if logger.level == logging.NOTSET:
        logger.setLevel(logging.INFO)
    # the default handler already prints; don't print again via the root logger
    logger.propagate = False
    return logger


def set_log_level(level):
    """Set how much DiskMINT reports.

    Args:
        level: a ``logging`` level or its name, e.g. ``'DEBUG'``, ``'INFO'``
            (default), ``'WARNING'``, ``'ERROR'``.
    """
    if isinstance(level, str):
        level = level.upper()
    logging.getLogger(LOGGER_NAME).setLevel(level)


def log_to_file(path, level=None, mode='a'):
    """Also write DiskMINT messages to a file.

    Args:
        path: log file path.
        level: optional level for this file only (default: the logger's level).
        mode: file mode, ``'a'`` (append, default) or ``'w'``.
    Returns:
        the ``logging.FileHandler`` that was added (pass it to
        ``logging.getLogger('diskmint').removeHandler`` to stop).
    """
    handler = logging.FileHandler(path, mode=mode)
    handler.setFormatter(logging.Formatter('%(asctime)s %(levelname)s %(name)s: %(message)s'))
    if level is not None:
        handler.setLevel(level.upper() if isinstance(level, str) else level)
    logging.getLogger(LOGGER_NAME).addHandler(handler)
    return handler


def remove_default_handler():
    """Remove the default stdout handler and let messages propagate to the root logger."""
    logger = logging.getLogger(LOGGER_NAME)
    for h in list(logger.handlers):
        if getattr(h, '_diskmint_default', False):
            logger.removeHandler(h)
    logger.propagate = True
