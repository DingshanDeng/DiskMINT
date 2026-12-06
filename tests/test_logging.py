"""DiskMINT messages go through the 'diskmint' logger (plan step 1.4).

By default they appear on stdout exactly like the old print output; the level
and destination can be changed with diskmint.set_log_level / log_to_file.
"""

import contextlib
import io
import logging

import pytest

import diskmint
import diskmint.disk_density  # noqa: F401  (module loggers exist after import)


@pytest.fixture
def module_logger():
    """A diskmint module logger; restores the package level afterwards."""
    parent = logging.getLogger("diskmint")
    old_level = parent.level
    yield logging.getLogger("diskmint.disk_density")
    parent.setLevel(old_level)


def _captured(fn):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        fn()
    return buf.getvalue()


def test_default_output_is_plain_message_on_stdout(module_logger):
    out = _captured(lambda: module_logger.info("hello %s", "disk"))
    assert out == "hello disk\n"


def test_warnings_also_plain(module_logger):
    out = _captured(lambda: module_logger.warning("[DiskMINT Warning] x"))
    assert out == "[DiskMINT Warning] x\n"


def test_set_log_level_hides_info(module_logger):
    diskmint.set_log_level("WARNING")
    out = _captured(lambda: (module_logger.info("quiet"), module_logger.warning("loud")))
    assert out == "loud\n"


def test_log_to_file(module_logger, tmp_path):
    path = tmp_path / "run.log"
    handler = diskmint.log_to_file(str(path))
    try:
        _captured(lambda: module_logger.info("to file"))
    finally:
        logging.getLogger("diskmint").removeHandler(handler)
        handler.close()
    assert "to file" in path.read_text()


def test_default_handler_added_once():
    import importlib
    importlib.reload(diskmint)
    defaults = [h for h in logging.getLogger("diskmint").handlers
                if getattr(h, "_diskmint_default", False)]
    assert len(defaults) == 1
