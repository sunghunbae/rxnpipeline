"""Tests for rxnpipeline.setup_logging (0.4.0)."""

import logging

import rxnpipeline


def _remove_handlers():
    """Remove all handlers from the rxnpipeline logger for a clean test."""
    pkg_logger = logging.getLogger("rxnpipeline")
    for h in list(pkg_logger.handlers):
        pkg_logger.removeHandler(h)


def test_setup_logging_adds_handler():
    _remove_handlers()
    try:
        rxnpipeline.setup_logging()
        pkg_logger = logging.getLogger("rxnpipeline")
        assert len(pkg_logger.handlers) == 1
        assert isinstance(pkg_logger.handlers[0], logging.StreamHandler)
        assert pkg_logger.level == logging.INFO
    finally:
        _remove_handlers()


def test_setup_logging_idempotent():
    """Calling setup_logging twice does not add a second handler."""
    _remove_handlers()
    try:
        rxnpipeline.setup_logging()
        rxnpipeline.setup_logging()
        pkg_logger = logging.getLogger("rxnpipeline")
        assert len(pkg_logger.handlers) == 1
    finally:
        _remove_handlers()


def test_setup_logging_format_includes_asctime_and_funcname():
    _remove_handlers()
    try:
        rxnpipeline.setup_logging()
        handler = logging.getLogger("rxnpipeline").handlers[0]
        fmt = handler.formatter._fmt
        assert "%(asctime)s" in fmt
        assert "%(funcName)s" in fmt
        assert "%(name)s" in fmt
        assert "%(levelname)s" in fmt
    finally:
        _remove_handlers()


def test_setup_logging_datefmt():
    _remove_handlers()
    try:
        rxnpipeline.setup_logging()
        handler = logging.getLogger("rxnpipeline").handlers[0]
        assert handler.formatter.datefmt == "%Y-%m-%d %H:%M:%S"
    finally:
        _remove_handlers()


def test_setup_logging_custom_level():
    _remove_handlers()
    try:
        rxnpipeline.setup_logging(level=logging.DEBUG)
        pkg_logger = logging.getLogger("rxnpipeline")
        assert pkg_logger.level == logging.DEBUG
    finally:
        _remove_handlers()
