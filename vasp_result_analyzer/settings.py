"""Shared access to the one settings.json beside this package.

Every dialog keeps its own top-level key in that single file, so a save must
merge into what is already on disk instead of replacing it — otherwise closing
one dialog discards every other dialog's settings.

The path is always passed in rather than derived from this module's __file__:
the dialog tests redirect their own module's __file__ at a temp dir to keep the
suite from writing into the package source tree, and that seam only works if
the path still comes from the caller.
"""

import json
import logging
import os

from .utils import save_json_atomic


def _read(path):
    """(mapping, readable): the settings, and False when the file exists but could not be opened."""
    if not os.path.exists(path):
        return {}, True
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    except OSError as e:
        logging.warning("Could not read settings from %s: %s", path, e)
        return {}, False
    except ValueError as e:
        logging.warning("Could not read settings from %s: %s", path, e)
        return {}, True
    if not isinstance(data, dict):
        logging.warning("Settings file %s is not a JSON object; ignoring it", path)
        return {}, True
    return data, True


def load_all(path):
    """Return the whole settings mapping, or {} if it is missing or unusable."""
    return _read(path)[0]


def load_section(path, key, default=None):
    """Return the mapping stored under *key*, or *default* ({} if unset)."""
    section = load_all(path).get(key)
    if not isinstance(section, dict):
        return {} if default is None else default
    return section


def save_section(path, key, values):
    """Merge *values* into the section *key*, preserving its other keys and the other sections.

    Returns True on success. Failures are logged rather than raised: settings
    are never important enough to take down the closeEvent that saves them.
    A file that exists but cannot be opened is left alone, so a transient
    lock does not wipe every other dialog's settings.
    """
    data, readable = _read(path)
    if not readable:
        logging.warning("Not saving %s settings: %s could not be read", key, path)
        return False
    section = data.get(key)
    merged = dict(section) if isinstance(section, dict) else {}
    merged.update(values)
    data[key] = merged
    try:
        save_json_atomic(path, data)
        return True
    except (OSError, TypeError, ValueError) as e:
        logging.warning("Could not save %s settings to %s: %s", key, path, e)
        return False
