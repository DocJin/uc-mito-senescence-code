"""Minimal import stub for Meeko workflows that do not use CIF templates."""


def __getattr__(name):
    raise RuntimeError(
        "gemmi functionality was requested, but the optional gemmi build "
        "is unavailable for this Python version"
    )
