"""Compatibility shim. The package is now ``ihubiome`` (IHUbiome)."""

from ihubiome import __version__ as __version__


def __getattr__(name: str):
    import ihubiome

    return getattr(ihubiome, name)
