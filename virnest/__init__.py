"""VirNest and VirNest-MG: hierarchical viral OTUs from protein-sharing networks."""

from importlib.metadata import PackageNotFoundError, version as _version

try:
    __version__ = _version("virnest")
except PackageNotFoundError:  # running from a source tree that was never installed
    __version__ = "0+unknown"

__all__ = ["__version__"]
