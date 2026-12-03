"""PCB Leaching: TURBOMOLE/COSMOtherm screening of deep eutectic solvents for PCB metal leaching."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("pcb-leaching")
except PackageNotFoundError:  # running from a source tree without installation
    __version__ = "0+unknown"

__all__ = ["__version__"]
