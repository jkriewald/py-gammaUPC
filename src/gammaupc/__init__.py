from .core import GammaUPC, BeamConfig, list_supported_beams

try:
    from importlib.metadata import version

    __version__ = version("gammaupc")
except Exception:
    __version__ = "unknown"

__all__ = ["GammaUPC", "BeamConfig", "list_supported_beams", "__version__"]
