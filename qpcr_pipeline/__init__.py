"""Unified qPCR analysis pipeline package."""

import importlib.metadata

try:
    from qpcr_pipeline._version import __version__
except ImportError:
    try:
        __version__ = importlib.metadata.version("qpcr-analysis-pipeline")
    except importlib.metadata.PackageNotFoundError:
        __version__ = "0.0.0.dev0"
