"""MRBuilder: build missing loops, tails and domains in protein structures.

    from mrbuilder import build
    result = build("6CT0", missing_model="template", jobs=16)
    print(result.model, result.rigid_bodies[0])
"""

__version__ = "0.1.0"
__all__ = ["build", "relax", "build_fibril", "build_core", "Config", "BuildResult", "__version__"]


def __getattr__(name):
    # loaded on first use: the command line sets the BLAS thread limits before
    # numpy is imported, and `import mrbuilder` stays fast
    if name in ("build", "relax", "BuildResult"):
        from . import api
        return getattr(api, name)
    if name in ("build_fibril", "build_core"):
        from . import fibril
        return getattr(fibril, name)
    if name == "Config":
        from .config import Config
        return Config
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(__all__)
