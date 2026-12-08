"""PyECSFinder's error types. The CLI reports these as one-line messages (exit 2)."""


class PyEcsfinderError(Exception):
    """Base for every error the package raises on purpose."""


class ConfigError(PyEcsfinderError, ValueError):
    """Invalid run parameters."""


class InputError(PyEcsfinderError, ValueError):
    """A missing, unreadable or malformed input file."""


class OutputDirError(PyEcsfinderError, FileExistsError):
    """An output directory that cannot be used."""


class ModelError(PyEcsfinderError, ValueError):
    """The model file is not the published model, or a backend cannot be used."""


class ToolError(PyEcsfinderError, RuntimeError):
    """A required external tool is missing or unusable."""


class UnpatchedSissiz(ToolError):
    """SISSIz's SCI depends on the seed (the SCI defect); the run is refused."""
