"""Project-specific exception hierarchy."""


class PcbLeachingError(Exception):
    """Base class for all expected, user-reportable errors."""


class ConfigError(PcbLeachingError):
    """Invalid, inconsistent or unresolvable configuration."""


class DefinitionError(PcbLeachingError):
    """A curated or user-supplied definition file cannot be parsed or is inconsistent."""


class CompositionError(PcbLeachingError):
    """A solvent composition cannot be resolved under the requested assumptions."""
