"""Exception hierarchy. Scientific code raises these instead of silently returning defaults."""


class ComboTransError(Exception):
    """Base class for all ComboTrans errors."""


class SchemaValidationError(ComboTransError):
    """Input data do not satisfy the canonical schema."""


class UnitConversionError(ComboTransError):
    """A unit conversion is undefined or lacks required information (e.g. molecular weight)."""


class AmbiguousMappingError(ComboTransError):
    """An identifier maps to more than one canonical entity."""


class InsufficientDataError(ComboTransError):
    """The data cannot support the requested analysis."""


class DataSourceUnavailableError(ComboTransError):
    """An external data source could not be reached or requires manual download."""


class CurveFitError(ComboTransError):
    """A dose-response model could not be fitted reliably."""
