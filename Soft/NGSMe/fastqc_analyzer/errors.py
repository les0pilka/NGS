class AnalyzerError(Exception):
    """Expected error, safe to show to CLI users without a traceback."""


class ArgumentError(AnalyzerError):
    exit_code = 2


class ReportError(AnalyzerError):
    exit_code = 3


class OutputError(AnalyzerError):
    exit_code = 4
