"""Offline FastQC interpretation; the API has no dependency on NGSMe."""

__version__ = "0.1.0"
__build__ = "ngsme-0.6.5-post1"
SCHEMA_VERSION = "1.0.0"


def analyze_reports(*args, **kwargs):
    """See fastqc_analyzer.engine.analyze_reports for the public API."""
    from .engine import analyze_reports as analyze
    return analyze(*args, **kwargs)


def analyze(*args, **kwargs):
    """Structured contract 1.0.0, distinguished by result_type=fastqc.analysis."""
    from .explain import analyze as explained
    return explained(*args, **kwargs)
