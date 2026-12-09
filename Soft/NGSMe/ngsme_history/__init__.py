"""Independent, offline NGSMe history protocol. No analyzer dependency."""
__version__ = "1.0.0"

from .writer import History, HistoryError

__all__ = ["History", "HistoryError"]
