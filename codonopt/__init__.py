"""CodonOpt: multi-objective codon optimization for heterologous protein expression."""

from __future__ import annotations

__version__ = "1.0.0"

from .codon_tables import HOST_INFO, CodonTable, list_hosts, load_table  # noqa: E402
from .optimizer import OptimizationConfig, OptimizationResult, optimize  # noqa: E402

__all__ = [
    "HOST_INFO",
    "CodonTable",
    "list_hosts",
    "load_table",
    "OptimizationConfig",
    "OptimizationResult",
    "optimize",
    "__version__",
]
