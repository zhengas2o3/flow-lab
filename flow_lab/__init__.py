"""flow-lab: network flow and assignment algorithms, zero dependencies."""

from .core import (
    bipartite_matching,
    generate_bipartite,
    generate_network,
    hungarian,
    max_flow,
    min_cost_flow,
    min_cut,
    minimum_vertex_cover,
    parse_edges,
)

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "parse_edges",
    "max_flow",
    "min_cut",
    "bipartite_matching",
    "minimum_vertex_cover",
    "hungarian",
    "min_cost_flow",
    "generate_network",
    "generate_bipartite",
]
