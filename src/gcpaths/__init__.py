"""gcpaths: optimal paths, betweenness, shuffle tests, knockouts and domain routes on correlation-weighted
residue networks.

Each analysis is one function that takes per-window graphs (:class:`WindowGraph`) and source and target nodes:

* :func:`optimal_paths` - shortest path of every source-target pair, with exact counts of tied paths;
* :func:`source_target_betweenness` - fraction of the optimal paths through every node;
* :func:`shuffle_test` - observed betweenness and path lengths against plain or stratified edge shuffles;
* :func:`router_knockout` - how much longer the paths get without a node;
* :func:`domain_routes` - domain-level routes, domain occupancy and entry modules.
"""
__version__ = "0.1.0"

from .betweenness import source_target_betweenness
from .domains import DomainRoutes, domain_routes, merge_route
from .graph import EDGE_LENGTHS, WindowGraph, edge_classes_by_part, graphs_from_edges
from .knockout import KnockoutResult, router_knockout
from .paths import OptimalPaths, optimal_paths
from .shuffle import ShuffleResult, permutation, shuffle_test
from .stats import length_summary, null_summary

__all__ = [
    "__version__", "WindowGraph", "graphs_from_edges", "edge_classes_by_part", "EDGE_LENGTHS",
    "optimal_paths", "OptimalPaths", "source_target_betweenness", "shuffle_test", "ShuffleResult", "permutation",
    "router_knockout", "KnockoutResult", "domain_routes", "DomainRoutes", "merge_route", "null_summary",
    "length_summary",
]
