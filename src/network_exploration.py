"""Optional topological exploration of a solved scenario"""
from collections.abc import Iterable, Mapping
import math
import networkx as nx
import pandas as pd


def shortest_active_paths(model, scenario_fluxes: Mapping[str, float] | pd.Series,
                          source_reaction_ids: Iterable[str], target_reaction_id: str,
                          *, excluded_metabolite_ids: Iterable[str] = (),
                          flux_threshold: float = 1e-6, max_sources: int = 10) -> pd.DataFrame:
    """One shortest directed path per source in the active reaction/metabolite graph.

    Net flux sign determines the traversed reaction direction. Connectivity is
    illustrative only.
    """
    if not math.isfinite(flux_threshold) or flux_threshold < 0:
        raise ValueError('flux_threshold must be a nonnegative finite number')
    if not isinstance(max_sources, int) or max_sources < 1:
        raise ValueError('max_sources must be a positive integer')
    reaction_ids = {r.id for r in model.reactions}
    metabolite_ids = {m.id for m in model.metabolites}
    sources = list(dict.fromkeys(source_reaction_ids))
    if unknown := set([target_reaction_id, *sources]) - reaction_ids:
        raise ValueError(f'Unknown reaction IDs: {sorted(unknown)}')
    excluded = set(excluded_metabolite_ids)
    if unknown := excluded - metabolite_ids:
        raise ValueError(f'Unknown excluded metabolite IDs: {sorted(unknown)}')
    graph = nx.DiGraph()
    for rxn in model.reactions:
        if rxn.id not in scenario_fluxes:
            raise ValueError(f'Solved flux vector is missing reaction {rxn.id}')
        flux = float(scenario_fluxes[rxn.id])
        if not math.isfinite(flux):
            raise ValueError(f'Invalid solved flux for reaction {rxn.id}')
        if abs(flux) <= flux_threshold:
            continue
        reaction_node = ('reaction', rxn.id)
        graph.add_node(reaction_node)
        for metabolite, coefficient in rxn.metabolites.items():
            if metabolite.id in excluded or coefficient == 0:
                continue
            metabolite_node = ('metabolite', metabolite.id)
            if (coefficient > 0) == (flux > 0):
                graph.add_edge(reaction_node, metabolite_node)
            else:
                graph.add_edge(metabolite_node, reaction_node)
    records = []
    for src in sources[:max_sources]:
        try:
            path = nx.shortest_path(graph, ('reaction', src), ('reaction', target_reaction_id))
        except (nx.NetworkXNoPath, nx.NodeNotFound):
            path = []
        records.append(dict(source_reaction_id=src, target_reaction_id=target_reaction_id,
                            path_found=bool(path), path_length_reactions=sum(node[0]=='reaction' for node in path) if path else None,
                            path=tuple(node[1] for node in path)))
    return pd.DataFrame(records, columns=['source_reaction_id','target_reaction_id','path_found','path_length_reactions','path'])
