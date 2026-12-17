"""Conservative, non-interactive extraction of the dissertation's scientific pipeline.

The legacy aggregation and normalization are retained, including the conditional
logarithmic mean when at least one TF/gene/exptype key is duplicated. Only
unigene GPR reactions are eligible for bound changes, using the original
multiplier 2**normalized_lfc, the exact non-zero WT flux and directional clamp.
No external data paths, widgets, sign transformations, or global model state.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import cobra
from cobra.util.solver import linear_reaction_coefficients
import numpy as np
import pandas as pd


GROUP_COLUMNS = ('expcondbiggrp', 'expcondsubgrp')
AGG_KEYS = ('tf', 'gene', 'exptype')
EXPRESSION_COLUMNS = ('tf', 'gene', 'log2fc', 'exptype', *GROUP_COLUMNS, 'isMet', 'evidence')
SCENARIO_COLUMNS = (
    'tf', 'exptype', *GROUP_COLUMNS, 'status', 'error', 'wt_target_flux',
    'target_flux', 'delta_target_flux', 'wt_biomass_flux', 'biomass_flux',
    'wt_pfba_objective_value', 'pfba_objective_value', 'improved', 'changed_bound_count',
)
CHANGED_BOUND_COLUMNS = (
    'tf', 'exptype', *GROUP_COLUMNS, 'reaction_id', 'wt_lb', 'wt_ub', 'new_lb', 'new_ub',
)
MULTIPLIER_COLUMNS = ('tf', 'exptype', *GROUP_COLUMNS, 'gene', 'p')
DETAIL_COLUMNS = (
    'reaction_id', 'reaction_name', 'gene_ids', 'wt_flux', 'new_flux',
    'wt_lb', 'wt_ub', 'new_lb', 'new_ub', 'changed_bounds',
)


@dataclass(frozen=True)
class GroupResult:
    """One group-specific WT reference and the complete attempted scenario log.

    ``fluxes`` contains one full flux Series per optimal scenario, keyed by
    ``(tf, exptype)``. ``changed_bounds`` and ``multipliers`` retain the actual
    bound changes/multipliers even when a scenario was infeasible.
    ``wt_bounds`` maps each reaction ID to its reference ``(lb, ub)``.
    """
    group: tuple[str, str]
    wt_solution: Any
    scenarios: pd.DataFrame
    changed_bounds: pd.DataFrame
    fluxes: dict[tuple[str, str], pd.Series]
    wt_bounds: dict[str, tuple[float, float]]
    multipliers: pd.DataFrame


def _require_columns(frame: pd.DataFrame, columns: tuple[str, ...]) -> None:
    missing = [c for c in columns if c not in frame.columns]
    if missing:
        raise ValueError(f'Missing required expression columns: {missing}')


def _one_group(frame: pd.DataFrame) -> tuple[str, str]:
    _require_columns(frame, GROUP_COLUMNS)
    if frame.empty:
        raise ValueError('Selection is empty; select at least one eligible expression row.')
    groups = frame.loc[:, list(GROUP_COLUMNS)].drop_duplicates()
    if len(groups) != 1:
        raise ValueError('Exactly one experimental group/subgroup pair is required. Pool conditions explicitly before aggregation.')
    big, sub = groups.iloc[0]
    if pd.isna(big) or pd.isna(sub):
        raise ValueError('Experimental group/subgroup must be present.')
    return (big, sub)


def _validate_objective(model: cobra.Model, biomass_id: str, target_id: str) -> None:
    for name, reaction_id in (('Biomass', biomass_id), ('Target', target_id)):
        if reaction_id not in model.reactions:
            raise ValueError(f'{name} reaction {reaction_id!r} is absent from the model.')
    coefficients = {rxn.id: coeff for rxn, coeff in linear_reaction_coefficients(model).items()}
    if model.objective.direction != 'max' or coefficients != {biomass_id: 1.0}:
        raise ValueError('Expected the reference single biomass maximization objective with coefficient 1; not changing model objective.')


def load_reference_model(
    model_path: str | Path,
    medium: Mapping[str, float],
    *,
    biomass_id: str = 'r_2111',
    target_id: str = 'r_1761',
    timeout: int = 20,
) -> cobra.Model:
    """Load the SBML, preserve its primary biomass objective and set medium/timeout.

    ``medium`` must be the full intended COBRA medium dictionary (positive
    uptake magnitudes by exchange ID), not a partial override. GLPK is used
    as in the original reference run, with its existing solver tolerances.
    """
    model_path = Path(model_path)
    if model_path.suffix.lower() in {'.gz', '.bz2', '.zip'}:
        model = cobra.io.read_sbml_model(str(model_path))
    else:
        # Python handles accented Windows paths that libSBML cannot open directly.
        with model_path.open(encoding='utf-8') as model_file:
            model = cobra.io.read_sbml_model(model_file)
    _validate_objective(model, biomass_id, target_id)
    if not isinstance(medium, Mapping):
        raise TypeError('Medium must be a complete mapping of exchange reaction IDs to uptake magnitudes.')
    exchanges = {r.id for r in model.exchanges}
    validated_medium = {}
    for reaction_id, magnitude in medium.items():
        if reaction_id not in exchanges:
            raise ValueError(f'Medium reaction {reaction_id!r} is not a model exchange reaction.')
        try:
            value = float(magnitude)
        except (ValueError, TypeError) as exc:
            raise ValueError(f'Medium magnitude for {reaction_id!r} must be finite and nonnegative.') from exc
        if not np.isfinite(value) or value < 0:
            raise ValueError(f'Medium magnitude for {reaction_id!r} must be finite and nonnegative.')
        validated_medium[reaction_id] = value
    if not isinstance(timeout, (int, np.integer)) or isinstance(timeout, bool) or timeout <= 0:
        raise ValueError('GLPK timeout must be a positive integer number of seconds.')
    if model.solver.interface.__name__ != 'optlang.glpk_interface':
        model.solver = 'glpk'
    model.solver.configuration.timeout = int(timeout)
    model.medium = validated_medium
    return model


def select_expression(
    frame: pd.DataFrame,
    *,
    tf: str | None = None,
    expression_type: str | None = None,
    group: tuple[str, str] | None = None,
    min_log2fc: float | None = None,
) -> pd.DataFrame:
    """Reproduce the original fixed BE/metabolic filters and optional selection.

    The Log2FC threshold is a signed ``>=`` comparison, not an absolute-value
    threshold. ``None`` leaves the corresponding selection dimension alone.
    Original row order, index and source fields are retained in a new frame.
    """
    _require_columns(frame, EXPRESSION_COLUMNS)
    mask = frame['isMet'].eq(True) & frame['evidence'].eq('BE')  # exact legacy filter
    if tf is not None:
        mask &= frame['tf'].eq(tf)
    if expression_type is not None:
        mask &= frame['exptype'].eq(expression_type)
    if group is not None:
        if not isinstance(group, tuple) or len(group) != 2:
            raise ValueError('Group must be one (big_group, subgroup) tuple or None.')
        mask &= frame['expcondbiggrp'].eq(group[0]) & frame['expcondsubgrp'].eq(group[1])
    if min_log2fc is not None:
        if not np.isfinite(min_log2fc):
            raise ValueError('Minimum Log2FC must be finite or None.')
        mask &= frame['log2fc'].ge(min_log2fc)
    return frame.loc[mask.fillna(False)].copy()


def aggregate_and_normalize(selection: pd.DataFrame) -> pd.DataFrame:
    """Extract cell 27 without changing its mathematical or ordering behavior.

    If any key is duplicated, the legacy code aggregates *all* keys using
    ``log2(mean(2**log2fc_values))`` in default sorted groupby order, including
    singleton groups. With no duplicated keys it preserves the input ordering
    and values (no unnecessary round-trip through exponentiation).
    """
    _require_columns(selection, EXPRESSION_COLUMNS)
    big, sub = _one_group(selection)
    aggregated = selection.copy()
    if aggregated[list(AGG_KEYS)].isna().any().any():
        raise ValueError('TF, gene and expression type must all be present before aggregation.')
    if not aggregated.index.is_unique:
        raise ValueError('Selection must have a unique index (row order and multiplicity are preserved).')
    # The source adapter supplies float64 values. Permit numeric integer input
    # in synthetic use as floats rather than exponentiating negative integers.
    vals = aggregated['log2fc'].to_numpy(dtype=float)
    if not np.isfinite(vals).all():
        raise ValueError('All selected Log2FC values must be finite.')
    if not pd.api.types.is_float_dtype(aggregated['log2fc'].dtype):
        aggregated['log2fc'] = vals
    duplicate_check = aggregated.groupby(list(AGG_KEYS)).size()
    if (duplicate_check > 1).any():
        rows = []
        for (tf, gene, exptype), group in aggregated.groupby(list(AGG_KEYS)):
            log2fc_values = group['log2fc'].values
            mean_log2fc = np.log2(np.mean(2**log2fc_values))
            rows.append({
                'tf': tf,
                'gene': gene,
                'log2fc': mean_log2fc,
                'exptype': exptype,
                'expcondbiggrp': big,
                'expcondsubgrp': sub,
                'isMet': group['isMet'].iloc[0],
                'evidence': group['evidence'].iloc[0],
            })
        aggregated = pd.DataFrame(rows, columns=EXPRESSION_COLUMNS)
    stats = aggregated.groupby(['tf', 'exptype'])['log2fc'].agg(['min', 'max'])
    aggregated['normalized_lfc'] = np.nan
    for idx, row in aggregated.iterrows():
        tf, exptype, log2fc = row['tf'], row['exptype'], row['log2fc']
        tf_min = stats.loc[(tf, exptype), 'min']
        tf_max = stats.loc[(tf, exptype), 'max']
        if log2fc < 0:
            normalized = (log2fc - tf_min) / (-1 * tf_min) if tf_min < 0 else 1.0
        else:
            normalized = 1 + (log2fc / tf_max) if tf_max > 0 else 1.0
        aggregated.at[idx, 'normalized_lfc'] = normalized
    if not np.isfinite(aggregated['normalized_lfc'].to_numpy(dtype=float)).all():
        raise ValueError('Aggregation or normalization produced a non-finite value.')
    return aggregated


def _apply_unigene_bounds(
    reaction: cobra.Reaction, wt_flux: float, multipliers: Mapping[str, float],
) -> None:
    """Apply exactly the effective unigene/nonzero branch of the legacy loop.

    Normalization yields p in [1,4], so p<1 is not part of this pipeline.
    The historical parser converted a mapped unigene multiplier to float from
    its string representation. Retain that conversion before computing bounds.
    """
    if not reaction.gene_reaction_rule or len(reaction.genes) != 1 or wt_flux == 0:
        return
    gene_id = next(iter(reaction.genes)).id
    if gene_id not in multipliers:
        return
    p = float(str(multipliers[gene_id]))
    if p == 1:
        return
    if not np.isfinite(p) or p < 1:
        raise ValueError('Unigene multiplier must be finite and at least 1.')
    new_bound = p * wt_flux
    if wt_flux > 0:
        reaction.lower_bound = min(new_bound, reaction.upper_bound)
    else:
        reaction.upper_bound = max(new_bound, reaction.lower_bound)


def run_group(
    model: cobra.Model,
    aggregated: pd.DataFrame,
    *,
    biomass_id: str = 'r_2111',
    target_id: str = 'r_1761',
) -> GroupResult:
    """Recompute WT pFBA once per group, then attempt each exptype/TF scenario.

    Successful means solver status ``optimal``; strict target improvement is
    recorded separately (no diagnostic threshold). Failed attempts retain the
    WT metrics, the solver/exception status and an error, without inventing
    mutant metrics/fluxes. The model context restores all perturbed bounds.
    """
    _require_columns(aggregated, (*EXPRESSION_COLUMNS, 'normalized_lfc'))
    group = _one_group(aggregated)
    _validate_objective(model, biomass_id, target_id)
    if aggregated[list(AGG_KEYS)].isna().any().any() or aggregated.duplicated(list(AGG_KEYS)).any():
        raise ValueError('Expected nonmissing and unique aggregated TF/gene/expression-type keys.')
    nlfc = aggregated['normalized_lfc'].to_numpy(dtype=float)
    if not np.isfinite(nlfc).all() or (nlfc < 0).any() or (nlfc > 2).any():
        raise ValueError('Expected normalized_lfc to be finite and in [0, 2].')
    try:
        wt_solution = cobra.flux_analysis.pfba(model)
    except Exception as exc:
        raise RuntimeError(f'WT pFBA failed: {type(exc).__name__}: {exc}') from exc
    if wt_solution.status != 'optimal':
        raise RuntimeError(f'WT pFBA is not optimal: {wt_solution.status}.')
    wt_target_flux = float(wt_solution.fluxes[target_id])
    wt_biomass_flux = float(wt_solution.fluxes[biomass_id])
    wt_pfba_objective_value = float(wt_solution.objective_value)
    wt_bounds = {r.id: r.bounds for r in model.reactions}
    scenarios: list[dict] = []
    changed_bounds: list[dict] = []
    multiplier_rows: list[dict] = []
    fluxes: dict[tuple[str, str], pd.Series] = {}
    for exptype in aggregated['exptype'].unique():
        by_type = aggregated[aggregated['exptype'] == exptype]
        for tf in by_type['tf'].unique():
            by_tf = by_type[by_type['tf'] == tf]
            key = (tf, exptype)
            ident = {'tf': tf, 'exptype': exptype, 'expcondbiggrp': group[0], 'expcondsubgrp': group[1]}
            attempt = {**ident, 'status': 'not_solved', 'error': None,
                       'wt_target_flux': wt_target_flux, 'target_flux': np.nan, 'delta_target_flux': np.nan,
                       'wt_biomass_flux': wt_biomass_flux, 'biomass_flux': np.nan,
                       'wt_pfba_objective_value': wt_pfba_objective_value, 'pfba_objective_value': np.nan,
                       'improved': False, 'changed_bound_count': 0}
            changes: list[dict] = []
            try:
                with model as temp_model:
                    # Match the original operation and iteration order (including
                    # Series scalar exponentiation) before converting for output.
                    expression_multipliers = {row['gene']: 2**row['normalized_lfc']
                                              for _, row in by_tf.iterrows() if row['gene'] in temp_model.genes}
                    multiplier_rows.extend({**ident, 'gene': gene, 'p': float(p)} for gene, p in expression_multipliers.items())
                    if not expression_multipliers:
                        attempt.update(status='skipped_no_model_genes', error='No selected genes found in model.')
                    else:
                        try:
                            for reaction in temp_model.reactions:
                                wt_flux = wt_solution.fluxes.get(reaction.id, 0)
                                _apply_unigene_bounds(reaction, wt_flux, expression_multipliers)
                            solution = cobra.flux_analysis.pfba(temp_model)
                            attempt['status'] = str(solution.status)
                            if solution.status == 'optimal':
                                target = float(solution.fluxes[target_id])
                                biomass = float(solution.fluxes[biomass_id])
                                objective = float(solution.objective_value)
                                if not np.isfinite([target, biomass, objective]).all():
                                    raise ValueError('Optimal pFBA solution returned non-finite target, biomass or objective.')
                                fluxes[key] = solution.fluxes.copy()
                                attempt.update(target_flux=target, delta_target_flux=target-wt_target_flux,
                                               biomass_flux=biomass, pfba_objective_value=objective,
                                               improved=target > wt_target_flux)
                            else:
                                attempt['error'] = f'pFBA did not return an optimal solution: {solution.status}.'
                        finally:
                            # Capture actual changed bounds from the still-active
                            # context, including partially applied/infeasible cases.
                            for reaction in temp_model.reactions:
                                wt_lb, wt_ub = wt_bounds[reaction.id]
                                new_lb, new_ub = reaction.bounds
                                if (wt_lb, wt_ub) != (new_lb, new_ub):
                                    changes.append({**ident, 'reaction_id': reaction.id, 'wt_lb': wt_lb, 'wt_ub': wt_ub,
                                                    'new_lb': new_lb, 'new_ub': new_ub})
            except Exception as exc:
                fluxes.pop(key, None)
                attempt.update(status=type(exc).__name__, error=str(exc), target_flux=np.nan,
                               delta_target_flux=np.nan, biomass_flux=np.nan, pfba_objective_value=np.nan,
                               improved=False)
            changed_bounds.extend(changes)
            attempt['changed_bound_count'] = len(changes)
            scenarios.append(attempt)
    if any(reaction.bounds != wt_bounds[reaction.id] for reaction in model.reactions):
        raise RuntimeError('Model context failed to restore original bounds.')
    return GroupResult(group=group, wt_solution=wt_solution,
                       scenarios=pd.DataFrame(scenarios, columns=SCENARIO_COLUMNS),
                       changed_bounds=pd.DataFrame(changed_bounds, columns=CHANGED_BOUND_COLUMNS),
                       fluxes=fluxes, wt_bounds=wt_bounds,
                       multipliers=pd.DataFrame(multiplier_rows, columns=MULTIPLIER_COLUMNS))


def reaction_details(model: cobra.Model, run: GroupResult, tf: str, exptype: str) -> pd.DataFrame:
    """Return WT/new reaction fluxes and bounds, including unchanged reactions.

    Details are available for every optimal scenario, not only strict
    improvements. A failed or nonexistent scenario cannot provide mutant
    fluxes and therefore raises an explicit error.
    """
    key = (tf, exptype)
    if key not in run.fluxes:
        scenario = run.scenarios[(run.scenarios['tf'] == tf) & (run.scenarios['exptype'] == exptype)]
        if scenario.empty:
            raise KeyError(f'Scenario {key!r} not present in this group.')
        raise ValueError(f'Reaction fluxes unavailable for {key!r}: {scenario.iloc[0]["status"]}.')
    changes = run.changed_bounds[(run.changed_bounds['tf'] == tf) & (run.changed_bounds['exptype'] == exptype)]
    changed = {row.reaction_id: (row.new_lb, row.new_ub) for row in changes.itertuples(index=False)}
    mutant_flux = run.fluxes[key]
    rows = []
    for reaction in model.reactions:
        wt_lb, wt_ub = run.wt_bounds[reaction.id]
        new_lb, new_ub = changed.get(reaction.id, (wt_lb, wt_ub))
        rows.append({'reaction_id': reaction.id, 'reaction_name': reaction.name,
                     'gene_ids': sorted(g.id for g in reaction.genes),
                     'wt_flux': float(run.wt_solution.fluxes[reaction.id]),
                     'new_flux': float(mutant_flux[reaction.id]),
                     'wt_lb': wt_lb, 'wt_ub': wt_ub, 'new_lb': new_lb, 'new_ub': new_ub,
                     'changed_bounds': (wt_lb, wt_ub) != (new_lb, new_ub)})
    return pd.DataFrame(rows, columns=DETAIL_COLUMNS)
