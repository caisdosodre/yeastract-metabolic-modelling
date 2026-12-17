"""Conservative adapter of the public YEASTRACT+ TSV export.

This module does not aggregate, normalize, reinterpret signs, adjust GPR bounds or
run pFBA. It builds the original notebook's input columns and separates evidence,
source provenance, and explicit orientation review. The caller must choose a
contrast policy; no policy silently changes a source Log2FC value.
"""
from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
from typing import Iterable, Mapping

import numpy as np
import pandas as pd

SOURCE_COLUMNS = ('TFgene','TForf','TGgene','TGorf','Pubmedid','Strain','EvidenceCode','EvidenceExperiment','AssociationType','EnvironmentalGroup','EnvironmentalSubgroup','EnvironmentalCondition','Log2FC')
INTERNAL_COLUMNS = ('tf','gene','log2fc','exptype','expcondbiggrp','expcondsubgrp')
MISSING = {'', 'N/A', 'NA', 'NAN', 'NULL', '-'}
EXPERIMENT_TYPES = {
    'Microarray analysis - WT vs TF Deletion':'KO',
    'RNA-seq analysis - WT vs TF Deletion':'KO',
    'Microarray analysis - TF Over-expression vs WT':'OE',
    'RNA-seq analysis - TF Over-expression vs WT':'OE',
    'Microarray hybridization - wt vs TF overexpression':'OE',
    'RNA-seq - wt vs TF overexpression':'OE',
    'RNA-seq analysis - WT vs TF Under-expression':'under_expression',
    'Microarray analysis - WT vs TF Under-expression':'under_expression',
    'RNA-seq analysis - WT vs TF Mutant':'generic_mutant',
    'Microarray hybridization - wt vs TF mutant':'generic_mutant',
    'RNA-seq analysis - TF GOF vs WT':'GOF',
    'Microarray analysis - TF GOF vs WT':'GOF',
}
POLICIES = ('as_exported','exclude_review','supported_only')

@dataclass(frozen=True)
class PublicImport:
    expression: pd.DataFrame
    evidence: pd.DataFrame
    row_decisions: pd.DataFrame
    diagnostics: dict


def _missing(values: pd.Series) -> pd.Series:
    return values.str.strip().str.upper().isin(MISSING)


def _counts(values: pd.Series) -> dict:
    return {str(k): int(v) for k,v in values.value_counts(dropna=False).sort_index().items()}


def sha256_file(path: Path) -> str:
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def _evidence_by_pair(tf: pd.Series, gene: pd.Series, evidence_code: pd.Series, valid_ids: pd.Series) -> pd.DataFrame:
    # Crucially uses every valid pair in the source snapshot, including direct
    # evidence and nonquantitative records, without condition or PMID restriction.
    codes=pd.DataFrame({'tf':tf[valid_ids],'gene':gene[valid_ids],'direct':evidence_code[valid_ids].eq('Direct'),'indirect':evidence_code[valid_ids].eq('Indirect')})
    pairs=codes.groupby(['tf','gene'],sort=True,as_index=False)[['direct','indirect']].any()
    pairs['evidence']=np.select([pairs.direct & pairs.indirect,pairs.indirect],['BE','E'],default='NA')
    return pairs[['tf','gene','evidence']]


def _apply_review_rules(source: pd.DataFrame, rules: Iterable[Mapping]) -> tuple[pd.Series,pd.Series,pd.Series,list[dict]]:
    status=pd.Series('unverified',index=source.index,dtype='object')
    reason=pd.Series('',index=source.index,dtype='object')
    citation=pd.Series('',index=source.index,dtype='object')
    counts=[]
    # Rules flag cohorts or individually corroborated examples only. A cohort
    # review flag takes precedence over any supported-example overlaps.
    rules=list(rules)
    for rule in rules:
        required={'pubmedid','experiment','status','reason','source'}
        if not required<=rule.keys() or any(not isinstance(rule[k],str) or not rule[k].strip() for k in required):
            raise ValueError('Each orientation review rule requires pubmedid, experiment, status, reason and source.')
        if rule['status'] not in {'review_required','direction_supported'}:
            raise ValueError('Unsupported orientation rule status; transformation rules are not implemented.')
        specific=rule.get('match',{})
        if not isinstance(specific,dict) or not set(specific)<=set(SOURCE_COLUMNS) or not all(isinstance(v,str) for v in specific.values()):
            raise ValueError('Rule match must contain exact source-column string values.')
        if rule['status']=='direction_supported' and not {'TFgene','TGorf','EnvironmentalCondition','Log2FC'}<=specific.keys():
            raise ValueError('Direction-supported rule must identify an exact example, not a whole cohort.')
    for rule in sorted(rules,key=lambda r:r['status']=='review_required'):
        mask=source.Pubmedid.eq(rule['pubmedid']) & source.EvidenceExperiment.eq(rule['experiment'])
        for col,val in rule.get('match',{}).items():
            mask &= source[col].eq(val)
        n=int(mask.sum())
        if rule['status']=='direction_supported' and n!=1:
            raise ValueError(f'Exact supported-example rule matched {n} source rows; expected one.')
        if n==0:
            raise ValueError(f'Orientation review rule matched no source records: {rule["pubmedid"]} / {rule["experiment"]}')
        status.loc[mask]=rule['status'];reason.loc[mask]=rule['reason'];citation.loc[mask]=rule['source']
        counts.append({'pubmedid':rule['pubmedid'],'experiment':rule['experiment'],'status':rule['status'],'matched_rows':n})
    return status,reason,citation,counts


def adapt_public_export(path: str | Path, *, review_rules: Iterable[Mapping]=()) -> PublicImport:
    """Produce quantitative KO/OE candidates and all-source pair-level evidence.

    ``expression`` contains the original six internal fields plus traceability.
    ``row_decisions`` contains one entry per source data record (1-based, excluding
    header). Unknown/unsupported perturbations are explicitly recorded, not coerced.
    Missing quantitative records still contribute their curated evidence to pairs.
    """
    path=Path(path)
    source=pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False,na_filter=False,encoding='utf-8-sig',compression='infer')
    if list(source.columns)!=list(SOURCE_COLUMNS):
        missing=set(SOURCE_COLUMNS)-set(source.columns)
        raise ValueError(f'Unexpected TSV header; expected the versioned public YEASTRACT+ schema. Missing columns: {sorted(missing)}')
    src_id=pd.Series(np.arange(1,len(source)+1,dtype=np.int64),index=source.index)
    tf=source.TFgene.str.strip().str.upper();gene=source.TGorf.str.strip().str.upper()
    valid_ids=~(_missing(tf)|_missing(gene))
    code=source.EvidenceCode.str.strip();experiment=source.EvidenceExperiment.str.strip()
    groups=source.EnvironmentalGroup.str.strip();subgroups=source.EnvironmentalSubgroup.str.strip()
    valid_groups=~(_missing(groups)|_missing(subgroups))
    lfc=pd.to_numeric(source.Log2FC,errors='coerce')
    finite=pd.Series(np.isfinite(lfc.to_numpy(dtype=float)),index=source.index)
    lfc_missing=_missing(source.Log2FC)
    perturb=experiment.map(EXPERIMENT_TYPES).fillna('unclassified')
    evidence=_evidence_by_pair(tf,gene,code,valid_ids)
    orientation,review_reason,review_source,rule_counts=_apply_review_rules(source,review_rules)
    # Deterministic disjoint decision labels, highest priority first. This is
    # an import boundary, not the downstream metabolic/BE selection.
    decision=pd.Series(np.select([
        ~valid_ids,~code.eq('Indirect'),lfc_missing,~finite,~perturb.isin(['KO','OE']),~valid_groups
    ],['missing_identifier','non_indirect_evidence','missing_log2fc','invalid_log2fc','unsupported_perturbation','missing_environment'],default='candidate'),index=source.index)
    candidate=decision.eq('candidate')
    orientation=orientation.where(candidate,'not_applicable')
    # AssociationType is only a diagnostic; neither type nor Log2FC is inferred from it.
    assoc=source.AssociationType.str.strip()
    discordance=(finite & ((lfc.gt(0)&assoc.eq('Negative')) | (lfc.lt(0)&assoc.eq('Positive'))))
    zero_signed=finite & lfc.eq(0) & assoc.isin(['Positive','Negative'])
    rows=pd.DataFrame({'source_record':src_id,'decision':decision,'perturbation':perturb,'orientation_status':orientation,'association_sign_discordance':discordance,'zero_with_signed_association':zero_signed})
    expression=pd.DataFrame({
        'tf':tf[candidate], 'gene':gene[candidate], 'log2fc':lfc[candidate].astype(float), 'exptype':perturb[candidate],
        'expcondbiggrp':groups[candidate],'expcondsubgrp':subgroups[candidate], 'source_record':src_id[candidate],
        'source_log2fc_text':source.loc[candidate,'Log2FC'],
        'orientation_status':orientation[candidate], 'orientation_review_reason':review_reason[candidate], 'orientation_review_source':review_source[candidate],
        'association_sign_discordance':discordance[candidate], 'zero_with_signed_association':zero_signed[candidate],
    })
    for col in SOURCE_COLUMNS:
        if col!='Log2FC':expression['source_'+col.lower()]=source.loc[candidate,col]
    expression=expression.reset_index(drop=True)
    diagnostics={
        'source_file':path.name,'source_sha256':sha256_file(path),'source_records':len(source),
        'evidence_records':_counts(code),'finite_log2fc':int(finite.sum()),'missing_log2fc':int(lfc_missing.sum()),
        'invalid_nonmissing_log2fc':int((~finite&~lfc_missing).sum()),'finite_expression_type_counts':_counts(perturb[finite]),
        'source_missing_values':{c:int(_missing(source[c]).sum()) for c in SOURCE_COLUMNS},
        'evidence_pair_count':len(evidence),'evidence_pairs':_counts(evidence.evidence),
        'source_decisions':_counts(decision),'candidate_expression_types':_counts(expression.exptype),
        'candidate_orientation_status':_counts(expression.orientation_status),'review_rules_matched':rule_counts,
        'source_environment_group_label_trim_changes':int((source.EnvironmentalGroup!=groups).sum()),'source_environment_subgroup_label_trim_changes':int((source.EnvironmentalSubgroup!=subgroups).sum()),'source_tf_key_normalizations':int((source.TFgene!=tf).sum()),'source_target_orf_key_normalizations':int((source.TGorf!=gene).sum()),
        'source_association_sign_discordances':int(discordance.sum()),'source_zero_with_signed_association':int(zero_signed.sum()),
        'candidate_association_sign_discordances':int(discordance[candidate].sum()),
    }
    return PublicImport(expression,evidence,rows,diagnostics)


def adapt_reviewed_export(path: str | Path, rules_path: str | Path) -> PublicImport:
    """Apply publicly documented review rules only to the exact reviewed snapshot.

    This is the intended entry point for the reorganized notebook. A changed
    release must be reviewed before applying the old cohort annotations.
    """
    meta=json.loads(Path(rules_path).read_text(encoding='utf-8'))
    expected=meta.get('source_sha256')
    if not isinstance(expected,str) or len(expected)!=64 or sha256_file(Path(path))!=expected:
        raise ValueError('Public snapshot SHA-256 does not match the reviewed rules. Review the new release first.')
    if not isinstance(meta.get('rules'),list):
        raise ValueError('Reviewed snapshot requires an explicit list of rules.')
    imported=adapt_public_export(path,review_rules=meta['rules'])
    if imported.diagnostics['source_sha256']!=expected:
        raise ValueError('Source file changed during import.')
    return imported


def model_input(imported: PublicImport, model_gene_ids: Iterable[str], *, orientation_policy: str, grouping: str) -> pd.DataFrame:
    """Original-schema input: add metabolic membership and all-source BE evidence.

    ``as_exported`` includes all explicit KO/OE candidates; ``exclude_review``
    excludes only specifically flagged cohorts; ``supported_only`` includes only
    individually corroborated examples. No policy applies a sign transformation.
    ``ungrouped`` pools conditions as the original A/B input does, while retaining
    exact original metadata in `source_environmentalgroup/subgroup`.
    The caller must still apply the original BE/metabolic/group/Log2FC filters.
    """
    if orientation_policy not in POLICIES:
        raise ValueError(f'Explicit orientation policy required: {POLICIES}.')
    if grouping not in {'grouped','ungrouped'}:
        raise ValueError('grouping must be grouped or ungrouped')
    expression=imported.expression
    if orientation_policy=='exclude_review':expression=expression.loc[~expression.orientation_status.eq('review_required')]
    elif orientation_policy=='supported_only':expression=expression.loc[expression.orientation_status.eq('direction_supported')]
    # Match directly against the decoded COBRApy gene IDs, not SBML-encoded XML identifiers.
    actual=set(map(str,model_gene_ids))
    got=expression.merge(imported.evidence,on=['tf','gene'],how='left',sort=False,validate='many_to_one')
    got['evidence']=got.evidence.fillna('NA')
    got['isMet']=got.gene.isin(actual)
    if grouping=='ungrouped':got['expcondbiggrp']='A';got['expcondsubgrp']='B'
    return got
