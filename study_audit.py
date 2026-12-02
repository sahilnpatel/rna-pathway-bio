"""Audit NSCLC triplets against study criteria and two explicitly revised tests.

Run: python study_audit.py discovery-results.json --out study-audit.json
Optional --evidence FILE maps each circ|mir|gene string to gate objects. Each
object contains source (public citation or versioned export) and the fields
in RULES below. Both survival records require endpoint=overall_survival,
cohort=TCGA-LUAD+LUSC, split=median, analyte=target_signature or the gene. The caller curates candidate-specific, NSCLC-specific data.
When the input contains association tests, the measured-miRNA check consumes
those directly, requiring concordance in both LUAD and LUSC for every cohort
in that run. Otherwise supply separate LUAD and LUSC summaries for a prespecified cohort.
These checks assess supplied records. They cannot authenticate an export or
establish a mechanism. --live-review sends aggregate records containing public annotations only to the
OpenAI API; default execution is offline. The existing --live-review option in
run.py is the separate three-role general evidence audit.
"""
import argparse
import json
import math
import os
import re
import tempfile
from pathlib import Path

from review import ReviewUnavailable, _ask
from discover import valid_circ, MATURE_ARM, SYMBOL

RULES = {
    'rank': 'CircNet lung cancer expression rank (database=CircNet, context=lung cancer or NSCLC, circ matches candidate, rank integer 1 to 50).',
    'prediction': 'CircNet prediction for this junction and arm (PITA, miRanda and TargetScan, each boolean true).',
    'go': 'CircNet GO annotation for the candidate target list (go_ids, nonempty list of GO:nnnnnnn). No original p cutoff.',
    'signature_survival': 'Median-split overall survival for the target signature in pooled TCGA LUAD/LUSC (logrank_p < 0.05).',
    'provenance': 'Public source records for each of the two component interactions. This checks traceability only.',
    'expression': 'Tumor versus normal in each of LUAD and LUSC (LUAD and LUSC records, each with log2fc >= 0.5 and p < 0.05).',
    'correlation': 'Revised: both LUAD and LUSC records require measured_mature and matched true, n >= 10, r < 0 and BH q < 0.05.',
    'gene_survival': 'Median-split overall survival for target mRNA in pooled TCGA LUAD/LUSC (logrank_p < 0.05).',
    'function': 'Revised: median-split GSVA follow-up across 22 preselected gene sets (median_split true, bh_q_by_set with 22 named adjusted p-values, at least one q < 0.05).',
}


def number(value, low=-math.inf, high=math.inf):
    return type(value) in (int, float) and math.isfinite(value) and low <= value <= high


def status(checks):
    if False in checks:
        return 'fail'
    if None in checks:
        return 'unknown'
    return 'pass'


def boolean(record, key):
    value = record.get(key)
    return value if type(value) is bool else None


def cutoff(record, key, limit, *, lower=-math.inf, upper=math.inf, at_least=False):
    value = record.get(key)
    if not number(value, lower, upper):
        return None
    return value >= limit if at_least else value < limit


def correlation_checks(record):
    if not isinstance(record,dict):
        return [None]
    n = record.get('n')
    return [boolean(record,'measured_mature'),boolean(record,'matched'),
            n >= 10 if type(n) is int and n >= 0 else None,
            cutoff(record,'r',0,lower=-1,upper=1),cutoff(record,'q',.05,lower=0,upper=1)]


def evaluate(gate, record, candidate):
    if not isinstance(record, dict) or not isinstance(record.get('source'), str) or not record['source'].strip():
        return 'unknown'
    if gate == 'rank':
        if (record.get('database') != 'CircNet' or record.get('context') not in ('NSCLC','lung cancer')
            or record.get('circ') != candidate['circ']):
            return 'unknown'
        rank = record.get('rank')
        return status([rank <= 50 if type(rank) is int and rank > 0 else None])
    if gate == 'prediction':
        return status([boolean(record, tool) for tool in ('PITA', 'miRanda', 'TargetScan')])
    if gate == 'go':
        ids = record.get('go_ids')
        if type(ids) is not list or any(type(i) is not str or not re.fullmatch(r'GO:\d{7}', i) for i in ids):
            return 'unknown'
        return status([bool(ids)])
    if gate in ('signature_survival','gene_survival'):
        expected_analyte = 'target_signature' if gate == 'signature_survival' else candidate['gene']
        if (record.get('analyte') != expected_analyte or record.get('endpoint') != 'overall_survival'
            or record.get('cohort') != 'TCGA-LUAD+LUSC' or record.get('split') != 'median'):
            return 'unknown'
        return status([cutoff(record, 'logrank_p', .05, lower=0, upper=1)])
    if gate == 'expression':
        checks = []
        for histology in ('LUAD','LUSC'):
            row = record.get(histology)
            if not isinstance(row, dict):
                checks.append(None)
            else:
                checks.extend([cutoff(row, 'log2fc', .5, at_least=True), cutoff(row, 'p', .05, lower=0, upper=1)])
        return status(checks)
    if gate == 'correlation':
        return status(correlation_checks(record.get('LUAD')) + correlation_checks(record.get('LUSC')))
    if gate == 'function':
        values = record.get('bh_q_by_set')
        complete = (isinstance(values,dict) and len(values)==22 and
                    all(isinstance(k,str) and k.strip() and number(v,0,1) for k,v in values.items()))
        return status([boolean(record,'median_split'), min(values.values())<.05 if complete else None])
    raise ValueError(f'Unexpected gate {gate}')


def correlation_from_run(candidate, discovery):
    """Require every available cohort to support the effect in both LUAD and LUSC."""
    tests = discovery.get('associations', {}).get('tests', [])
    if not tests:
        return None, 'unknown'
    cohorts = sorted({t['cohort'] for t in tests})
    results = []
    checks = []
    for cohort in cohorts:
        for subtype in ('LUAD', 'LUSC'):
            selected = [t for t in tests if t['cohort']==cohort and t['histology']==subtype
                        and t['left_type']=='mir' and t['right_type']=='gene'
                        and t['left']==candidate['mir'] and t['right']==candidate['gene']]
            if len(selected)!=1 or selected[0]['status']!='tested':
                checks.append(None)
                results.append(dict(cohort=cohort,histology=subtype,status='unavailable'))
                continue
            row = selected[0]
            evidence = dict(source='RNA Pathway Bio association output',measured_mature=True,
                            matched=True,n=row['n'],r=row['rho'],q=row['q'])
            result = status(correlation_checks(evidence))
            results.append(dict(cohort=cohort,histology=subtype,status=result,n=row['n'],r=row['rho'],q=row['q']))
            checks.append({'pass':True,'fail':False,'unknown':None}[result])
    return {'source':'RNA Pathway Bio association output','strata':results},status(checks)


def audit(discovery, evidence):
    candidates = []
    keys = set()
    for candidate in discovery['candidates']:
        identifiers = {k:candidate[k] for k in ('circ','mir','gene')}
        if (not valid_circ(identifiers['circ']) or not MATURE_ARM.fullmatch(identifiers['mir'])
                or not SYMBOL.fullmatch(identifiers['gene'])):
            raise ValueError('Expected canonical discovery identifiers')
        key = '|'.join(identifiers.values())
        if key in keys:
            raise ValueError(f'Duplicate triplet {key}')
        keys.add(key)
        submitted = evidence.get(key, {})
        if not isinstance(submitted,dict) or set(submitted) - (set(RULES)-{'provenance'}):
            raise ValueError(f'Unexpected gate name or evidence format for {key}')
        gates = {}
        for gate, rule in RULES.items():
            record = submitted.get(gate)
            if gate == 'provenance':
                record = {k:[e.get('source') for e in candidate.get(k,[]) if isinstance(e,dict) and
                             isinstance(e.get('source'),str) and e['source'].strip()]
                          for k in ('circ_mir_evidence','mir_gene_evidence')}
                verdict = 'pass' if all(record.values()) else 'unknown'
            elif gate == 'correlation' and discovery.get('associations', {}).get('tests'):
                record, verdict = correlation_from_run(candidate, discovery)
            else:
                verdict = evaluate(gate, record, candidate)
            gates[gate] = {'status':verdict,'reason':rule,'evidence':record}
        verdicts = {r['status'] for r in gates.values()}
        result = 'fail' if 'fail' in verdicts else 'unknown' if 'unknown' in verdicts else 'pass'
        candidates.append(dict(identifiers, gates=gates, status=result))
    if set(evidence)-keys:
        raise ValueError('Evidence contains triplets absent from discovery input')
    return {'candidates':candidates,'summary':{s:sum(c['status']==s for c in candidates)
            for s in ('pass','fail','unknown')},'review':{'status':'not_requested'}}


def public_gate(candidate, gate):
    """Send identifiers, decisions and specified numeric fields only; omit arbitrary metadata."""
    evidence=candidate['gates'][gate]['evidence'] or {}
    if not isinstance(evidence,dict):
        evidence={}
    row={k:candidate[k] for k in ('circ','mir','gene')}
    row['status']=candidate['gates'][gate]['status']
    for key in ('rank','PITA','miRanda','TargetScan','logrank_p','matched','measured_mature','n','r','q','median_split'):
        v=evidence.get(key)
        if type(v) is bool or number(v):
            row[key]=v
    if gate in ('expression','correlation'):
        for subtype in ('LUAD','LUSC'):
            stats=evidence.get(subtype)
            if isinstance(stats,dict):
                row[subtype]={k:stats[k] for k in ('log2fc','p','n','r','q','matched','measured_mature')
                              if number(stats.get(k)) or type(stats.get(k)) is bool}
    if gate=='function' and isinstance(evidence.get('bh_q_by_set'),dict):
        row['adjusted_p_values']=[v for v in evidence['bh_q_by_set'].values() if number(v,0,1)]
    if gate=='go' and isinstance(evidence.get('go_ids'),list):
        row['go_ids']=[x for x in evidence['go_ids'] if isinstance(x,str) and re.fullmatch(r'GO:\d{7}',x)]
    if gate=='provenance':
        row['sources']={k:[s for s in v if isinstance(s,str) and re.fullmatch(
            r'https://pubmed\.ncbi\.nlm\.nih\.gov/[0-9]+/?|PMID:[0-9]+|https://doi\.org/10\.[0-9]{4,9}/[A-Za-z0-9._()/;-]+',s)]
            for k,v in evidence.items() if isinstance(v,list)}
        row['record_counts']={k:len(v) for k,v in evidence.items() if isinstance(v,list)}
    if gate=='correlation' and isinstance(evidence.get('strata'),list):
        row['strata']=[{'histology':s['histology'],**{k:s[k] for k in ('n','r','q') if number(s.get(k))}}
                       for s in evidence['strata'] if isinstance(s,dict) and s.get('histology') in ('LUAD','LUSC')]
    return row


def review_gates(candidates):
    worker=os.getenv('RNA_REVIEW_MODEL','gpt-5.4-mini')
    supervisor=os.getenv('RNA_SUPERVISOR_MODEL','gpt-5.4')
    report={'status':'held','worker_model':worker,'supervisor_model':supervisor,'history':[]}
    if not candidates:
        report['reason']='No candidates'
        return report
    try:
        holds = []
        for gate, rule in RULES.items():
            rows = [public_gate(c, gate) for c in candidates]
            packet = {'gate':gate,'rule':rule,'rows':rows}
            if len(json.dumps(packet)) > 64000:
                report['reason']='Aggregate packet too large; partition input and retain multiplicity-adjusted statistics'
                return report
            feedback = None
            for attempt in (1,2):
                worker_review = _ask(worker,'low','Audit only this gate and its pass/fail/unknown assignments.',
                                     {'audit':packet,'feedback':feedback})
                critic = _ask(worker,'low','Independently check this gate and its reviewer. Identify unsupported status changes.',
                              {'audit':packet,'worker':worker_review})
                feedback = {'gate':gate,'attempt':attempt,'worker':worker_review,'critic':critic}
                report['history'].append(feedback)
                decisions = {response['decision'] for response in (worker_review,critic)}
                if decisions == {'accept'}:
                    break
                if 'hold' in decisions or attempt==2:
                    holds.append(gate)
                    break
        final = _ask(supervisor,'xhigh','Review gate audits; agreement verifies reporting only. Scientific status is immutable.',
                     {'rules':RULES,'decisions':report['history'],'candidates':[{k:c[k] for k in ('circ','mir','gene','status')} for c in candidates]})
        report['supervisor']=final
        report['held_gates']=holds
        if final['decision']=='accept' and not holds:
            report['status']='reviewed'
    except ReviewUnavailable as error:
        report['reason']=str(error)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('discovery',type=Path)
    parser.add_argument('--evidence',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--live-review',action='store_true')
    args=parser.parse_args()
    inputs=[args.discovery]+([args.evidence] if args.evidence else [])
    if args.out.resolve() in {p.resolve() for p in inputs}:
        parser.error('Output would overwrite input')
    report=audit(json.loads(args.discovery.read_text()),json.loads(args.evidence.read_text()) if args.evidence else {})
    if args.live_review:
        report['review']=review_gates(report['candidates'])
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',dir=args.out.parent,delete=False) as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write('\n')
    os.replace(f.name,args.out)
    print(json.dumps(report['summary']))
    return 2 if report['review']['status']=='held' else 0


if __name__=='__main__':
    raise SystemExit(main())
