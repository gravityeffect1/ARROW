"""Paired comparison of fixed ViennaRNA estimators on ArchiveII."""
import argparse, hashlib, json
from pathlib import Path
from dataclasses import asdict
import pandas as pd
import numpy as np
from tqdm import tqdm
from arrowrna.metrics import score, pairs

FAMILIES = {'trna','5srrna','srp','srprna','rnasep','rnaseprna'}
def family_key(s):
    return ''.join(c for c in str(s).lower() if c.isalnum())

def run(path, out, limit):
    import RNA
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = {'id','sequence','secondary_structure','family'}
    if not required <= set(df): raise ValueError(f'Missing columns: {required-set(df)}')
    if df.id.duplicated().any(): raise ValueError('Duplicate IDs')
    out.mkdir(parents=True, exist_ok=True)
    rows, excluded, seen = [], [], set()
    for r in tqdm(df.sort_values('id').itertuples(index=False), total=len(df)):
        seq, ref = r.sequence.strip().upper(), r.secondary_structure.strip()
        reason = None
        if family_key(r.family) not in FAMILIES: reason='outside_selected_families'
        elif not 1 <= len(seq) <= limit: reason='length'
        elif set(seq)-set('ACGU'): reason='noncanonical_sequence'
        elif len(seq)!=len(ref): reason='length_mismatch'
        elif set(ref)-set('.()'): reason='unsupported_reference_notation'
        else:
            try: pairs(ref)
            except ValueError: reason='malformed_reference'
        if reason is None and (seq,ref,r.family) in seen: reason='exact_duplicate'
        if reason:
            excluded.append({'id':r.id,'family':r.family,'reason':reason}); continue
        seen.add((seq,ref,r.family))
        fc=RNA.fold_compound(seq)
        mfe, energy=fc.mfe(); fc.exp_params_rescale(energy); fc.pf()
        centroid, _=fc.centroid(); mea, _=fc.MEA(1.0)
        diversity=float(fc.mean_bp_distance())
        for method,pred in [('MFE',mfe),('Centroid',centroid),('MEA',mea)]:
            rows.append(dict(id=r.id,family=r.family,length=len(seq),gc=(seq.count('G')+seq.count('C'))/len(seq),mfe_kcal=energy,diversity_per_nt=diversity/len(seq),method=method,reference=ref,prediction=pred,**asdict(score(ref,pred))))
    pd.DataFrame(excluded,columns=['id','family','reason']).to_csv(out/'exclusions.csv',index=False)
    if not rows: raise ValueError(f'No eligible records. Families: {df.family.unique().tolist()}')
    res=pd.DataFrame(rows); res.to_csv(out/'predictions.csv',index=False)
    summary=res.groupby(['family','method']).agg(n=('id','size'),n_defined=('f1','count'),macro_f1=('f1','mean'),tp=('tp','sum'),fp=('fp','sum'),fn=('fn','sum')).reset_index()
    summary['micro_f1']=2*summary.tp/(2*summary.tp+summary.fp+summary.fn)
    summary.to_csv(out/'family_summary.csv',index=False)
    overall=res.groupby('method').agg(n=('id','size'),macro_f1=('f1','mean'),tp=('tp','sum'),fp=('fp','sum'),fn=('fn','sum')).reset_index()
    overall['micro_f1']=2*overall.tp/(2*overall.tp+overall.fp+overall.fn)
    overall['precision']=overall.tp/(overall.tp+overall.fp)
    overall['recall']=overall.tp/(overall.tp+overall.fn)
    overall[['method','n','macro_f1','micro_f1','precision','recall','tp','fp','fn']].to_csv(out/'overall_summary.csv',index=False)
    pd.DataFrame(excluded,columns=['id','family','reason']).reason.value_counts().rename_axis('reason').reset_index(name='n').to_csv(out/'exclusion_summary.csv',index=False)
    (out/'manifest.json').write_text(json.dumps(dict(input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),viennarna_version=RNA.__version__,max_length=limit,input_n=len(df),included_n=res.id.nunique(),excluded_n=len(excluded),mea_gamma=1.0,reference_policy='exclude nonstandard notation; deduplicate exact sequence/reference/family triples'),indent=2))
    print(summary.to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--input',type=Path,default=Path('data/archiveii.csv')); p.add_argument('--out',type=Path,default=Path('results/archiveii')); p.add_argument('--max-length',type=int,default=512); a=p.parse_args(); run(a.input,a.out,a.max_length)
