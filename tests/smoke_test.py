"""Synthetic-data smoke tests, not verification of the publication."""
import importlib.util
import pathlib
import subprocess
import sys
import tempfile
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]

def run(script,*args):
    subprocess.run([sys.executable,str(ROOT/'scripts'/script),*map(str,args)],check=True)

with tempfile.TemporaryDirectory() as folder:
    p=pathlib.Path(folder)
    t=['15min','1h','3h','6h','24h']
    rows=[]
    for i,(gene,pt) in enumerate([('ALK','Y'),('ALK','S'),('ALK','T'),('GAB1','Y'),('FRS2','S'),('GAB2','T'),('ALK','Y'),('GAB2','Y')]):
        r={'site_id':f'{gene}_{pt}{i+1}','gene name':gene,'pt':pt,'ps':i+1}
        for j,k in enumerate(t):
            r['fc '+k]=float((i+1)*(j+1))*.1
            r['q '+k]=2.0+j*.1
        rows.append(r)
    d=pd.DataFrame(rows); d.to_csv(p/'plist.tsv',sep='\t',index=False)
    (p/'sites.txt').write_text('\n'.join(d.site_id)+'\n')
    (p/'genes.txt').write_text('ALK\nGAB1\nFRS2\nGAB2\n')
    run('alk_phospho_scores.py',p/'plist.tsv','--timepoints','article','--out',p/'alk')
    assert (p/'alk/total_sd.svg').stat().st_size>0
    run('adaptor_phospho_scores.py',p/'plist.tsv','--timepoints','article','--out',p/'adaptor')
    import numpy as np
    for folder, genes in [('alk', ['ALK']), ('adaptor', ['GAB1', 'GAB2', 'FRS2'])]:
        bounds = pd.read_csv(p/folder/'total_sd.tsv', sep='\t')
        assert len(bounds) == 18
        assert (p/folder/'total_sd.pdf').stat().st_size>0
        for residue in ['Y', 'T', 'S']:
            sub = d[d['gene name'].isin(genes) & (d.pt == residue)]
            ref = bounds[(bounds.residue == residue) & (bounds.time_min == 1)].iloc[0]
            np.testing.assert_allclose([ref.total, ref.sd_width], [1, 0])
            for j, k in enumerate(t):
                scores = sub['fc '+k] * sub['q '+k]
                total = scores.sum()
                sd = sum(np.std(g['fc '+k] * g['q '+k], ddof=0) for _, g in sub.groupby('gene name'))
                r = bounds[bounds.residue == residue].iloc[j+1]
                np.testing.assert_allclose([r.total, r.sd_width, r.lower, r.upper], [total, sd, total-sd, total+sd])
                assert r.n_sites == len(scores)
    # The historical header mapping is opt-in and exports the source labels.
    legacy=d.rename(columns={'fc 1h':'fc 30min','q 1h':'q 30min','fc 3h':'fc 1h','q 3h':'q 1h'})
    legacy.to_csv(p/'legacy.tsv',sep='\t',index=False)
    run('alk_phospho_scores.py',p/'legacy.tsv','--timepoints','notebook','--out',p/'legacy')
    h=pd.read_csv(p/'legacy/total_sd.tsv',sep='\t')
    a=pd.read_csv(p/'alk/total_sd.tsv',sep='\t')
    np.testing.assert_allclose(h.total,a.total)
    assert h.loc[h.time_min==60,'input_time_label'].eq('30min').all()
    print('PASS: ALK and adaptor summed scores, SD bounds and reference; legacy mapping')
    run('dotplot.py',p/'plist.tsv','--sites',p/'sites.txt','--timepoints','article','--out',p/'dot.svg')
    assert (p/'dot.svg').stat().st_size>0
    run('prepare_network_matrix.py',p/'plist.tsv','--genes',p/'genes.txt','--timepoints','article','--out',p/'matrix.tsv')
    m=pd.read_csv(p/'matrix.tsv',sep='\t')
    assert abs(m.iloc[0,1]-.2)<1e-10 and len(m)==len(d)
    pd.DataFrame({'Genes':['MTOR','NOT_IN_LIST'],'test':[1,2]}).to_csv(p/'mtor.tsv',sep='\t',index=False)
    run('mtor_gene_filter.py',p/'mtor.tsv','--out',p/'mtor_out.tsv')
    assert pd.read_csv(p/'mtor_out.tsv',sep='\t').Genes.tolist()==['MTOR']
    run('phosphorylation_distribution.py','--out',p/'pie')
    counts = pd.read_csv(p/'pie/counts.tsv',sep='\t')
    assert counts.increased.tolist()==[3715,424,173] and counts.decreased.tolist()==[4331,686,134]
    (p/'circos.txt').write_text('1 2 3 chr1 10 20\n')
    run('prepare_circos_tracks.py',p/'circos.txt','--out',p/'circos')
    assert (p/'circos/output_2.txt').read_text()=='chr1 10 20 2\n'
    print('PASS: ALK, adaptors, dot plot, matrix adapter, mTOR filter, distributions and Circos preparation')
    if importlib.util.find_spec('adjustText'):
        run('volcano.py',p/'plist.tsv','--out',p/'volcano')
        assert len(list((p/'volcano').glob('*.png')))==3
        print('PASS: volcano')
    else:
        print('SKIP: volcano (adjustText missing)')
    if importlib.util.find_spec('community'):
        for s in ['kinase','membrane']:
            run(s+'_network.py',p/'matrix.tsv','--exclude-zero','--seed','42','--out',p/s)
            assert (p/s/'communities.tsv').exists()
            if s=='kinase': assert list((p/s).glob('Cluster_*_pY.svg'))
        print('PASS: network scripts')
    else:
        print('SKIP: network scripts (python-louvain missing)')
    print('SKIP: remote g:Profiler call (not a local smoke test)')
