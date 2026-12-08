"""Offline integration smoke test. Uses synthetic counts/statistics and GMT records."""
import json, tempfile, os
from pathlib import Path
os.environ['MPLBACKEND']='Agg'
import pandas as pd
import numpy as np
from zipfile import ZipFile

nb = json.loads((Path(__file__).resolve().parents[1]/'notebooks/RNA_cohort_GO_KEGG.ipynb').read_text())
ns={}
rng=np.random.default_rng(7)
with tempfile.TemporaryDirectory() as tmp:
    for cell in nb['cells']:
        if cell['cell_type']!='code': continue
        src=''.join(cell['source'])
        src=src.replace("ROOT = Path('/content')",f"ROOT = Path({tmp!r})")
        src=src.replace('SHOW_PLOTS = True','SHOW_PLOTS = False')
        exec(compile(src,'notebook','exec'),ns)
        if 'DESIGN = ' in src:
            genes=[f'G{i}' for i in range(100)]
            for c,spec in ns['DESIGN'].items():
                df=pd.DataFrame({'ENSEMBL':[f'ENSG{i:011}' for i in range(100)],'SYMBOL':genes})
                for s in [s for ss in spec['groups'].values() for s in ss]: df[s]=rng.normal(7,1,100)
                for k in spec['contrasts']:
                    for m in ns['METRICS']:
                        df[f'{m}_{k}']=1.0
                    df[f'baseMean_{k}']=100
                    df[f'log2FoldChange_{k}']=0.1
                    df.loc[:14,f'log2FoldChange_{k}']=2
                    df.loc[15:29,f'log2FoldChange_{k}']=-2
                    df.loc[:29,f'padj_{k}']=0.001
                    df.loc[99,f'padj_{k}']=np.nan
                df.to_csv(Path(tmp)/f'{c}_all_RNA.csv',index=False)
            for name in ns['LIBRARIES'].values():
                (ns['CACHE']/f'{name}.gmt').write_text('UP_TERM\tna\t'+'\t'.join(genes[:15])+'\nDOWN_TERM\tna\t'+'\t'.join(genes[15:30])+'\nOTHER_TERM\tna\t'+'\t'.join(genes[30:])+'\n')
    assert len(ns['summary'])==5 and (ns['summary'].Up==15).all()
    assert len(ns['enrichment_summary'])==40
    assert (ns['enrichment_summary'].significant_terms>=1).all()
    assert np.allclose(ns['bh']([.01,.04,.03]),[.03,.04,.04])
    with ZipFile(ns['archive']) as z:
        names=z.namelist()
        assert 'analysis_summary.xlsx' in names
        assert sum(s.endswith('_all_RNA.xlsx') for s in names)==3
        assert sum(s.endswith('_GO_KEGG.xlsx') for s in names)==5
        assert sum(s.endswith('_network.png') for s in names)==40
    print('PASS: all five contrasts, 40 ORA tests, plots, XLSX, ZIP, BH correction')
