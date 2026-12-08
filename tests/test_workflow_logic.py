"""Dependency-free checks of metadata logic, merge logic and count matrix construction.
Not a Snakemake DAG or R integration test.
"""
import csv
import gzip
import os
import re
import runpy
import sys
import tempfile
import types
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
source = (ROOT / 'Snakefile').read_text()
# Stub only the imported exception; execute the actual top-level Python logic.
class WorkflowError(Exception):
    pass
sm = types.ModuleType('snakemake')
exc = types.ModuleType('snakemake.exceptions')
exc.WorkflowError = WorkflowError
sys.modules['snakemake'] = sm
sys.modules['snakemake.exceptions'] = exc
ns = {'config': {'samples': str(ROOT/'samples.example.tsv'), 'star_index': 'reference/index', 'gtf': 'reference/genes.gtf'}}
exec(source.split('\nrule all:')[0], ns)
assert len(ns['SAMPLES']) == 21
assert sum(len(v['reads']) for v in ns['SAMPLES'].values()) == 24
expected = {
    'Caki_Trim_KO_vs_WT', 'Caki_DKO_vs_WT', 'Caki_DKO_vs_Trim_KO',
    'HEK_K42R_vs_WT', 'HEK_Kaiso_KO_vs_WT', 'HEK_Trim_KO_vs_WT',
    'HEK_Kaiso_KO_vs_K42R', 'HEK_Trim_KO_vs_K42R', 'HEK_Trim_KO_vs_Kaiso_KO',
}
assert set(ns['COMPARISONS']) == expected
assert len(ns['GROUP_IDS']) == 7
for name, comp in ns['COMPARISONS'].items():
    assert len(comp['control']) == len(comp['treatment']) == 3
    assert set(comp['control']).isdisjoint(comp['treatment'])
    assert all(s.startswith(name.split('_')[0] + '_') for s in comp['control'] + comp['treatment'])

with tempfile.TemporaryDirectory() as d:
    tmp = Path(d)
    parts = [tmp/'a.fastq.gz', tmp/'b.fastq.gz']
    records = [b'@read1\nACGT\n+\nIIII\n', b'@read2\nTGCA\n+\nIIII\n']
    for path, record in zip(parts, records):
        path.write_bytes(gzip.compress(record))
    # Execute the original rule body with mock Snakemake input/output objects.
    block = source.split('\nrule prepare_reads:')[1].split('\nrule fastqc:')[0].split('    run:\n')[1]
    import textwrap
    code = textwrap.dedent(block)
    merged = tmp/'merged.fastq.gz'
    exec(code, {'Path': Path, 'input': parts, 'output': [merged]})
    assert gzip.decompress(merged.read_bytes()) == b''.join(records)
    single = tmp/'single.fastq.gz'
    exec(code, {'Path': Path, 'input': parts[:1], 'output': [single]})
    assert single.is_symlink() and single.read_bytes() == parts[0].read_bytes()
    a, b, out = tmp/'a.counts', tmp/'b.counts', tmp/'final.tsv'
    a.write_text('g1\t10\ng2\t20\n__no_feature\t1\n')
    b.write_text('g2\t40\ng1\t30\n__no_feature\t2\n')
    mock = types.SimpleNamespace(params=types.SimpleNamespace(samples=['s1','s2']), input=[a,b], output=[out])
    runpy.run_path(str(ROOT/'script/combine_counts.py'), init_globals={'snakemake':mock})
    assert out.read_text() == 'GeneID\ts1\ts2\ng1\t10\t30\ng2\t20\t40\n'
    b.write_text('g2\t40\ng3\t30\n')
    try:
        runpy.run_path(str(ROOT/'script/combine_counts.py'), init_globals={'snakemake':mock})
    except ValueError as e:
        assert 'Gene IDs differ' in str(e)
    else:
        raise AssertionError('Expected mismatch rejection')
print('PASS: 21 samples, 24 FASTQs, 9 contrasts, gzip concatenation, symlinks and keyed count merge.')

basic = (ROOT / "script/deseq.R").read_text()
strict = (ROOT / "script/deseq_strict.R").read_text()
assert 'script: "script/deseq.R"' in source.split('rule run_deseq_strict:')[0]
assert 'script: "script/deseq_strict.R"' in source.split('rule run_deseq_strict:')[1]
assert 'rowSums(counts(dds)' not in basic
assert 'filterFun = ihw' in strict and 'alpha = 0.01' in strict
assert 'lfcThreshold = 1' in strict and 'res = res_strict' in strict
assert 'rowSums(counts(dds) >= 10)' in strict
for script in (basic, strict):
    assert 'ont           = "ALL"' in script
    assert 'qvalueCutoff  = 0.2' in script
    assert 'scale.unit = TRUE' in script
    assert 'print(fviz_pca_ind(' in script
print('PASS: static checks for restored R script routing and original statistical parameters.')
