"""Rebuild the fixed external comparison from two original workbooks and frozen weights.

python quick_check.py DATA_ROOT                    # Python 3.12 standard library
python quick_check.py DATA_ROOT --intervals        # also needs NumPy
No network, local caches, Excel application, image libraries or R required.
This targeted check does not refit or re-estimate training uncertainty.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import math
import re
import zipfile
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
GROUPS = ['00', '10', '01', '11']
N = 10000


def read_csv(f):
    with f.open(encoding='utf-8-sig', newline='') as s:
        return list(csv.DictReader(s))


def first_sheet(f, name):
    # Only the two specific files checked below are supported, not arbitrary XLSX.
    with zipfile.ZipFile(f) as z:
        sheet = ET.fromstring(z.read('xl/workbook.xml')).find('.//{*}sheet')
        if sheet.attrib['name'] != name:
            raise ValueError('Wrong source worksheet')
        strings = [''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        data = ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    for row in data.findall('.//{*}sheetData/{*}row'):
        values = {}
        for c in row.findall('{*}c'):
            value = c.findtext('{*}v', default='')
            if c.get('t') == 's' and value:
                value = strings[int(value)]
            values[re.sub(r'\d+$', '', c.get('r'))] = str(value).strip()
        yield values


def read_series(path, weights):
    files = {}
    for line in read_csv(ROOT/'support/inputs.csv'):
        key = line['relative_path']
        if not key.startswith('02_Struzinska/') or not key.endswith('.xlsx'):
            continue
        f = path/key
        if f.stat().st_size != int(line['file_bytes']) or hashlib.sha256(f.read_bytes()).hexdigest() != line['observed_SHA256']:
            raise ValueError('Source file differs from the manifest: '+key)
        files['DNA' if 'MOESM2' in key else 'RNA'] = f
    head, *rows = first_sheet(files['DNA'], 'mutation spectrum')
    genes = [next(c for c in head if head[c] == g) for g in ['ARID1A','PIK3CA']]
    dna = {}
    for r in rows:
        if not r.get('A'):
            continue
        key = int(r['A'])
        assert key not in dna
        dna[key] = ''.join(str(int(bool(r.get(c)))) for c in genes)
    head, *rows = first_sheet(files['RNA'], 'Raw RPKM data')
    rna = {int(v.split()[0]): c for c,v in head.items() if re.fullmatch(r'\d{3} - RPKM', v)}
    feats = {r.get('A'):r for r in rows if r.get('A')}
    ids = sorted(dna.keys() & rna.keys())
    assert (len(dna),len(rna),len(ids)) == (100,105,92)
    x = [[float(feats[r['feature']][rna[i]]) for r in weights] for i in ids]
    assert all(math.isfinite(v) for row in x for v in row)
    grp = [dna[k] for k in ids]
    groups = [[i for i,g in enumerate(grp) if g == k] for k in GROUPS]
    assert [len(h) for h in groups] == [29,19,14,30]
    return x, groups


def decisions(x, weights):
    a, p = [[float(q[k+'_weight']) for q in weights] for k in ['ARID1A','PIK3CA']]
    common = [(u+v)/2 for u,v in zip(a,p)]
    out = [[[0]*len(x) for _ in x] for _ in range(3)]
    for i, row in enumerate(x):
        for j in range(i):
            d = [(v>w)-(v<w) for v,w in zip(row,x[j])]
            for m,beta in zip(out,[a,p,common]):
                v = math.fsum(v*w for v,w in zip(d,beta))
                m[i][j] = (v>1e-12)-(v < -1e-12)
                m[j][i] = -m[i][j]
                assert m[i][j] != 0
    return out


def estimates(mats, g):
    def rate(m,u,v):
        return sum(m[i][j]>0 for i in g[u] for j in g[v])/(len(g[u])*len(g[v]))
    a,p,h = mats
    def test(a,p):
        return [(rate(a,1,0)+rate(a,3,2))/2,(rate(p,2,0)+rate(p,3,1))/2,rate(a,1,2),rate(p,2,1)]
    for label,vals in [('Separate',test(a,p)),('Shared',test(h,h))]:
        print(label, ' '.join(f'{k} {v:.2%}' for k,v in zip(['S_A','S_P','D_A','D_P'],vals)))
    tab = [sum((a[i][j]>0)==u and (p[i][j]<0)==v for i in g[1] for j in g[2])
           for u,v in [(True,True),(True,False),(False,True),(False,False)]]
    print('Both correct, A only correct, P only correct, both wrong:', *tab)
    same = sum(a[i][j]==p[i][j] for group in g for i in group for j in group if i<j)
    total = sum(math.comb(len(group),2) for group in g)
    print('Same tumor in direct pairs:',tab[1]+tab[2],'of',sum(tab))
    print('Same tumor within DNA groups:',same,'of',total)
    assert tab == [62,85,96,23] and (same,total)==(800,1103)
    assert sum(h[i][j]>0 for i in g[1] for j in g[2])==127


def intervals(mats, groups):
    import numpy as np
    rng = np.random.default_rng(2026122216)
    mult = np.zeros((N,92),dtype=float)
    for g in groups:
        sel = rng.choice(g,size=(N,len(g)),replace=True)
        np.add.at(mult,(np.arange(N)[:,None],sel),1)
    def rate(m,u,v):
        i,j = groups[u],groups[v]
        wins = m[np.ix_(i,j)]>0
        return ((mult[:,i]@wins)*mult[:,j]).sum(1)/(len(i)*len(j))
    def test(a,p):
        return np.array([(rate(a,1,0)+rate(a,3,2))/2,(rate(p,2,0)+rate(p,3,1))/2,rate(a,1,2),rate(p,2,1)])
    a,p,h = map(np.array,mats)
    sep,common = test(a,p),test(h,h)
    print('Conditional on frozen coefficients. 10,000 patient resamples.')
    for label,v,alpha in [('Separate',sep,.025),('Shared',common,.025),('Separate minus shared',sep-common,.05)]:
        print(label,f'{100*(1-alpha):g}% intervals')
        for k,xx in zip(['S_A','S_P','D_A','D_P'],v):
            lo,hi = np.quantile(xx,[alpha/2,1-alpha/2])
            print(f'  {k} {100*lo:.2f} to {100*hi:.2f}', 'pp' if alpha==.05 else '%')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions on')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('--intervals',action='store_true')
    args = p.parse_args()
    w = read_csv(ROOT/'scorer/Supplementary_Data_1_RNA_rules.csv')
    assert len(w)==len({t['feature'] for t in w})==118
    x,g = read_series(args.data,w)
    print('External paired tumors:',len(x),'groups:',[len(z) for z in g])
    m = decisions(x,w)
    estimates(m,g)
    if args.intervals:
        intervals(m,g)
