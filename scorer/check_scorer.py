"""Stand-alone software check using synthetic columns, not observations on people."""
from pathlib import Path
import csv, hashlib, math, subprocess, sys, tempfile
HERE=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("Please run without -O")
sys.path.insert(0,str(HERE))
from score_pair import read_csv, score

def test():
    coef=HERE/'Supplementary_Data_1_RNA_rules.csv'
    assert hashlib.sha256(coef.read_bytes()).hexdigest()=='83a9b72ffbd986b49a215b9cac86261829b95e12ac48fcc8e624b76c2f0ce8b5'
    rule=read_csv(coef);names=list(rule)
    assert len(names)==118
    pairs={n:{'first':'0','second':'0'} for n in rule}
    assert all(r==(0,0.0)for r in score(pairs,rule).values())
    pairs['ACTN1']['first']='1'
    out=score(pairs,rule)
    for g,margin in [('ARID1A',0.006847324075917785),('PIK3CA',0.012314950794463332)]:
        assert out[g][0]==1 and math.isclose(out[g][1],margin,rel_tol=1e-13)
    reverse={k:{'first':v['second'],'second':v['first']}for k,v in reversed(list(pairs.items()))}
    assert score(reverse,rule)=={k:(-s,-z)for k,(s,z)in out.items()}
    for bad in ['','NaN','Inf','-Inf','not measured']:
        t=dict(pairs);t['ACTN1']=dict(first=bad,second='1')
        try:score(t,rule)
        except ValueError:pass
        else:raise AssertionError('Invalid value accepted')
    try:score(dict(list(pairs.items())[1:]),rule)
    except ValueError:pass
    else:raise AssertionError('Omitted gene accepted')
    with tempfile.TemporaryDirectory()as scratch:
        f=Path(scratch)/'test.csv'
        with f.open('w',encoding='utf-8-sig',newline='')as h:
            w=csv.writer(h);w.writerow(['feature','first','second'])
            for k,r in pairs.items():w.writerow([k,r['first'],r['second']])
        cmd=[sys.executable,'-B',str(HERE/'score_pair.py'),str(f)]
        result=subprocess.run(cmd,cwd=scratch,check=True,capture_output=True,text=True,timeout=10)
        assert [v.split()[:2]for v in result.stdout.splitlines()]==[['ARID1A','first'],['PIK3CA','first']]
        with f.open('a',encoding='utf8')as h:h.write('ACTN1,1,0\n')
        try:read_csv(f)
        except ValueError:pass
        else:raise AssertionError('Repeated name accepted')
    print('PASS 118 features, ties, signed margins, swapping, invalid values, omissions, duplicates, CLI')
if __name__=='__main__':test()
