"""Post-draft score check. Does any single ordering agree with all strict pair choices?
Only frozen calls are read. Counts of overlapping combinations have no independent-trial meaning.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from core6 import *

A=read(BL/'s92_main.csv');D=[r for r in read(EV/'17_直接比较双向逐格.csv')if r['范围']=='主外部92']
assert len(A)==4186 and len(D)==266
case=lambda k:int(k[1:])-1
people=range(92);assert {(case(r['标本1']),case(r['标本2']))for r in A}==set(itertools.combinations(people,2))
row=sorted({r['仅A代号']for r in D});col=sorted({r['仅P代号']for r in D})
assert len(row)==19 and len(col)==14 and not set(row)&set(col)
def all3(m):
    return sum(m[i,j]==m[j,k]==m[k,i]for i,j,k in itertools.combinations(range(len(m)),3))
def all4(t):
    n,m=t.shape
    return sum(t[i,j]==t[g,h]==-t[i,h]==-t[g,j]for i,g in itertools.combinations(range(n),2)for j,h in itertools.combinations(range(m),2))
assert all3(np.array([[0,1,-1],[-1,0,1],[1,-1,0]]))==1
assert all3(np.sign(np.subtract.outer(range(5),range(5))))==0
assert all4(np.array([[1,-1],[-1,1]]))==all4(np.array([[-1,1],[1,-1]]))==1
assert all4(np.array([[-1,1],[-1,1]]))==0
rows=[]
for rule in 'AP':
    m=np.zeros((92,92),int)
    for d in A:
        i=case(d['标本1']);j=case(d['标本2']);v=int(d[rule+'方向'])
        assert v in (-1,1)
        m[i,j]=v;m[j,i]=-v
    assert ((m+m.T)==0).all()
    total=math.comb(92,3);n=int(all3(m))
    z=total-sum(math.comb(int(s),2)for s in (m>0).sum(axis=1))
    assert n==z==int(np.trace(np.linalg.matrix_power((m>0).astype(int),3)))//3
    rows.append([rule,'全92例的三人组合',92,total,n,z,n/total])
    mat=m[np.ix_(list(map(case,row)),list(map(case,col)))]
    for d in D:
        assert mat[row.index(d['仅A代号']),col.index(d['仅P代号'])]==int(d[rule+'对1错-1平0'])*(1 if rule=='A'else -1)
    total=math.comb(19,2)*math.comb(14,2);n=int(all4(mat))
    def alt(x):return sum(int(((a>0)&(b<0)).sum())*int(((b>0)&(a<0)).sum())for a,b in itertools.combinations(x,2))
    assert n==alt(mat)==alt(mat.T);z=alt(mat)
    rows.append([rule,'单独两组各取2人',33,total,n,z,n/total])
tab(QA/'16_两两输出次序核对.csv',['规则','组合','患者人数','组合数','枚举循环数','另算法循环数','循环占比'],rows)
print(rows)
