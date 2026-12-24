"""Validate package files, supplied inputs or selected reconstructed CSVs. No network access."""
from pathlib import Path
import argparse,csv,hashlib,math,itertools,sys
root=Path(__file__).resolve().parent
def digest(f):
    with f.open('rb') as src:
        return hashlib.file_digest(src,'sha256').hexdigest()
def table(f):
    with f.open('r',encoding='utf-8-sig',newline='') as src:
        return list(csv.DictReader(src))
def compare(r,out):
    if digest(r)==digest(out):return True
    with r.open(encoding='utf-8-sig',newline='') as a,out.open(encoding='utf-8-sig',newline='') as b:
        for j,(x,y) in enumerate(itertools.zip_longest(csv.reader(a),csv.reader(b)),1):
            if x is None or y is None or len(x)!=len(y):
                raise ValueError(f'{out}, row {j}, shape differs')
            for k,(u,v) in enumerate(zip(x,y),1):
                if u==v: continue
                try:ok=j>1 and math.isclose(float(u),float(v),rel_tol=1e-8,abs_tol=1e-10)
                except ValueError:ok=False
                if not ok:raise ValueError(f'{out}, row {j}, column {k}, {u!r} vs {v!r}')
    return False
def validate(label,base,entries):
    problems=[]
    for e in entries:
        f=base/e['relative_path']
        if not f.is_file():problems.append('Missing '+str(f))
        elif f.stat().st_size!=int(e['file_bytes']) or digest(f)!=e['observed_SHA256'].lower():
            problems.append('Content mismatch '+str(f))
    if problems:raise ValueError('\n'.join(problems))
    print(label,'verified',len(entries))
def cohort_check(base):
    """Reconcile the sample mapping and the DNA panel as reported in the first section of the Supplementary Methods."""
    from collections import Counter
    from xml.etree import ElementTree as ET
    from zipfile import ZipFile

    root1 = base/'01_Bolton'
    def read(name):
        with (root1/name).open(encoding='latin1', newline='') as fh:
            return list(csv.DictReader(fh, delimiter=',' if name.endswith('csv') else '\t'))

    def missing(value):
        return value.strip().lower() in {'na', 'na.', 'n/a', '', 'none', 'missing', 'unknown', '8888', '9999'}

    clinical = {r['leukgen_sample_id']: r for r in read('clinical_fin_minimum.txt')}
    links = read('idMapping_RNA_clinical.csv')
    mapped = {r['leukgen_sample_id'] for r in links}
    wide = read('masterdf_wide_minimum.txt')
    cases = [r for r in wide if not missing(r['site'])]
    def patient(r):
        return clinical[r['TARGET_NAME']]['leukgen_individualid']

    freq = Counter(patient(r) for r in cases)
    matched = [r for r in cases if r['TARGET_NAME'] in mapped]
    groups = Counter(('missing' if missing(patient(r)) else
                      'repeated' if freq[patient(r)] > 1 else 'unique',
                      r['has_rna']) for r in matched)
    if (len(links), len(mapped), len(cases), len(matched)) != (200, 200, 421, 199):
        raise ValueError('Unexpected development link counts')
    if groups != {('unique', '1'): 197, ('repeated', '1'): 1, ('missing', '0'): 1}:
        raise ValueError('Unexpected identifier and RNA flag counts')
    print('Development: 200 sample links, 199 matched, 197 unique patients with RNA flags.')

    source = base/'02_Struzinska/13000_2023_1358_MOESM1_ESM.docx'
    with ZipFile(source) as z:
        xml = ET.fromstring(z.read('word/document.xml'))
    pars = [''.join(e.text or '' for e in p.findall('.//{*}t')).strip()
            for p in xml.findall('./{*}body/{*}p')]
    pars = [p for p in pars if p]
    i = pars.index('Gene panel used for DNA NGS analysis')
    terms = [x.strip() for x in pars[i+1].split(';') if x.strip()]
    if len(terms) != 727 or len(set(terms)) != 726 or terms.count('NT5C2') != 2:
        raise ValueError('Unexpected external DNA panel list')
    if not {'ARID1A', 'PIK3CA', 'PIK3R1', 'PTEN', 'TP53'} <= set(terms):
        raise ValueError('A study gene is absent from the listed targets')
    print('External DNA list: 727 entries, 726 distinct literal labels, NT5C2 appears twice.')


def rebuild_figures():
    """Recreate all numerical plotting inputs from local analysis outputs.

    No plot value is taken from the publication tables. The study diagram and
    three-variable illustration use four fixed CSV templates. Compare against
    the deposited data after reconstruction. Never change an original input.
    """
    from collections import Counter
    import io
    import numpy as np
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    X=root/'local'
    IN=X/'01_输入核验'
    DEV=X/'02_开发与封存'
    Q=X/'02_追加核验'
    EV=X/'04_外部评价'
    MT=X/'05_标本构成'
    RG=X/'06_显微分区'
    SC=X/'07_单核与单细胞'
    ST=X/'08_空间与图像'
    TRA=ST/'04_图像训练'
    CHK=ST/'06_图像评价'
    MOL=ST/'07_实测空间'
    MO=[r['编号'] for r in table(root/'support/空间按片重核可用块数.csv') if r['编号'].startswith('Mori_')]
    A=X/'sensitivity'
    Ya=X/'context'
    Yr=X/'review'
    source=root/'figures/data'
    fd=X/'plots/data'
    missing=[p.name for p in (DEV,EV,RG,CHK,Q,A,Ya,Yr,X/'specificity') if not p.is_dir()]
    if missing:
        raise ValueError('Complete the reconstruction first. Missing: '+', '.join(missing))
    if fd.resolve()!=fd:raise ValueError("Unexpected output path")
    fd.mkdir(parents=True,exist_ok=True)
    made=set()

    def write_to(p,content):
        if p.is_symlink() or p.parent!=fd or p.name in made:
            raise ValueError('Unexpected output name: '+p.name)
        if p.exists():
            if p.read_bytes()!=content:raise ValueError('Existing output differs: '+str(p))
        else:
            with p.open('xb') as f:f.write(content)
        made.add(p.name)
    def tab(p,header,obs,crlf=False):
        b=io.StringIO(newline='')
        w=csv.writer(b,lineterminator='\r\n' if crlf else '\n')
        w.writerow(header)
        for r in obs:
            assert len(r)==len(header)
            w.writerow(r)
        write_to(p,b.getvalue().encode('utf-8-sig'))
    def dat(n,p):
        write_to(fd/(n+'.csv'),p.read_bytes())
    def cp(n,obs):
        tab(fd/(n+'.csv'),list(obs[0]),[list(r.values()) for r in obs],True)
    def put(name,head,obs):
        tab(fd/(name+'.csv'),head.split(),obs)
    def get(directory,k):
        p,=directory.glob(f'{k:02d}_*.csv')
        return table(p)
    def cols(a,h):return [a[x]for x in h.split()]
    def load(p):
        with np.load(p,allow_pickle=False)as z:return {k:z[k]for k in z}
    def four(labels):return [int(np.sum(labels==k))for k in ['00','10','01','11']]
    # Patient counts and case order are derived before plotting.
    q=load(EV/'01_外部参照.npz')
    b=load(IN/'06_仅开发.npz')
    development=np.array(['00','10','01','11'])[b['y'][:,0]+2*b['y'][:,1]]
    c=[['Development',*four(development)],['External',*four(q['g'])],
       ['Recurrent',*four(q['gre'][q['rec']])]]
    assert [a[1:] for a in c]==[[71,45,27,54],[29,19,14,30],[3,7,3,14]]
    assert [int(a['保留数']) for a in get(IN,2)]==[437,421,416,413,412,197]
    assert list(map(int,cols(get(EV,2)[8],'均无 仅A 仅P 均有')))==c[2][1:]
    put('S1_cases','cohort neither Aonly Ponly both',c)
    put('S1_variants','gene patients entries targetPatients targetEntries frameshift nonsense missense spliceOrOther inFrame',[
        cols(a,'基因 有记录人数 记录数 指定类型至少一次人数 指定类型记录数 移码插缺条目 无义条目 错义条目 剪接或其他条目 框内插缺条目')for a in get(IN,13)if a['人群']=='全部有该基因记录'])
    put('S8_sites','site rule metric n pairs wins ties estimate',[cols(a,'留出来源 目标 层 例数 对数 对 平 一致率')for a in get(DEV,1)if a['训练']=='main'and a['层']in('S','D')])
    u=load(DEV/'09_千轮联合置换.npz')
    v=[]
    for n,k in enumerate('AP'):
        for j in (5,3):
            y=np.nanmean(u['sim'][:,n,:,j],axis=1);value=np.nanmean(u['obs'][n,:,j])
            v.extend([[k,u['h'][j],i,z]for i,z in enumerate(np.r_[value,y])])
    put('S8_null','rule metric round estimate',v)
    put('F2_estimates','rule metric level estimate lo hi valid',[cols(a,'规则 指标 区间水平 估计 下限 上限 有效重抽次数')for a in get(EV,6)])
    put('F2_decompose','rule stratum pairs wins ties totalWeight contribution',[cols(a,'规则 层 对数 胜 平 总体权重 对T减D贡献')for a in get(EV,7)])
    for s,c in [('F2','主外部92'),('S2','Dai27')]:
        z=[a for a in get(EV,17)if a['范围']==c]
        u,v=[sorted(set(a[r]for a in z))for r in ['仅A代号','仅P代号']]
        assert len(u)*len(v)==len(z)
        put(s+'_matrix','i j A P',[[u.index(a['仅A代号'])+1,v.index(a['仅P代号'])+1,*cols(a,'A对1错-1平0 P对1错-1平0')]for a in z])
    put('S9_sensitivity','method rule metric estimate lo hi valid',[cols(a,'方案 目标 指标 估计 下限 上限 有效重复')for a in get(EV,19)if a['指标']in('S','D')])
    put('S9_compare','method ref rule metric diff lo hi valid',[cols(a,'新方案 参照 目标 指标 新减旧 下限 上限 有效重复')for a in get(EV,20)if a['指标']in('S','D')])
    put('S9_shuffle','rule metric diff q025 q50 q975 ge repeats',[cols(a,'目标 比较 固定减普通 随机P2.5 随机中位 随机P97.5 随机不低于固定次数 总轮次')for a in get(EV,23)if a['比较']in('S','D')])
    put('S9_preference','condition rule group cases pairs score lo hi valid',[cols(a,'条件 规则')+['mean' if a['同组']=='四组等权'else a['同组']]+cols(a,'有可比对人数 对数 较高方得分 95%下限 95%上限 有效重抽')for a in get(MT,1)])
    put('S5_anchor','group rule n low high diff deleteMin deleteMax',[cols(a,'固定组 规则 合格数 面对低比例 面对高比例 选择差 删后最小差 删后最大差')for a in get(MT,8)if a['条件']=='gap10'])
    h={'自身间质':'paired','共同间质':'common','自体上皮':'control'}
    put('S10_comp','set type rule tumors pairs flipsOne flipsTwo score deleteMin deleteMax',[[a['范围'][:-1],h[a['条件']],*cols(a,'规则 肿瘤编号数 对数 左10翻转 左30翻转 平均变动 删编号最小 删编号最大')]for a in get(RG,8)])
    put('S10_perm','rule observed q025 q50 q975 n',[cols(a,'规则 原配 P2.5 中位 P97.5 重排数')for a in get(RG,9)if a['范围']=='16组'and a['删除']=='全'])
    r=[a for a in get(SC,5)if [a[k]for k in ['研究','分组','参照','方式','替换份额']]==['Mori','base','跨供者','原计数','0.2']]
    z=sorted(set(a['供者']for a in r));assert len(z)==6
    put('S5_cells','rule donor E F delta',[[a['方向'],z.index(a['供者'])+1,*cols(a,'上皮替换变动 成纤维替换变动 额外变动')]for a in r])
    put('S2_loo','group DA DP both',[cols(a,'组 DA DP 同时正确')for a in get(EV,14)if a['范围']=='Dai27'])
    put('S2_external','cohort rule metric n estimate',[cols(a,'范围 规则 指标 对数 估计')for a in get(EV,16) if a['范围']=='Dai27'])
    # Integrate over open intervals. Direction changes occur at boundaries.
    intervals=get(RG,13);path0=get(RG,11);paths=[]
    for mode,eng in [('分配','allocation'),('共同','shared')]:
        for t in 'AP':
            ref={(a['编号1'],a['编号2']):int(a['参照'])for a in path0 if a['路径']==mode and a['规则']==t}
            assert len(ref)==120
            points=Counter()
            for a in intervals:
                if a['路径']!=mode:continue
                if int(a[t])*ref[a['编号1'],a['编号2']]==-1:
                    points[float(a['开区间左'])]+=1;points[float(a['开区间右'])]-=1
            x0,x1=(-.2,.2)if mode=='分配'else (0.,.5)
            points[x0]+=0;points[x1]+=0
            keys=sorted(points);curr=0;area=0
            for l,m in zip(keys,keys[1:]):
                curr+=points[l];area+=curr/120*(m-l)
                if points[l]==0 and l!=keys[0]:paths[-1][3]=m
                else:paths.append([eng,t,l,m,curr/120])
            assert curr+points[keys[-1]]==0
            a=next(a for a in get(RG,12)if a['范围']=='16组'and a['删除']=='全'and a['路径']==mode and a['规则']==t)
            assert abs(area/(x1-x0)-float(a['平均长度份额']))<1e-10,(area,a)
    put('S3_paths','path rule start end rate',paths)
    put('S3_spatial','section rule blocks repeats hi lo diff',[[MO.index(a['切片'])+1,*cols(a,'规则 每批块 轮次 换高变动 换低变动 额外变动')]for a in get(MOL,5)if a['方式']=='完整换区'])
    images=[]
    for d,num,tag in [(TRA,1,'AU'),(CHK,1,'JP'),(CHK,6,'OC')]:
        for i,a in enumerate(get(d,num)):
            images.append([tag,i+1,int(a['人审']=='图像质量受限'),*cols(a,'完整块 三窗块 基础 增强 增强减基础 对齐减错移')])
    put('S4_image','site case flag full common base enhanced gain shift',images)

    # Within-group agreement, restrictions on training and permutations.
    orig=table(Q/'01_alignment.csv');train0=table(Q/'10_joint_training_permutations.csv');pair0=table(Q/'17_matched_resampling.csv')
    def one(tab0,**where):
        out=[r for r in tab0 if all(str(r[k])==v for k,v in where.items())];assert len(out)==1
        return out[0]
    g4=[]
    for tag,key,label0 in [('primary','00','Neither'),('primary','10','ARID1A only'),('primary','01','PIK3CA only'),('primary','11','Both'),('primary','W','All primary'),('rec27','W','Recurrent series')]:
        t=one(orig,series=tag,comparison=key)
        g4.append([label0,*[t[k]for k in ('participants','same','pairs','same_rate','lo_same','hi_same','level')]])
    tab(fd/'F3_profiles.csv',['label','people','same','pairs','rate','lo','hi','level'],g4)
    g4=[]
    for tag,label0 in [('primary','Primary'),('rec27','Recurrent series')]:
        t=one(train0,series=tag,metric='W_same')
        g4.append([label0,*[t[k]for k in ('observed','q025','median','q975','atleast')]])
    g4[0][0]='Primary, all 197'
    g4[1][0]='Recurrent, all 197'
    permutations=table(A/'07_same_source_permutations.csv')
    assert len(permutations)==1001
    for index, r in enumerate(table(A/'07_same_source_summary.csv')[1:3],1):
        tag='Primary, '+('standard' if index==1 else 'matched')+' 173'
        count=sum(float(v[r['method']])>=float(r['observed'])for v in permutations[1:])
        g4.insert(index,[tag,r['observed'],r['q025'],r['median'],r['q975'],count])
    tab(fd/'F3_shuffle.csv',['label','rate','lo','center','hi','atleast'],g4,True)
    g4=[]
    for k,label0 in [('W_same','Same choice, same records'),('D_same','Same choice, opposite records'),('D_A','Correct ARID1A choice'),('D_P','Correct PIK3CA choice'),('D_joint_correct','Both correct'),('D_both_wrong','Both incorrect')]:
        r0=one(pair0,measure=k)
        g4.append([label0,*[r0[t]for t in ('five','matched','difference','q025','q975')]])
    tab(fd/'F3_paired_change.csv',['label','ordinary','matched','rate','lo','hi'],g4)

    # Mutation records, amino acid substitutions, alternative models and checks.
    cohs=[('Bolton','DNA set','Bolton'),('Chao','reported plus PTEN coding','Chao'),('MSK-50K','one primary','MSK-50K'),('Ye','listed IDs only','Ye')]
    dna=table(Ya/'19_intervals.csv');flg=table(Ya/'09_exact.csv')
    f4=[];f5=[]
    for nm0,typ,short in cohs[:1]+[('Struzinska','DNA set','Stružinská')]+cohs[1:]:
     q0=[r for r in dna if (r['cohort'],r['scope'])==(nm0,typ)]
     for lv in ['00','10','01','11']:
      a1,=[r for r in q0 if r['level']==lv and r['metric']=='either_extra']
      f4.append(dict(study=short,**a1))
     if nm0!='Struzinska':
      q,=[r for r in flg if (r['cohort'],r['scope'],r['A'])==(nm0,typ,'all')]
      for m in ['listed_among_any_P','listed_among_any_P_or_extra']:
       a1,=[r for r in q0 if r['level']=='A=all'and r['metric']==m]
       assert a1['k']==q['listed12']
       f5.append(dict(study=short,series_n=q['n'],**a1))
    cp('F4_context',f4);cp('F5_capture',f5)
    dat('F4_restrictions',Yr/'04_external_W.csv');dat('F4_extra',Ya/'02_direct.csv');dat('F4_bygroup',Yr/'11_profiles.csv')
    cp('F5_select',[r for r in table(Ya/'17_target.csv')if r['left']=='H' and r['right']=='O'and r['scope']=='all'])
    dat('F5_without',Ya/'24_target_exclude.csv');dat('F5_sites',Ya/'18_target_sites.csv')
    dat('F6_scalar',A/'06_scalar_intervals.csv');dat('F6_auc',A/'06_all_aucs.csv');dat('F6_cycles',Yr/'14_cycles.csv')
    dat('S11_qc',Yr/'06_rna_qc.csv');dat('S11_qc_summary',Yr/'07_rna_summary.csv');dat('S11_nuclei',Yr/'09_nuclear.csv')
    dat('S12_planning',Yr/'01_planning.csv')
    dat('S8_weights',A/'03_weighting.csv')
    dat('S6_power',A/'01_power/power.csv')
    dat('F2_shared',X/'specificity/01_concordance.csv')
    dat('F6_stability',X/'specificity/07_stability.csv')
    assert len(made)==43
    fixed=['F1_nodes','F1_edges','S7_example','S7_edges']
    for key in fixed:dat(key,source/(key+'.csv'))
    assert made=={p.name for p in source.glob('*.csv')}=={p.name for p in fd.glob('*.csv')}
    identical=sum(compare(source/key,fd/key)for key in sorted(made))
    print('Plot tables: 43 reconstructed, 4 fixed templates,',identical,'of 47 byte-identical')
    print('To render these files: Rscript --vanilla figures/Figures.R local/plots')



def export_supplements():
    """Rebuild the CSV sources for Supplementary Data 1–16. No patient rows."""
    local = root / 'local'
    out = local / 'supplementary'
    ev = '04_外部评价'
    direct = '12_事后直接比较对照'
    added = '02_追加核验'
    metadata = [
        # Stem, data rows and publication SHA-256. Hashes are for checks only.
        ('Supplementary_Data_1_RNA_rules', 118, '83a9b72ffbd986b49a215b9cac86261829b95e12ac48fcc8e624b76c2f0ce8b5'),
        ('Supplementary_Data_2_Sensitivity', 324, '69599d06b5c40b54f49c925743b13dbb9148818249730d7e9c03c0e8c1c21267'),
        ('Supplementary_Data_3_Paired_differences', 360, '47b0422ca785a86ffa0abb086621cadf771147181d608679dfce648c71b1d216'),
        ('Supplementary_Data_4_Contributors', 144, '9edb4c15dd71382075098348199716aa9a78af3278d5bfb6f016e6dc32759b9a'),
        ('Supplementary_Data_5_Post_hoc_sources', 8, '0c91e65dbdb02a72091ccd8492507f0b451170e135221464bd0f9272f33dd6c1'),
        ('Supplementary_Data_6_Post_hoc_direct', 18, 'e6713436e3fec0ca65997f5a36a31d3a7c6fe8fc721e13486f1460be1111b7ee'),
        ('Supplementary_Data_7_Inputs', 44, '14667bc1aefe92c10650b13cb918cb7b839df84ac331083ac26162a92fd1418a'),
        ('Supplementary_Data_8_Shared_choices', 18, '192298ed7bae4ec4a8401672deebad690b6266b903c188b6338bdd8a046c54db'),
        ('Supplementary_Data_9_Robustness', 61, 'a90e5e46b54814c56ff67f009adc934975c376507462768ce375669b4c93e502'),
        ('Supplementary_Data_10_Matching', 94, '2716b14a17889f52a40dcd2a578d81d7fefd61d2e6b9e46f3de25cb1bd27c69a'),
        ('Supplementary_Data_11_Model_controls', 120, 'bac4465b1b5290baad5296f2dfa0b21af69e1a3f9cb0a3a07b2f5ee6db4b6639'),
    ]
    written, different = set(), []
    def read(folder, n):
        p, = (local/folder).glob(f'{n:02d}_*.csv')
        return table(p)

    def emit(n, fields, data):
        stem, size, expected = metadata[n-1]
        p = out/(stem+'.csv')
        if len(data) != size:
            raise ValueError(f'{p.name}: expected {size} rows, got {len(data)}')
        if fields is None:  # union in first-appearance order
            columns = list(dict.fromkeys(k for row in data for k in row))
            data = [[row.get(k, '') for k in columns] for row in data]
        else:
            columns = fields.split()
        if any(len(row) != len(columns) for row in data):
            raise ValueError(f'Column count: {stem}')
        out.mkdir(parents=True, exist_ok=True)
        with p.open('w', newline='', encoding='utf-8-sig') as f:
            w = csv.writer(f, lineterminator='\n')
            w.writerow(columns)
            w.writerows(data)
        written.add(p)
        if digest(p) != expected:
            different.append(p.name)

    # Recreate the scorer from the retrained coefficients, not the frozen copy.
    meta = {r['原文符号']: r for r in read('01_输入核验', 5)}
    coef = []
    for r in read('02_开发与封存', 4):
        symbol = r['输入']
        m = meta[symbol]
        if m['主规则118'] == '1':
            coef.append([symbol, m['GENCODE版本号'], m['染色体'], r['A_main'], r['P_main']])
    emit(1, 'feature GENCODE_26_id chromosome ARID1A_weight PIK3CA_weight', coef)

    names = {
        'main': 'Primary',
        'self': 'Own transcript',
        '139': '139 features',
        '141': '141 features',
        'noCOEUR': 'Omit COEUR',
        'equal': 'Equal sources',
        'pre190': 'Untreated at collection',
        'noDist171': 'Also omit known distant',
        'lambda0.1': 'Penalty 0.1',
        'lambda10': 'Penalty 10',
        'five': 'Five sources',
        'fixed': 'Matched training',
        'noPtext': 'Omit text entry',
        'noTP53': 'TP53 unrecorded',
        'complete': 'Fraction known',
        'gap10': 'Within 10 pp',
        'gap5': 'Within 5 pp',
        'depth125': 'Depth ratio ≤1.25',
    }
    definitions = {
        'C0': 'other record absent', 'C1': 'other record present',
        'B': 'both against neither', 'D': 'single records against each other',
        'S': 'C0 and C1 equally weighted', 'Sw': 'C0 and C1 weighted by pair count',
        'T': 'overall', 'T-D': 'overall minus direct', 'S-D': 'equal backgrounds minus direct'
    }
    gene = {'A': 'ARID1A', 'P': 'PIK3CA'}
    def percent(x):
        return format(100*float(x), '.10f') if str(x).strip() else ''
    def bounds(r, estimate='估计', lo='下限', hi='上限', count='有效重复'):
        return [percent(r[k]) for k in [estimate, lo, hi]] + [r[count]]

    primary = []
    for r in read(ev, 19):
        m, h = r['方案'], r['指标']
        level = 97.5 if m == 'main' and h in ('S', 'D') else 95
        unit = 'percentage points' if '-' in h else 'percent'
        primary.append([m, names[m], gene[r['目标']], h, definitions[h], unit, level, *bounds(r)])
    emit(2, 'analysis setting target measure definition unit interval_percent estimate lower upper bootstrap_draws_used', primary)

    diffs = []
    for r in read(ev, 20):
        m, base = r['新方案'], r['参照']
        diffs.append([m, names[m], base, names[base], gene[r['目标']], r['指标'], 95, *bounds(r, '新减旧')])
    emit(3, 'analysis setting reference reference_setting target measure interval_percent difference_pp lower_pp upper_pp bootstrap_draws_used', diffs)

    fields = '目标人数 对照人数 对数 胜 平 负 目标最大复用 对照最大复用'.split()
    groups = [[r['方案'], names[r['方案']], gene[r['目标']], r['层'], *[r[k] for k in fields]] for r in read(ev, 18)]
    emit(4, 'analysis setting target stratum recorded_cases comparison_cases pairs wins ties losses max_pairs_per_recorded_case max_pairs_per_comparison_case', groups)

    weights = {r['来源']: r['权重'] for r in read(direct, 2) if r['训练方案'] == '全来源'}
    held = [[r['来源'], r['仅A'], r['仅P'], percent(weights.get(r['来源'], 0)),
             r['可作对数'], r['对'], r['平'], r['错'], percent(r['一致率'])] for r in read(direct, 1)]
    emit(5, 'source_held_out A_only P_only weight_in_full_fit_percent held_out_pairs correct ties incorrect held_out_concordance_percent', held)

    series = {'s92': 'Primary external', 'r29': 'Recurrent pretreatment'}
    diff, refit = read(direct, 8), read(direct, 9)
    controls = []
    for z in read(direct, 7):
        cohort, tag = z['队列'], z['方案']
        interval = 'External resampling' if cohort == 's92' else 'No interval'
        head = [series[cohort], tag, interval]
        block = [[*head, 'Concordance', 'percent', z['对数'], z['对'], z['平'], z['错'], '', '',
                  *bounds(z, count='有效轮数')]]
        for r in diff:
            if r['队列'] == cohort and r['方案'] == tag:
                block.append([*head, 'Difference from '+r['原任务'], 'percentage points', z['对数'],
                              '', '', '', r['改对'], r['改错'], *bounds(r, '差值', count='有效轮数')])
        controls.extend(block)
        if cohort == 's92':
            for r in refit:
                if r['方案'] != tag:
                    continue
                task = r['原任务或本身']
                key = 'Concordance' if task == 'Direct concordance' else 'Difference from '+task
                base, = [v for v in block if v[3] == key]
                controls.append([*base[:2], 'Refit and external resampling', *base[3:11],
                                 *bounds(r, '估计或差值', '分位下限', '分位上限', '有效轮数')])
    emit(6, 'cohort analysis interval_conditional_on measure unit pairs correct ties incorrect corrected introduced estimate lower_95 upper_95 draws_used', controls)
    # This source inventory is fixed, not estimated.
    emit(7, None, table(root/'support/inputs.csv'))

    def named(v):
        return 'group_'+v if v in ('00', '01', '10', '11') else v
    alignment = read(added, 1)
    for ext in (2, 3):
        supplement = read(added, ext)
        for row in alignment:
            for item in supplement:
                if all(row[k] == item[k] for k in ('series', 'comparison')):
                    for k, v in item.items():
                        row.setdefault(k, v)
    for row in alignment:
        row['comparison'] = named(row['comparison'])
    emit(8, None, alignment)

    def stack(n, specs):
        merged = []
        rename = {'comparison':'contrast', 'W_rate':'same_rate', 'participants':'people'}
        for part, analysis, series_label in specs:
            for src in read(added, part):
                rec = {'analysis':analysis}
                if series_label:
                    rec['series'] = series_label
                for k, v in src.items():
                    k = rename.get(k, k)
                    rec[k] = named(v) if k == 'contrast' else v
                merged.append(rec)
        emit(n, None, merged)
    stack(9, [(4,'primary_restrictions','primary'), (19,'profile_weighting',''),
              (5,'site_holdout','development'), (20,'site_average','development')])
    stack(10, [(12,'main_refit','primary'), (14,'paired_training_fixed_rules',''),
               (17,'paired_training_both_resampled','primary'), (15,'paired_training_random_controls','')])
    stack(11, [(10,'shuffled_training_labels',''), (8,'model_estimate',''), (9,'model_difference','')])

    # The reference tree supplies filenames and checks, not source values.
    # Do not copy patient-level intermediates or individual simulation batches.
    folders = {'sensitivity':12, 'context':13, 'review':15, 'specificity':16}
    hotspot = {9, 10, 11, 12, 13, 17, 18, 24}
    for folder, number in folders.items():
        base = root/'reference'/folder
        for check in sorted(base.rglob('*.csv')):
            rel = check.relative_to(base)
            p = local/folder/rel
            n = 14 if folder == 'context' and int(rel.name[:2]) in hotspot else number
            dest = out/f'Data_{n}'/rel
            if not compare(check, p):
                different.append(dest.relative_to(out).as_posix())
            dest.parent.mkdir(exist_ok=True, parents=True)
            dest.write_bytes(p.read_bytes())
            written.add(dest)
    if len(written) != 81:
        raise ValueError('Supplementary data: expected 81 CSVs')
    print('Supplementary Data 1-16:', len(written), 'CSV sources;', len(written)-len(different), 'byte-identical')
    if different:
        print('Review non-identical CSVs for rounding or platform differences:', ', '.join(different))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--package',action='store_true')
    ap.add_argument('--data',type=Path)
    ap.add_argument('--counts',type=Path)
    ap.add_argument('--extra',type=Path)
    ap.add_argument('--outputs',action='store_true')
    ap.add_argument('--figures',action='store_true',help='After full analysis, rebuild plot data in local/plots/data and compare to published tables')
    ap.add_argument('--tables',action='store_true',help='Assemble the CSV sources for Supplementary Data 1-16 from a full run')
    opt=ap.parse_args()
    if not any(vars(opt).values()):ap.error('Use --package, --data, --counts, --extra, --outputs, --figures or --tables')
    if opt.package:validate('Package files',root,table(root/'manifest.csv'))
    if opt.data:
        validate('Source files',opt.data,table(root/'support/inputs.csv'))
        cohort_check(opt.data)
    if opt.counts:validate('Count sources',opt.counts,table(root/'support/count_sources.csv'))
    if opt.extra:validate('Additional sources',opt.extra,table(root/'context/sources.csv'))
    if opt.figures:rebuild_figures()
    if opt.tables:export_supplements()
    if opt.outputs:
        p=root/'reference';refs=sorted(p.rglob('*.csv'))
        if len(refs)!=83:raise ValueError('Incomplete reference tree')
        equal=sum(compare(q,root/'local'/q.relative_to(p))for q in refs)
        print('Reference CSVs passed',len(refs),'including',equal,'byte-identical files')
if __name__=='__main__':main()
