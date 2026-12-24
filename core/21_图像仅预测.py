"""只读封存参数、冻结特征、几何与质控标志。无外测表达入口。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from vision6 import *
check(TRA/'04_图像模型封存.json');check(ST/'02_几何指纹.json')
oc='--oc'in sys.argv
if oc:
    check(CHK/'05_外测锁定.json');assert js(CHK/'04_门槛.json')['通过']
    check(IMG/'01_OCCC特征.json')
else:check(IMG/'00_开发和外测特征.json')
mod=[load(TRA/('final_'+str(i)+'.npz'))for i in [0,1]]
targets=OC if oc else JP
saved=[]
for c in targets:
    assert all(c not in m['train']for m in mod)
    pr=make_predictions(c,mod)
    saved.append(arrays(PRED/(c+'.npz'),**pr))
    print('仅图像',c,pr['F'].shape[1],pr['T'].shape[1])
seal(PRED/('02_OCCC图像预测封存.json'if oc else '01_外测图像预测封存.json'),saved+[TRA/'04_图像模型封存.json',J/'21_图像仅预测.py'],'仅图像与坐标输入，含三窗。未按外测标记差选择模型。')
print('已封存',now())
