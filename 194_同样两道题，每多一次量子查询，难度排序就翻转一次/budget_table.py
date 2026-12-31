"""Rebuild the short reading table with the same interval tests as crossings.py."""
from pathlib import Path
import runpy
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
root=Path(__file__).resolve().parent
ns=runpy.run_path(str(root/'crossings.py'))
Z, direct=ns['Z'],ns['direct']
rows=[]
for q in range(49,88):
    a,b=direct(q,10000,1,1)
    assert -Z<a<=b<0
    k,l=(9999,9800) if q%2 else (9800,9999)
    assert direct(q,10000,1,k)[1]<a
    assert direct(q,10000,1,l)[0]>b
    scale=10**12
    lo=(a+Z)*scale//(2*Z)
    hi=(b+Z)*scale//(2*Z)+1
    assert hi==lo+1
    if q>49:
        assert hi<prev
        winner,other=('甲','乙') if q%2 else ('乙','甲')
        rows.append(f'| {q} | {winner} | {lo/10**10:.6f}% | {other} | {prev/10**10:.6f}% |')
    prev=hi
assert len(rows)==38
doc="""# 从第 50 次到第 87 次，谁的错误率更低

20,000 个开关，判断是否全部相同。若有例外，甲题允许有 1 个或 9,999 个少数位，乙题允许有 1 个或 9,800 个。每一行按同一个量子查询次数上限比较，错误率以最坏输入为准。

**读第一行即可理解全表。** 在 50 次查询时，乙可把错误率压到约 34.352449%。甲的最低错误率严格高于乙的精确最优值。甲也可以沿用 49 次的方案，故它的最优错误率有一个已知上界。表的最后一列给的是这一上界的近似数，不能当成甲的实际错误率。下一行甲乙互换。两列百分数均四舍五入至小数点后六位。

| 最多查询次数 | 更准的题 | 最优错误率约 | 另一题 | 另一题的错误率上界约 |
|---:|---|---:|---|---:|
"""+'\n'.join(rows)+"""

每次预算增加，两题的最优错误率都不会上升。两条曲线的上下次序连续变化 37 次。经典随机算法在两题上的最优错误率始终相同。

[简明说明](README.md)　[数学证明](proofs.html)　[本表复算程序](budget_table.py)

本表使用[直接整数区间递推](finite/proof.md)逐行确认两题在单种例外的理论最低值处一方通过、另一方失败。为计算表中首行的上界，还单独核对了第 49 次的结果。所有大小关系均在舍入前判断。结论依赖[最优性证明](rigid.md)，尚待独立人工复核。
"""
(root/'逐次对照.md').write_bytes(doc.encode())
print(rows[:2],rows[-2:])