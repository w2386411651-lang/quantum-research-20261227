const fs=require('fs'),path=require('path')
const deps=path.resolve(__dirname,'../../tmp/critical_render/node_modules')
const katex=require(deps+'/katex'),md=require(deps+'/markdown-it')({html:false,linkify:false,typographer:false})
const read=f=>fs.readFileSync(f,'utf8')
const names=[["README", "先看结果与限制"], ["example/proof", "40 位上为什么恰好要 9 次"], ["synthesis", "从概率反推查询步骤"], ["general", "任意有限组的整数答案"], ["speed", "最优时间处的严格性"], ["control/proof", "不依赖切换次数的取整"], ["finite", "全重量的有限判定"], ["sdp/proof", "编译器和见证核验"], ["phase/proof", "逐地址检查补串符号"], ["grid", "连续常数的上下界"], ["polynomial", "何时只用一个多项式"], ["support", "整函数的严格性和唯一性"], ["cluster/proof", "两组恰好 60 次的实例"], ["prior/README", "前期 · 先看结果与限制"], ["prior/integer", "前期 · 12 组精确整数答案"], ["prior/rounding", "前期 · 何时可以直接取整"], ["prior/gap", "前期 · 一个额外数量的代价"], ["prior/blocks", "前期 · 反转换来多大差距"], ["prior/central/proof", "前期 · 均分时的精确答案"], ["prior/example/proof", "前期 · 1,116 个区间的下界"], ["prior/asymptotic/proof", "前期 · 第二个数量很大时"], ["prior/plan", "前期 · 本轮问题和改动记录"], ["prior/prior/README", "前期 · 读者说明与复核方法"], ["prior/prior/flip", "前期 · 连续 37 次翻转"], ["prior/prior/lifting", "前期 · 如何多保留一种例外"], ["prior/prior/rigid", "前期 · 为何所有输入都被限制"], ["prior/prior/two", "前期 · 任意两个固定数量"], ["prior/prior/windows", "前期 · 固定数量也能反复换位"], ["prior/prior/many", "前期 · 任意固定有限集合"], ["prior/prior/bands/proof", "前期 · 十组数值区间"], ["prior/prior/finite/proof", "前期 · 所有正错误预算的判号"], ["prior/prior/finite/square", "前期 · 为什么偶尔会多一段"], ["prior/prior/stability/proof", "前期 · 定量下界和有限查询数"], ["prior/prior/plan", "前期 · 初始问题与后续变动"], ["prior/prior/prior/README", "前期 · 结果与复核方法"], ["prior/prior/prior/extension", "前期 · 1 位与 9 位为何分开"], ["prior/prior/prior/theorem", "前期 · 不等错误要求的判据"], ["prior/prior/prior/single", "前期 · 什么时候多一层才有影响"], ["prior/prior/prior/example/proof", "前期 · 614 位的最坏错误率"], ["prior/prior/prior/limit/proof", "前期 · 1 位或 3 位的极限"], ["prior/prior/prior/stages", "前期 · 奇偶判断的四段变化"], ["prior/prior/prior/bias/proof", "前期 · 平均正确率的精确解"], ["prior/prior/prior/plan", "前期 · 研究计划与变更"], ["prior/prior/prior/prior/README", "前期 · 主要结论与复核方法"], ["prior/prior/prior/prior/case614", "前期 · 614 位问题的 28 次下界和构造"], ["prior/prior/prior/prior/cut", "前期 · 所有长度上的精确判据"], ["prior/prior/prior/prior/limit/proof", "前期 · 固定尾层数的渐近常数"], ["prior/prior/prior/prior/examples/proof", "前期 · 18 例的上下界证书"], ["prior/prior/prior/prior/model", "前期 · 单端和双端旋转模型"], ["prior/prior/prior/prior/correct", "前期 · 误差如何精确消除"], ["prior/prior/prior/prior/general", "前期 · 任意固定集合的极限"], ["prior/prior/prior/prior/levels/layers", "前期 · 附录 · 层上正交分解"], ["prior/prior/prior/prior/levels/rotation", "前期 · 附录 · 分级变换的必要性"], ["prior/prior/prior/prior/prior/README", "前期 · 结论与复核路线"], ["prior/prior/prior/prior/prior/threshold", "前期 · 平均正确率与精确分界"], ["prior/prior/prior/prior/prior/law", "前期 · 起点的统一估计"], ["prior/prior/prior/prior/prior/exact", "前期 · 有限范围的等价判据"], ["prior/prior/prior/prior/prior/window", "前期 · 两个极限与临界台阶"], ["prior/prior/prior/prior/prior/central/proof", "前期 · 质心、舍入和对数乘积"], ["prior/prior/prior/prior/prior/compare/proof", "前期 · 1,788 组有限证书"], ["prior/prior/prior/prior/prior/tails/proof", "前期 · 另一种固定比例推导"], ["prior/prior/prior/prior/prior/earlier/README", "前期 · 596 位问题的独立短证"], ["prior/prior/prior/prior/prior/earlier/example", "前期 · 298 次的直接构造"], ["prior/prior/prior/prior/prior/full/proof", "前期 · 全指定问题的解析构造"]]
let mathCount=0
const index=new Map(names.map(([n],i)=>[n+'.md','c'+(i+1)]))
const xhtml=s=>s.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;')
let nav='',body=''
for(let [num,[f,title]] of names.entries()){
 const source=read(f+'.md').replaceAll('\\(',()=> '$').replaceAll('\\)',()=> '$').replaceAll('$env:', 'LITERAL_DOLLAR_ENV').replaceAll('\\[',()=> '$$').replaceAll('\\]',()=> '$$')
 const id='c'+(num+1)
 const label=(num+1).toString().padStart(2,'0')
 let equations=[]
 const protect=source.replace(/\$\$([\s\S]+?)\$\$|\$([^$\n]+)\$/g,(_,block,line)=>{
   let t=(block||line).trim().replaceAll('\\mathbb1','\\mathbf{1}')
   const macro={'\\Tr':'\\operatorname{Tr}','\\ket':'\\left|#1\\right\\rangle','\\bra':'\\left\\langle#1\\right|'}
   let code
   try{code=katex.renderToString(t,{throwOnError:true,displayMode:!!block,macros:macro,strict:'ignore',trust:false})}
   catch(e){console.log(f,e.message,t.slice(0,170));process.exit(1)}
   let n=equations.push(code)-1
   mathCount++
   return 'EQMATH'+n+'X'
 })
 if(protect.includes('$'))throw Error('unpaired math '+f)
 let n=0
 const h=md.render(protect).replaceAll('LITERAL_DOLLAR_ENV',()=>'$env:').replace(/EQMATH([0-9]+)X/g,(_,t)=>equations[Number(t)]).replace(/href="([^"]+)"/g,(_,link)=>{
    if(link.startsWith('https://'))return _
    const to=path.posix.normalize(path.posix.join(path.posix.dirname(f),decodeURIComponent(link)))
    if(to==='proofs.html')return 'href="#start"'
    if(index.has(to))return 'href="#'+index.get(to)+'"'
    if(to!=='SHA256.json' && to!=='verify.py' && !to.endsWith('determinant_check.py') && !to.endsWith('independent.py') && !to.endsWith('完整方法.html') && !fs.existsSync(to))throw Error('missing link '+f+' => '+to)
    return 'href="'+encodeURI(to)+'"'
 }).replaceAll('<h2>',()=>'<h2 id="'+id+'s'+(++n)+'">')
 nav+='<a href="#'+id+'"><b>'+label+'</b>'+title+'</a>'
 body+='<article id="'+id+'"><div class="id">'+label+' &nbsp; / &nbsp; '+(f.startsWith('prior/')?'前期证明':'研究手稿')+'<a href="#start">返回目录 ↑</a></div>'+h+'</article>'
}
const katexCSS=read(deps+'/katex/dist/katex.min.css').replace(/src:url\(([^)]+\.woff2)\)[^}]+/g,(_,url)=>'src:url(data:font/woff2;base64,'+fs.readFileSync(deps+'/katex/dist/'+url).toString('base64')+') format("woff2")')
const style=String.raw`
:root{--ink:#112f3a;--green:#006659;--line:#cadad6;--muted:#536c72;font:17px/1.88 'Microsoft YaHei','PingFang SC',sans-serif;color:var(--ink);background:#f6f8f6}
*{box-sizing:border-box}
body{margin:0 auto;max-width:1360px;padding:42px;display:grid;grid-template-columns:262px minmax(0,1fr);gap:40px}
a{color:var(--green);text-underline-offset:.23em}
nav{position:sticky;top:24px;align-self:start;max-height:calc(100vh - 55px);overflow:auto;padding:0 10px 14px 0}
nav a,nav strong{display:block;text-decoration:none;font-size:.855rem;border-bottom:1px solid var(--line);padding:6px 5px}
nav strong{font-size:1.04rem}
nav b{display:inline-block;font:normal .78rem monospace;color:var(--muted);width:32px}
nav a:hover{background:#e0eee9}
main{min-width:0}
header{color:#fff;background:var(--ink);padding:38px clamp(22px,4vw,55px)}
header h1{font-size:clamp(1.65rem,3vw,2.35rem);margin:10px 0 19px}
header div{font-size:.85rem;color:#a6ded1;letter-spacing:.08em}
header p{color:#e4efed;margin:8px 0}
article{background:white;padding:34px clamp(20px,4vw,55px);border-bottom:3px solid var(--green);margin:24px 0 0;overflow-wrap:anywhere}
.id{font-size:.84rem;color:#546e78;font-weight:600;border-bottom:1px solid var(--line);padding-bottom:10px;letter-spacing:.07em}
.id a{float:right;text-decoration:none;letter-spacing:normal}
h1,h2,h3{line-height:1.48}
h1{font-size:1.65rem}
h2{font-size:1.28rem;color:var(--green);margin-top:1.8em}
h3{font-size:1.1rem}
p,li{margin:.8em 0}
p:has(>.katex-display){line-height:1.76}
.katex{font-size:1.07em}
.katex-display{overflow:auto hidden;margin:.8em 0;padding:.7em .35em;background:#f7faf9}
.katex-display>.katex{display:table;margin:auto;min-width:96%}
.katex-display>.katex>.tag{position:static!important;display:inline-block;margin-left:1em}
table{display:block;overflow:auto;font-size:90%;border-collapse:collapse}
td,th{padding:7px 16px;border-bottom:1px solid var(--line);text-align:left}
th{background:#e2eee9}
pre{overflow:auto}code{font-size:.85em}
details{margin-top:28px;font-size:.83em;color:var(--muted)}
@media(max-width:920px){body{display:block;padding:12px}nav{position:static;max-height:230px;margin-bottom:15px}article{padding:20px 15px}:root{font-size:16px}}
@media print{body{display:block;padding:0;font-size:10pt}nav,.id a{display:none}article{page-break-before:always;padding:0;border:none}h2,h3{break-after:avoid}.katex-display{overflow:visible;break-inside:avoid;font-size:9pt}header{background:white;color:var(--ink)}header p,header div{color:var(--ink)}}
`
const out='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>量子查询 · 多种例外与精确代价</title><style>'+katexCSS+style+'</style></head><body id="start"><nav><strong>研究目录</strong>'+nav+'</nav><main><header><div>量子查询　/　本地研究稿　/　2026 年 12 月 27 日</div><h1>同时识别多种例外，量子算法要问多少次</h1><p>从 40 位的 9 次查询出发，推导任意固定有限组的取整规律，并给出可逐步验证的算法。</p><p>候选证明 · 未公开 · 待独立人工复核</p></header>'+body+'<details><summary>公式排版与字体许可</summary><pre>'+xhtml(read(deps+'/katex/LICENSE'))+'</pre></details></main></body></html>'
if(out.includes('EQMATH')||out.includes('katex-error')||out.includes('<script'))throw Error('unexpected markup')
fs.writeFileSync('proofs.html',out)
console.log(names.length,mathCount,Buffer.byteLength(out))

