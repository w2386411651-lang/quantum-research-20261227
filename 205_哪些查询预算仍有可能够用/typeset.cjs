const fs=require('fs'),path=require('path')
const deps=path.resolve(__dirname,'../../tmp/critical_render/node_modules')
const katex=require(deps+'/katex'),md=require(deps+'/markdown-it')({html:false,linkify:false,typographer:false})
const read=f=>fs.readFileSync(f,'utf8')
const names=[["README", "结论与适用范围"], ["joint", "第二矩消去后还剩什么"], ["second/proof", "首矩的第二项展开"], ["edge", "用边缘分布确定常数符号"], ["integral/proof", "分母、余数与单侧检验"], ["geometry/proof", "八分之七次方的计数界"], ["prior/README", "结论、范围与局限"], ["prior/surface", "全部参数的总数上界"], ["prior/slope", "极点和与曲线重数"], ["prior/extra/proof", "用算术属数复核曲线估计"], ["prior/prior/README", "主要结果和算例"], ["prior/prior/density", "量子查询预算的例外数"], ["prior/prior/degree", "半平面上的精确降次公式"], ["prior/prior/constant", "首矩偏差的共同极限"], ["prior/prior/transfer/proof", "升次公式与数值实验"], ["prior/prior/numeric/proof", "共同极限的区间检验"], ["prior/prior/other/proof", "3 和 5 的幂与线性缺口"], ["prior/prior/power/proof", "二次幂段长下排除缺口 10"], ["prior/prior/sign/proof", "局部方法的适用边界"], ["prior/prior/prior/README", "结论和适用范围"], ["prior/prior/prior/general", "任意外段长度的上界"], ["prior/prior/prior/growth", "峰数缺口的立方根下界"], ["prior/prior/prior/even/proof", "二次幂外段的加强"], ["prior/prior/prior/phase/proof", "全部内根次数的首矩界"], ["prior/prior/prior/base/README", "结果与适用范围"], ["prior/prior/prior/base/main", "二次幂外段的查询下界"], ["prior/prior/prior/base/real", "首矩的显式双边界"], ["prior/prior/prior/base/local/proof", "二进制上界的四项排除"], ["prior/prior/prior/base/local/equality", "等号情形的端点赋值"], ["prior/prior/prior/base/local/uniform", "首矩的模平方同余"], ["prior/prior/prior/base/local/lift", "平方和同余的短证"], ["prior/prior/prior/base/local/construction", "前期的二进制构造"], ["prior/prior/prior/base/finite", "155 组参数的全长度排除"], ["prior/prior/prior/base/second/proof", "连分数复核"], ["prior/prior/prior/base/ratio", "两个正节点的比值界"], ["prior/prior/prior/base/tail", "整矩的误差与长度上界"], ["prior/prior/prior/base/nodes", "节点区间证明"], ["prior/prior/prior/base/count", "固定峰数后的参数计数"], ["prior/prior/prior/base/spacing/proof", "第二种推导与参数间距"], ["prior/prior/prior/base/log", "大素因子数的对数下界"], ["prior/prior/prior/base/packing/proof", "素数分散的基础引理"], ["prior/prior/prior/base/prior/linked", "同一素数的三次与六次整除"], ["prior/prior/prior/base/prior/pair/proof", "立方因子的总量下界"], ["prior/prior/prior/base/prior/tree/proof", "小素数幂覆盖"], ["prior/prior/prior/base/prior/moment/proof", "用首矩恢复长度"], ["prior/prior/prior/base/prior/previous/cubes", "大素数立方为何必须出现"], ["prior/prior/prior/base/prior/previous/local/proof", "二进制余数限制"], ["prior/prior/prior/base/prior/previous/height/proof", "从低阶矩恢复长度"], ["prior/prior/prior/base/prior/previous/invariant/proof", "两种符号的外根插值"], ["prior/prior/prior/base/prior/previous/base/count", "全部长度的计数"], ["prior/prior/prior/base/prior/previous/base/bridge", "从量子任务到方程"], ["prior/prior/prior/base/prior/previous/base/gap", "长度的渐近唯一性"], ["prior/prior/prior/base/prior/previous/base/analytic/proof", "输入长度的上界"], ["prior/prior/prior/base/prior/previous/base/valuation/proof", "接触阶与矩阵的秩"], ["prior/prior/prior/base/prior/previous/base/linear/proof", "峰数的线性下界"], ["prior/prior/prior/base/prior/previous/base/prior/monotone", "交替极小元与单调性"], ["prior/prior/prior/base/prior/previous/base/prior/moments", "外根整矩与首阶修正"], ["prior/prior/prior/base/prior/previous/base/prior/dyadic", "二进制计数"], ["prior/prior/prior/base/prior/previous/base/prior/local", "局部相位"], ["prior/prior/prior/base/prior/previous/base/prior/exponential", "输入长度的指数下界"], ["prior/prior/prior/base/prior/previous/base/prior/ratio", "更精细的峰数比例"], ["prior/prior/prior/base/prior/previous/base/prior/layers", "重量层上的正交分解"], ["prior/prior/prior/base/prior/previous/base/prior/rotation", "一次查询的作用"]]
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
const out='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>精确量子查询 · 第二矩和例外计数</title><style>'+katexCSS+style+'</style></head><body id="start"><nav><strong>研究目录</strong>'+nav+'</nav><main><header><div>精确量子查询　/　本地研究稿　/　2026 年 12 月 27 日</div><h1>哪些查询预算仍有可能够用</h1><p>在一类要求每次都答对的任务里，找出两项必须同时满足的整数条件，并收紧例外预算的总数上界。</p><p>候选证明 · 未公开 · 待独立人工复核</p></header>'+body+'<details><summary>公式排版与字体许可</summary><pre>'+xhtml(read(deps+'/katex/LICENSE'))+'</pre></details></main></body></html>'
if(out.includes('EQMATH')||out.includes('katex-error')||out.includes('<script'))throw Error('unexpected markup')
fs.writeFileSync('proofs.html',out)
console.log(names.length,mathCount,Buffer.byteLength(out))

