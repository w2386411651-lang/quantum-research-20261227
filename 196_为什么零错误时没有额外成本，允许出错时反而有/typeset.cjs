const fs=require('fs'),path=require('path')
const deps=path.resolve(__dirname,'../../tmp/critical_render/node_modules')
const katex=require(deps+'/katex'),md=require(deps+'/markdown-it')({html:false,linkify:false,typographer:false})
const read=f=>fs.readFileSync(f,'utf8')
const names=[["README", "结果与复核方法"], ["extension", "1 位与 9 位为何分开"], ["theorem", "不等错误要求的判据"], ["single", "什么时候多一层才有影响"], ["example/proof", "614 位的最坏错误率"], ["limit/proof", "1 位或 3 位的极限"], ["stages", "奇偶判断的四段变化"], ["bias/proof", "平均正确率的精确解"], ["plan", "研究计划与变更"], ["prior/README", "前期 · 主要结论与复核方法"], ["prior/case614", "前期 · 614 位问题的 28 次下界和构造"], ["prior/cut", "前期 · 所有长度上的精确判据"], ["prior/limit/proof", "前期 · 固定尾层数的渐近常数"], ["prior/examples/proof", "前期 · 18 例的上下界证书"], ["prior/model", "前期 · 单端和双端旋转模型"], ["prior/correct", "前期 · 误差如何精确消除"], ["prior/general", "前期 · 任意固定集合的极限"], ["prior/levels/layers", "前期 · 附录 · 层上正交分解"], ["prior/levels/rotation", "前期 · 附录 · 分级变换的必要性"], ["prior/prior/README", "前期 · 结论与复核路线"], ["prior/prior/threshold", "前期 · 平均正确率与精确分界"], ["prior/prior/law", "前期 · 起点的统一估计"], ["prior/prior/exact", "前期 · 有限范围的等价判据"], ["prior/prior/window", "前期 · 两个极限与临界台阶"], ["prior/prior/central/proof", "前期 · 质心、舍入和对数乘积"], ["prior/prior/compare/proof", "前期 · 1,788 组有限证书"], ["prior/prior/tails/proof", "前期 · 另一种固定比例推导"], ["prior/prior/earlier/README", "前期 · 596 位问题的独立短证"], ["prior/prior/earlier/example", "前期 · 298 次的直接构造"], ["prior/prior/full/proof", "前期 · 全指定问题的解析构造"]]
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
const out='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>量子查询 · 误差与最低成本</title><style>'+katexCSS+style+'</style></head><body id="start"><nav><strong>研究目录</strong>'+nav+'</nav><main><header><div>量子查询　/　本地研究稿　/　2026 年 12 月 27 日</div><h1>允许犯错后，多一种例外会多花多少次查询</h1><p>比较零错误与允许出错两种要求，给出有限长度的精确判据和长输入上的分界。</p><p>候选证明 · 未公开 · 待独立人工复核</p></header>'+body+'<details><summary>公式排版与字体许可</summary><pre>'+xhtml(read(deps+'/katex/LICENSE'))+'</pre></details></main></body></html>'
if(out.includes('EQMATH')||out.includes('katex-error')||out.includes('<script'))throw Error('unexpected markup')
fs.writeFileSync('proofs.html',out)
console.log(names.length,mathCount,Buffer.byteLength(out))

