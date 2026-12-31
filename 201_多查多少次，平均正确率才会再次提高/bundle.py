from pathlib import Path
import json,sys,subprocess,posixpath,re
from tempfile import TemporaryDirectory
from zipfile import ZipFile,ZIP_DEFLATED
from html.parser import HTMLParser
from hashlib import sha256
root=Path.cwd()
files=['README.md','exact.md','law.md','threshold.md','window.md','query.py','verify.py','proofs.html','law_check.py']
for d in ('central','tails','compare','earlier','full'):
 files.extend(p.as_posix() for p in sorted(Path(d).iterdir()) if p.is_file() and p.suffix in ('.json','.md','.py','.html'))
assert len(files)==len(set(files))
class Check(HTMLParser):
 def __init__(self):
  super().__init__()
  self.links=set()
  self.ids=set()
 def handle_starttag(self,tag,attrs):
  assert tag not in ('script','object','iframe','embed')
  if 'href' in dict(attrs):self.links.add(dict(attrs)['href'])
  if 'id' in dict(attrs):self.ids.add(dict(attrs)['id'])
for n in files:
 p=Path(n)
 s=p.read_text('utf8')
 assert not any(t in s for t in ['D:/','C:/Users','23864','@gmail','ghp_','sk-proj-','github_pat_','katex-error','EQMATH'])
 if n.endswith('.md'):
  clean=re.sub(r'\$\$[\s\S]+?\$\$|\$[^$\n]+\$',' ',s)
  for a in re.findall(r'\]\((.*?)\)',clean):
   target=posixpath.normpath(posixpath.join(posixpath.dirname(n),a))
   assert target in files,(n,a)
 if n.endswith('html'):
  c=Check()
  c.feed(s)
  for a in c.links:
   if a.startswith('#'):assert a[1:] in c.ids
   else:assert posixpath.normpath(posixpath.join(posixpath.dirname(n),a)) in files,(n,a)
  print(n,'links',len(c.links),'formulas',s.count('class="katex"'),flush=True)
p=Path('quantum-law-private.zip')
manifest={n:sha256(Path(n).read_bytes()).hexdigest() for n in files}
Path('SHA256.json').write_bytes((json.dumps(manifest,indent=2)+'\n').encode())
with ZipFile(p,'w',ZIP_DEFLATED,compresslevel=9) as z:
 for n in sorted(files+['SHA256.json']):z.write(n)
print(p,p.stat().st_size,len(files)+1,flush=True)
with TemporaryDirectory(dir=root) as d:
 with ZipFile(p) as z:
  assert z.testzip()==None
  z.extractall(d)
 s=subprocess.run([sys.executable,'-I','-B','-X','utf8','verify.py'],cwd=d,capture_output=True,encoding='utf8')
 if s.returncode:print(s.stderr);s.check_returncode()
 report=json.loads(s.stdout.split('\nOK: ')[0])
 assert len(report)==9
 print(s.stdout[-630:])
receipt={'file':p.name,'sha256':sha256(p.read_bytes()).hexdigest(),'results':report}
Path('receipt.json').write_bytes(json.dumps(receipt,ensure_ascii=False,indent=2).encode())
print(receipt['sha256'])