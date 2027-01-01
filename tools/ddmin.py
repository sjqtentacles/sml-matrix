#!/usr/bin/env python3
"""Find where Poly/ML's compiler crashes: the file, then the declarations it needs to crash."""
import subprocess, sys, os, re, time, collections
PAT = os.environ.get('CRASH_PAT', 'InternalError')
def expand(mlb):
    out=[]; d=os.path.dirname(mlb); txt=re.sub(r'\(\*.*?\*\)','',open(mlb).read(),flags=re.S)
    for ln in txt.split('\n'):
        ln=ln.strip()
        if not ln or ln.startswith('$'): continue
        p=os.path.normpath(os.path.join(d,ln))
        if ln.endswith('.mlb'): out+=expand(p)
        elif ln.endswith(('.sml','.sig','.fun')) and os.path.basename(p)!='main.sml': out.append(p)
    return out
def run(files):
    script=''.join('val () = print "@@ %s\\n";\nuse "%s";\n'%(f,f) for f in files)
    try: r=subprocess.run(['poly','-q','--error-exit'],input=script,capture_output=True,text=True,timeout=300)
    except subprocess.TimeoutExpired: return 'TIMEOUT'
    return r.stdout+r.stderr
files=expand(sys.argv[1]); print('files:',len(files),flush=True)
bad=None
for i in range(len(files)):
    o=run(files[:i+1])
    if PAT in o: bad=i; print('CRASH in',files[i]); break
if bad is None: print('no crash'); sys.exit(0)
pre=files[:bad]; target=files[bad]
lines=[re.sub(r'^(structure \w+) :> \w+ =',r'\1 =',l) for l in open(target).read().split('\n')]
cnt=collections.Counter(len(m.group(1)) for l in lines for m in [re.match(r'^( +)(fun|val) ',l)] if m)
big=sorted(k for k,v in cnt.items() if v>=20); ind=big[0] if big else cnt.most_common(1)[0][0]; sp=' '*ind
start=re.compile('^'+sp+r'(fun|val|local|exception|datatype|type|structure|open|infix|infixr|nonfix) ?')
# blocks: [first,last] line indexes; `local`/`structure` run to the matching `end` at the same indent
blocks=[]; i=0; first=None
for j,l in enumerate(lines):
    if start.match(l): first=j; break
i=first
while i<len(lines):
    if not start.match(lines[i]): break
    j=i+1
    if re.match('^'+sp+r'(local|structure)\b',lines[i]):
        while j<len(lines) and lines[j].rstrip()!=sp+'end': j+=1
        j+=1
    while j<len(lines) and not start.match(lines[j]) and not re.match('^ {0,%d}(in|end)\\b'%(ind-1 if ind else 0),lines[j]) : j+=1
    blocks.append((i,j)); i=j
tail=blocks[-1][1]
print('indent',ind,'blocks',len(blocks),'lines',first,'..',tail,flush=True)
tmp='/tmp/dd_variant.sml'; trials=0
def crashes(keep):
    global trials; trials+=1
    body=[]
    for k,(a,b) in enumerate(blocks):
        if keep[k]: body+=lines[a:b]
    open(tmp,'w').write('\n'.join(lines[:first]+body+lines[tail:])+'\n')
    return PAT in run(pre+[tmp])
keep=[True]*len(blocks)
print('sanity: unsealed full file crashes =',crashes(keep),flush=True)
t0=time.time()
for k in range(len(blocks)-1,-1,-1):
    if time.time()-t0>float(os.environ.get('DD_BUDGET','1500')): print('budget out at block',k); break
    keep[k]=False
    if not crashes(keep): keep[k]=True
left=[k for k in range(len(blocks)) if keep[k]]
print('=== %d of %d blocks needed, %d trials, file %s'%(len(left),len(blocks),trials,target))
for k in left: print('%5d: %s'%(blocks[k][0]+1,lines[blocks[k][0]][:110]))
print('=== full text of the last needed blocks')
for k in left[-2:]:
    a,b=blocks[k]
    for n in range(a,b): print('%5d| %s'%(n+1,lines[n]))

# ---- phase 2: probe the last needed block ----
a,b=blocks[left[-1]]
def variant(blocklines):
    body=[]
    for k,(x,y) in enumerate(blocks):
        if k==left[-1]: body+=blocklines
        elif keep[k]: body+=lines[x:y]
    open(tmp,'w').write('\n'.join(lines[:first]+body+lines[tail:])+'\n')
    o=run(pre+[tmp])
    return 'CRASH' if PAT in o else ('ok' if 'rror' not in o and 'Exception' not in o else 'other-error')
orig=lines[a:b]; txt='\n'.join(orig)
probes=[('macheps->k075',r'\bmacheps\b','k075'),('Real.abs->Math.sqrt',r'Real\.abs','Math.sqrt'),('Math.sqrt->Real.abs',r'Math\.sqrt','Real.abs'),
 ('Real.== -> <=',r'Real\.== \(([^,()]+), ([^()]+)\)',r'(\1 <= \2)'),('raise NoConvergence->()',r'raise NoConvergence','()'),
 ('unary ~ -> Real.abs',r'~ \(','Real.abs ('),('Int.min->#1',r'Int\.min','#1'),('Int.max->#1',r'Int\.max','#1'),
 ('eachZ body off',r'eachZ \(fn za => columns \(za, n\)\)','()'),('exshift reads->kZero',r'!exshift','kZero'),
 ('notlast->true',r'\bnotlast\b(?! =)','true'),('iter mod->false',r'iter mod 20 = 10','false'),('matlab shift off',r'iter > 0 andalso iter mod 20 = 0','false')]
print('=== probes on block at line',a+1)
for name,pat,rep in probes:
    t=re.sub(pat,rep,txt)
    print('%-28s %s'%(name, 'no-match' if t==txt else variant(t.split('\n'))),flush=True)
# ---- phase 3: candidate workarounds, tried in the reduced file and in the whole file ----
def variant2(blocklines, everything):
    body=[]
    for k,(x,y) in enumerate(blocks):
        if k==left[-1]: body+=blocklines
        elif everything or keep[k]: body+=lines[x:y]
    open(tmp,'w').write('\n'.join(lines[:first]+body+lines[tail:])+'\n')
    o=run(pre+[tmp])
    return 'CRASH' if PAT in o else ('ok' if 'rror' not in o and 'Exception' not in o else 'other-error: '+o[-200:].replace('\n',' '))
def after(t, marker, f):
    i=t.find(marker)
    return t if i<0 else t[:i+len(marker)]+f(t[i+len(marker):])
PQ='val p = p1 / r and q = q1 / r'
def forcell(t): return '  val forCell = ref for\n'+re.sub(r'\bfor \(','(!forCell) (',t)
def zzsum(t): return t.replace('val zz = if p >= kZero then p + root else p - root','val zz = p + (if p >= kZero then root else ~ root)')
def rename(t): return after(t.replace(PQ,'val cs = p1 / r and sn = q1 / r'),'sn = q1 / r',lambda u: re.sub(r'\bp \*','cs *',re.sub(r'\bq \*','sn *',u)))
def boxed(t): return after(t.replace(PQ,'val pc = ref (p1 / r) and qc = ref (q1 / r)'),'qc = ref (q1 / r)',lambda u: re.sub(r'\bp \*','!pc *',re.sub(r'\bq \*','!qc *',u)))
def noabs(t): return t.replace('Math.sqrt (Real.abs q)','Math.sqrt q')
def hcell(t): return t.replace('fun H (i, j) = Array.sub (h, i * n + j)','val hc = ref h\n      fun H (i, j) = Array.sub (!hc, i * n + j)')
def split2(t): return t.replace('val p1 = x / s and q1 = zz / s','val p1 = x / s\n              val q1 = zz / s').replace(PQ,'val p = p1 / r\n              val q = q1 / r')
cands=[('unchanged',lambda t:t),('for through a ref',forcell),('zz as a sum',zzsum),('rename p,q',rename),('p,q in refs',boxed),
       ('sqrt without abs',noabs),('h through a ref',hcell),('no val..and',split2),('for ref + zz',lambda t:forcell(zzsum(t))),
       ('for ref + boxed',lambda t:forcell(boxed(t))),('boxed + zz',lambda t:boxed(zzsum(t)))]
print('=== candidate workarounds: reduced file / whole file')
for name,f in cands:
    t=f(txt)
    if t==txt and name!='unchanged': print('%-20s no-match'%name); continue
    bl=t.split('\n'); print('%-20s %s / %s'%(name,variant2(bl,False),variant2(bl,True)),flush=True)
