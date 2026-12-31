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
