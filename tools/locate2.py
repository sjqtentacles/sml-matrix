#!/usr/bin/env python3
"""Which structure of a file crashes Poly/ML's compiler, and the fewest of its lines that still do."""
import subprocess, sys, os, re, time
PAT=os.environ.get('CRASH_PAT','InternalError')
mlb, target = sys.argv[1:3]
def expand(mlb):
    out=[]; d=os.path.dirname(mlb); txt=re.sub(r'\(\*.*?\*\)','',open(mlb).read(),flags=re.S)
    for ln in txt.split('\n'):
        ln=ln.strip()
        if not ln or ln.startswith('$'): continue
        p=os.path.normpath(os.path.join(d,ln))
        if ln.endswith('.mlb'): out+=expand(p)
        elif ln.endswith(('.sml','.sig','.fun')) and os.path.basename(p)!='main.sml': out.append(p)
    return out
files=expand(mlb); ti=[os.path.normpath(f) for f in files].index(os.path.normpath(target)); pre=files[:ti]
src=re.sub(r'\(\*.*?\*\)','',open(target).read(),flags=re.S)
lines=[l for l in src.split('\n') if l.strip()]
tmp='/tmp/loc_variant.sml'; trials=0
def crashes(text):
    global trials; trials+=1
    open(tmp,'w').write(text+'\n')
    script=''.join('use "%s";\n'%f for f in pre+[tmp])
    try: r=subprocess.run(['poly','-q','--error-exit'],input=script,capture_output=True,text=True,timeout=300)
    except subprocess.TimeoutExpired: return False
    return PAT in r.stdout+r.stderr
# split into top-level structures: a line at column 0 starting `structure` up to the line `end`
tops=[]; i=0
while i<len(lines):
    j=i
    while j<len(lines) and lines[j].rstrip()!='end': j+=1
    tops.append(lines[i:j+1]); i=j+1
print('structures:',[t[0][:40] for t in tops],flush=True)
bad=None
for k in range(len(tops)):
    if crashes('\n'.join(l for t in tops[:k+1] for l in t)): bad=k; break
if bad is None: print('no crash in this file; it is later (tests?)'); sys.exit(0)
print('CRASH first appears with structure',tops[bad][0][:50],flush=True)
head='\n'.join(l for t in tops[:bad] for l in t)
opener=re.sub(r' :> \w+ =',' =',tops[bad][0]); body=tops[bad][1:-1]
if body and body[0].strip()=='struct': opener+='\nstruct'; body=body[1:]
def c(bl): return crashes(head+'\n'+opener+'\n'+'\n'.join(bl)+'\nend')
print('unsealed still crashes:',c(body),'lines',len(body),flush=True)
t0=time.time(); budget=float(os.environ.get('MIN_BUDGET','1500')); changed=True
# first pass: whole top-level declarations, last to first
start=re.compile(r'^  (fun|val|local|exception|datatype|type|structure|open|infix|infixr|nonfix) ?')
idxs=[k for k,l in enumerate(body) if start.match(l)]+[len(body)]
for n in range(len(idxs)-2,-1,-1):
    a,b=idxs[n],idxs[n+1]
    cand=body[:a]+body[b:]
    if time.time()-t0<budget and c(cand):
        body=cand; d=b-a; idxs=[x if x<=a else x-d for x in idxs]
print('after declaration pass:',len(body),'lines,',trials,'trials',flush=True)
while changed and time.time()-t0<budget:
    changed=False
    for size in (8,4,2,1):
        i=len(body)-size
        while i>=0 and time.time()-t0<budget:
            cand=body[:i]+body[i+size:]
            if cand and c(cand): body=cand; changed=True; i-=size
            else: i-=1
    print('pass done:',len(body),'lines,',trials,'trials',flush=True)
print('=== MINIMAL (%d lines, %d trials)'%(len(body),trials)); print(opener); print('\n'.join(body)); print('end')
