#!/usr/bin/env python3
"""Shrink a file that crashes Poly/ML's compiler to the fewest lines that still crash it."""
import subprocess, sys, os, re, time
PAT=os.environ.get('CRASH_PAT','InternalError')
mlb, target = sys.argv[1:3]; keepres = sys.argv[3:]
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
lines=open(target).read().split('\n')
start=re.compile(r'^  (fun|val|local|exception|datatype|type|structure|open|infix|infixr|nonfix) ?')
first=next(j for j,l in enumerate(lines) if start.match(l)); blocks=[]; i=first
while i<len(lines) and start.match(lines[i]):
    j=i+1
    if re.match(r'^  (local|structure)\b',lines[i]):
        while j<len(lines) and lines[j].rstrip()!='  end': j+=1
        j+=1
    while j<len(lines) and not start.match(lines[j]) and not re.match(r'^ {0,1}(in|end)\b',lines[j]): j+=1
    blocks.append((i,j)); i=j
tail=blocks[-1][1]
body=[]
for a,b in blocks:
    if any(re.search(r,lines[a]) for r in keepres): body+=lines[a:b]
# drop comments and blank lines first
txt=re.sub(r'\(\*.*?\*\)','','\n'.join(body),flags=re.S); body=[l for l in txt.split('\n') if l.strip()]
tmp='/tmp/min_variant.sml'; trials=0
def crashes(bl):
    global trials; trials+=1
    open(tmp,'w').write('structure Matrix =\nstruct\n'+'\n'.join(bl)+'\nend\n')
    script=''.join('use "%s";\n'%f for f in pre+[tmp])
    try: r=subprocess.run(['poly','-q','--error-exit'],input=script,capture_output=True,text=True,timeout=120)
    except subprocess.TimeoutExpired: return False
    return PAT in r.stdout+r.stderr
print('start lines',len(body),'crashes:',crashes(body),flush=True)
t0=time.time(); budget=float(os.environ.get('MIN_BUDGET','1500'))
changed=True
while changed and time.time()-t0<budget:
    changed=False
    for size in (16,8,4,3,2,1):
        i=len(body)-size
        while i>=0 and time.time()-t0<budget:
            cand=body[:i]+body[i+size:]
            if cand and crashes(cand): body=cand; changed=True; i-=size
            else: i-=1
    # token-level simplifications, one line at a time
    subs=[(r'Real\.abs \(([^()]*)\)',r'\1'),(r'Real\.abs (\w+)',r'\1'),(r'Math\.sqrt \(([^()]*)\)',r'(\1)'),(r' : real array option',''),(r' : real ref',''),
          (r'H \(([^()]*)\)','kZero'),(r'Array\.sub \(([^()]*)\)','kZero'),(r'en [-+] 1','en'),(r'i0 \+ 1','i0'),(r'i \* n \+ en','i'),(r'\(\) else \(\)','()')]
    for k in range(len(body)):
        for pat,rep in subs:
            new=re.sub(pat,rep,body[k],count=1)
            if new!=body[k] and time.time()-t0<budget:
                cand=body[:k]+[new]+body[k+1:]
                if crashes(cand): body=cand; changed=True
    print('pass done:',len(body),'lines,',trials,'trials',flush=True)
print('=== MINIMAL (%d lines, %d trials)'%(len(body),trials))
print('structure Matrix =\nstruct\n'+'\n'.join(body)+'\nend')
