#!/usr/bin/env python3
"""Find where Poly/ML's compiler crashes: first the file, then a minimal set of its lines."""
import subprocess, sys, os, re, time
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
    if PAT in o: bad=i; print('CRASH in',files[i]); print(o[-600:]); break
if bad is None: print('no crash'); sys.exit(0)
pre=files[:bad]; target=files[bad]; lines=open(target).read().split('\n'); tmp='/tmp/dd_variant.sml'
n_trials=0
def crashes(keep):
    global n_trials; n_trials+=1
    open(tmp,'w').write('\n'.join(lines[i] for i in keep)+'\n')
    return PAT in run(pre+[tmp])
keep=list(range(len(lines))); n=2; t0=time.time()
while len(keep)>=2 and time.time()-t0<float(os.environ.get('DD_BUDGET','1200')):
    size=max(1,len(keep)//n); chunks=[keep[i:i+size] for i in range(0,len(keep),size)]; reduced=False
    for c in chunks:
        comp=[x for x in keep if x not in set(c)]
        if comp and crashes(comp):
            keep=comp; n=max(n-1,2); reduced=True; break
    if not reduced:
        if n>=len(keep): break
        n=min(len(keep),n*2)
    print('kept',len(keep),'lines after',n_trials,'trials',flush=True)
print('=== MINIMAL (%d lines, %d trials) of %s'%(len(keep),n_trials,target))
for i in keep: print('%5d: %s'%(i+1,lines[i]))
