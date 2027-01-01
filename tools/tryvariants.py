#!/usr/bin/env python3
"""Swap one top-level function of a file for each candidate text and report whether Poly/ML compiles the file."""
import subprocess, sys, os, re, glob
PAT='InternalError'
mlb, target, blockre, vdir = sys.argv[1:5]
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
    script=''.join('use "%s";\n'%f for f in files)
    r=subprocess.run(['poly','-q','--error-exit'],input=script,capture_output=True,text=True,timeout=600)
    return r.stdout+r.stderr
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
tb=next(k for k,(a,b) in enumerate(blocks) if re.search(blockre,lines[a]))
tmp='/tmp/tv_variant.sml'
def build(rep,upto=None):
    body=[]
    for k,(a,b) in enumerate(blocks):
        if upto is not None and k>upto: break
        body+= rep if (k==tb and rep is not None) else lines[a:b]
    open(tmp,'w').write('\n'.join([re.sub(r' :> \w+ =',' =',l) for l in lines[:first]]+body+lines[tail:])+'\n')
    o=run(pre+[tmp]); return 'CRASH' if PAT in o else ('ok' if 'rror' not in o else 'other-error: '+o[-300:].replace('\n',' '))
def where(rep):
    lo,hi=0,len(blocks)-1          # smallest prefix that crashes
    while lo<hi:
        mid=(lo+hi)//2
        if build(rep,mid)=='CRASH': hi=mid
        else: lo=mid+1
    return lines[blocks[lo][0]].strip()[:60] if lo!=tb else '(the replaced function itself)'
print('blocks',len(blocks),'target block',tb,lines[blocks[tb][0]].strip()[:50],flush=True)
for name,rep in [('unchanged',None)]+[(os.path.basename(v),open(v).read().rstrip('\n').split('\n')+['']) for v in sorted(glob.glob(vdir+'/*.sml'))]:
    r=build(rep); print('%-24s %s%s'%(name,r,'  first crashing declaration: '+where(rep) if r=='CRASH' else ''),flush=True)
