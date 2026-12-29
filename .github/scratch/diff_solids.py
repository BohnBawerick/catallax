import re,sys
def solids(path):
    out={}
    name=None
    for line in open(path):
        if line.startswith('FILE '): name=line[5:].strip().split('/')[-1]; continue
        if name and line.startswith('Ok(') or name and line.startswith('Err('): out[name]=line; name=None
    return out
def clean(t):
    k=t.find('kept: None, copies'); t=t[:k] if k>0 else t
    # drop caches: balanced braces after 'samples: Samples' and 'kept: Kept'
    for key in ('samples: Samples ','kept: Kept','cells: RwLock ','parts: RwLock '):
        i=0
        while True:
            i=t.find(key,i)
            if i<0: break
            j=i+len(key); d=0
            while True:
                c=t[j]
                if c in '{([': d+=1
                elif c in '})]':
                    d-=1
                    if d==0: break
                j+=1
            t=t[:i]+t[j+1:]
    return t
tok=re.compile(r'-?\d+\.?\d*(?:e-?\d+)?|[A-Za-z_]+|"[^"]*"|[\[\](){},:]')
def parts(t,what):
    i=t.find(what+': ['); d=0; j=i+len(what)+2; s=j; items=[]; start=None
    while True:
        c=t[j]
        if c in '[{(':
            d+=1
        elif c in ']})':
            d-=1
            if d==0: break
            if d==1 and c=='}':
                items.append(t[start:j+1]); start=None
        if d==1 and start is None and c not in '[], ' : start=j
        j+=1
    return items
def num(x):
    try: return float(x)
    except: return None
old,new=solids(sys.argv[1]),solids(sys.argv[2])
for n in old:
    print('=====',n, old[n][:60] if old[n].startswith('Err') else '', (new.get(n) or 'none')[:200] if not (new.get(n) or '').startswith('Ok') else '')
    if not old[n].startswith('Ok') or not (new.get(n) or '').startswith('Ok'): continue
    a,b=clean(old[n]),clean(new[n])
    for what in ('vertices','edges','faces'):
        p,q=parts(a,what),parts(b,what)
        print(what,len(p),len(q))
        shown=0
        for k,(x,y) in enumerate(zip(p,q)):
            tx,ty=tok.findall(x),tok.findall(y)
            diff=None
            if len(tx)!=len(ty): diff='length %d %d'%(len(tx),len(ty))
            else:
                worst=0
                for i,(u,v) in enumerate(zip(tx,ty)):
                    fu,fv=num(u),num(v)
                    if fu is not None and fv is not None:
                        tolfield='tol' in tx[max(0,i-2):i]
                        e=abs(fu-fv)
                        if tolfield:
                            if fv>3*fu+1e-9 or fu>3*fv+1e-9: diff='tol %s %s'%(u,v)
                        elif e>1e-9*(1+abs(fu)): diff='number %s %s at %d %s'%(u,v,i,' '.join(tx[max(0,i-6):i])); break
                    elif u!=v: diff='word %s %s'%(u,v); break
            if diff:
                shown+=1
                if shown<=5: print(' ',k,diff,'\n    OLD',x[:330],'\n    NEW',y[:330])
        print('  differ',shown)
