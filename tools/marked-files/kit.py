
import sys, os, re, json, random, math
from OCP.gp import *
from OCP.BRepPrimAPI import *
from OCP.BRepAlgoAPI import *
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepBuilderAPI import *
from OCP.STEPControl import *
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import *
from OCP.TopoDS import TopoDS
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.GeomAbs import *
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.Interface import Interface_Static
from OCP.Geom import *
from OCP.GeomAPI import GeomAPI_PointsToBSpline
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.IFSelect import *
out=sys.argv[1]; os.makedirs(out,exist_ok=True); random.seed(7)
Z=gp_Dir(0,0,1)
def ax(x=0,y=0,z=0,d=Z): return gp_Ax2(gp_Pnt(x,y,z),d)
def box(x,y,z,a,b,c): return BRepPrimAPI_MakeBox(gp_Pnt(x,y,z),a,b,c).Shape()
def cyl(r,h,*p): return BRepPrimAPI_MakeCylinder(ax(*p),r,h).Shape()
def cone(a,b,h,*p): return BRepPrimAPI_MakeCone(ax(*p),a,b,h).Shape()
def tor(R,r,*p): return BRepPrimAPI_MakeTorus(ax(*p),R,r).Shape()
def ball(r,*p): return BRepPrimAPI_MakeSphere(ax(*p),r).Shape()
def uni(s):
    u=ShapeUpgrade_UnifySameDomain(s,True,True,False); u.Build(); return u.Shape()
def fuse(a,b): return uni(BRepAlgoAPI_Fuse(a,b).Shape())
def cut(a,b): return uni(BRepAlgoAPI_Cut(a,b).Shape())
def common(a,b): return uni(BRepAlgoAPI_Common(a,b).Shape())
def edges(s):
    e=TopExp_Explorer(s,TopAbs_EDGE); seen=[]
    while e.More():
        x=TopoDS.Edge_s(e.Current())
        if not any(x.IsSame(y) for y in seen): seen.append(x)
        e.Next()
    return seen
def fil(s,r,pick):
    m=BRepFilletAPI_MakeFillet(s); n=0
    for e in edges(s):
        c=BRepAdaptor_Curve(e)
        if c.GetType()==GeomAbs_Circle and pick(c.Circle()): m.Add(r,e); n+=1
    assert n,"no edge"
    m.Build(); assert m.IsDone(); return m.Shape()
def at(z,r=None): return lambda c: abs(c.Location().Z()-z)<1e-7 and (r is None or abs(c.Radius()-r)<1e-7)
def anyc(c): return True
def turned(pts):
    a=TColgp_Array1OfPnt(1,len(pts))
    for i,p in enumerate(pts): a.SetValue(i+1,gp_Pnt(p[0],0,p[1]))
    c=GeomAPI_PointsToBSpline(a).Curve()
    e=BRepBuilderAPI_MakeEdge(c).Edge()
    P=lambda x,z: gp_Pnt(x,0,z)
    lo,hi=pts[0],pts[-1]
    w=BRepBuilderAPI_MakeWire()
    if lo[0]>1e-9: w.Add(BRepBuilderAPI_MakeEdge(P(0,lo[1]),P(*lo)).Edge())
    w.Add(e)
    if hi[0]>1e-9: w.Add(BRepBuilderAPI_MakeEdge(P(*hi),P(0,hi[1])).Edge())
    w.Add(BRepBuilderAPI_MakeEdge(P(0,hi[1]),P(0,lo[1])).Edge())
    f=BRepBuilderAPI_MakeFace(w.Wire()).Face()
    return BRepPrimAPI_MakeRevol(f,gp_Ax1(gp_Pnt(0,0,0),Z)).Shape()
def nurbs(s): return BRepBuilderAPI_NurbsConvert(s,True).Shape()
cube=lambda: box(-30,-30,-30,60,60,60)
def alledges(s,r):
    m=BRepFilletAPI_MakeFillet(s); [m.Add(r,e) for e in edges(s)]; m.Build(); assert m.IsDone(); return m.Shape()
parts={
 'corner': lambda: (lambda b: (lambda m: ([m.Add(2,e) for e in edges(b) if any(abs(p.X())+abs(p.Y())+abs(p.Z())<1e-9 for p in (BRepAdaptor_Curve(e).Value(BRepAdaptor_Curve(e).FirstParameter()),BRepAdaptor_Curve(e).Value(BRepAdaptor_Curve(e).LastParameter())))],m.Build(),m.Shape())[-1])(BRepFilletAPI_MakeFillet(b)))(box(0,0,0,12,10,8)),
 'softbox': lambda: alledges(box(0,0,0,30,20,12),2),
 'softboss': lambda: fil(fuse(alledges(box(0,0,0,40,40,10),2),cyl(6,8,20,20,8)),1.5,at(16)),
 'softhole': lambda: fil(cut(alledges(box(0,0,0,40,40,10),2),cyl(6,20,20,20,-5)),1,anyc),
 'softfoot': lambda: fil(fuse(alledges(box(0,0,0,40,40,10),2),cyl(6,8,20,20,8)),2,at(10)),
 'boss': lambda: fuse(box(0,0,0,40,40,5),cyl(6,8,13,17,5)),
 'blind': lambda: cut(box(0,0,0,30,30,10),cyl(4,6,9,11,4)),
 'bossfoot': lambda: fil(fuse(box(0,0,0,40,40,5),cyl(6,8,13,17,5)),2,at(5)),
 'conefoot': lambda: fil(fuse(box(-20,-20,0,40,40,5),cone(8,4,8,0,0,5)),1.5,at(5)),
 'groove': lambda: cut(cyl(20,15),tor(12,3,0,0,15)),
 'ringhollow': lambda: cut(cube(),tor(15,4)),
 'roundhollow': lambda: cut(cube(),fil(cyl(10,12,0,0,-6),2,anyc)),
 'twohollows': lambda: cut(cut(cube(),ball(6,-15,0,0)),tor(8,2,14,0,0)),
 'nest2': lambda: fuse(cut(cube(),ball(20)),ball(10)),
 'nest3': lambda: fuse(cut(cube(),ball(25)),cut(ball(18),tor(8,3))),
 'halfring': lambda: common(tor(15,3),box(-30,-30,0,60,60,10)),
 'quarterring': lambda: common(tor(15,3),box(0,0,-5,60,60,10)),
 'rims': lambda: fil(cyl(10,8),1.5,anyc),
 'toprim': lambda: fil(cyl(10,8),1.5,at(8)),
 'conerim': lambda: fil(cone(10,6,8),1,anyc),
 'cap': lambda: common(ball(10),box(-20,-20,4,40,40,20)),
 'bigcap': lambda: common(ball(10),box(-20,-20,-6,40,40,20)),
 'zone': lambda: common(ball(10),box(-20,-20,-3,40,40,8)),
 'dome': lambda: fuse(cyl(6,5),common(ball(6,0,0,5),box(-9,-9,5,18,18,9))),
 'ring': lambda: tor(15,4), 'ball': lambda: ball(10),
 'box': lambda: box(0,0,0,20,30,10), 'tube': lambda: cut(cyl(9,14),cyl(5,14)),
 'holes': lambda: cut(cut(cut(box(0,0,0,50,30,8),cyl(4,8,10,10,0)),cyl(6,8,28,14,0)),cyl(3,5,43,22,3)),
 'cross': lambda: cut(cyl(10,40),BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-20,0,20),gp_Dir(1,0,0)),4,40).Shape()),
 'ballbore': lambda: cut(ball(12),cyl(4,40,0,0,-20)),
 'ringcut': lambda: cut(tor(15,4),cyl(1.5,20,15,0,-10)),
 'vase': lambda: turned([(6,0),(9,4),(5,9),(7,14)]),
 'drop': lambda: turned([(0,0),(5,1.5),(7,6),(3,11),(0,12)]),
 'nboss': lambda: nurbs(fuse(box(0,0,0,40,40,5),cyl(6,8,13,17,5))),
 'nrims': lambda: nurbs(fil(cyl(10,8),1.5,anyc)),
 'nring': lambda: nurbs(tor(15,4)),
 'nringhollow': lambda: nurbs(cut(cube(),tor(15,4))),
 'ncap': lambda: nurbs(common(ball(10),box(-20,-20,4,40,40,20))),
}
def moves():
    m=gp_Trsf(); m.SetMirror(gp_Ax2(gp_Pnt(1,2,3),gp_Dir(1,0.3,0.2)))
    t=gp_Trsf(); t.SetRotation(gp_Ax1(gp_Pnt(3,-2,1),gp_Dir(0.3,0.5,0.8)),0.7)
    return {'p':None,'m':m,'t':t}
def props(s):
    g=GProp_GProps(); BRepGProp.VolumeProperties_s(s,g,1e-9,False); a=GProp_GProps(); BRepGProp.SurfaceProperties_s(s,a,1e-9)
    c=g.CentreOfMass(); return dict(volume=g.Mass(),area=a.Mass(),centre=[c.X(),c.Y(),c.Z()])
Interface_Static.SetIVal_s('write.surfacecurve.mode',0)
truth={}
def entities(t):
    return {int(m[1]):[m[2],m[3]] for m in re.finditer(r'#(\d+)\s*=\s*([A-Z_0-9]+)\s*\((.*?)\);',t,re.S)}
def turn(t,ids):
    ids=set(ids)
    def f(m):
        if int(m[1]) not in ids: return m[0]
        s=m[0]; i=max(s.rfind('.T.'),s.rfind('.F.')); return s[:i]+('.F.' if s[i:i+3]=='.T.' else '.T.')+s[i+3:]
    return re.sub(r'#(\d+)\s*=\s*[A-Z_0-9]+\s*\(.*?\);',f,t,flags=re.S)
def refs(s): return [int(x) for x in re.findall(r'#(\d+)',s)]
def seamless(t,consistent):
    e=entities(t); new=max(e)+1; kill={}; add=[]; bounds=[]
    fb={}
    for f,(k,a) in e.items():
        if k!='ADVANCED_FACE': continue
        r=refs(a); surf=r[-1]; bs=r[:-1]; nb=[]; changed=False
        for b in bs:
            lk,la=e[refs(e[b][1])[0]]
            if lk!='EDGE_LOOP': return None
            os_=refs(la); ec=[refs(e[o][1])[-1] for o in os_]
            if len(set(ec))==len(ec): nb.append(b); continue
            changed=True; flag=e[b][1].rstrip()[-3:]
            for o,c in zip(os_,ec):
                if ec.count(c)>1: continue
                v=refs(e[c][1])[:2]
                if v[0]!=v[1]: return None
                add.append(f"#{new} = EDGE_LOOP('',(#{o}));"); add.append(f"#{new+1} = FACE_BOUND('',#{new},{flag});"); nb.append(new+1); bounds.append((new+1,f,c,o,flag)); new+=2
        if changed: kill[f]=(nb,surf,a.rstrip()[-3:])
    if not kill or any(not v[0] for v in kill.values()): return None
    def f(m):
        i=int(m[1])
        if i in kill: nb,s,fl=kill[i]; return f"#{i} = ADVANCED_FACE('',({','.join('#%d'%b for b in nb)}),#{s},{fl});"
        return m[0]
    t=re.sub(r'#(\d+)\s*=\s*[A-Z_0-9]+\s*\(.*?\);',f,t,flags=re.S)
    i=t.index('ENDSEC;',t.index('DATA;')); t=t[:i]+'\n'.join(add)+'\n'+t[i:]
    if consistent:
        # every edge once each way, from the faces that kept their loops
        for _ in range(8):
            e=entities(t); way={}
            for fa,(k,a) in e.items():
                if k!='ADVANCED_FACE': continue
                for b in refs(a)[:-1]:
                    fl=e[b][1].rstrip()[-3:]=='.T.'
                    for o in refs(e[refs(e[b][1])[0]][1]): way.setdefault(refs(e[o][1])[-1],[]).append((b,fl==(e[o][1].rstrip()[-3:]=='.T.')))
            own={b for b,*_ in bounds}; ring={b:0 if e.get(refs(e[f][1])[-1],['?'])[0] in('TOROIDAL_SURFACE','SPHERICAL_SURFACE','SURFACE_OF_REVOLUTION') else 1 for b,f,*_ in bounds}; bad=set(); fixed=getattr(seamless,'x',None)
            for c,w in way.items():
                if len(w)==2 and w[0][1]==w[1][1]:
                    mine=[b for b,_ in w if b in own]
                    if mine: bad.add(min(mine,key=lambda b: ring[b]))
            if not bad: break
            t=turn(t,bad)
        else: return None
    return t
def num(w):
    s=('%.17G'%(0.0 if abs(w)<1e-15 else w)); m,_,x=s.partition('E'); m=m if '.' in m else m+'.'
    return m+('E'+x if x else '')
def revolved(t):
    e=entities(t); new=max(e)+1; add=[]
    f=lambda i:[float(x) for x in re.findall(r'-?\d+\.?\d*(?:[eE][-+]?\d+)?',e[i][1].split("'")[-1])]
    for i,(k,a) in list(e.items()):
        if k!='TOROIDAL_SURFACE': continue
        ax=refs(a)[0]; R,r=[float(x) for x in a.split(',')[-2:]]; o,z,x=[f(j) for j in refs(e[ax][1])[:3]]
        c=[p+R*q for p,q in zip(o,x)]; y=[z[1]*x[2]-z[2]*x[1],z[2]*x[0]-z[0]*x[2],z[0]*x[1]-z[1]*x[0]]
        v=lambda q:'('+','.join(num(w) for w in q)+')'
        add+=[f"#{new} = CARTESIAN_POINT('',{v(c)});",f"#{new+1} = DIRECTION('',{v([-w for w in y])});",f"#{new+2} = AXIS2_PLACEMENT_3D('',#{new},#{new+1},#{refs(e[ax][1])[2]});",f"#{new+3} = CIRCLE('',#{new+2},{num(r)});",f"#{new+4} = AXIS1_PLACEMENT('',#{refs(e[ax][1])[0]},#{refs(e[ax][1])[1]});"]
        t=re.sub(r'#%d\s*=\s*TOROIDAL_SURFACE\s*\(.*?\);'%i,f"#{i} = SURFACE_OF_REVOLUTION('',#{new+3},#{new+4});",t,flags=re.S); new+=5
    if not add: return None
    j=t.index('ENDSEC;',t.index('DATA;')); return t[:j]+'\n'.join(add)+'\n'+t[j:]
def put(name,text,true,kind):
    open(f'{out}/{name}.step','w').write(text); truth[name]=dict(true,kind=kind)
def marks(name,t,true,few=False,base='seam'):
    e=entities(t); fs=[i for i,(k,_) in e.items() if k=='ADVANCED_FACE']; bs=[i for i,(k,_) in e.items() if k in('FACE_BOUND','FACE_OUTER_BOUND')]
    flat=[f for f in fs if e.get(refs(e[f][1])[-1],['?'])[0]=='PLANE']; curved=[f for f in fs if f not in flat]
    fb=[b for f in flat for b in refs(e[f][1])[:-1]]; cb=[b for f in curved for b in refs(e[f][1])[:-1]]
    put(name,t,true,base)
    sets={}
    for i in fs: sets[f's{i}']=[i]
    for i in bs: sets[f'b{i}']=[i]
    sets.update(allsense=fs,allbound=bs,all=fs+bs,flatsense=flat,flatbound=fb,curvedsense=curved,curvedbound=cb,flatall=flat+fb,curvedall=curved+cb)
    for k in range(3 if few else 6):
        sets[f'r{k}']=random.sample(fs+bs,random.randint(2,max(2,(len(fs)+len(bs))//2)))
    keys=list(sets)
    if few and len(keys)>16: keys=[k for k in keys if not re.match(r'[sb]\d',k)]+(lambda one: random.sample(one,min(8,len(one))))([k for k in keys if re.match(r'[sb]\d',k)])
    for k in keys:
        if sets[k]: put(f'{name}-{k}',turn(t,sets[k]),true,base+'-marked')
for name,make in parts.items():
    try: s=make()
    except Exception as x: print('PART FAILED',name,x); continue
    for mv,tr in moves().items():
        q=s if tr is None else BRepBuilderAPI_Transform(s,tr,True).Shape()
        true=props(q)
        if true['volume']<0: true['volume']*=-1
        if name in ('vase','drop'):
            c=gp_Pnt(0,0,props(s)['centre'][2])   # the middle of a turned part is on its axis
            if tr is not None: c.Transform(tr)
            true['centre']=[c.X(),c.Y(),c.Z()]
        w=STEPControl_Writer(); w.Transfer(q,STEPControl_AsIs); p=f'{out}/tmp.stp'; w.Write(p); t=open(p).read(); os.remove(p)
        marks(f'{name}_{mv}',t,true,few=mv!='p')
        w=revolved(t)
        if w and mv!='m': marks(f'{name}_{mv}_rev',w,true,few=True)
        if w and mv=='p':
            u=seamless(w,True)
            if u: marks(f'{name}_{mv}_revns',u,true,few=True,base='noseam-consistent')
        for c in (False,True):
            u=seamless(t,c)
            if u and mv!='t': marks(f'{name}_{mv}_ns{int(c)}',u,true,few=True,base='noseam-consistent' if c else 'noseam-asis')
json.dump(truth,open(f'{out}/truth.json','w')); print(len(truth),'files')
