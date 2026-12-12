#!/usr/bin/env python3
"""Independent, local-only, bounded polygon modeling engine. Python 3.10+."""
import argparse
import base64
from collections import Counter
from dataclasses import dataclass
import json
import math
import re
import struct
import sys

VERSION = '0.1.0'
MAX_FRAME = 65536
MAX_PARTS = 32
MAX_TRIANGLES = 24000
MAX_HISTORY = 4
MAX_EXPORT = 8 * 1024 * 1024
LIMIT = 1e5
NAME = re.compile(r'[A-Za-z_][A-Za-z0-9_]{0,47}\Z', re.ASCII)
NUM = re.compile(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d{1,3})?\Z', re.ASCII)
CALL = re.compile(r'([a-z_]+)\(([^()]*)\)\Z', re.ASCII)

class Rejected(ValueError):
    pass

def require(ok, msg):
    if not ok:
        raise Rejected(msg)

def number(x):
    require(type(x) in (float,int) and math.isfinite(x) and abs(x)<=LIMIT, 'invalid or excessive numeric value')
    return float(x)

def positive(x):
    x=number(x); require(x>=1e-4,'dimension must be at least 0.0001'); return x

def segments(x):
    require(x==int(x) and 8<=x<=96, 'segments must be integer 8..96'); return int(x)

def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b): return sum(x*y for x,y in zip(a,b))

@dataclass(frozen=True)
class Mesh:
    vertices: tuple
    faces: tuple
    # Axis-aligned box occupancy representation, if retained.
    boxes: tuple = ()
    def check(self):
        require(0<len(self.faces)<=MAX_TRIANGLES and len(self.vertices)<=MAX_TRIANGLES*3,'mesh budget exceeded')
        edges=Counter(); directed=Counter(); volume=0.0
        for v in self.vertices:
            for x in v: number(x)
        origin=self.vertices[0]
        for a,b,c in self.faces:
            require(len({a,b,c})==3 and all(0<=i<len(self.vertices) for i in (a,b,c)), 'invalid triangle')
            va,vb,vc=(self.vertices[i] for i in (a,b,c)); n=cross(sub(vb,va),sub(vc,va))
            require(dot(n,n)>1e-32,'degenerate triangle')
            volume+=dot(sub(va,origin),cross(sub(vb,origin),sub(vc,origin)))/6
            for x,y in ((a,b),(b,c),(c,a)):
                edges[tuple(sorted((x,y)))]+=1; directed[x,y]+=1
        require(all(v==2 for v in edges.values()) and all(directed[a,b]==directed[b,a]==1 for a,b in edges),'non-manifold or inconsistent winding')
        require(math.isfinite(volume) and volume>0,'nonpositive volume')
        # A vertex link must form exactly one cycle (reject point-touching shells).
        links={}
        for a,b,c in self.faces:
            for v,x,y in ((a,b,c),(b,c,a),(c,a,b)):
                g=links.setdefault(v,{}); g.setdefault(x,set()).add(y); g.setdefault(y,set()).add(x)
        for g in links.values():
            require(all(len(ns)==2 for ns in g.values()),'non-manifold vertex')
            start=next(iter(g)); seen={start}; stack=[start]
            while stack:
                for nxt in g[stack.pop()]-seen: seen.add(nxt); stack.append(nxt)
            require(len(seen)==len(g),'non-manifold vertex')
        return {'vertices':len(self.vertices),'triangles':len(self.faces),'volume_mm3':volume,'bounds_mm':[[min(v[i] for v in self.vertices) for i in range(3)],[max(v[i] for v in self.vertices) for i in range(3)]], 'closed_oriented_edges':True}

# Exact axis-aligned cell CSG. Coordinate planes split occupied cells; only exterior faces emitted.
def solid_boxes(a,b=(),op='union'):
    allb=a+b; require(0<len(allb)<=64,'box CSG input budget exceeded')
    axes=[sorted({box[k][i] for box in allb for k in (0,1)}) for i in range(3)]
    nx,ny,nz=(len(v)-1 for v in axes)
    require(nx*ny*nz<=4096,'CSG grid budget exceeded')
    indices=[{v:j for j,v in enumerate(ax)} for ax in axes]
    def cells(bs):
        out=set()
        for lo,hi in bs:
            ranges=[range(indices[i][lo[i]],indices[i][hi[i]]) for i in range(3)]
            out.update((i,j,k) for i in ranges[0] for j in ranges[1] for k in ranges[2])
        return out
    aa,bb=cells(a),cells(b)
    occ={'union':lambda:aa|bb,'cut':lambda:aa-bb,'intersect':lambda:aa&bb}[op]()
    require(occ,'empty solid')
    vertices=[]; lookup={}; faces=[]; result=[]
    def vid(pt):
        if pt not in lookup: lookup[pt]=len(vertices); vertices.append(pt)
        return lookup[pt]
    # Each face winds outward, with consistent shared cell edges.
    quads=[((-1,0,0),(0,4,7,3)),((1,0,0),(1,2,6,5)),((0,-1,0),(0,1,5,4)),((0,1,0),(3,7,6,2)),((0,0,-1),(0,3,2,1)),((0,0,1),(4,5,6,7))]
    for i,j,k in sorted(occ):
        x,X=axes[0][i:i+2]; y,Y=axes[1][j:j+2]; z,Z=axes[2][k:k+2]
        result.append(((x,y,z),(X,Y,Z)))
        corners=((x,y,z),(X,y,z),(X,Y,z),(x,Y,z),(x,y,Z),(X,y,Z),(X,Y,Z),(x,Y,Z))
        for (di,dj,dk),q in quads:
            if (i+di,j+dj,k+dk) not in occ:
                u,v,w,t=(vid(corners[h]) for h in q); faces.extend(((u,v,w),(u,w,t)))
                require(len(faces)<=MAX_TRIANGLES,'CSG triangle budget exceeded')
    # Large valid result can be exported but not used in further CSG.
    return Mesh(tuple(vertices),tuple(faces),tuple(result) if len(result)<=64 else ())

def box(x,y,z):
    x,y,z=map(positive,(x,y,z)); return solid_boxes((((-x/2,-y/2,0),(x/2,y/2,z)),))

def cylinder(r,h,n=32):
    r,h,n=positive(r),positive(h),segments(n)
    v=[(r*math.cos(2*math.pi*i/n),r*math.sin(2*math.pi*i/n),z) for z in (0,h) for i in range(n)] + [(0,0,0),(0,0,h)]
    f=[]
    for i in range(n):
        j=(i+1)%n; f.extend(((i,j,j+n),(i,j+n,i+n),(2*n,j,i),(2*n+1,i+n,j+n)))
    return Mesh(tuple(v),tuple(f))

def sphere(r,n=32):
    r,n=positive(r),segments(n); m=n//2
    v=[(0,0,-r)]
    for j in range(1,m):
        phi=-math.pi/2+math.pi*j/m
        v.extend((r*math.cos(phi)*math.cos(2*math.pi*i/n),r*math.cos(phi)*math.sin(2*math.pi*i/n),r*math.sin(phi)) for i in range(n))
    v.append((0,0,r)); top=len(v)-1; f=[]
    for i in range(n):
        j=(i+1)%n; f.append((0,1+j,1+i))
        for k in range(m-2):
            a=1+k*n+i;b=1+k*n+j;f.extend(((a,b,b+n),(a,b+n,a+n)))
        f.append((top,1+(m-2)*n+i,1+(m-2)*n+j))
    return Mesh(tuple(v),tuple(f))

def torus(R,r,n=32,m=16):
    R,r,n,m=positive(R),positive(r),segments(n),segments(m); require(R>r,'major radius must exceed tube radius')
    v=[]; f=[]
    for i in range(n):
        a=2*math.pi*i/n
        for j in range(m):
            b=2*math.pi*j/m; v.append(((R+r*math.cos(b))*math.cos(a),(R+r*math.cos(b))*math.sin(a),r*math.sin(b)))
    for i in range(n):
        for j in range(m):
            a=i*m+j;b=((i+1)%n)*m+j;c=((i+1)%n)*m+(j+1)%m;d=i*m+(j+1)%m;f.extend(((a,b,c),(a,c,d)))
    return Mesh(tuple(v),tuple(f))

def transform(mesh,op,args):
    if op=='move':
        require(len(args)==3,'move(x,y,z)'); d=tuple(args)
        fn=lambda v:tuple(v[i]+d[i] for i in range(3))
    elif op=='scale':
        require(len(args) in (1,3),'scale(s) or scale(x,y,z)'); d=tuple(map(positive,args*3 if len(args)==1 else args))
        fn=lambda v:tuple(v[i]*d[i] for i in range(3))
    else:
        require(len(args)==3,'rotate(x,y,z) in degrees'); a,b,c=map(math.radians,args)
        def fn(v):
            x,y,z=v;y,z=y*math.cos(a)-z*math.sin(a),y*math.sin(a)+z*math.cos(a);x,z=x*math.cos(b)+z*math.sin(b),-x*math.sin(b)+z*math.cos(b);return (x*math.cos(c)-y*math.sin(c),x*math.sin(c)+y*math.cos(c),z)
    return Mesh(tuple(map(fn,mesh.vertices)),mesh.faces,tuple((fn(lo),fn(hi)) for lo,hi in mesh.boxes) if op!='rotate' else ())

PRIMS={'box':(box,{3}),'cylinder':(cylinder,{2,3}),'sphere':(sphere,{1,2}),'torus':(torus,{2,3,4})}
def parse_call(s):
    m=CALL.fullmatch(s.strip());require(m is not None,'expected operation(arguments)'); op,raw=m.groups(); vals=[x.strip() for x in raw.split(',')] if raw.strip() else []
    require(len(vals)<=4,'too many arguments');return op,vals

def nums(vals):
    require(all(len(s)<=32 and NUM.fullmatch(s) for s in vals),'only finite numeric literals accepted'); return [number(float(s)) for s in vals]

class Session:
    def __init__(self): self.parts={};self.history=[];self.checkpoints={}
    def commit(self,parts):
        require(len(parts)<=MAX_PARTS and sum(len(m.faces) for m in parts.values())<=MAX_TRIANGLES,'scene budget exceeded')
        self.history=(self.history+[self.parts])[-MAX_HISTORY:];self.parts=parts
    def evaluate(self,code):
        require(isinstance(code,str) and len(code.encode('utf-8'))<=MAX_FRAME,'script too large or wrong type'); lines=[s.strip() for s in code.splitlines() if s.strip() and not s.lstrip().startswith('#')]
        require(0<len(lines)<=64,'script must have 1..64 statements'); parts=self.parts.copy()
        for line in lines:
            require(len(line)<=512,'statement too long'); name,sep,expr=line.partition('=');name=name.strip();require(sep and NAME.fullmatch(name),'expected name = expression')
            stages=expr.split('|');require(len(stages)<=16,'pipeline too long'); first=stages[0].strip()
            if first in parts: mesh=parts[first]
            else:
                op,vals=parse_call(first);require(op in PRIMS,'unsupported primitive');fn,arity=PRIMS[op];require(len(vals) in arity,'invalid primitive arity');mesh=fn(*nums(vals))
            for stage in stages[1:]:
                op,vals=parse_call(stage)
                if op in ('move','scale','rotate'): mesh=transform(mesh,op,nums(vals))
                elif op in ('union','cut','intersect'):
                    require(len(vals)==1 and vals[0] in parts,'CSG requires existing named part');other=parts[vals[0]];require(mesh.boxes and other.boxes,'CSG limited to axis-aligned box solids');mesh=solid_boxes(mesh.boxes,other.boxes,op)
                else: raise Rejected('unsupported operation')
                require(len(mesh.faces)<=MAX_TRIANGLES,'mesh budget exceeded')
                for vertex in mesh.vertices:
                    for coordinate in vertex: number(coordinate)
            mesh.check();parts[name]=mesh
            require(len(parts)<=MAX_PARTS and sum(len(m.faces) for m in parts.values())<=MAX_TRIANGLES,'scene budget exceeded')
        self.commit(parts);return self.inspect()
    def inspect(self,part=None):
        if part is not None: require(isinstance(part,str) and part in self.parts,'unknown part');return {part:self.parts[part].check()}
        return {k:v.check() for k,v in self.parts.items() if not k.startswith('_')}
    def tx(self,action,tag=None):
        require(isinstance(action,str),'invalid action')
        if action=='checkpoint':
            require(isinstance(tag,str) and NAME.fullmatch(tag),'invalid checkpoint tag');require(tag in self.checkpoints or len(self.checkpoints)<MAX_HISTORY,'checkpoint limit reached');self.checkpoints[tag]=self.parts
        elif action=='rollback':
            require(isinstance(tag,str) and tag in self.checkpoints,'unknown checkpoint');self.commit(self.checkpoints[tag])
        elif action=='undo': require(self.history,'nothing to undo');self.parts=self.history.pop()
        elif action=='reset': self.parts={};self.history=[];self.checkpoints={}
        else: raise Rejected('unknown transaction action')
        return {'parts':list(self.parts)}
    def export(self,fmt,part=None):
        require(isinstance(fmt,str) and fmt in ('obj','stl','glb'),'unsupported export format')
        if part is not None: require(isinstance(part,str) and part in self.parts,'unknown part'); meshes=[(part,self.parts[part])]
        else: meshes=[(k,v) for k,v in self.parts.items() if not k.startswith('_')]
        require(meshes,'empty scene'); data=encode_meshes(meshes,fmt);require(len(data)<=MAX_EXPORT,'export budget exceeded');return data

def float32_mesh(mesh, factor=1.0):
    v=tuple(tuple(struct.unpack('<f',struct.pack('<f',x*factor))[0] for x in p) for p in mesh.vertices)
    require(len(set(v))==len(v),'float32 export would merge vertices')
    for a,b,c in mesh.faces:
        n=cross(sub(v[b],v[a]),sub(v[c],v[a]));require(dot(n,n)>0,'float32 export would collapse a face')
    return v

def encode_meshes(meshes,fmt):
    if fmt=='obj':
        lines=['# Sculta Safe - model units millimeters']; offset=1
        for name,m in meshes:
            lines.append('o '+name);lines.extend('v %.17g %.17g %.17g'%v for v in m.vertices);lines.extend('f %d %d %d'%(a+offset,b+offset,c+offset) for a,b,c in m.faces);offset+=len(m.vertices)
        return ('\n'.join(lines)+'\n').encode()
    if fmt=='stl':
        buf=bytearray(b'Sculta Safe (mm)'.ljust(80,b'\0'));buf+=struct.pack('<I',sum(len(m.faces) for _,m in meshes))
        for _,m in meshes:
            vv=float32_mesh(m)
            for a,b,c in m.faces:
                p,q,r=(vv[i] for i in (a,b,c));n=cross(sub(q,p),sub(r,p));l=math.sqrt(dot(n,n));buf+=struct.pack('<12fH',*(tuple(x/l for x in n)+p+q+r),0)
        return bytes(buf)
    # glTF binary, positions meters and Y-up, indexed triangles.
    binbuf=bytearray(); views=[];access=[];gmeshes=[];nodes=[]
    def view(data,target):
        offset=len(binbuf);binbuf.extend(data);binbuf.extend(b'\0'*(-len(binbuf)%4));views.append({'buffer':0,'byteOffset':offset,'byteLength':len(data),'target':target});return len(views)-1
    for name,m in meshes:
        vv=[(x,z,-y) for x,y,z in float32_mesh(m,0.001)];pp=view(b''.join(struct.pack('<3f',*v) for v in vv),34962);ii=view(b''.join(struct.pack('<3I',*f) for f in m.faces),34963)
        pos=len(access);access.append({'bufferView':pp,'componentType':5126,'count':len(vv),'type':'VEC3','min':[min(v[i] for v in vv) for i in range(3)],'max':[max(v[i] for v in vv) for i in range(3)]});idx=len(access);access.append({'bufferView':ii,'componentType':5125,'count':len(m.faces)*3,'type':'SCALAR'});nodes.append({'mesh':len(gmeshes),'name':name});gmeshes.append({'name':name,'primitives':[{'attributes':{'POSITION':pos},'indices':idx}]})
    doc={'asset':{'version':'2.0','generator':'Sculta Safe'},'scene':0,'scenes':[{'nodes':list(range(len(nodes)))}],'nodes':nodes,'meshes':gmeshes,'buffers':[{'byteLength':len(binbuf)}],'bufferViews':views,'accessors':access};j=json.dumps(doc,separators=(',',':'),allow_nan=False).encode();j+=b' '*(-len(j)%4)
    return struct.pack('<4sII',b'glTF',2,28+len(j)+len(binbuf))+struct.pack('<I4s',len(j),b'JSON')+j+struct.pack('<I4s',len(binbuf),b'BIN\0')+binbuf

TOOLS=[{'name':'eval','description':'Evaluate a bounded numeric geometry pipeline atomically. No file paths or executable code.','inputSchema':{'type':'object','properties':{'code':{'type':'string'}},'required':['code'],'additionalProperties':False}},{'name':'inspect','description':'Inspect named part or visible scene.','inputSchema':{'type':'object','properties':{'part':{'type':'string'}},'additionalProperties':False}},{'name':'tx','description':'Checkpoint, rollback, undo, or reset.','inputSchema':{'type':'object','properties':{'action':{'enum':['checkpoint','rollback','undo','reset']},'tag':{'type':'string'}},'required':['action'],'additionalProperties':False}},{'name':'export','description':'Return model bytes as base64, never write a file.','inputSchema':{'type':'object','properties':{'format':{'enum':['obj','stl','glb']},'part':{'type':'string'}},'required':['format'],'additionalProperties':False}}]

def tool(session,name,args):
    require(isinstance(name,str) and isinstance(args,dict),'invalid tool call'); schema=next((t['inputSchema'] for t in TOOLS if t['name']==name),None);require(schema is not None,'unknown tool');require(set(args)<=set(schema['properties']) and set(schema.get('required',[]))<=set(args),'invalid tool arguments')
    if name=='eval':return session.evaluate(args['code'])
    if name=='inspect':return session.inspect(args.get('part'))
    if name=='tx':return session.tx(args['action'],args.get('tag'))
    fmt=args['format'];data=session.export(fmt,args.get('part'));return {'format':fmt,'encoding':'base64','data':base64.b64encode(data).decode('ascii')}

def strict_json(data):
    def pairs(items):
        out={}
        for k,v in items: require(k not in out,'duplicate JSON key');out[k]=v
        return out
    def reject(x): raise Rejected('non-finite JSON constant')
    return json.loads(data,object_pairs_hook=pairs,parse_constant=reject)

def rpc(session,req):
    require(isinstance(req,dict) and req.get('jsonrpc')=='2.0' and isinstance(req.get('method'),str),'invalid request');mid=req.get('id');require(mid is None or type(mid) in (str,int),'invalid id');method=req['method'];params=req.get('params',{});require(isinstance(params,dict),'invalid params')
    if 'id' not in req:return None
    if method=='initialize': result={'protocolVersion':'2024-11-05','capabilities':{'tools':{}},'serverInfo':{'name':'sculta-safe','version':VERSION}}
    elif method=='ping':result={}
    elif method=='tools/list':result={'tools':TOOLS}
    elif method=='tools/call':
        try: result={'content':[{'type':'text','text':json.dumps(tool(session,params.get('name'),params.get('arguments',{})),allow_nan=False,separators=(',',':'))}],'isError':False}
        except (Rejected,TypeError,OverflowError,UnicodeError):result={'content':[{'type':'text','text':'Rejected: invalid or unsupported modeling request'}],'isError':True}
    else:return {'jsonrpc':'2.0','id':mid,'error':{'code':-32601,'message':'Method not found'}}
    return {'jsonrpc':'2.0','id':mid,'result':result}

def serve():
    s=Session(); inp=sys.stdin.buffer;out=sys.stdout
    while True:
        raw=inp.readline(MAX_FRAME+1)
        if not raw:return
        if len(raw)>MAX_FRAME:
            # Fail closed instead of reading arbitrary-length attacker frames.
            out.write('{"jsonrpc":"2.0","id":null,"error":{"code":-32600,"message":"Frame too large"}}\n');out.flush();return
        try: reply=rpc(s,strict_json(raw))
        except (ValueError,TypeError,RecursionError,OverflowError,UnicodeError):reply={'jsonrpc':'2.0','id':None,'error':{'code':-32600,'message':'Invalid request'}}
        if reply is not None: out.write(json.dumps(reply,allow_nan=False,separators=(',',':'))+'\n');out.flush()

def main():
    p=argparse.ArgumentParser(description=__doc__);sp=p.add_subparsers(dest='command',required=True);sp.add_parser('mcp');ev=sp.add_parser('eval');ev.add_argument('script',help='operator-selected file, or - for stdin');ev.add_argument('--out');ev.add_argument('--part');a=p.parse_args()
    if a.command=='mcp':serve();return 0
    try:
        if a.script=='-': raw=sys.stdin.buffer.read(MAX_FRAME+1)
        else:
            with open(a.script,'rb') as f:raw=f.read(MAX_FRAME+1)
        require(len(raw)<=MAX_FRAME,'script too large');s=Session();report=s.evaluate(raw.decode('utf-8'))
        if a.out:
            fmt=a.out.rsplit('.',1)[-1].lower();data=s.export(fmt,a.part)
            # Explicit operator-only path; exclusive creation rejects existing files/symlinks.
            with open(a.out,'xb') as f:f.write(data)
        print(json.dumps(report,indent=2,allow_nan=False));return 0
    except (Rejected,OSError,UnicodeError,OverflowError) as e: print('Error:',e,file=sys.stderr);return 1

if __name__=='__main__':raise SystemExit(main())
