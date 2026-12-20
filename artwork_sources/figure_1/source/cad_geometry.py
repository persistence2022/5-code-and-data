
from lxml import etree as E
N={'p': 'http://schemas.openxmlformats.org/presentationml/2006/main', 'a': 'http://schemas.openxmlformats.org/drawingml/2006/main'}

def tag(p,k):return '{'+N[p]+'}'+k

def emu(v):return round(v*9525)

def element(p,k,**attrs):return E.Element(tag(p,k),{a:str(b) for a,b in attrs.items()})

def geometry(paths):
 coords=[(c[i],c[i+1]) for commands in paths for c in commands for i in range(1,len(c)-1,2)]
 x=min(p[0] for p in coords);y=min(p[1] for p in coords)
 w=max(.001,max(p[0] for p in coords)-x);h=max(.001,max(p[1] for p in coords)-y)
 return x,y,w,h

def update_shape(shape,paths,name,shape_id):
 nv=shape.find('p:nvSpPr/p:cNvPr',N);nv.set('name',name);nv.set('id',str(shape_id))
 x,y,w,h=geometry(paths);pr=shape.find('p:spPr',N);xf=pr.find('a:xfrm',N)
 xf.find('a:off',N).set('x',str(emu(x)));xf.find('a:off',N).set('y',str(emu(y)))
 xf.find('a:ext',N).set('cx',str(emu(w)));xf.find('a:ext',N).set('cy',str(emu(h)))
 pl=pr.find('a:custGeom/a:pathLst',N);path=pl.find('a:path',N)
 if path is None or len(pl)!=1:raise ValueError('Expected one compound path in each native CAD freeform')
 path.set('w',str(emu(w)));path.set('h',str(emu(h)))
 for child in list(path):path.remove(child)
 for commands in paths:
  for c in commands:
   kind={'M':'moveTo','L':'lnTo','C':'cubicBezTo','Z':'close'}.get(c[0])
   if kind is None:raise ValueError('Unsupported path command '+c[0])
   q=E.SubElement(path,tag('a',kind))
   for i in range(1,len(c)-1,2):q.append(element('a','pt',x=emu(c[i]-x),y=emu(c[i+1]-y)))
 return shape
