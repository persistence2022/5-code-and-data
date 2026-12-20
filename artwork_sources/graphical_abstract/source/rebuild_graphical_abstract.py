from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from lxml import etree as E
import argparse,json,hashlib,copy,re
from legend_layout import apply_legend_layout
N={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main','m':'http://schemas.openxmlformats.org/officeDocument/2006/math'}
HERE=Path(__file__).resolve().parent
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

BLOCK=128
def digest(f):
 return hashlib.sha256(f.read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--input','--layout',dest='input',type=Path,default=HERE/'../graphical_abstract.pptx')
 ap.add_argument('--geometry-dir',type=Path,default=HERE/'geometry')
 ap.add_argument('--output',type=Path,required=True)
 opt=ap.parse_args()
 dest=opt.output.resolve()
 if dest.exists() or dest.suffix.lower()!='.pptx':raise ValueError('Supply a new .pptx path')
 for src in json.loads((HERE/'scientific_data.json').read_text('utf-8'))['source_files']:
  if digest(HERE/src['path'])!=src['sha256']:raise ValueError('Unexpected numerical input '+src['path'])
 with ZipFile(opt.input) as z:files={n:z.read(n)for n in z.namelist()}
 sheet='ppt/slides/slide1.xml'
 root=E.fromstring(files[sheet])
 title=json.loads((HERE/'scientific_data.json').read_text('utf-8'))['figure_labels']['title']
 heading,=root.xpath('.//p:sp[p:nvSpPr/p:cNvPr[@name="Heading__Title"]]',namespaces=N)
 assert ' '.join(heading.xpath('.//a:t/text()',namespaces=N))==title
 for item in ('docProps/app.xml','docProps/core.xml'):
  if title.encode('utf8') not in files[item]:raise ValueError('Title mismatch in '+item)
 apply_legend_layout(root)
 if len(root.findall('.//m:oMath',N))!=3:raise ValueError('Unexpected Office Math object count')
 for label,box in [('Tower', [86, 224, 158, 284]), ('Joint', [280, 232, 184, 270])]:
  d=json.loads((opt.geometry_dir/(label.lower()+'_geometry.json')).read_text('utf-8'))
  if len(d['paths'])!=d['native_path_count']:raise ValueError(label)
  scale=min(box[2]/d['width'],box[3]/d['height'])
  x=box[0]+(box[2]-d['width']*scale)/2
  y=box[1]+(box[3]-d['height']*scale)/2
  units=[[[c[0]]+[x+c[i]*scale if i%2 else y+c[i]*scale for i in range(1,len(c))]for c in row]for row in d['paths']]
  used=set()
  for sp in root.findall('.//p:sp',N):
   nv=sp.find('p:nvSpPr/p:cNvPr',N)
   name=nv.get('name','')
   index=re.fullmatch(r'(?:A__)?'+label+r' CAD paths (\d+)(?:-\d+)?',name)
   if not index:continue
   pos=int(index[1])-1
   if pos%128 or pos in used:raise ValueError(name)
   used.add(pos)
   update_shape(sp,units[pos:pos+BLOCK],name,nv.get('id'))
  if used!=set(range(0,len(units),BLOCK)):raise ValueError('CAD frame count differs from projection')
  print(label,len(units),'projected paths in',len(used),'editable freeforms')
 files[sheet]=E.tostring(root,encoding='UTF-8',xml_declaration=True,standalone=True)
 dest.parent.mkdir(parents=True,exist_ok=True)
 with ZipFile(dest,'x',ZIP_DEFLATED)as z:
  for k,v in files.items():z.writestr(k,v)
if __name__=='__main__':main()

