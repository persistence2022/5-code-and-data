from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from lxml import etree as E
import argparse,json,hashlib,copy,re
from legend_layout import apply_legend_layout
N={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main','m':'http://schemas.openxmlformats.org/officeDocument/2006/math'}
HERE=Path(__file__).resolve().parent
from cad_geometry import update_shape
BLOCK=128
def digest(f):
 return hashlib.sha256(f.read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--input','--layout',dest='input',type=Path,default=HERE/'layout_template.pptx')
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
 apply_legend_layout(root)
 if len(root.findall('.//m:oMath',N))!=13:raise ValueError('Unexpected Office Math object count')
 for label,box in [('Tower', [68, 125, 130, 270]), ('Joint', [266, 124, 198, 273])]:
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

