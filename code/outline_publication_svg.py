from pathlib import Path
import argparse, re
from copy import deepcopy
from lxml import etree as E
import pymupdf as fitz
def outline_pdf(pdf):
 p=pdf[0];svg=p.get_svg_image(text_as_path=True)
 data=E.fromstring(svg.encode('utf8'))
 xl='{http://www.w3.org/1999/xlink}href'
 use=data.findall('.//{*}use')
 defs={n.get('id'):n for n in data.xpath('//*[@id]')}
 for y in use:
  path=defs[y.get(xl)[1:]]
  assert E.QName(path).localname=='path'
  df=deepcopy(path);df.attrib.pop('id',None)
  for key,v in y.attrib.items():
   if key not in ('data-text',xl):df.set(key,v)
  df.tail=y.tail;y.getparent().replace(y,df)
 for s in defs:
  n=defs[s]
  if s.startswith('font_'):n.getparent().remove(n)
 for e in data.iter():
  if e.get('data-text'):e.attrib.pop('data-text')
 data.set('width',('%g'%p.rect.width)+'pt');data.set('height',('%g'%p.rect.height)+'pt')
 assert not data.findall('.//{*}image') and not data.findall('.//{*}use')
 return E.tostring(data,xml_declaration=True,encoding='utf-8')
def circles(svg):
 root=E.fromstring(svg)
 count=0
 for path in root.xpath('//*[@stroke-dasharray="0,4"]'):
  d=path.get('d')
  assert re.fullmatch(r'M[.0-9]+ [.0-9]+[VH][.0-9]+',d),d
  x,y,q=map(float,re.findall(r'\d+(?:\.\d+)?',d))
  assert path.get('stroke-width')=='1'and path.get('stroke-linecap')=='round'
  dx,dy=(1,0)if 'H'in d else(0,-1)
  assert abs((q-(x if dx else y))*(dx+dy)-337)<1e-6
  g=E.Element('{http://www.w3.org/2000/svg}g',fill=path.get('stroke'),transform=path.get('transform'))
  for j in range(0,338,4):
   E.SubElement(g,'{http://www.w3.org/2000/svg}circle',cx=('%g'%(x+j*dx)),cy=('%g'%(y+j*dy)),r='0.5')
   count+=1
  path.getparent().replace(path,g)
 assert count==340
 return E.tostring(root,encoding='utf-8',xml_declaration=True)

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--input',type=Path,required=True)
 ap.add_argument('--output',type=Path,required=True)
 opt=ap.parse_args()
 f=opt.input.resolve(strict=True)
 docs=[f] if f.is_file() else sorted(f.glob('*.pdf'))
 if not docs:raise ValueError("No PDFs in input directory")
 target=opt.output.resolve()
 target.mkdir(parents=True,exist_ok=False)
 for p in docs:
  with fitz.open(p) as x:
   if x.page_count!=1 or x[0].get_image_info():raise ValueError('Expected a single vector artboard in '+str(p))
   s=outline_pdf(x)
   if p.stem=='FigS09_response_scale_domains':s=circles(s)
   (target/(p.stem+'.svg')).write_bytes(s)
   print(p.name)
if __name__=='__main__':main()
