N={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
POSITIONS={'Math__nominal': [9944100, 1435100], 'Math__half': [9944100, 1803400], 'Vertex key': [681990, 8962390], 'Vertex key label': [876300, 8851900], 'Stationary key': [1908810, 8957310], 'Stationary key label': [2108200, 8851900], 'Curve key nominal': [9740900, 1625600], 'Curve key half preload': [9740900, 1993900]}
def apply_legend_layout(root):
 found=set()
 for sp in root.findall('.//p:sp',N)+root.findall('.//p:cxnSp',N):
  nv=sp.find('./*/p:cNvPr',N)
  if nv is None:continue
  name=nv.get('name','')
  if name in POSITIONS:
   found.add(name)
   off=sp.find('p:spPr/a:xfrm/a:off',N)
   off.set('x',str(POSITIONS[name][0]))
   off.set('y',str(POSITIONS[name][1]))
 if set(POSITIONS)!=found:raise ValueError('Expected legend objects are missing')
 return root
