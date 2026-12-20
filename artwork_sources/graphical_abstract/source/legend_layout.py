N={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
POSITIONS={'Response__Nominal swatch': [1152525, 6962775], 'Response__Nominal legend': [1552575, 6819900], 'Response__Half swatch': [1152525, 7258050], 'Response__Half legend': [1552575, 7115175], 'Mechanism__Positive key': [14287500, 7610475], 'Mechanism__Positive legend': [14573250, 7486650], 'Mechanism__Negative key': [14287500, 7867650], 'Mechanism__Negative legend': [14573250, 7743825], 'Mechanism__Cumulative key': [14287500, 8172450], 'Mechanism__Cumulative legend': [14678025, 8001000], 'Vertex legend symbol': [8141970, 2096770], 'Vertex legend': [8331200, 1968500], 'Edge root legend symbol': [9152890, 2091690], 'Edge root legend': [9347200, 1968500]}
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
