







from pathlib import Path
from pypdf import PdfReader
from pypdf.generic import ContentStream
from lxml import etree as E
import json, math, copy, hashlib, collections, argparse
P=argparse.ArgumentParser()
P.add_argument('--projection-dir',required=True,type=Path)
P.add_argument('--output-dir',required=True,type=Path)
ARGS=P.parse_args()
INPUT=ARGS.projection_dir.resolve()
ROOT=ARGS.output_dir.resolve()
if ROOT.exists():raise FileExistsError('Use a new output directory: '+str(ROOT))
ROOT.mkdir(parents=True)
NS='http://www.w3.org/2000/svg'
def mul(a,b):
    A,B,C,D,X,Y=a;a,b,c,d,e,f=b
    return [A*a+C*b,B*a+D*b,A*c+C*d,B*c+D*d,A*e+C*f+X,B*e+D*f+Y]
def point(m,x,y):return [m[0]*x+m[2]*y+m[4],m[1]*x+m[3]*y+m[5]]
def color(v):
    if len(v)==1:v=v*3
    if len(v)==4:
        c,m,y,k=v;v=[1-min(1,c+k),1-min(1,m+k),1-min(1,y+k)]
    return '#'+''.join(f'{max(0,min(255,round(float(q)*255))):02x}' for q in v)
def path_bounds(cmds):
    vals=[];curr=None;start=None
    for c in cmds:
        if c[0]=='M':curr=c[1:];start=curr;vals.append(curr)
        elif c[0]=='L':curr=c[1:];vals.append(curr)
        elif c[0]=='C':
            p0=curr;p1=c[1:3];p2=c[3:5];p3=c[5:7];vals.extend([p0,p3])
            for j in [0,1]:
                a=-p0[j]+3*p1[j]-3*p2[j]+p3[j];b=2*(p0[j]-2*p1[j]+p2[j]);d=p1[j]-p0[j]
                ts=[]
                if abs(a)<1e-14:
                    if abs(b)>1e-14:ts=[-d/b]
                else:
                    disc=b*b-4*a*d
                    if disc>=0:ts=[(-b+math.sqrt(disc))/(2*a),(-b-math.sqrt(disc))/(2*a)]
                for t in ts:
                    if 0<t<1:vals.append([(1-t)**3*p0[k]+3*(1-t)**2*t*p1[k]+3*(1-t)*t*t*p2[k]+t**3*p3[k] for k in [0,1]])
            curr=p3
        elif c[0]=='Z':curr=start
    return [min(p[0] for p in vals),min(p[1] for p in vals),max(p[0] for p in vals),max(p[1] for p in vals)]
def transform_cmd(c,ox,top):
    if c[0]=='Z':return ['Z']
    out=[c[0]]
    for i in range(1,len(c),2):out.extend([c[i]-ox,top-c[i+1]])
    return out
def path_string(cmds):return ' '.join(c[0]+(' '.join(format(float(x),'.16g') for x in c[1:]) if len(c)>1 else '') for c in cmds)
def convert(kind):
    src=INPUT/f'{kind}_model_projection.pdf'
    reader=PdfReader(src);assert len(reader.pages)==1
    p=reader.pages[0];res=p['/Resources'];ops=ContentStream(p.get_contents(),reader).operations
    state={'ctm':[1,0,0,1,0,0],'width':1,'stroke':'#000000','fill':'#000000','strokeOpacity':1,'fillOpacity':1,'lineJoin':'miter','lineCap':'butt','miterLimit':10,'clips':[],'dash':[],'dashOffset':0}
    stack=[];paths=[];clips=[];cur=[];clipPending=None;counts=collections.Counter()
    for operands,ob in ops:
        op=ob.decode();counts[op]+=1
        v=list(operands)
        if op=='q':stack.append(copy.deepcopy(state))
        elif op=='Q':state=stack.pop()
        elif op=='cm':state['ctm']=mul(state['ctm'],list(map(float,v)))
        elif op in ['m','l']:
            cur.append([{'m':'M','l':'L'}[op]]+point(state['ctm'],float(v[0]),float(v[1])))
        elif op=='c':cur.append(['C']+sum([point(state['ctm'],float(v[i]),float(v[i+1])) for i in [0,2,4]],[]))
        elif op=='v':
            cp=cur[-1][-2:];cur.append(['C']+cp+point(state['ctm'],float(v[0]),float(v[1]))+point(state['ctm'],float(v[2]),float(v[3])))
        elif op=='y':
            a=point(state['ctm'],float(v[0]),float(v[1]));b=point(state['ctm'],float(v[2]),float(v[3]));cur.append(['C']+a+b+b)
        elif op=='h':cur.append(['Z'])
        elif op=='re':
            x,y,w,h=map(float,v);cur.extend([['M']+point(state['ctm'],x,y),['L']+point(state['ctm'],x+w,y),['L']+point(state['ctm'],x+w,y+h),['L']+point(state['ctm'],x,y+h),['Z']])
        elif op in ['W','W*']:clipPending='nonzero' if op=='W' else 'evenodd'
        elif op in ['S','s','f','f*','F','B','B*','b','b*','n']:
            if op in ['s','b','b*']:cur.append(['Z'])
            if op!='n':
                a,b,c,d,_,_=state['ctm'];sx=math.hypot(a,b);sy=math.hypot(c,d)
                if abs(sx-sy)>1e-9 or abs(a*c+b*d)>1e-9:raise RuntimeError('Nonuniform/skew stroke CTM needs explicit geometric stroking, not scalar approximation')
                q={'id':len(paths)+1,'type':'path','commands':copy.deepcopy(cur),'stroke':'#19354C' if op in ['S','s','B','B*','b','b*'] else 'none','fill':'#FFFFFF' if op in ['f','f*','F','B','B*','b','b*'] else 'none','sourceStroke':state['stroke'],'sourceFill':state['fill'],'strokeWidth':state['width']*sx,'lineJoin':state['lineJoin'],'lineCap':state['lineCap'],'miterLimit':state['miterLimit'],'strokeOpacity':state['strokeOpacity'],'fillOpacity':state['fillOpacity'],'fillRule':'evenodd' if '*' in op else 'nonzero','clipIds':list(state['clips']),'dash':[x*sx for x in state['dash']],'dashOffset':state['dashOffset']*sx,'sourceCTM':list(state['ctm'])}
                paths.append(q)
            if clipPending:
                clip={'id':'clip'+str(len(clips)+1),'commands':copy.deepcopy(cur),'fillRule':clipPending,'sourceCTM':list(state['ctm']),'bbox':path_bounds(cur)};clips.append(clip);state['clips'].append(clip['id']);clipPending=None
            cur=[]
        elif op=='w':state['width']=float(v[0])
        elif op=='j':state['lineJoin']=['miter','round','bevel'][int(v[0])]
        elif op=='J':state['lineCap']=['butt','round','square'][int(v[0])]
        elif op=='M':state['miterLimit']=float(v[0])
        elif op=='d':state['dash']=list(map(float,v[0]));state['dashOffset']=float(v[1])
        elif op in ['RG','G','K']:state['stroke']=color(list(map(float,v)))
        elif op in ['rg','g','k']:state['fill']=color(list(map(float,v)))
        elif op=='gs':
            g=res['/ExtGState'][v[0]].get_object()
            for key,value in g.items():
                if key=='/CA':state['strokeOpacity']=float(value)
                elif key=='/ca':state['fillOpacity']=float(value)
                elif key=='/BM':assert str(value)=='/Normal'
                elif key not in ['/Type']:raise RuntimeError('Unhandled graphics state '+key)
        elif op in ['CS','cs']:assert str(v[0]) in ['/DeviceGray','/DeviceRGB','/DeviceCMYK']
        elif op in ['BDC','BMC','EMC']:
                                                                             
            pass
        else:raise RuntimeError('Unsupported PDF operator: '+op)
    assert not stack and not cur
    bbox=None;cliplookup={c['id']:c for c in clips};outside=0
    for pth in paths:
        b=path_bounds(pth['commands']);r=pth['strokeWidth']/2 if pth['stroke']!='none' else 0
        b=[b[0]-r,b[1]-r,b[2]+r,b[3]+r]
        for cid in pth['clipIds']:
            cb=cliplookup[cid]['bbox'];old=list(b);b=[max(b[0],cb[0]),max(b[1],cb[1]),min(b[2],cb[2]),min(b[3],cb[3])]
            outside+=b!=old
        if b[2]<b[0] or b[3]<b[1]:continue
        bbox=b if bbox is None else [min(bbox[0],b[0]),min(bbox[1],b[1]),max(bbox[2],b[2]),max(bbox[3],b[3])]
    ox,oy,xmax,top=bbox;w=xmax-ox;h=top-oy
    for item in paths+clips:item['commands']=[transform_cmd(c,ox,top) for c in item['commands']]
    for cl in clips:cl['bbox']=path_bounds(cl['commands'])
    scene={'schema':'ordered-vector-scene-1','source':str(src),'sourceSha256':hashlib.sha256(src.read_bytes()).hexdigest(),'width':w,'height':h,'viewBox':[0,0,w,h],'sourceInkBBoxPDF':bbox,'pdfToSceneCTM':[1,0,0,-1,-ox,top],'coordinateUnits':'PDF points','coordinateRule':'Absolute cropped-canvas coordinates, top-down y. No path sampling, simplification, or raster tracing.','clips':clips,'shapes':paths,'operatorCounts':dict(counts),'recoloring':'All strokes #19354C; painted fills white if present. Original paint colors also recorded per path.','sourceCurveNote':'These AutoCAD hidden-line PDFs contain native M/L paths only; no cubic curves occur. Converter preserves C commands analytically whenever present.'}
    compact={'name':kind,'width':w,'height':h,'units':'PDF points','paths':[p['commands'] for p in paths],'source_pdf':kind+'_model_projection.pdf','source_pdf_sha256':scene['sourceSha256'],'native_path_count':len(paths),'geometry_rule':'All native AutoCAD hidden-line paths preserved without simplification. Uniform scaling and translation only.'}
    dst=ROOT/f'{kind}_geometry.json';dst.write_text(json.dumps(compact,separators=(',',':')),encoding='utf8')
    svg=E.Element('{'+NS+'}svg',nsmap={None:NS},width=f'{w}pt',height=f'{h}pt',viewBox=f'0 0 {w} {h}')
    defs=E.SubElement(svg,'{'+NS+'}defs')
    for cl in clips:
        cp=E.SubElement(defs,'{'+NS+'}clipPath',id=cl['id'],clipPathUnits='userSpaceOnUse');E.SubElement(cp,'{'+NS+'}path',d=path_string(cl['commands']),attrib={'clip-rule':cl['fillRule']})
    for pth in paths:
        parent=svg
        for cid in pth['clipIds']:parent=E.SubElement(parent,'{'+NS+'}g',attrib={'clip-path':f'url(#{cid})'})
        attrs={'d':path_string(pth['commands']),'fill':pth['fill'],'stroke':pth['stroke'],'stroke-width':str(pth['strokeWidth']),'stroke-linecap':pth['lineCap'],'stroke-linejoin':pth['lineJoin'],'stroke-miterlimit':str(pth['miterLimit']),'fill-rule':pth['fillRule'],'stroke-opacity':str(pth['strokeOpacity']),'fill-opacity':str(pth['fillOpacity'])}
        if pth['dash']:attrs['stroke-dasharray']=' '.join(map(str,pth['dash']));attrs['stroke-dashoffset']=str(pth['dashOffset'])
        E.SubElement(parent,'{'+NS+'}path',attrib=attrs)
    svgpath=ROOT/f'{kind}_model_projection.svg';svgpath.write_bytes(E.tostring(svg,encoding='utf8',xml_declaration=True))
    report={'kind':kind,'source_sha256':scene['sourceSha256'],'paths':len(paths),'clips':len(clips),'path_command_counts':dict(collections.Counter(c[0] for p in paths for c in p['commands'])),'strokeWidths':sorted(set(p['strokeWidth'] for p in paths)),'ctms':list({tuple(p['sourceCTM']) for p in paths}),'crop_bbox_pdf_points':bbox,'width_pt':w,'height_pt':h,'stroke_bbox_intersected_with_clip':outside,'images':0,'raster_tracing':False,'approximation_used':False,'paint_order_preserved':True,'native_curves_found':counts.get('c',0)+counts.get('v',0)+counts.get('y',0)}
    return report
if __name__=='__main__':
    out=[convert(k) for k in ['tower','joint']]
    (ROOT/'cad_vector_scene_audit.json').write_text(json.dumps(out,indent=2),encoding='utf8');print(json.dumps(out,indent=2))
