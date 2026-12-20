from pathlib import Path
import argparse, csv, hashlib, json, subprocess, sys
from typing import Final
from xml.dom import minidom
from zipfile import ZipFile, ZIP_DEFLATED
import pythoncom
from win32com.client import dynamic
D=Path(__file__).resolve().parents[2]
def rows(p):
 with p.open(encoding="utf-8-sig",newline="") as f:
  return list(csv.DictReader(f))
navy='183855'; teal='007C84'; rust='C3482B';gray='677989';slate='445D71';dark='1B2936';white='FFFFFF'; pale='C5D3DD'
def rgb(c):return int(c[4:6]+c[2:4]+c[:2],16)
def shape(n,x,name=True):
 if name:x.Name=n
 if collecting is not None:collecting.append(n)
 return x
def settext(x,txt=None,fs=None,c=None,b=None,align=None):
 tf=x.TextFrame
 tf.AutoSize=0;tf.WordWrap=0
 tf.MarginTop=0;tf.MarginBottom=0;tf.MarginLeft=0;tf.MarginRight=0
 tf.VerticalAnchor=3
 tr=tf.TextRange
 if txt is not None:
  tr.Text=txt
  if tr.Text != txt:raise ValueError('Text changed in PowerPoint')
 tr.Font.Name="Times New Roman"
 if fs:tr.Font.Size=float(fs)
 if b!=None:tr.Font.Bold=-int(bool(b))
 if c:tr.Font.Color.RGB=rgb(c)
 if align:tr.ParagraphFormat.Alignment=align
 return x
def text(n,x,y,w,h,txt,fs=19,c=navy,b=0,align=2):
 z=shape(n,sh.AddTextbox(1,float(x),float(y),float(w),float(h)))
 z.Line.Visible=0;z.Fill.Visible=0
 return settext(z,txt,fs,c,b,align)
def style(s,fill=None,edge=None,lw=1.1,dash=1):
 if fill:
  s.Fill.Visible=-1;s.Fill.Solid();s.Fill.ForeColor.RGB=rgb(fill)
 else:s.Fill.Visible=0
 s.Line.Visible=-int(bool(edge))
 if edge:
  s.Line.ForeColor.RGB=rgb(edge);s.Line.Weight=lw;s.Line.DashStyle=dash
 return s
def seg(n,x,y,x1,y1,c=navy,lw=1.3,dash=1,arrow=False):
 s=shape(n,sh.AddLine(float(x),float(y),float(x1),float(y1)))
 s.Line.ForeColor.RGB=rgb(c);s.Line.Weight=lw;s.Line.DashStyle=dash
 if arrow:
  s.Line.EndArrowheadStyle=2;s.Line.EndArrowheadLength=3;s.Line.EndArrowheadWidth=3
 return s
def rect(n,x,y,w,h,fill=None,edge=None,lw=1.1,dash=1):
 return style(shape(n,sh.AddShape(1,float(x),float(y),float(w),float(h))),fill,edge,lw,dash)
def dot(n,x,y,r,fill,edge=white,lw=.8):
 return style(shape(n,sh.AddShape(9,float(x-r),float(y-r),float(2*r),float(2*r))),fill,edge,lw)
def path(n,pts,fill=None,edge=None,lw=1.1,dash=1):
 u=sh.BuildFreeform(1,*pts[0])
 for x,y in pts[1:]+([pts[0]] if fill else []):u.AddNodes(0,1,float(x),float(y))
 return style(shape(n,u.ConvertToShape()),fill,edge,lw,dash)
def begin():
 global collecting
 assert collecting is None
 collecting=[]
def finish(n):
 global collecting
 if len(collecting)>1:
  grp=sh.Range(tuple(collecting)).Group()
  grp.Name=n
 collecting=None

def scale():
    tab = rows(D/'figures/data/FigS09_zero_contours.csv')
    if len(tab) != 18:
        raise ValueError("Expected two nine-point boundaries")
    for i, idx in enumerate("abcd"):
        j, zoom = i % 2, i >= 2
        h = ("TC1-18", "TC2-18")[j]
        p = idx + "__"
        left, top = 510*j, 455*int(zoom)
        X, Y, size = left+118., top+34., 337.
        limits = [(-.1, .1, -.1, .1)] * 2 + [(-.1, -.08, .08, .1), (.09, .1, -.1, -.09)]
        lo, hi, y0, y1 = limits[i]

        def xy(x, y):
            return (X+size*(x-lo)/(hi-lo), Y+size*(y1-y)/(y1-y0))

        points = [xy(float(r["change_A_pct"]), float(r["change_B_pct"]))
                  for r in tab if r["hotspot"] == h]
        if len(points) != 9 or not all(X-1e-6 <= x <= X+size+1e-6 and
                                      Y-1e-6 <= y <= Y+size+1e-6 for x,y in points):
            raise ValueError("Invalid zero contour for " + h)
        begin()
        pos, neg = "DEEFEF", "F9E7E1"
        rect(p+"Separate scales", X, Y, size, size, neg if j else pos)
        corner = (X+size, Y+size) if j else (X, Y)
        path(p+"Sign reversal", points+[corner], pos if j else neg)
        if not zoom:
            seg(p+"Unchanged half preload", X+size/2, Y, X+size/2, Y+size, "91A6B7", 1., 3)
            seg(p+"Unchanged nominal", X, Y+size/2, X+size, Y+size/2, "91A6B7", 1., 3)
            seg(p+"Common scale", X, Y+size, X+size, Y, navy, 2.6, 4)

            dx = size * (.05 if j else .1) * (-1 if j else 1)
            a, b = corner
            path(p+"Detail window", [(a+dx,b),(a+dx,b+dx),(a,b+dx)], None, dark, 1.65, 4)
        path(p+"Equal damage contour", points, None, dark, 3.1)
        rect(p+"Frame", X, Y, size, size, None, dark, 1.3)
        if not zoom:
            dot(p+"Unscaled pair", X+size/2, Y+size/2, 5.4, navy, white, 1.5)

            seg(p+"Common scale key", X+15, Y+57, X+43, Y+57, navy, 2.6, 4)
            dot(p+"Unit scales key", X+29, Y+88, 5.4, navy, white, 1.5)
            seg(p+"Equal damage key", X+15, Y+119, X+43, Y+119, dark, 3.1)
        else:
            key_x, key_y = (X+154, Y+151) if not j else (X+24, Y+150)
            seg(p+"Equal damage key", key_x, key_y, key_x+28, key_y, dark, 3.1)
        for k in range(5):
            dx = size*k/4
            seg(p+f"x tick {k}", X+dx, Y+size, X+dx, Y+size+5, dark, 1.25)
            seg(p+f"y tick {k}", X-5, Y+size-dx, X, Y+size-dx, dark, 1.25)

        if not zoom:
            for k, (label, colour) in enumerate([("Common scale", navy), ("Unit scales", navy),
                                                    ("Equal damage", dark)]):
                text(p+label+" label", X+50, Y+42+k*31, 116, 28, label, 18.5, colour, 0, 1)
            text(p+"Main sign", X+174, Y+250, 134, 30,
                 "Negative" if j else "Positive", 20.5, rust if j else teal, 1)
        else:
            text(p+"Equal damage label", key_x+35, key_y-15, 122, 28,
                 "Equal damage", 18.5, dark, 0, 1)
            text(p+"Negative sign", X+14, Y+45, 121, 30, "Negative", 20.5, rust, 1)
            text(p+"Positive sign", X+197, Y+250, 121, 30, "Positive", 20.5, teal, 1)

        def fmt(val):
            if abs(val) < 1.e-8:
                return "0"
            digits = 4 if zoom and j else 3 if zoom else 2
            return f"{val:.{digits}f}".replace("-", "−")

        for k in range(5):
            dx = size*k/4
            text(p+f"x number {k}", X+dx-39, Y+size+6, 78, 26,
                 fmt(lo+(hi-lo)*k/4), 18, dark)
            text(p+f"y number {k}", X-82, Y+size-dx-13.5, 71, 26,
                 fmt(y0+(y1-y0)*k/4), 18, dark, 0, 3)
        text(p+"Horizontal axis", X-20, Y+size+37, 377, 29,
             "Half-preload scale change (%)", 19.4, dark)
        z = text(p+"Vertical axis", left+20.-size/2, Y+size/2-15, size, 30,
                 "Nominal scale change (%)", 19.4, dark)
        z.Rotation = 270
        text(p+"Panel", left+6, top+1, 48, 30, "("+idx+")", 23, navy, 1, 1)
        finish("Panel "+idx+"   "+h+("   Detail" if zoom else "   Scale domain"))


def powerpoint():
    raw = pythoncom.GetActiveObject("{91493441-5A91-11CF-8700-00AA0060263B}")
    return dynamic.Dispatch(raw.QueryInterface(pythoncom.IID_IDispatch))


def isolated_shell(source, destination):
    ns = "{http://schemas.openxmlformats.org/presentationml/2006/main}"
    with ZipFile(source) as src, ZipFile(destination, "x", ZIP_DEFLATED) as dst:
        for name in src.namelist():
            b = src.read(name)
            if name == "ppt/slides/slide1.xml":
                slide = minidom.parseString(b)
                groups = list(slide.getElementsByTagNameNS(ns[1:-1],"grpSp"))
                if len(groups) != 4:
                    raise ValueError("Expected four original panel groups")
                for group in groups:
                    group.parentNode.removeChild(group)
                b = slide.toxml(encoding="utf-8")
            dst.writestr(name, b)


def bind(pres, target, read_only):
    if Path(pres.FullName).resolve() != target or bool(pres.ReadOnly) != read_only:
        raise RuntimeError("Unexpected presentation or access mode")


def remove_editor_metadata(file):
    copy = file.with_suffix(".metadata")
    with ZipFile(file) as src, ZipFile(copy, "x", ZIP_DEFLATED) as dest:
        for name in src.namelist():
            data = src.read(name)
            if name == "docProps/core.xml":
                document = minidom.parseString(data)
                root = document.documentElement
                for node in list(root.childNodes):
                    if node.nodeType == node.ELEMENT_NODE and node.localName != "title":
                        root.removeChild(node)
                data = document.toxml(encoding="utf-8")
            dest.writestr(name, data)
    copy.replace(file)


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def main():
    global sh, collecting
    parser = argparse.ArgumentParser(description="Build Fig. S9 using native PowerPoint geometry")
    parser.add_argument("--output", type=Path, required=True)
    folder = parser.parse_args().output.resolve()
    stem = "FigS09_response_scale_domains"
    AUTHORIZED_TARGET_PPTX: Final = (folder / (stem+".pptx")).resolve()
    source = D / "figures" / "native" / AUTHORIZED_TARGET_PPTX.name
    folder.mkdir(parents=True, exist_ok=False)
    isolated_shell(source, AUTHORIZED_TARGET_PPTX)


    pids = subprocess.check_output(["tasklist", "/FI", "IMAGENAME eq POWERPNT.EXE",
                                    "/FO", "csv", "/NH"])
    app = powerpoint()
    protected = [str(app.Presentations.Item(k).FullName)
                 for k in range(1, app.Presentations.Count+1)]
    if any(Path(f).resolve() == AUTHORIZED_TARGET_PPTX for f in protected):
        raise RuntimeError("Output is already open")
    print("PowerPoint", app.Version, "Protected presentations:", len(protected))
    print("Drawing session:", AUTHORIZED_TARGET_PPTX)
    pres = app.Presentations.Open(str(AUTHORIZED_TARGET_PPTX), 0, 0, 0)
    bind(pres, AUTHORIZED_TARGET_PPTX, False)
    if pres.Slides.Count != 1 or pres.Slides.Item(1).Shapes.Count:
        raise ValueError("Expected an empty drawing layer")
    pres.PageSetup.SlideWidth = 1020
    pres.PageSetup.SlideHeight = 910
    sl = pres.Slides.Item(1)
    sh = sl.Shapes
    collecting = None
    scale()
    if sh.Count != 4:
        raise ValueError("Panel count")
    bind(pres, AUTHORIZED_TARGET_PPTX, False)
    pres.Save()
    bind(pres, AUTHORIZED_TARGET_PPTX, False)
    if not pres.Saved:
        raise RuntimeError("Drawing remains unsaved")

    pres.Close()
    del pres, sh, sl
    remove_editor_metadata(AUTHORIZED_TARGET_PPTX)
    print("Read-only export:", AUTHORIZED_TARGET_PPTX)
    pres = app.Presentations.Open(str(AUTHORIZED_TARGET_PPTX), -1, 0, 0)
    bind(pres, AUTHORIZED_TARGET_PPTX, True)
    sl = pres.Slides.Item(1)
    if sl.Shapes.Count != 4:
        raise ValueError("Saved panel count")
    for k, idx in enumerate("abcd", 1):
        group = sl.Shapes.Item(k)
        if not group.Name.startswith("Panel "+idx):
            raise ValueError("Panel order")
        label = group.GroupItems.Item(idx+"__Panel")
        if label.TextFrame.TextRange.Text != "("+idx+")":
            raise ValueError("Panel letter")
    base = AUTHORIZED_TARGET_PPTX.with_suffix("")
    pres.SaveCopyAs(str(base.with_suffix(".pdf")), 32)
    sl.Export(str(base.with_suffix(".emf")), "EMF")
    sl.Export(str(base.with_suffix(".png")), "PNG", 2040, 1820)
    bind(pres, AUTHORIZED_TARGET_PPTX, True)
    pres.Close()

    subprocess.run([sys.executable, "-B", str(D/"code/outline_publication_svg.py"),
                    "--input", str(base.with_suffix(".pdf")), "--output", str(folder/"outlines")],
                   check=True)
    svg = base.with_suffix(".svg")
    (folder/"outlines"/svg.name).replace(svg)
    record = {"figure_id":stem, "source_kind":"PowerPoint"}
    for key, suffix in [("native","pptx"), ("pdf","pdf"), ("emf","emf"), ("svg","svg")]:
        item = base.with_suffix("."+suffix)
        record[key+"_file"] = item.name
        record[key+"_sha256"] = digest(item)
    base.with_suffix(".json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
