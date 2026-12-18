from pathlib import Path
from xml.etree import ElementTree as ET
import re
p=Path(__file__).resolve().parents[1]
for svg in sorted((p/"figures").glob("*.svg")):
    art=ET.parse(svg).getroot()
    w,h=map(float,art.attrib["viewBox"].split()[2:])
    rows=[];issues=[];units=[]
    for t in art.iter():
        if not t.tag.endswith("}text") or not t.text or "transform" in t.attrib:continue
        at=t.attrib;f=float(re.search("font-size: ([.0-9]+)",at["style"])[1]);l=float(at["textLength"].rstrip("px"))
        x=float(at["x"])-l*dict(start=0,middle=.5,end=1)[at.get("text-anchor","start")];y=float(at["y"])
        a=x,y-.72*f,x+l,y+.16*f
        if min(a[0],w-a[2],a[1],h-a[3])<.2:issues.append(('edge',t.text))
        for k,v in rows:
            dx=min(a[2],k[2])-max(a[0],k[0])
            dy=min(a[3],k[3])-max(a[1],k[1])
            if dx>.25 and dy>.6:issues.append(('overprint',v,t.text,round(dx,1),round(dy,1)))
        rows.append((a,t.text))
        units.append(f)
    print(svg.name,len(rows),min(units),len(issues),issues[:5])
    if issues: raise ValueError((svg.name, issues[:5]))
