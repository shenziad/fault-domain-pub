"""Author native draw.io figures for the R12 ePrint source."""
from pathlib import Path
import xml.etree.ElementTree as ET


INK, BLUE, TEAL, GOLD, GRAY = "#172b40", "#2b5f8c", "#007b72", "#a85621", "#5a6a78"
EDGE, LIGHT, MINT, WARM = "#c3cdd5", "#edf3f8", "#e6f3ef", "#f9eee5"
OUT = Path(__file__).resolve().parent / "figures"


class Diagram:
    def __init__(self, name, height):
        self.name, self.height = name, height
        self.doc = ET.Element("mxfile", host="app.diagrams.net")
        page = ET.SubElement(self.doc, "diagram", name=name, id=name)
        graph = ET.SubElement(page, "mxGraphModel", page="1", pageWidth="900", pageHeight=str(height),
                              grid="0", arrows="1", shadow="0", math="0", background="#ffffff")
        self.root = ET.SubElement(graph, "root")
        ET.SubElement(self.root, "mxCell", id="0")
        ET.SubElement(self.root, "mxCell", id="1", parent="0")
        self.cell(1, 1, 898, height-2, "", "opacity=0;strokeColor=none;fillColor=none;")

    def cell(self, x, y, w, h, value, style):
        cell = ET.SubElement(self.root, "mxCell", id=str(len(self.root)), parent="1", vertex="1",
                             value=str(value), style=style)
        ET.SubElement(cell, "mxGeometry", x=str(x), y=str(y), width=str(w), height=str(h), **{"as": "geometry"})

    def text(self, x, y, w, h, value, *, size=18, color=INK, bold=False, align="left"):
        self.cell(x,y,w,h,value,f"text;html=1;whiteSpace=wrap;overflow=visible;verticalAlign=middle;"
                  f"align={align};fontFamily=Helvetica;fontSize={size};fontColor={color};fontStyle={1 if bold else 0};spacing=0;")

    def box(self, x,y,w,h,value="", *, fill=LIGHT, stroke=EDGE, size=18, color=INK, rounded=True):
        self.cell(x,y,w,h,value,f"rounded={int(rounded)};arcSize=12;whiteSpace=wrap;html=1;"
                  f"fillColor={fill};strokeColor={stroke};fontFamily=Helvetica;fontColor={color};fontSize={size};spacing=5;")

    def dot(self,x,y,r,color=TEAL,fill=None):
        self.cell(x-r,y-r,2*r,2*r,"",f"ellipse;fillColor={fill or color};strokeColor={color};strokeWidth=2;")

    def line(self,x1,y1,x2,y2, *, color=GRAY, width=2, arrow=False, dashed=False):
        cell=ET.SubElement(self.root,"mxCell",id=str(len(self.root)),edge="1",parent="1",
                           style=f"html=1;rounded=0;startArrow=none;endArrow={'block' if arrow else 'none'};"
                                 f"endFill=1;strokeColor={color};strokeWidth={width};dashed={int(dashed)};")
        geometry=ET.SubElement(cell,"mxGeometry",relative="1",**{"as":"geometry"})
        for x,y,name in ((x1,y1,"sourcePoint"),(x2,y2,"targetPoint")):
            ET.SubElement(geometry,"mxPoint",x=str(x),y=str(y),**{"as":name})

    def heading(self,x,y,label,w=420):
        self.text(x,y,w,27,label,bold=True)

    def save(self):
        ET.indent(self.doc)
        ET.ElementTree(self.doc).write(OUT/f"{self.name}.drawio",encoding="utf-8",xml_declaration=True)


def overview():
    d=Diagram("overview",214)
    d.heading(18,10,"(a) Overlapping exposure")
    for x,site,selected in ((18,"i",{0,1}),(219,"j",{2})):
        d.box(x,46,173,96)
        d.text(x+8,48,154,27,f"Site <i>{site}</i>",align="center",bold=True)
        for j,name in enumerate("abc"):
            d.box(x+12+52*j,83,44,37,f"<i>{name}</i><sub>{site}</sub>",fill=WARM if j in selected else "#ffffff",
                  stroke=GOLD if j in selected else EDGE)
    d.text(18,151,375,36,"Added domain {a<sub>i</sub>, b<sub>i</sub>, c<sub>j</sub>}",color=GOLD,align="center")
    d.line(415,12,415,192,color=EDGE)
    d.heading(440,10,"(b) Equal cardinality, different decisions")
    d.box(440,48,438,62,"{a<sub>i</sub>, b<sub>i</sub>, c<sub>j</sub>, a<sub>j</sub>}<br><b>Forbidden</b> · contains a domain",fill=WARM,stroke=GOLD)
    d.box(440,122,438,62,"{a<sub>i</sub>, b<sub>i</sub>, a<sub>j</sub>, b<sub>j</sub>}<br><b>Authorized</b> · contains no domain",fill=MINT,stroke=TEAL)
    return d


def masks():
    d=Diagram("masks",245)
    d.heading(20,8,"(a) Independent mask spaces")
    d.heading(475,8,"(b) A shared mask with different lifts")
    d.line(450,10,450,224,color=EDGE)
    for x,label in ((66,"Q<sub>A</sub>"),(278,"Q<sub>B</sub>")):
        d.box(x,51,105,44,label,stroke=BLUE)
        d.line(x+52,96,x+52,123,arrow=True)
    d.box(30,126,390,49,"Primary space <i>V</i> contains target <i>T</i>",fill=LIGHT,stroke=BLUE)
    d.text(30,183,390,36,"P<sub>A+B</sub> = P<sub>A</sub> + P<sub>B</sub>",align="center",size=20)
    d.box(618,45,108,38,"Mask <i>z</i>",fill=WARM,stroke=GOLD)
    for x,label in ((510,"<i>z</i>"),(764,"<i>z</i> + <i>e</i>")):
        d.line(672,84,x+47,112,arrow=True)
        d.box(x,115,94,38,label,fill=MINT if x>600 else LIGHT)
        d.line(x+47,155,672,182,arrow=True)
    d.box(575,184,194,38,"Lift difference ±<i>e</i>",fill=MINT,stroke=TEAL)
    return d


def components():
    d=Diagram("components",212)
    d.heading(18,9,"Two independent one-edge cores")
    for x,name in ((18,"A"),(230,"B")):
        d.box(x,55,66,40,"Site")
        d.box(x+114,55,66,40,"Site")
        d.line(x+68,75,x+112,75,color=GOLD,arrow=True)
        d.text(x,101,180,32,f"Core {name} · +7 symbols",align="center")
        d.line(x+90,133,x+90,152,arrow=True)
    d.box(18,154,392,40,"A mixed 2+2 quartet can recover",fill=MINT,stroke=TEAL)
    d.line(438,10,438,196,color=EDGE)
    d.heading(465,10,"Exact excess storage")
    for x,w,label,fill in ((466,215,"Unit-width baseline",LIGHT),(681,91,"+7",MINT),(772,91,"+7",WARM)):
        d.box(x,65,w,45,label,fill=fill,rounded=False)
    d.text(466,125,397,49,"<b>Total = <i>n</i> + 14 symbols</b>",size=22)
    return d


def path():
    d=Diagram("path",270)
    d.heading(18,8,"(a) Disjoint windows charge 13 extra rows",w=860)
    x=[22+125*i for i in range(7)]
    for i,q in enumerate(x):
        d.box(q,50,92,42,f"<i>u</i><sub>{i}</sub>")
        if i<6: d.line(q+94,71,x[i+1]-2,71,arrow=True)
    for lo,hi,label,col in ((0,1,"≥4",BLUE),(2,3,"≥4",BLUE),(4,6,"≥5 · terminal",GOLD)):
        a,b=x[lo],x[hi]+92
        d.line(a,107,b,107,color=col)
        for end in (a,b): d.line(end,99,end,107,color=col)
        d.text(a,111,b-a,29,label,align="center",color=col)
    d.heading(18,148,"(b) Alternating light and heavy sites attain the bound",w=860)
    for i,q in enumerate(x):
        d.box(q,192,92,39,"L" if i%2==0 else "H",fill=MINT if i%2==0 else LIGHT,stroke=TEAL if i%2==0 else BLUE)
        d.text(q,231,92,27,"7 rows" if i%2==0 else "9 rows",align="center")
        if i<6: d.line(q+94,211,x[i+1]-2,211,arrow=True)
    return d


def trees():
    d=Diagram("trees",269)
    d.heading(19,9,"(a) High side · linked star motifs")
    d.heading(465,9,"(b) Low side · leaf discounts")
    d.line(445,10,445,200,color=EDGE)
    for cx in (117,330):
        spots=[(cx+dx,111+dy) for dx,dy in ((-69,-42),(-69,42),(69,-42),(69,42))]
        for x,y in spots:
            d.line(x,y,cx,111,arrow=True)
            d.dot(x,y,7,GRAY,"#ffffff")
        d.dot(cx,111,9,BLUE)
    d.line(126,106,252,72,color=GOLD,width=3,arrow=True)
    for k,x in enumerate((515,650,785)):
        if k<2: d.line(x+9,108,x+126,108,arrow=True)
        d.line(x,66,x,100,arrow=True)
        d.line(x,153,x,117,arrow=True)
        d.line(x,189,x,160,arrow=True)
        d.dot(x,108,9,BLUE)
        d.dot(x,58,7,TEAL)
        d.dot(x,154,7,GRAY,"#ffffff")
        d.dot(x,193,7,TEAL)
    d.box(29,214,393,38,"174 signers · proven lower bound 454",fill=WARM,stroke=GOLD)
    d.box(467,214,401,38,"174 signers · constructive upper bound 452",fill=MINT,stroke=TEAL)
    return d


def storage():
    d=Diagram("storage",338)
    x=lambda k: 120+53*k
    y=lambda w: 270-(w-40)*2.43
    for w in (48,72,92,112,124):
        d.line(120,y(w),821,y(w),color=EDGE,width=1)
        d.text(66,y(w)-12,43,24,w,align="right",size=16)
    for k in (0,2,4,6,8,10,12,13):
        d.text(x(k)-19,271,38,22,k,align="center",size=16)
    d.line(120,50,120,269)
    d.line(120,269,821,269)
    costs=(48,55,62,68,72,78,82,88,92,98,102,108,112,118)
    for k,(a,b) in enumerate(zip(costs,costs[1:])):
        d.line(x(k),y(a),x(k+1),y(b),color=TEAL,width=3)
    for k,w in ((0,48),(4,72),(8,92),(12,112)):
        d.dot(x(k),y(w),5.5)
    for k,w in ((0,48),(4,76),(8,100),(12,124)):
        d.box(x(k)-4,y(w)-4,8,8,fill=WARM,stroke=GOLD,rounded=False)
    d.text(119,8,345,26,"Stored field symbols per key",bold=True)
    d.line(500,20,545,20,color=TEAL,width=3)
    d.dot(523,20,4)
    d.text(555,8,185,26,"Optimum / Exact",size=16)
    d.box(747,16,8,8,fill=WARM,stroke=GOLD,rounded=False)
    d.text(765,8,112,26,"Affine",size=16)
    d.text(120,298,701,27,"Added domains <i>k</i>",align="center")
    return d


def transfer():
    d=Diagram("transfer",238)
    for i,(label,percent) in enumerate((("Installed storage",9.68),("32-key remote payload",9.92),
                                        ("32-key remote TLS",4.52),("Single-key remote TLS",0.25))):
        y=30+39*i
        d.text(14,y-8,251,30,label,align="right")
        d.box(285,y,percent*49,14,fill=TEAL,stroke=TEAL,rounded=False)
        d.text(294+percent*49,y-8,80,30,f"{percent:.2f}%",color=TEAL,size=17)
    d.line(285,187,835,187)
    for v in range(0,11,2):
        x=285+49*v
        d.line(x,187,x,194)
        d.text(x-16,194,32,23,v,align="center",size=16)
    d.text(285,213,550,22,"Reduction relative to Affine (%)",align="center",size=18)
    return d


def timeline():
    d=Diagram("timeline",318)
    for base,head,grant,end in ((0,"(a) Install, retire, then activate",714,540),
                                (155,"(b) Early-activation test",425,714)):
        d.heading(20,base+4,head,w=855)
        d.text(20,base+38,216,23,"Old encoding",color=BLUE)
        d.text(20,base+67,216,23,"New encoding verified",color=TEAL)
        d.text(20,base+96,216,23,"Grant active",color=GOLD)
        d.line(244,base+50,end,base+50,color=BLUE,width=7)
        d.line(465 if base else 383,base+79,867,base+79,color=TEAL,width=7)
        d.line(grant,base+108,867,base+108,color=GOLD,width=7)
        d.line(244,base+123,873,base+123,color=EDGE,arrow=True)
        for x,label in ((grant,"Activate grant"),(end,"Retire old state")):
            d.line(x,base+35,x,base+124,color=GRAY,width=1,dashed=True)
            d.text(x-85,base+125,170,19,label,size=15,align="center")
    return d


def frontier():
    d=Diagram("frontier",320)
    x=lambda a:123+(a-2.2)*822
    y=lambda a:249-(a-6.75)*164
    d.box(x(2.2),56,x(7/3)-x(2.2),193,fill=WARM,stroke="none",rounded=False)
    d.box(x(7/3),56,x(2.5)-x(7/3),193,fill=LIGHT,stroke="none",rounded=False)
    for w in (7,7.25,7.5,7.75):
        d.line(123,y(w),829,y(w),color=EDGE,width=1)
        d.text(67,y(w)-10,43,21,f"{w:g}",align="right",size=16)
    for b,s in ((7/3,"7/3"),(2.5,"5/2"),(2.75,"11/4"),(3,"3")):
        d.text(x(b)-25,249,50,25,s,align="center",size=16)
    d.line(123,55,123,249)
    d.line(123,249,830,249)
    d.line(x(2.5),y(7.5),x(3),y(7),color=TEAL,width=4)
    for b in (2.5,2.75,3): d.dot(x(b),y(10-b),5)
    d.text(123,9,475,30,"Excess C<sub>s,B</sub> / s − n",bold=True)
    for a,b,label,color in ((2.2,7/3,"Infeasible",GOLD),(7/3,2.5,"Open",GRAY)):
        d.text(x(a),68,x(b)-x(a),24,label,color=color,size=15,align="center")
    d.text(533,66,246,26,"Exact frontier",color=TEAL)
    d.text(123,283,707,26,"Normalized peak B / s",align="center")
    return d


def matched():
    d=Diagram("matched-costs",242)
    triples=((174,(454,492),(370,452),40,2),(342,(904,982),(734,900),82,4),
             (510,(1352,1472),(1098,1348),124,4))
    for j,(n,high,low,gap,proved) in enumerate(triples):
        left=18+j*292
        d.text(left,6,270,25,f"<b>{n} signers</b>",align="center")
        d.text(left,31,270,22,f"Layout gap {gap} · optimum gap ≥ {proved}",align="center",size=15)
        x=lambda value: left+58+(value-low[0])*185/(high[1]-low[0])
        for y,(lo,hi) in ((95,high),(160,low)):
            d.line(x(lo),y,x(hi),y,color=EDGE,width=3)
            d.dot(x(lo),y,5,BLUE)
            d.box(x(hi)-5,y-5,10,10,fill="#ffffff",stroke=GOLD,rounded=False)
            d.dot(x(hi),y+14,5,TEAL)
            d.text(x(lo)-26,y-25,52,18,lo,align="center",size=15,color=BLUE)
            d.text(x(hi)-26,y-25,52,18,hi,align="center",size=15,color=GOLD)
            d.text(x(hi)-26,y+22,52,18,hi,align="center",size=15,color=TEAL)
        if j: d.line(left-10,12,left-10,196,color=EDGE)
        d.text(left,86,45,18,"High",size=13,color=GRAY)
        d.text(left,151,45,18,"Low",size=13,color=GRAY)
    for x,label,col in ((57,"Proven lower bound",BLUE),(300,"Constructive upper bound",GOLD),(610,"Instantiated layout",TEAL)):
        if col==GOLD: d.box(x-5,220,10,10,fill="#ffffff",stroke=col,rounded=False)
        else: d.dot(x,225,5,col)
        d.text(x+15,214,266,21,label,size=16)
    return d


if __name__ == "__main__":
    for make in (overview,masks,components,path,trees,storage,transfer,timeline,frontier,matched):
        make().save()
