"""Build the R12 diagrams in paper order using the archived observations.

Run with --check to compare the XML in memory without changing any files.
"""
import argparse
import gzip
import json
from collections import Counter
from io import BytesIO
from math import cos, pi, sin
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
MATCHED = HERE / "results" / "r11-matched-tree-construction-20261209"
PATH_RUN = HERE.parent / "results" / "kubernetes-policy-reconfiguration-20261203"


def read_json(file):
    return json.loads(file.read_text(encoding="utf-8"))


def matched_bounds():
    rows = []
    for case in read_json(MATCHED / "summary.json")["instances"]:
        bounds = []
        for side in ("high", "low"):
            record = case["trees"][side]
            upper = record["constructive_upper_bound"]
            if record["instantiated_layout_symbols"] != upper:
                raise ValueError("The combined square and dot need distinct locations")
            bounds.append((record["proven_lower_bound"], upper))
        rows.append((case["matched_controls"]["participants"], *bounds))
    return rows


def transfer_rows():
    cells = read_json(PATH_RUN / "summary.json")["cells"]
    last = {(r["key_batch"], r["layout"]): r for r in cells if r["edges"] == 12}
    a, b = (last[32, layout] for layout in ("affine", "exact"))
    x, y = (last[1, layout] for layout in ("affine", "exact"))
    payload = lambda row: row["counts"]["share_payload_bytes"]["median"]
    tls = lambda row: row["tls_total_bytes"]["median"]
    return [
        ("Storage per key", a["storage"], b["storage"], BLUE),
        ("Payload, 32 keys", payload(a), payload(b), TEAL),
        ("TLS, 32 keys", tls(a), tls(b), TEAL),
        ("TLS, 1 key", tls(x), tls(y), TEAL),
    ]


WHITE='#FFFFFF'
INK='#142C45'
STEEL='#4B6279'
SIL='#8DA1B5'
GRID='#CCD8E2'
LIGHT='#E6EFF6'
MIST='#F2F6FA'
BASE='#C0D3E6'
BLUE='#235D9B'
TEAL='#007B70'
SEA='#DDF3ED'
DKT='#00675D'
RUST='#B34517'
OR='#CD5C1D'
APR='#FFEAD5'
WARM='#FFF4E9'
def f(v):
    if isinstance(v,str): return v
    return ('%.3f'%v).rstrip('0').rstrip('.')
def it(t): return '<i>'+t+'</i>'
def mathtext(t):return '<font face="Times New Roman">'+t+'</font>'
def sub(t,s):return it(t)+'<sub>'+s+'</sub>'
def sup(t,s):return it(t)+'<sup>'+s+'</sup>'

class D:
    """Separate labels from all geometry so diagrams stay legible label-free."""
    def __init__(self,name,h,w=900):
        self.name=name
        self.w,self.h=w,h
        self.file=ET.Element('mxfile',host='app.diagrams.net',version='32.8.0',type='device',compressed='false')
        page=ET.SubElement(self.file,'diagram',id='r12-'+name,name=name.replace('-',' ').title())
        graph=ET.SubElement(page,'mxGraphModel',dx=str(w),dy=str(h),grid='0',gridSize='5',guides='1',tooltips='1',connect='1',arrows='1',fold='1',page='1',pageScale='1',pageWidth=str(w),pageHeight=str(h),background=WHITE,shadow='0',math='0')
        self.root=ET.SubElement(graph,'root')
        self.uid=0
        ET.SubElement(self.root,'mxCell',id='0')
        for i,label in [('guides','Print area'),('geometry','Diagram'),('labels','Labels')]:
            ET.SubElement(self.root,'mxCell',id=i,parent='0',value=label)
        self.vertex(1,1,w-2,h-2,'','opacity=0;strokeColor=none;fillColor=none;locked=1;','guides','bounds')
    def ident(self,tag):
        self.uid+=1
        return tag or 'c%03d'%self.uid
    def vertex(self,x,y,w,h,v,style,layer='geometry',tag=None):
        c=ET.SubElement(self.root,'mxCell',id=self.ident(tag),parent=layer,vertex='1',style=style,value=str(v))
        ET.SubElement(c,'mxGeometry',x=f(x),y=f(y),width=f(w),height=f(h),**{'as':'geometry'})
    def txt(self,x,y,t,size=19,col=INK,bold=False,align='center',w=170,h=None,tag=None,family='Arial',extra=''):
        h=h or size+9
        x-=w*{'center':0.5,'left':0,'right':1}[align]
        st=('text;html=1;whiteSpace=nowrap;overflow=visible;strokeColor=none;fillColor=none;'
            f'align={align};verticalAlign=middle;spacing=0;fontFamily={family};fontSize={f(size)};fontStyle={int(bold)};fontColor={col};'+extra)
        self.vertex(x,y-h/2,w,h,t,st,'labels',tag)
    def shp(self,x,y,w,h,fill,line,lw,typ='',dash='',tag=None,extra=''):
        st=f'{typ}html=1;fillColor={fill};strokeColor={line};strokeWidth={f(lw)};shadow=0;'
        if dash: st+=f'dashed=1;dashPattern={dash};fixDash=1;'
        self.vertex(x,y,w,h,'',st+extra,tag=tag)
    def rect(self,x,y,w,h,fill=WHITE,line='none',lw=1.6,r=0,dash='',tag=None,extra=''):
        rounded=f'rounded=1;absoluteArcSize=1;arcSize={f(2*r)};' if r else 'rounded=0;'
        self.shp(x,y,w,h,fill,line,lw,rounded,dash,tag,extra)
    def circ(self,x,y,r,fill=WHITE,col='none',lw=2,tag=None,extra=''):
        self.shp(x-r,y-r,2*r,2*r,fill,col,lw,'ellipse;aspect=fixed;',tag=tag,extra=extra)
    def diamond(self,x,y,r,fill=WHITE,col='none',lw=2,tag=None,extra=''):
        self.shp(x-r,y-r,2*r,2*r,fill,col,lw,'rhombus;',tag=tag,extra=extra)
    def line(self,x,y,X,Y,col=STEEL,lw=2,arrow=False,dash='',tag=None,**kw):
        self.poly([(x,y),(X,Y)],col,lw,arrow,dash,tag=tag,**kw)
    def poly(self,pts,col=STEEL,lw=2,arrow=False,dash='',rounding=0,curve=0,tag=None,begin=False,end=6):
        st=('html=1;edgeStyle=none;strokeColor='+col+';strokeWidth='+f(lw)+';'
            'startArrow='+('block' if begin else 'none')+';endArrow='+('block' if arrow else 'none')+';'
            f'startFill=1;endFill=1;startSize={end};endSize={end};lineCap=round;lineJoin=round;'
            +f'curved={curve};rounded={int(bool(rounding))};arcSize={f(2*rounding)};')
        if dash: st+='dashed=1;fixDash=1;dashPattern='+dash+';'
        cell=ET.SubElement(self.root,'mxCell',parent='geometry',id=self.ident(tag),edge='1',style=st)
        geo=ET.SubElement(cell,'mxGeometry',relative='1',**{'as':'geometry'})
        for pt,typ in ((pts[0],'sourcePoint'),(pts[-1],'targetPoint')):
            ET.SubElement(geo,'mxPoint',x=f(pt[0]),y=f(pt[1]),**{'as':typ})
        if len(pts)>2:
            arr=ET.SubElement(geo,'Array',**{'as':'points'})
            for x,y in pts[1:-1]:ET.SubElement(arr,'mxPoint',x=f(x),y=f(y))
    def bracket(self,x1,x2,y,ht=8,col=STEEL,lw=2):
        self.poly([(x1,y+ht),(x1,y),(x2,y),(x2,y+ht)],col,lw,rounding=2)
    def lock(self,x,y,closed=True,col=INK,s=1):
        # Native outline and filled body, matching both policy and timing figures.
        mid=0 if closed else -12
        pts=[(-6,0)]+[(mid+6*cos(t),-5+6*sin(t)) for t in [pi+i*pi/8 for i in range(9)]]+[(mid+6,-1 if closed else -4)]
        if not closed:pts=[(-18,-4)]+pts[1:-1]+[(-6,0)]
        self.poly([(x+u*s,y+v*s) for u,v in pts],col,2.8*s,curve=1)
        self.rect(x-10*s,y-1.6*s,20*s,14.7*s,col,r=2.6*s)
        self.circ(x,y+4*s,2.2*s,WHITE)
        self.rect(x-1.05*s,y+4.5*s,2.1*s,4.7*s,WHITE,r=.5*s)
    def hatch(self,x,y,w,h,color,step=12,lw=1.3):
        k=step
        while k<w+h:
            self.line(x+max(k-h,0),y+min(h,k),x+min(k,w),y+max(0,k-w),color,lw)
            k+=step

    def xml(self):
        ids = [n.get("id") for n in self.root]
        if len(set(ids)) != len(ids):
            raise ValueError("Duplicate cell ID in " + self.name)
        return serialize(self.file)


def serialize(element):
    ET.indent(element, space="  ")
    out = BytesIO()
    ET.ElementTree(element).write(out, encoding="utf-8", xml_declaration=True)
    return out.getvalue()

def overview():
    d=D('overview',218)
    for center in (300,600):
        d.line(center,21,center,199,GRID,1.5)
    for panel,cx in enumerate([150,450,750]):
        y=105
        for j,site in enumerate('ij'):
            x=cx+(-65 if j==0 else 65)
            d.circ(x,y,59,MIST,'#9BAFC2',2)
            d.txt(x,22,'Site '+mathtext(it(site)),19,STEEL,w=110)
        d.rect(cx-64,y-50,119,100,APR,OR,2.35,23,'7 4',tag=f'domain-{panel}',extra='fillOpacity=80;')
        nodes={'ai':(-38,-26),'bi':(-38,26),'ci':(-94,0),'aj':(92,-26),'bj':(92,26),'cj':(28,0)}
        chosen=({'ai','bi','cj'},{'ai','bi','cj','aj'},{'ai','bi','aj','bj'})[panel]
        for name,(dx,dy) in nodes.items():
            sel=name in chosen
            edge=(RUST if panel==0 else BLUE) if sel else STEEL
            fill=(OR if panel==0 else BLUE) if sel else WHITE
            anchor=name[0]=='c'
            (d.diamond if anchor else d.circ)(cx+dx,y+dy,21.5 if anchor else 16.4,fill,edge,2.15,tag=f'p{panel}-{name}')
            if not panel:
                d.txt(cx+dx,y+dy-1,mathtext(sub(*name)),21,WHITE if sel else INK,w=39,h=28)
        if panel==0:
            d.rect(cx-88,184,27,18,APR,OR,2,6,'6 3')
            d.txt(cx+16,193,'Added domain',20,INK,True,w=170)
        else:
            col=RUST if panel==1 else DKT
            d.lock(cx-54,192,panel==1,col,1.05)
            d.txt(cx+19,193,'Forbidden' if panel==1 else 'Authorized',20,col,True,w=144)
    return d

def masks():
    d=D('masks',248)
    # Both examples in the same three independent coordinates.
    d.line(450,16,450,231,GRID,1.5)
    for p,x in enumerate((0,450)):
        d.txt(x+221,21,'Shared mask' if p else 'Independent masks',21,INK,True,w=300)
        centers=[x+i for i in (152,228,340)]
        d.rect(x+115,47,150,185,MIST,r=7)
        d.rect(x+304,47,72,185,'#ECF7F4',r=7)
        for j,(xx,label) in enumerate(zip(centers,[sub('z','1'),sub('z','2'),it('e')])):
            d.txt(xx,64,mathtext(label),23,DKT if j==2 else BLUE,w=58)
        d.line(x+284,52,x+284,228,SIL,1.65,dash='4 4')
        coords=[[1,0,1],[1,0,0],[0,0,1]] if p else [[0,1,1],[1,0,0],[-1,1,1]]
        for i,(y,val) in enumerate(zip((103,147,209),coords)):
            label=[it('b'),it('a'),it('b')+' − '+it('a')][i]
            d.txt(x+93,y-1,mathtext(label),23,INK,False,'right',80)
            for j,(xx,n) in enumerate(zip(centers,val)):
                active=TEAL if j==2 else BLUE
                if n:
                    d.rect(xx-26,y-16,52,32,active if n==1 else WHITE,active,2,5,tag=f'p{p}-r{i}-c{j}')
                    d.txt(xx,y,'1' if n==1 else '−1',20,WHITE if n==1 else BLUE,True,w=49)
                else:
                    d.txt(xx,y,'0',19,'#748698',w=55)
        d.line(x+43,178,x+396,178,INK,2)
        if p:
            d.rect(x+121,188,138,43,'none',SIL,1.6,6,'5 4')
            d.line(x+375,209,x+395,209,TEAL,2.3,True,end=5)
            d.txt(x+413,207,mathtext(it('e')),26,DKT,w=30)
    return d

def minicore(d,cx,cy,tone,tag):
    for j,c in enumerate([cx-67,cx+67]):
        d.circ(c,cy,32,MIST,SIL,1.8)
        for k,(dx,dy) in enumerate(((11,-13),(11,13),(-14,0))):
            sel=k==0
            (d.circ if k!=2 else d.diamond)(c+dx,cy+dy,7.5 if k!=2 else 9.2,tone if sel else WHITE,tone if sel else STEEL,1.7,tag=tag+str(j)+'-'+str(k))
    d.line(cx-29,cy,cx+28,cy,STEEL,2.5,True,end=6)

def components():
    d=D('components',241)
    d.line(434,15,434,224,GRID,1.5)
    d.txt(212,24,'Mixed recovery',21,INK,True,w=310)
    d.txt(667,24,'Storage by signer',21,INK,True,w=340)
    for i,(y,col) in enumerate(((91,BLUE),(184,TEAL))):
        d.txt(22,y,mathtext(it('AB'[i])),24,col,True,w=38)
        minicore(d,150,y,col,'AB'[i])
        d.poly([(256,y),(268,y),(304,137+(-14 if i==0 else 14)),(312,137+(-14 if i==0 else 14))],col,2.5,True,rounding=12,end=5)
        for j in range(2):d.circ(331+j*23,137+(-12 if i==0 else 12),8.2,col)
    d.lock(398,134,False,DKT,1.36)
    # Exact n=18 layout, 6 core signers per component and 6 unit exterior shares.
    for g,(name,x,col) in enumerate([(mathtext(it('A')),470,BLUE),(mathtext(it('B')),613,TEAL),('Exterior',756,STEEL)]):
        for i in range(6):
            w=1 if g==2 else 2+int(i==2)
            for j in range(w):
                d.rect(x+i*19+(4 if i>=3 else 0),121-23*j,16,20,col if j else BASE,r=2,tag=f'g{g}-s{i}-w{j}')
        d.bracket(x,x+115,150, -5,STEEL,1.65)
        d.txt(x+57,168,name,20,col,True,w=130)
    d.txt(664,211,mathtext('18 + <font color="'+BLUE+'">7</font> + <font color="'+DKT+'">7</font> = 32'),24,INK,True,w=322)
    return d

def path():
    d=D('path',219)
    widths = read_json(HERE.parent / "results" / "path_six_edge_20261202.json")["six_edge"]["widths"]
    if widths != [2, 2, 3, 3, 3, 3] * 3 + [2, 2, 3]:
        raise ValueError("The site pattern differs from the six-edge construction")
    xx=[65+128*i for i in range(7)]
    for i,(a,b,n) in enumerate([(0,1,4),(2,3,4),(4,6,5)]):
        col=BLUE if i!=2 else RUST
        d.bracket(xx[a]-47,xx[b]+47,52,11,col,2.2)
        terms=' + '.join(sub('u',str(j)) for j in range(a,b+1))+' ≥ '+str(n)
        d.txt((xx[a]+xx[b])/2,24,mathtext(terms),23,col,w=230 if i<2 else 330)
    for i,x in enumerate(xx):
        d.rect(x-44,80,88,87,MIST,GRID,1.5,9)
        for a in range(3):
            for b in range(3):
                extra=b==2
                empty = b >= widths[3*i + a]
                fill=WHITE if empty else TEAL if extra else BASE
                d.rect(x-34+24*a,138-24*b,20,19,fill,SIL if empty else 'none',1.65,2.5,'3 3' if empty else '',tag=f's{i}-col{a}-row{b}')
        if i<6:d.line(x+48,123,x+80,123,STEEL,2.5,True,end=5)
        d.txt(x,196,mathtext(it('H' if i%2 else 'L'))+(' (9)' if i%2 else ' (7)'),21,INK,w=103)
    return d

def treeglyph(d,x,y,typ,ident=None):
    if typ=='root':
        d.circ(x,y,11,WHITE,INK,2.35,tag=ident)
        d.circ(x,y,6.7,INK)
    elif typ=='hub': d.circ(x,y,8,INK,tag=ident)
    elif typ=='branch': d.rect(x-5.3,y-5.3,10.6,10.6,BASE,STEEL,1.65,1,tag=ident)
    elif typ=='leaf': d.circ(x,y,5.55,WHITE,STEEL,2.0,tag=ident)
    else:d.diamond(x,y,7.45,TEAL,DKT,1.25,tag=ident)

def trees():
    d=D('trees',310)
    # Use the actual ordered arcs and selected leaves of the two 174-signer layouts.
    trees = {}
    for suffix in ("t1-high", "t1-low"):
        with gzip.open(MATCHED / (suffix + ".json.gz"), "rt", encoding="utf-8") as data:
            trees[suffix] = json.load(data)
    d.line(454,10,454,258,GRID,1.65)
    high={0:(257,57)}
    for j,x in enumerate([125,264,335,406]):
        high[j+1]=((257+x)/2,92)
        high[5*j+5]=(x,127)
        for r in range(4):
            high[5*j+6+r]=(x+(r-1.5)*(60 if not j else 17),165)
    for j in range(4):
        x=35+j*60
        high[25+5*j]=(x,205)
        for r in range(4):high[26+5*j+r]=(x+(r-1.5)*15,245)
    high[45]=(250,205)
    for i in range(10):high[46+i]=(260+19.1*i,245)
    low={}
    for i in range(9):
        x=488+i*46.7
        low[i]=(x,158)
        base=9+i*5
        low[base]=(x if i!=8 else x-11.8,217)
        for j,s in enumerate((-1,1)):
            low[base+1+j*2]=(x+s*11.65,106)
            low[base+2+j*2]=(x+s*11.65,58)
    low[54]=(x+12,200)
    low[55]=(x+12,245)
    for side,xy,hdr,sign in [('high',high,226,'+'),('low',low,681,'−')]:
        g=trees['t1-'+side]
        selected=set(g['discounted_leaf_sites'])
        arcs=g['arcs']
        degrees=Counter(y for x,y in arcs)
        assert set(xy)==set(range(56)) and len(arcs)==55 and len(set(xy.values()))==56
        assert {u for u in xy if not degrees[u]}.issuperset(selected)
        assert Counter(degrees[i] for i in xy)=={0:28,4:9,1:19}
        assert len(set(p for v,p in arcs if v in selected))==len(selected)
        assert {min(v for v,p in arcs if p==u and not degrees[v]) for u in xy if any(p==u and not degrees[v] for v,p in arcs)}==selected
        d.txt(hdr,21,mathtext(sup('G',sign))+' &nbsp; '+str(len(selected))+' selected leaves',21,INK,True,w=310)
        crossing={(6,5),(5,1),(1,0)} if side=='high' else set()
        assert crossing <= set(map(tuple,arcs))
        for u,v in arcs:
            accent=(u,v) in crossing
            col=OR if accent else TEAL if u in selected else '#60788F'
            d.line(*xy[u],*xy[v],col,4.7 if accent else 2.25 if u in selected else 1.95,tag=side+f'-edge-{u}-{v}')
        for i,(xx,yy) in xy.items():
            kind='root' if i==0 else 'hub' if degrees[i]==4 else 'branch' if degrees[i]==1 else 'selected' if i in selected else 'leaf'
            treeglyph(d,xx,yy,kind,f'{side}-site-{i}-{kind}')
    for x,txt,typ,w in [(32,'Root','root',66),(139,'Hub','hub',60),(238,'One child','branch',97),(380,'Other leaf','leaf',100),(526,'Selected leaf','selected',128)]:
        treeglyph(d,x,287,typ)
        d.txt(x+19,287,txt,18,STEEL,False,'left',w)
    d.line(701,287,729,287,OR,4.7)
    d.txt(741,287,'Four-site path',18,STEEL,False,'left',148)
    return d


def bound(d,x,y,kind):
    if kind=='lower':d.diamond(x,y,9,BLUE,BLUE,1.5)
    if kind in ('upper','both'):d.rect(x-9,y-9,18,18,WHITE,OR,2.8)
    if kind in ('layout','both'):d.circ(x,y,5,TEAL)
def matched():
    records = matched_bounds()
    if records != [(174, (454, 492), (370, 452)), (342, (904, 982), (734, 900)),
                   (510, (1352, 1472), (1098, 1348))]:
        raise ValueError("Review axis scales and the two endpoint calculations")
    d=D('matched-costs',283)
    d.line(472,12,472,270,GRID,1.5)
    d.txt(235,22,'Storage at 174 signers',21,INK,True,w=355)
    d.txt(684,22,'Gap in symbols',21,INK,True,w=310)
    for x,k,txt,wd in [(29,'lower','Lower bound',126),(190,'upper','Upper bound',130),(348,'layout','Layout',78)]:
        bound(d,x,60,k)
        d.txt(x+17,60,txt,17,STEEL,False,'left',wd)
    X=lambda v:81+(v-370)*(354/122)
    # From lower to upper endpoint of each certified interval.
    for yy,sign,(lo,hi) in [(121,'+',records[0][1]),(193,'−',records[0][2])]:
        d.txt(29,yy,mathtext(sup('G',sign)),24,INK,False,w=48)
        d.line(X(lo),yy,X(hi),yy,STEEL,3.25)
        bound(d,X(lo),yy,'lower')
        bound(d,X(hi),yy,'both')
        for val in (lo,hi):d.txt(X(val),yy+(-25 if sign=='+' else 27),val,19,INK,False,w=59)
    for v in [452,454]:
        d.line(X(v),136,X(v),178,SIL,1.5,dash='4 3')
    d.txt(115,256,'454 − 452 = <b>2</b>',19,BLUE,False,w=210)
    d.txt(338,256,'492 − 452 = <b>40</b>',19,DKT,False,w=219)
    for xf,name,col,ww in [(500,'Gap lower bound',BLUE,187),(721,'Layout gap',TEAL,148)]:
        if col==TEAL:
            d.rect(xf,52,15,15,SEA,DKT,1.35)
            d.hatch(xf,52,15,15,TEAL,6,1.9)
        else: d.rect(xf,52,15,15,col)
        d.txt(xf+23,60,name,17,STEEL,False,'left',ww)
    y=lambda v:226-v*1.03
    for v in [0,40,80,120]:
        d.line(535,y(v),888,y(v),STEEL if not v else GRID,1.7 if not v else 1.2)
        d.txt(522,y(v),v,17,STEEL,False,'right',44)
    for j,(n,high,low) in enumerate(records):
        x=604+j*115
        for k,(v,col) in enumerate([(high[0]-low[1],BLUE),(high[1]-low[1],TEAL)]):
            xx=x+(-18 if k==0 else 18)
            if k:
                d.rect(xx-15,y(v),30,y(0)-y(v),SEA,DKT,1.65,tag=f'n{n}-gap{k}')
                d.hatch(xx-15,y(v),30,y(0)-y(v),TEAL,8,2.5)
            else:
                d.rect(xx-15,y(v),30,y(0)-y(v),col,tag=f'n{n}-gap{k}')
            d.txt(xx,y(v)-15,v,18,col,True,w=45)
        d.txt(x,253,mathtext(it('n')+' = '+str(n)),20,INK,w=109)
    return d


def storage():
    d=D('storage',347)
    X=lambda k:67+56.4*k
    Y=lambda v:274-2.65*(v-40)
    d.txt(22,19,'Symbols per key',20,INK,True,'left',220)
    for v in range(40,121,20):
        y=Y(v)
        d.line(X(0),y,X(13)+16,y,STEEL if v==40 else GRID,1.6 if v==40 else 1.25)
        d.txt(52,y,str(v),17,STEEL,False,'right',45)
    for k in range(14):
        x=X(k)
        d.line(x,274,x,280,STEEL,1.45)
        d.txt(x,295,str(k),17,INK if k%4==0 else STEEL,k%4==0,w=38)
    d.txt(435,326,'Added domains '+mathtext(it('k')),19,INK,w=270)
    # A line for the discrete theorem, symbols only at deployed policies.
    d.line(260,19,299,19,BLUE,3.4)
    d.txt(312,19,'Optimum',18,INK,False,'left',99)
    d.circ(439,19,6,TEAL)
    d.txt(457,19,'Exact',18,INK,False,'left',86)
    d.rect(565,13,12,12,WHITE,OR,2.9)
    d.txt(592,19,'Affine',18,INK,False,'left',84)
    exact=[48,55,62,68]+[48+5*k+4+k%2 for k in range(4,14)]
    assert exact==[48,55,62,68,72,78,82,88,92,98,102,108,112,118]
    for i in [4,8,12]:
        d.line(X(i),Y(exact[i])+8,X(i),274,SIL,1.35,dash='4 5')
    d.poly([(X(j),Y(v)) for j,v in enumerate(exact)],BLUE,3.35,tag='exact-theorem')
    for j in range(14):
        if j%4:d.circ(X(j),Y(exact[j]),2.6,BLUE)
    installed = read_json(PATH_RUN / "matrix-ranks.json")
    for record in installed:
        if record["layout"] == "exact" and record["symbols"] != exact[record["edges"]]:
            raise ValueError("Unexpected installed path cost")
    affine = sorted((row["edges"], row["symbols"]) for row in installed if row["layout"] == "affine")
    if affine != [(0, 48), (4, 76), (8, 100), (12, 124)]:
        raise ValueError("Review the deployed path markers")
    for k,a in affine:
        x,ya,ye=X(k),Y(a),Y(exact[k])
        if k:d.line(x,ya,x,ye,OR,2.2)
        r=5 if k else 10
        d.rect(x-r,ya-r,2*r,2*r,WHITE,OR,2.5,tag=f'affine-{k}')
        d.circ(x,ye,5.8,TEAL,WHITE,1.2,tag=f'exact-{k}')
        if k:
            d.rect(x-49,ya-24,35,22,WHITE)
            d.txt(x-18,ya-14,a,18,RUST,True,'right',49)
            d.rect(x+12,ye+5,46,22,WHITE)
            d.txt(x+16,ye+15,exact[k],18,DKT,True,'left',47)
        else:
            d.rect(x-13,ya-36,30,22,WHITE)
            d.txt(x+2,ya-25,a,18,INK,True,w=54)
    x=X(12)
    d.line(x+9,Y(124),826,Y(124),SIL,1.3,dash='4 3')
    d.line(x+9,Y(112),826,Y(112),SIL,1.3,dash='4 3')
    d.poly([(817,Y(124)),(828,Y(124)),(828,Y(112)),(817,Y(112))],INK,1.9,rounding=2)
    d.txt(859,(Y(124)+Y(112))/2,'12',20,INK,True,w=48)
    return d

def storage_icon(d,x,y):
    for s in [-8,0,8]:
        d.rect(x-13,y+s-3.5,26,7,BLUE,r=1.75)
        d.circ(x-7,y+s,1.25,WHITE)
        d.line(x+1,y+s,x+9,y+s,WHITE,1.3)

def payload_icon(d,x,y):
    c=DKT
    d.rect(x-13,y-10,26,20,'none',c,2.2,1.7)
    d.poly([(x-12,y-8),(x,y+1),(x+12,y-8)],c,2.1)

def transfer():
    d=D('transfer',259)
    Z=253
    X=lambda v:Z+53*v
    d.txt(Z,20,'Reduction relative to Affine',20,INK,True,'left',340)
    for i in range(0,11,2):
        x=X(i)
        d.line(x,41,x,218,STEEL if not i else GRID,1.6 if not i else 1.25)
        d.txt(x,237,str(i)+'%',17,STEEL,w=52)
    for i,(lab,u,v,col) in enumerate(transfer_rows()):
        pct=(u-v)/u*100
        y=60+i*46
        if not i: storage_icon(d,28,y)
        elif i==1:payload_icon(d,28,y)
        else:
            if i==2:
                d.rect(10,y-15,21,23,WHITE,DKT,1.6,2)
                d.rect(14,y-11,21,23,WHITE,DKT,1.6,2)
            d.rect(18,y-7 if i==2 else y-11,21,23,WHITE,DKT,1.7,2)
            d.line(22,y-1 if i==2 else y-5,32,y-1 if i==2 else y-5,DKT,1.45)
            d.line(22,y+3 if i==2 else y-1,29,y+3 if i==2 else y-1,DKT,1.45)
            d.circ(39,y+7 if i==2 else y+3,10.5,WHITE)
            d.lock(39,y+7 if i==2 else y+3,True,DKT,.77)
        d.txt(57,y,lab,19,INK,False,'left',190)
        d.rect(Z,y-9,X(pct)-Z,18,col,tag='reduction-'+str(i))
        d.txt(X(pct)+12,y,'%.2f%%'%pct,19,BLUE if not i else DKT,True,'left',81)
    return d

def timeline():
    d=D('timeline',295)
    # Common reference levels for event order, not elapsed durations.
    left=188
    verify=440
    retire=585
    last=821
    d.line(14,146,885,146,GRID,1.5)
    for i,(name,activation) in enumerate([('Normal order',711),('Early grant',309)]):
        y=7+146*i
        d.txt(18,y+15,name,20,INK,True,'left',166)
        if i:
            d.rect(activation,y+34,retire-activation,94,WARM)
            d.hatch(activation,y+34,retire-activation,94,'#F0B38C',12,1.4)
        for x,lab,c in [(activation,'Activate',RUST),(retire,'Retire',BLUE),(verify,'Verify',DKT)]:
            d.txt(x,y+15,lab,18,c,True,w=111)
            d.line(x,y+33,x,y+128,c,1.45,dash='4 4')
        for j,(lab,x0,x1,c) in enumerate([('Old shares',left,retire,BLUE),('New shares',verify,last,TEAL),('Grant active',activation,last,OR)]):
            yy=y+49+j*32
            d.txt(18,yy,lab,18,INK,False,'left',151)
            d.rect(x0,yy-6,x1-x0,12,c,tag=f'order-{i}-{j}')
            if j==0:
                d.line(x1,yy-11,x1,yy+11,BLUE,3.4)
            else: d.circ(x0,yy,7.7,c,WHITE,1.7)
        d.lock(864,y+78,not i,RUST if i else DKT,1.56)
    return d


def unit(d,x,y,double=False):
    d.rect(x-6.5,y-12,13,12,TEAL if double else BLUE,r=1)
    if double:d.rect(x-6.5,y-27,13,12,TEAL,r=1)
def frontier():
    d=D('frontier',320)
    X=lambda u:81+744*(u-2)
    Y=lambda v:230-(v-7)*251
    a,b,c,end=X(2),X(7/3),X(2.5),X(3)
    d.txt(25,22,'Excess  '+mathtext(sub('C','<i>s</i>,<i>B</i>')+' / '+it('s')+' − '+it('n')),20,INK,True,'left',293)
    unit(d,460,33)
    d.txt(477,25,'Source anchor '+mathtext(it('c')),18,INK,False,'left',166)
    unit(d,661,34,True)
    d.txt(679,25,'Destination pair '+mathtext(it('u')+', '+it('v')),18,INK,False,'left',201)
    d.rect(a,51,b-a,201,WARM)
    d.hatch(a,51,b-a,201,'#F4CBA9',15,1.4)
    d.rect(b,51,c-b,201,MIST)
    for v in [7,7.25,7.50]:
        y=Y(v)
        d.line(a,y,end+41,y,GRID,1.25)
        d.txt(65,y,f'{v:.2f}',17,STEEL,False,'right',51)
    for x0,x1,lab,tone,fill in [(a,b,'Infeasible',RUST,WARM),(b,c,'Open',STEEL,MIST)]:
        x=(x0+x1)/2
        d.rect(x-52,138,104,29,fill)
        d.txt(x,152,lab,19,tone,True,w=114)
    for x in [b,c]:
        d.line(x,51,x,252,STEEL,1.65,dash='5 4')
    d.line(a,252,end+41,252,STEEL,1.8)
    for v,txt in [(2,2),(7/3,'7/3'),(2.5,'5/2'),(2.75,'11/4'),(3,3)]:
        x=X(v)
        d.line(x,252,x,258,STEEL,1.55)
        d.txt(x,273,txt,18,INK,w=67)
    d.txt(464,301,'Normalized peak '+mathtext(it('B')+' / '+it('s')),19,INK,w=320)
    d.line(c,Y(7.5),end,Y(7),INK,3.6,tag='proven-segment')
    for i,B in enumerate([10,11,12]):
        x=X(B/4)
        y=Y(10-B/4)
        if i:d.line(x,y,x,252,SIL,1.5,dash='4 4')
        d.circ(x,y,6.8,INK,WHITE,1.6,tag=f'peak{B}')
        for j in range(4):
            unit(d,x+17*(j-1.5)+(42 if not i else 0),y-(9 if not i else 25),j>=B-8)
    d.txt(740,87,mathtext('10 − '+it('B')+' / '+it('s')),23,INK,w=143)
    return d


PAGES = [
    (overview, "Overlap and recovery"),
    (masks, "Mask cancellation"),
    (components, "Mixed recovery"),
    (path, "Path windows"),
    (trees, "Matched trees"),
    (matched, "Storage bounds"),
    (storage, "Path costs"),
    (transfer, "Redistribution"),
    (timeline, "Activation order"),
    (frontier, "Vector frontier"),
]


def build():
    bundle = ET.Element("mxfile", host="app.diagrams.net", version="32.8.0",
                        type="device", compressed="false", pages=str(len(PAGES)))
    for index, (draw, title) in enumerate(PAGES, 1):
        diagram = draw()
        xml = diagram.xml()
        page = ET.fromstring(xml)[0]
        page.set("name", f"{index:02}  {title}")
        bundle.append(page)
        yield diagram.name + ".drawio", xml
    yield "R12-figures.drawio", serialize(bundle)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=HERE / "figures",
                     help="directory of the eleven draw.io files")
    cli.add_argument("--check", action="store_true",
                     help="compare the generated XML with the directory without writing")
    args = cli.parse_args()
    if not args.check:
        args.output.mkdir(exist_ok=True, parents=True)
    for name, expected in build():
        file = args.output / name
        if args.check:
            if not file.is_file() or file.read_bytes() != expected:
                raise SystemExit(f"Missing or different figure source: {file}")
        else:
            file.write_bytes(expected)
    print(("Verified" if args.check else "Wrote"), "10 figure sources and the combined document.")


if __name__ == "__main__":
    main()
