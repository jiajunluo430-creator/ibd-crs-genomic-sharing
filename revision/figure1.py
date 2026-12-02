from pathlib import Path
from math import hypot
import csv
from lxml import etree as ET
from reportlab.pdfgen import canvas
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
from reportlab.lib.colors import HexColor

import argparse
parser=argparse.ArgumentParser()
parser.add_argument('project',type=Path)
parser.add_argument('out',type=Path)
parser.add_argument('--regular-font',default='C:/Windows/Fonts/arial.ttf')
parser.add_argument('--bold-font',default='C:/Windows/Fonts/arialbd.ttf')
args=parser.parse_args()
ROOT=args.project
OUT=args.out
OUT.mkdir(parents=True,exist_ok=True)
W, H = 170 * 72 / 25.4, 539
RIGHT = W - 3
MID = W / 2
NS = "http://www.w3.org/2000/svg"
T = lambda tag: "{%s}%s" % (NS, tag)
ink, slate, rule = "#182C36", "#38515D", "#A5B7BA"
teal, navy, brown = "#256B64", "#315773", "#805737"
navy_bg, teal_bg, buff = "#EDF3F6", "#ECF4F1", "#F7F2E9"
white = "#FFFFFF"
pdfmetrics.registerFont(TTFont("HGRegular", args.regular_font))
pdfmetrics.registerFont(TTFont("HGBold", args.bold_font))
pdf = canvas.Canvas(str(OUT/"Figure_1.pdf"), pagesize=(W,H), pageCompression=1, initialFontName="HGRegular")
pdf.setTitle("Study design for genetic and tissue expression analyses of IBD and CRS")
pdf.setSubject("GWAS inputs, parallel genetic analyses and tissue expression comparisons")
pdf.setAuthor("")
svg = ET.Element(T("svg"), nsmap={None:NS}, width="170mm", height=f"{H*25.4/72:.3f}mm", viewBox=f"0 0 {W:.4f} {H}")
svg.set("role","img")
svg.set("aria-labelledby","figure-title figure-desc")
ET.SubElement(svg,T("title"),id="figure-title").text="Study design for genetic and tissue expression analyses of IBD and CRS"
ET.SubElement(svg,T("desc"),id="figure-desc").text=("Five GWAS populations supply two parallel branches: genome-wide and local genetic correlation, and GWAS-selected colocalization. "
    "Sensitivity analyses follow the local scan. In tissue data, candidate genes are examined separately from inflammatory gene sets defined from ileal expression.")
def group(parent,name):
    return ET.SubElement(parent,T("g"),id=name)
def element(parent,tag,**vals):
    return ET.SubElement(parent,T(tag), {k.replace("_","-"):str(v) for k,v in vals.items()})
def rect(g,x,y,w,h,fill=None,edge=None,sw=.65):
    element(g,"rect",x=x,y=y,width=w,height=h,fill=fill or "none",stroke=edge or "none",stroke_width=sw)
    if fill: pdf.setFillColor(HexColor(fill))
    if edge: pdf.setStrokeColor(HexColor(edge))
    pdf.setLineWidth(sw);pdf.rect(x,H-y-h,w,h,fill=bool(fill),stroke=bool(edge))
def line(g,pts,color=rule,width=.65,arrow=False):
    points=" ".join(f"{x:.3f},{y:.3f}" for x,y in pts)
    element(g,"polyline",points=points,fill="none",stroke=color,stroke_width=width,stroke_linejoin="round",stroke_linecap="round")
    pdf.setStrokeColor(HexColor(color));pdf.setLineWidth(width);pdf.setLineCap(1);pdf.setLineJoin(1)
    path=pdf.beginPath();path.moveTo(pts[0][0],H-pts[0][1])
    for x,y in pts[1:]:path.lineTo(x,H-y)
    pdf.drawPath(path)
    if arrow:
        (x1,y1),(x2,y2)=pts[-2:]
        d=hypot(x2-x1,y2-y1);dx,dy=(x2-x1)/d,(y2-y1)/d
        bx,by=x2-4.4*dx,y2-4.4*dy
        tip=[(x2,y2),(bx+2.25*dy,by-2.25*dx),(bx-2.25*dy,by+2.25*dx)]
        element(g,"polygon",points=" ".join(f"{x:.3f},{y:.3f}" for x,y in tip),fill=color,stroke="none")
        path=pdf.beginPath();path.moveTo(tip[0][0],H-tip[0][1])
        for x,y in tip[1:]:path.lineTo(x,H-y)
        path.close();pdf.setFillColor(HexColor(color));pdf.drawPath(path,stroke=0,fill=1)
def txt(g,x,y,s,size=9.2,bold=False,color=ink,anchor="start",left=None,right=None):
    font="HGBold" if bold else "HGRegular"
    width=pdfmetrics.stringWidth(s,font,size)
    start=x-(width if anchor=="end" else width/2 if anchor=="middle" else 0)
    assert (left if left is not None else 0)-.02<=start and start+width<=(right if right is not None else W)+.02,(s,start,width,right)
    node=element(g,"text",x=x,y=y,font_family="Arial",font_size=size,font_weight="bold" if bold else "normal",fill=color,text_anchor=anchor)
    node.text=s;pdf.setFillColor(HexColor(color));pdf.setFont(font,size);pdf.drawString(start,H-y,s)
def panel(mark,x,y,w,bottom,title,accent,bg):
    g=group(svg,"panel_"+mark);shapes=group(g,f"panel_{mark}_axis");labels=group(g,f"panel_{mark}_labels")
    data=group(g,f"panel_{mark}_data");key=group(g,f"panel_{mark}_legend");anno=group(g,f"panel_{mark}_annotations")
    rect(shapes,x,y,w,bottom-y,white,rule,.65)
    rect(shapes,x+.4,y+.4,w-.8,19.2,bg)
    rect(key,x+.4,y+.4,18.9,19.2,accent)
    txt(key,x+9.8,y+13.9,mark,11.4,True,white,"middle")
    txt(labels,x+25,y+14,title,11.15,True,accent,right=x+w-5)
    return shapes,labels,data,anno

# The two branches share cohort inputs but neither is conditional on the other.
link=group(svg,"analysis_connections")
rect(group(link,"paper"),0,0,W,H,white)
lmid,rmid=118,363
line(link,[(MID,127.4),(MID,137.5)],slate,.95)
line(link,[(MID,137.5),(lmid,137.5),(lmid,145.1)],slate,.95,True)
line(link,[(MID,137.5),(rmid,137.5),(rmid,145.1)],slate,.95,True)
line(link,[(lmid,246),(lmid,259.6)],navy,1.05,True)
line(link,[(RIGHT-9,395.7),(RIGHT-9,405.2),(rmid,405.2),(rmid,414.5)],teal,.9)

# A. Cohort table uses the study's actual nominal case/control counts.
a,al,ad,an=panel("A",3,3,RIGHT-3,127,"GWAS populations",navy,navy_bg)
txt(al,RIGHT-8,17,"Six bowel–sinonasal phenotype pairs",8.6,False,slate,"end")
txt(ad,12,36,"Phenotype",8.55,True)
txt(ad,161,36,"GWAS source",8.55,True)
for x,lab in [(347,"Cases"),(409,"Controls"),(RIGHT-8,"Total N")]:txt(ad,x,36,lab,8.55,True,anchor="end")
line(a,[(11,40),(RIGHT-7,40)],rule,.7)
mapping=[("IBD","Inflammatory bowel disease (IBD)","de Lange et al."),
         ("CD","Crohn’s disease (CD)","de Lange et al."),
         ("UC","Ulcerative colitis (UC)","de Lange et al."),
         ("CRS","Chronic rhinosinusitis (broad CRS)","FinnGen R12"),
         ("CRSwNP","CRS with nasal polyps (CRSwNP)","FinnGen R9 + UK Biobank")]
with (ROOT/"config/harmonization_manifest.tsv").open(encoding="utf-8-sig") as f:
    rows={v["phenotype"]:v for v in csv.DictReader(f,delimiter="\t") if v["role"].startswith("core_")}
for (key,phen,source),y in zip(mapping,[52.5,68.2,83.9,103.0,118.8]):
    r=rows[key];txt(ad,12,y,phen,8.85,right=157);txt(ad,161,y,source,8.85,right=300)
    for col,x in [("n_cases",347),("n_controls",409),("n_total",RIGHT-8)]:txt(ad,x,y,f"{int(r[col]):,}",9,anchor="end")
line(a,[(11,90),(RIGHT-7,90)],rule,.55)

# B and D. Local-scan sensitivity attaches to the bottom (LAVA) row of B.
lw=231.2;rx=247.6;rw=RIGHT-rx
b,bl,bd,bn=panel("B",3,146.7,lw,246,"Primary analyses",navy,navy_bg)
txt(bd,14,181,"Genome-wide correlation",10,True)
txt(bd,14,194.8,"LD score regression across common variants",9.05,right=229)
line(b,[(14,203.5),(226,203.5)],rule,.55)
txt(bd,14,219,"Local genetic correlation",10,True)
txt(bd,14,233,"LAVA scan of 2,495 autosomal blocks per pair",9.05,right=229)
d,dl,dd,dn=panel("D",3,261.2,lw,395.7,"Sensitivity analyses",navy,navy_bg)
txt(dd,14,294.3,"Across the local scan",9.7,True)
txt(dd,14,306.5,"Account for sample overlap. Apply a stricter",9.05,right=229)
txt(dd,14,318.1,"local heritability threshold.",9.05,right=229)
txt(dd,14,331,"In selected blocks",9.7,True)
txt(dd,14,343.2,"Vary PC retention on chromosome 10.",9.05,right=230)
txt(dd,14,354.1,"Condition on asthma using matched SNPs and PCs.",9.05,right=230)

line(d,[(14,362),(225,362)],rule,.55)
txt(dd,14,375,"Asthma GWAS: FinnGen R9 and UK Biobank",8.75,True,right=229)
txt(dd,14,388,"71,481 cases and 685,602 controls",9.05,right=229)

# C. Selected GWAS windows are distinct from the LAVA scan blocks.
c,cl,cd,cn=panel("C",rx,146.7,rw,395.7,"Exploratory analyses",teal,teal_bg)
cx=rx+13
txt(cd,cx,183,"Colocalization in 601 HapMap3 windows",9.85,True,right=RIGHT-8)
txt(cd,cx,197.2,"PP4 and PP4/(PP3 + PP4) ≥ 0.80 in all nine settings.",8.35,right=RIGHT-8)
txt(cd,cx,209.6,"P < 0.00001 per trait. Exclude FUT2. Either direction.",8.25,right=RIGHT-8)
line(c,[(cx+7,217),(cx+7,229)],teal,1.0,True)
txt(cd,cx,243.6,"Repeat with dense variants",9.85,True)
txt(cd,cx,257.8,"Include all eligible common variants within",9.05,right=RIGHT-8)
txt(cd,cx,270.2,"the same 18 pair-specific windows.",9.05,right=RIGHT-8)
txt(cd,cx,282.6,"The windows cover 10 physical intervals.",9.05,right=RIGHT-8)
branch_x=cx+pdfmetrics.stringWidth("The windows cover 10 physical intervals.","HGRegular",9.05)+4
line(cn,[(branch_x,279.6),(RIGHT-9,279.6),(RIGHT-9,395.7)],teal,.9)
line(c,[(cx+7,289.3),(cx+7,301.3)],teal,1.0,True)
txt(cd,cx,317.3,"Allow multiple signals",9.85,True)
txt(cd,cx,331.5,"Fit SuSiE-coloc in five selected windows",9.05,right=RIGHT-8)
txt(cd,cx,343.9,"using external signed LD.",9.05,right=RIGHT-8)

line(c,[(cx,351),(RIGHT-17,351)],rule,.55)
txt(cd,cx,364,"Compare windows with LAVA blocks",9.45,True,right=RIGHT-15)
txt(cd,cx,377,"Test local correlation in matching blocks and",8.95,right=RIGHT-13)
txt(cd,cx,389,"colocalization in two additional full blocks.",8.95,right=RIGHT-13)

# E. Candidate genes come from the dense results; selection does not require a SuSiE fit.
e,el,ed,en=panel("E",3,414.4,RIGHT-3,535,"Exploratory biological analyses",brown,buff)
line(e,[(MID,438.0),(MID,491.0)],rule,.65)
txt(ed,14,449.8,"Ileal inflammatory signatures",9.95,True,right=MID-9)
txt(ed,14,465.0,"Define gene sets from CD ileal expression.",9.05,right=MID-9)
txt(ed,14,477.3,"Test enrichment in nasal bulk and donor",9.05,right=MID-9)
txt(ed,14,489.6,"pseudobulk. Include a psoriasis comparison.",9.05,right=MID-9)
txt(ed,rx+9,449.8,"Genes near selected variants",9.95,True,right=RIGHT-8)
txt(ed,rx+9,465.0,"Examine ileal and nasal expression.",9.05,right=RIGHT-8)
txt(ed,rx+9,477.3,"Examine published bowel-disease signals",9.05,right=RIGHT-8)
txt(ed,rx+9,489.6,"with eQTLs across IBDverse tissues.",9.05,right=RIGHT-8)
# Continue the input arrow through the unused right side of the header to target the gene column precisely.
line(en,[(rmid,414.9),(rmid,439.7)],teal,.9,True)
line(e,[(14,496),(RIGHT-10,496)],rule,.55)
txt(ed,14,510,"Sources: IBDverse ileal and eQTL studies; nasal bulk GSE36830, GSE136825 and GSE179265;",8.35,right=RIGHT-7)
txt(ed,14,523,"Liao et al. nasal single-cell atlas; psoriasis expression GSE13355.",8.35,right=RIGHT-7)
pdf.showPage();pdf.save()
ET.ElementTree(svg).write(str(OUT/"Figure_1.svg"),encoding="UTF-8",xml_declaration=True,pretty_print=True)
