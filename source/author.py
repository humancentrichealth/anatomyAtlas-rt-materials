# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native multi-tissue optical reference geometry. Wave 59 A native workflow."""
from pathlib import Path
from math import cos,sin,tau,pi,hypot
import json
import runpy
import sys
ROOT=Path(__file__).resolve().parent
PROD=ROOT.parents[1]
A=runpy.run_path(str(PROD/"anatomy-wave67/found-field-topology-r2/author.py"))
A["native"].__globals__["HERE"]=ROOT
GOLD=PROD/"anatomy-wave59/limb-ankle-subtalar-r2/author.py"
N=A["native"];pin=A["pin"];write=A["write_json"];text=A["write_text"];licensed=A["licensed"]
read=lambda path:json.loads(path.read_text(encoding="utf-8-sig"))
SLUG="multitissue-calibrated-optical-pbr-material-reference-cortical-trabecular-bone-myocardium-parenchyma-biliary-serosa-arterial-myelin-and-epidermis-skl2"
IRI="urn:qualia:anatomy:medical-atlas:runtime:adult-reference:"+SLUG+":r4"
JOB="RT-MATERIALS"
PRODUCER="w80-p7-rt-materials-multitissue-pbr"
LEAF=SLUG+".10d";FIELD=SLUG+".sdfb";BUNDLE=SLUG+".hmc";C=ROOT/"canonical"
BILE=IRI+"#optical-biliary-serosal-calibration-lumen"
ARTERY=IRI+"#optical-arterial-endothelial-calibration-lumen"
WALL=IRI+"#calibrated-tissue-wall"
NEUTRAL=IRI+"#mixed-optical-section-neutral"
HEADER=["// Copyright (c) 2026 Timothy Charles Holborn","// CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/",
        'requires [capability("capability.invoke")];']
EXACT={
 "coronal-eight-tissue-optical-calibration-array":[0,0,1,-.00013],
 "axial-biliary-arterial-subsurface-depth":[0,1,0,.01985],
 "sagittal-layered-tissue-reflectance":[1,0,0,-.05715],
}
CUTS={"axial-olive-biliary-cropped-lumen":("biliary",BILE,EXACT["axial-biliary-arterial-subsurface-depth"]),
      "axial-elastic-arterial-endothelial-lumen":("arterial",ARTERY,EXACT["axial-biliary-arterial-subsurface-depth"])}
STATIONS={
 "cortical":(-57,20,0),"trabecular":(-19,20,0),"myocardium":(19,20,0),"parenchyma":(57,20,0),
 "biliary":(-57,-20,0),"arterial":(-19,-20,0),"nerve":(19,-20,0),"skin":(57,-20,0)}
# Linear RGB and roughness/metallic scalars are illustrative authored PBR settings.
# IOR belongs to the analytic closure, not the primary MAT1 representation.
# mu_a and reduced mu_s are independent illustrative model settings in mm^-1 at 633 nm.
OPTICS={
 "cortical":((.78,.66,.47),.53,.0,1.51,.07,2.35),
 "trabecular":((.88,.75,.50),.67,.0,1.47,.10,1.75),
 "myocardium":((.55,.105,.12),.48,.0,1.40,.18,.89),
 "parenchyma":((.40,.15,.10),.39,.0,1.38,.23,.81),
 "biliary":((.27,.34,.105),.31,.0,1.37,.11,1.28),
 "arterial":((.70,.30,.18),.34,.0,1.42,.14,1.62),
 "nerve":((.84,.69,.43),.46,.0,1.44,.06,2.70),
 "skin":((.70,.36,.28),.60,.0,1.43,.12,2.45),
 "renal":((.47,.22,.17),.44,.0,1.39,.15,2.10),
 "biliary-mucosa":((.57,.46,.13),.50,.0,1.38,.15,1.42),
 "arterial-intima":((.89,.49,.29),.27,.0,1.40,.12,1.45),
 "arterial-adventitia":((.78,.54,.32),.57,.0,1.42,.10,1.78),
 "axon":((.58,.38,.23),.50,.0,1.38,.08,1.08),
 "stratum-corneum":((.79,.49,.35),.70,.0,1.48,.18,2.80),
 "suprabasal-epidermis":((.73,.39,.30),.57,.0,1.44,.16,2.70),
 "basal-epidermis":((.59,.26,.21),.54,.0,1.43,.27,2.45),
 "papillary-dermis":((.67,.31,.26),.44,.0,1.41,.15,2.32),
 "reticular-dermis":((.73,.42,.34),.53,.0,1.42,.13,2.43),
}
LITERATURE=[
 dict(role="reticular-dermis",citation="https://doi.org/10.1364/AO.32.000435",wavelengthNm=633,
      absorptionMmInverse=.13,reducedScatteringMmInverse=2.43,absorptionSDMmInverse=.06,scatteringSDMmInverse=.35,
      context="Graaff et al. (1993), Table 1 model d, Monte Carlo reanalysis of in-vitro human skin measurements; dermal estimate within a two-layer assumption. Reticular-dermis calibration cites this as a dermis-level provenance reference only."),
 dict(role="myocardium",citation="https://doi.org/10.1364/OL.37.004443",wavelengthNm=710,totalScatteringMmInverse=13.26,anisotropy=.96,
      context="Yi and Backman, Table 1, ex-vivo rat heart; separate method/wavelength/species context only."),
 dict(role="parenchyma",citation="https://doi.org/10.1364/OL.37.004443",wavelengthNm=710,totalScatteringMmInverse=10.32,anisotropy=.91,
      context="Yi and Backman, Table 1, ex-vivo rat liver; separate method/wavelength/species context only."),
]
def iri(key):return IRI+"#"+key.replace("_","-")
def q(value):return json.dumps(value,separators=(",",":"))
def invoke(n,op,args):return f'let {n} = capability.invoke("hypermedia.{op}",{args});'
def name(k):return k.replace("-","_")
def native_loft(rows,n,rings,axis="y",inside=False,caps=False):
    flip=(axis!="y")^inside
    normalized=[[[round(v*.001,9) for v in p] for p in (list(reversed(r)) if flip else r)] for r in rings]
    rows.append(invoke(n,"manifold.loft",f'{{sections:{q(normalized)},interpolation:"linear",samples:2,caps:{str(caps).lower()}}}'))
def axes(p,axis,t,u,v):
    x,y,z=p
    if axis=="y":return x+u,y+t,z+v
    if axis=="z":return x+u,y+v,z+t
    return x+t,y+u,z+v
def circular(p,axis,stations,n=64,detail=None):
    result=[]
    for index,(t,rx,ry,du,dv) in enumerate(stations):
        ring=[]
        for i in range(n):
            a=tau*i/n
            scale=detail(index,a) if detail else 1.
            ring.append(axes(p,axis,t,du+scale*rx*cos(a),dv+scale*ry*sin(a)))
        result.append(ring)
    return result
def record(key,material=None,subject=None):
    return key,material or key,subject or (material or key)
def token(value):
    number=0xcbf29ce484222325
    for c in value.encode("utf-8"):
        number=((number^c)*0x100000001b3)&0xffffffffffffffff
    return number&0x0fffffffffffffff

def group(rows,n,parts):
    body=[]
    for handle,material,subject in parts:
        rgb,r,metal,*_=OPTICS[material]
        body.append(f'{{key:"{handle}",mesh:{handle},semantic_id:{token(iri("surface-"+handle))},color:{q([*rgb,1.0])},roughness:{r},metallic:{metal},shading:"smooth"}}')
    rows.append(invoke(n,"manifold.sweep_assembly_profile",f'{{title:"Tissue optical calibration ensemble",parts:[{",".join(body)}]}}'))
def solid(rows,key,p,axis,stations,detail=None,material=None,subject=None):
    rings=circular(p,axis,stations,detail=detail)
    native_loft(rows,key,rings,axis,caps=True)
    return record(key,material,subject)
def wall(rows,key,outer,inner,outer_mat,inner_mat,axis="y",subject=None):
    ingredients=[(outer,False,outer_mat),(inner,True,inner_mat),([inner[0],outer[0]],False,outer_mat),([outer[-1],inner[-1]],False,outer_mat)]
    assembled=[]
    for i,(rings,flip,mat) in enumerate(ingredients):
        n=f"{key}_{i}"
        native_loft(rows,n,rings,axis,inside=flip)
        assembled.append(record(n,mat,subject or mat))
    return assembled
def trabeculae(rows):
    """Nine through pores in an integral branching panel with shared seams."""
    cx,cy,cz=STATIONS["trabecular"]
    n=8
    def cell(i,j):
        x=cx+10*(i-1);y=cy+8*(j-1)
        corners=[(x-5,y-4),(x+5,y-4),(x+5,y+4),(x-5,y+4)]
        blocks=[[(u+(v-u)*m/n,p+(q-p)*m/n) for m in range(n)] for (u,p),(v,q) in zip(corners,corners[1:]+corners[:1])]
        return (x,y),blocks
    edge={}
    patches=[]
    for i in range(3):
        for j in range(3):
            (x,y),blocks=cell(i,j)
            for side,points in enumerate(blocks):
                if (side==0 and j==0) or (side==1 and i==2) or (side==2 and j==2) or (side==3 and i==0):edge[i,j,side]=points
            patches.append((i,j,x,y,sum(blocks,[])))
    perimeter=sum([edge[i,0,0] for i in range(3)]+[edge[2,j,1] for j in range(3)]+
                  [edge[i,2,2] for i in reversed(range(3))]+[edge[0,j,3] for j in reversed(range(3))],[])
    def lift(path,t):return [(x+0.11*t*sin((y-cy)*.3),y+0.08*t*sin((x-cx)*.4),cz+t+.18*sin((x-cx)*.26)*cos((y-cy)*.32)) for x,y in path]
    key="trabecular_surface"
    native_loft(rows,key,[lift(perimeter,t) for t in (-3.35,-1.9,0,1.9,3.35)],"z")
    out=[record(key,"trabecular")]
    from math import atan2
    for i,j,x,y,grid in patches:
        def open_ring(k):
            result=[]
            for u,v in grid:
                a=atan2((v-y)/4,(u-x)/5)
                r=1+.12*cos(3*a+.51*i+.42*j)
                result.append((x+k*3.34*r*cos(a),y+k*2.71*r*sin(a)))
            return result
        before=lift(open_ring(1),-3.35)
        after=lift(open_ring(.97),3.35)
        sections=[([before,lift(open_ring(.87),-1.7),lift(open_ring(1.09),.2),lift(open_ring(1.04),1.9),after],True),
                  ([before,lift(grid,-3.35)],False),([lift(grid,3.35),after],False)]
        for t,(ring,inside) in enumerate(sections):
            label=f"trabecular_{i}{j}_{t}"
            native_loft(rows,label,ring,"z",inside)
            out.append(record(label,"trabecular"))
    return out
def model():
    rows=HEADER.copy()
    parts=[]; sampler=[]
    def push(p):parts.append(p);sampler.append(p)
    p=STATIONS["cortical"]
    push(solid(rows,"cortical",p,"x",[(-14,5.7,4.0,0,0),(-11,7.1,5.5,0,0),(-6,8.4,5.7,0,0),
               (0,9.2,6.0,0,0),(6,9,5.8,0,0),(11,7.4,5.4,0,0),(14,5.8,4,0,0)],
               lambda i,a:1+.024*cos(9*a+.2*i)+.027*cos(3*a-.2*i)))
    lattice=trabeculae(rows)
    parts.extend(lattice);sampler.extend(lattice)
    p=STATIONS["myocardium"]
    spin=[(-15,2.6,2.0,-1.4,-.7),(-12,4.6,3.5,-.8,0),(-8,6.5,4.8,0,0),(-4,7.7,5.9,.8,.1),
          (0,8.3,6.6,1.1,.35),(4,8,6.3,.5,.15),(8,6.6,5.2,-.6,0),(12,4.1,3.7,-1.8,-.3),(15,1.9,1.5,-2.4,-.9)]
    push(solid(rows,"myocardium",p,"x",spin,lambda i,a:1+.093*cos(9*a-.31*i)+.048*cos(5*a+.42*i)))
    for key,x,y,mat,rz in (("hepatic",51,21.0,"parenchyma",6.8),("renal",64,19.0,"renal",5.7)):
        stations=[(-10,1.35,1.7,0,0),(-8,3.35,.63*rz,-.5,0),(-5,4.8,.86*rz,-.2,0),(0,5.35,rz,.25,0),
                  (4,5.3,.92*rz,.15,0),(7,4.0,.72*rz,-.5,0),(9,2.0,.43*rz,-.6,0)]
        detail=(lambda i,a:1-.18*max(0.,cos(a))**3*sin(pi*i/6)**2) if key=="renal" else (lambda i,a:1+.11*sin(a+.31*i)+.04*cos(3*a))
        push(solid(rows,key,(x,y,.12),"y",stations,detail,material=mat,subject=key))
    p=STATIONS["biliary"]
    scale=[(-13,10.5,8.7,-1.1,.55),(-11,12.3,10.3,-.8,.3),(-7,13.6,11.0,-.5,0),(-3,13.0,10.3,0,0),
           (0,11.8,9.8,.6,0),(4,10.25,8.65,1.45,.2),(8,7.35,6.0,2.5,.45),(12,5.0,4.05,3.,.78),(15,4.3,3.7,3.3,1.)]
    bi_o=circular(p,"y",scale,detail=lambda i,t:1+.053*cos(3*t+.28*i)+.025*sin(t))
    bi_i=circular(p,"y",[(y,x-1.70,z-1.47,o,u) for y,x,z,o,u in scale],detail=lambda i,t:1+.056*cos(10*t-.75*i)+.038*cos(3*t+.28*i))
    biliar=wall(rows,"biliary",bi_o,bi_i,"biliary","biliary-mucosa")
    parts.extend(biliar);sampler.extend(biliar)
    p=STATIONS["arterial"]
    t=[(-13,10.1,9.05,-1.05,.4),(-10,10.2,9.1,-.7,.20),(-6,10.3,9.25,-.25,0),(0,10.45,9.3,0,0),
       (5,10.6,9.45,.48,.15),(10,10.65,9.38,1.0,.33),(14,10.5,9.3,1.4,.55)]
    surfaces=[]
    for i,th in enumerate((0.,.64,1.83,2.30)):
        surfaces.append(circular(p,"y",[(a,x-th,z-th,u,v) for a,x,z,u,v in t],detail=lambda j,b:1+.016*cos(6*b+.3*j)+i*.003*cos(13*b+j*.4)))
    group_a=[]
    for i,mat in enumerate(("arterial-adventitia","arterial","arterial-intima")):
        groups=wall(rows,"arterial_phase_"+str(i),surfaces[i],surfaces[i+1],mat,mat,subject=mat)
        parts.extend(groups)
        group_a.extend(groups)
    main_artery=wall(rows,"arterial_sample",surfaces[0],surfaces[-1],"arterial","arterial-intima")
    sampler.extend(main_artery)
    p=STATIONS["nerve"]
    for j,(y,z) in enumerate(((-6,.1),(0,-2.6),(6,.7),(0,3.5))):
        pp=(p[0],p[1]+y,p[2]+z)
        profile=[(-14,1.75,1.62,0,-.65),(-8,2.6,2.15,.14,-.5),(-3,2.5,2.35,.32,-.2),
                 (3,2.5,2.38,.50,.2),(9,2.65,2.14,.20,.4),(14,1.68,1.56,0,.65)]
        outer=circular(pp,"x",profile,detail=lambda i,t:1+.028*cos(7*t+.31*i))
        inner=circular(pp,"x",[(x,.57*y,.57*z,u,v) for x,y,z,u,v in profile],detail=lambda i,t:1+.024*cos(7*t+.31*i))
        parts.extend(wall(rows,"myelin_"+str(j),outer,inner,"nerve","nerve","x",subject="nerve"))
        n="axon_"+str(j)
        native_loft(rows,n,inner,"x",caps=True)
        parts.append(record(n,"axon","axon"))
        n="nerve_sample_"+str(j)
        native_loft(rows,n,outer,"x",caps=True)
        sampler.append(record(n,"nerve"))
    p=STATIONS["skin"]
    z=[-4.7,-1.22,.46,1.19,2.08,2.76]
    layers=("reticular-dermis","papillary-dermis","basal-epidermis","suprabasal-epidermis","stratum-corneum")
    def skin_ring(t):
        ring=[]
        for i in range(64):
            a=tau*i/64
            u,v=cos(a),sin(a)
            x=13.1*(abs(u)**.79)*(1 if u>=0 else -1)
            y=11.4*(abs(v)**.84)*(1 if v>=0 else -1)
            z=t+(.32*sin(.57*x)*cos(.32*y)+.21*cos(.36*y))
            ring.append(axes(p,"z",z,x,y))
        return ring
    for i,lay in enumerate(layers):
        handle=name(lay)
        native_loft(rows,handle,[skin_ring(v) for v in (z[i],(z[i]+z[i+1])*.5,z[i+1])],"z",caps=True)
        parts.append(record(handle,lay,lay))
    native_loft(rows,"skin_sample",[skin_ring(t) for t in z],"z",caps=True)
    sampler.append(record("skin_sample","skin","skin"))
    return rows,parts,sampler,{"biliary":biliar,"arterial":main_artery}

def witness():
    rows,parts,sampling,local=model()
    group(rows,"composite",parts)
    group(rows,"geometric",sampling)
    entries={"composition.10d":"composite.container_10d","sampling.10d":"geometric.container_10d",
             "material-native-snapshot.png":"composite.turntable_png"}
    for k,v in local.items():
        group(rows,k+"_section",v)
        entries[k+".10d"]=k+"_section.container_10d"
    ret=A["run_native_source"](ROOT/"witness-c",A["file_bank"](rows,entries))
    print(ret,flush=True)
if __name__=="__main__":witness()
