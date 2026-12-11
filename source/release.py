# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Assemble, validate and freeze the selected native craniovertebral package."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from struct import unpack_from
from math import hypot
import json,os,subprocess,sys
import author as a
import native_stage as n
import proof as p
import semantics as s
from checks import canonical_primary, sec

C=a.C
PRIMARY=canonical_primary()
FIELD=PRIMARY.parent/"whole.sdfb"
def preview():
    C.mkdir(exist_ok=True)
    d=C/"preview"
    if not d.exists():a.N(C,["preview","--asset",PRIMARY,"--out",d],C/"native-preview.log",timeout=480,gpu=True)
    r=a.read(d/"review-receipt.json")
    assert r["source"]["sha256"]==a.pin(PRIMARY)["sha256"] and len(r["views"])==3
    for v in r["views"]:a.pin(d/v["file"],v["sha256"])

def validate_model():
    fields=[dict(name=k,value=v,claim_basis=b) for k,v,b in (
          ("height_or_length_m",0.140,"Derived"),("body_mass_kg",None,"Unknown"),("cortical_bmd_g_cm3",None,"Unknown"),
          ("kinematic_solver_regime","Fixed native registered teaching coupons","ModelAssumption"),
          ("joint_swing_twist_limits",[0,0,0,0],"ModelAssumption"),
          ("musculotendon_actuation_pathways",None,"Unknown"),("multiscale_strata_l0_l6",["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"))]
    args=dict(subject_class="HumanAnatomy",asset_10d_path=str(C/"export"/a.LEAF),fields=fields,
              data_ttl=(C/"element.n3").read_text(encoding="utf-8"),shapes_ttl=(C/"element.shacl.ttl").read_text(encoding="utf-8"))
    calls=[dict(jsonrpc="2.0",id=1,method="initialize",params=dict(protocolVersion="2025-03-26",capabilities={},clientInfo=dict(name=a.PRODUCER,version="1"))),
           dict(jsonrpc="2.0",method="notifications/initialized"),
           dict(jsonrpc="2.0",id=2,method="tools/call",params=dict(name="synth_validate_model",arguments=args))]
    r=subprocess.run([str(a.A["SYNTH"]),"mcp"],cwd=C,env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=a.ROOT.as_posix()),
                     input="\n".join(map(json.dumps,calls))+"\n",capture_output=True,encoding="utf-8",timeout=150,check=True)
    native=next(k for k in map(json.loads,r.stdout.splitlines()) if k.get("id")==2)
    result=native["result"]["structuredContent"]
    assert result["status"]=="pass" and result["shacl_extension_validation"]["conforms"],result
    a.write(C/"native-model-validation.json",a.licensed(modelFields=fields,response=native))

def verify():
    def strict():
        root=C/"strict";root.mkdir(exist_ok=True)
        a.N(C,["produce","--reopen",C/a.BUNDLE,"--out",root/a.BUNDLE,"--export-dir",root/"export"],C/"native-strict.log",timeout=450)
        assert a.pin(C/a.BUNDLE)["sha256"]==a.pin(root/a.BUNDLE)["sha256"]
    def outputs():
        path=C/"native-output-verification.log"
        a.N(C,["verify-outputs",C/"export"],path,timeout=520)
        assert a.read(path)["overall_technical_status"]=="pass"
    with ThreadPoolExecutor(3) as pool:list(pool.map(lambda fn:fn(),[strict,outputs,validate_model]))


def geometry():
    from collections import Counter, defaultdict
    from hashlib import sha256
    from screen import decode,screen
    from checks import measure_native_materials
    from math import dist
    ident=p.B["identity_from_10d"](PRIMARY)
    assert ident["mesh_triangle_count"]==26880 and all(ident["has_"+k] for k in ("holo","sdfb","skl2","cbld"))
    assert sec(PRIMARY,24)==FIELD.read_bytes()
    samp=a.ROOT/"witness-c/export/sampling.10d"
    clean=a.A["topology_probe"](samp)
    assert len(clean["components"])==12 and clean["negativeComponents"]==0 and not any(
        z[k] for z in clean["components"] for k in ("openEdges","nonmanifoldEdges","windingDefects"))
    verts,faces=decode(PRIMARY)
    mats=measure_native_materials(PRIMARY)
    owner={}
    for m in mats:
        owner.update((i,m["handle"]) for i in range(m["firstTriangle"],m["firstTriangle"]+m["triangles"]))
    assert set(owner)==set(range(len(faces)))
    def directed_tri(f):
        p=tuple(verts[i] for i in f)
        return min(p,p[1:]+p[:1],p[2:]+p[:2])
    tri=defaultdict(list)
    for i,f in enumerate(faces):
        d=directed_tri(f)
        tri[tuple(sorted(d))].append((i,d))
    contact=Counter()
    areas=Counter()
    for v in tri.values():
        if len(v)==1:continue
        assert len(v)==2
        (i,u),(j,w)=v
        assert (u[0],u[2],u[1])==w
        part=tuple(sorted((owner[i],owner[j])))
        assert part[0]!=part[1]
        contact[part]+=1
        ab,bc,ca=dist(u[0],u[1])*1000,dist(u[1],u[2])*1000,dist(u[2],u[0])*1000
        sem=(ab+bc+ca)/2
        areas[part]+=(sem*(sem-ab)*(sem-bc)*(sem-ca))**.5
    assert len(contact)==4,contact
    pairs=[("arterial_phase_0_1","arterial_phase_1_0"),("arterial_phase_1_1","arterial_phase_2_0")]
    pairs.extend((f"myelin_{i}_1",f"axon_{i}") for i in range(4))
    from math import sqrt
    def surface(label):
        row=next(m for m in mats if m["handle"]==label)
        return [tuple(verts[ix] for ix in f) for f in faces[row["firstTriangle"]:row["firstTriangle"]+row["triangles"]]]
    def difference(x,y):return tuple(a-b for a,b in zip(x,y))
    def dot(x,y):return sum(a*b for a,b in zip(x,y))
    def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
    paired_surfaces=[]
    for left,right in pairs:
        first,second=surface(left),surface(right)
        shared=set(v for face in first for v in face)
        second=[face for face in second if set(face)<=shared]
        assert len(first)==len(second) and shared==set(v for f in second for v in f)
        incidence=defaultdict(list)
        for f in second:
            for v in f:incidence[v].append(f)
        gaps=[]
        for f in first:
            centre=tuple(sum(v[i] for v in f)/3 for i in range(3))
            u=cross(difference(f[1],f[0]),difference(f[2],f[0]))
            near=[]
            for g in {g for v in f for g in incidence[v]}:
                u2=cross(difference(g[1],g[0]),difference(g[2],g[0]))
                length=dot(u2,u2)
                if dot(u,u2)>=0 or length==0:continue
                value=dot(difference(centre,g[0]),u2)
                proj=tuple(x-value/length*n for x,n in zip(centre,u2))
                if all(dot(cross(difference(y,x),difference(proj,x)),u2)>=-1e-19 for x,y in zip(g,g[1:]+g[:1])):
                    near.append(abs(value)/sqrt(length)*1000)
            assert near,(left,f)
            gaps.append(min(near))
        assert max(gaps)<.12,(left,max(gaps))
        paired_surfaces.append(dict(nativeParts=[left,right],opposedFacingTrianglePairs=len(gaps),coincidentVertexCount=len(shared),
             maximumFaceCentroidToOppositeTriangleMm=max(gaps),
             scope="Coincident quantized vertex rails, with separately triangulated opposed faces."))
    folder=a.ROOT/"geometry-screen"
    if not (folder/"fast-triangle-crossings.json").exists():screen(folder,PRIMARY)
    crossing=a.read(folder/"fast-triangle-crossings.json")
    assert not crossing["nonAdjacentCrossings"] and crossing["source"]["sha256"]==a.pin(PRIMARY)["sha256"]
    plane_reviews={}
    for k,plane in a.EXACT.items():
        path=PRIMARY.parent/"diagnostics"/(k+".json")
        d=a.read(path)
        assert d["plane_abcd"]==plane and d["cut_wall_triangles"]>=200
        assert d["source_sha256"]==a.pin(PRIMARY.parent/"whole.10d")["sha256"]
        groups=[r["iri"] for r in d["pick_groups"] if r["surface_region"]==2]
        assert set(groups)<={a.NEUTRAL}
        plane_reviews[k]=dict(planeABCD=plane,nativeWallTriangles=d["cut_wall_triangles"],neutralLumenTriangles=d["lumen_triangles"],
            source=a.pin(PRIMARY.parent/"whole.10d"),descriptor=a.pin(path))
    a.write(C/"geometry-review.json",a.licensed(primary=a.pin(PRIMARY),nativeIdentity=ident,field=a.pin(FIELD),
          exactNeutralPlaneReviews=plane_reviews,properCrossings=0,triangleCandidates=crossing["testedPairs"],
          signSamplingShell=a.pin(samp),samplingTopology=clean,duplicateInterfaceTriangles=sum(contact.values()),
          opposedSharedVertexInterfaceFits=paired_surfaces,phaseContacts=[dict(nativeParts=k,coincidentOppositelyOrientedTriangles=v,contactAreaMm2=areas[k]) for k,v in contact.items()],
          scope="Separate conforming material shells share opposed finite interfaces with coincident skin faces and co-registered tube vertices. Signed sampling omits the duplicate interior boundaries only. Skin, three arterial layers and nerve fill remain in the primary mesh."))

def pack():
    a.text(C/"manifest.q42.yaml",s.HEAD+json.dumps(dict(schema="yaml-ld-q42/v2",asset_id=a.IRI,assetId=a.IRI,
          strata={"L0":"Native signed walls, open lumen and measured coupon thickness","L1":"Native static material and station registration",
                  "L2":"Conforming tissue phases","L3":"Illustrative optical coefficients and independent transport calculation",
                  "L4":"Human teaching coupon geometry","L5":"Outside scope","L6":"L6QuantumPhysics"},
          clinicalDisposition="held-pending-qualified-review"),indent=2)+"\n")
    entries=[]
    def keep(key,kind,source):
        assert source.is_file(),source
        entries.append((key,kind,source))
    keep(a.LEAF,"10d",PRIMARY)
    keep(a.FIELD,"sdfb",FIELD)
    for k in ("whole","biliary","arterial"):
        src,fld=p.role(k)
        keep("registered-sources/"+k+".10d","10d",src)
        if k!="whole":keep("registered-sources/"+k+".sdfb","sdfb",fld)
        keep("authoring/"+k+".vibe","vibe",src.parent.parent/"source.vibe")
        for f in src.parent.rglob("*.json"):keep(f.relative_to(src.parent).as_posix(),"json",f)
    for name in ("element.q42",a.SLUG+".q42"):keep(name,"q42",C/name)
    for name in ("manifest.q42.yaml","element.n3","element.shacl.ttl","element.shex","authorship.n3","partonomy-rules.n3",
                 "species.md","semantic-readback.json","geometry-review.json","material-physical-readback.json","cut-proof.json","experimental-calibration.json","native-shapemap-controls.json"):
        ext=Path(name).suffix
        keep("semantics/"+name,{".shex":"text",".md":"text"}.get(ext,ext[1:]),C/name)
    for name in ("author.py","checks.py","calibrate.py","native_shapes.py","refreeze_calibration.py","native_stage.py","transport.py","proof.py","semantics.py","screen.py","screen_native_surface.mjs","release.py"):
        keep("authoring/"+name,"text",a.ROOT/name)
    for name in ("front-view-assumed.png","side-view-assumed.png","three-quarter-view-assumed.png","review-receipt.json"):
        keep("preview/"+name,"png" if name.endswith(".png") else "json",C/"preview"/name)
    optical=a.ROOT/"optical-controls"
    keep("authoring/optical-controls.vibe","vibe",optical/"source.vibe")
    for path in sorted((optical/"export").iterdir()):
        keep("optical-surface-preview/"+path.name,path.suffix[1:],path)
    keep("evidence/crossing-screen.json","json",a.ROOT/"geometry-screen/fast-triangle-crossings.json")
    keep("registered-sources/occupancy-sampling.10d","10d",a.ROOT/"witness-c/export/sampling.10d")
    source=s.HEAD.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(
        f'{{key:"{name}",kind:"{kind}",input:"input-{i}"}}' for i,(name,kind,_) in enumerate(entries))+"]};\n"
    assert len(entries)==len({x[0] for x in entries})
    a.text(C/"source.vibe",source)
    cmd=["produce","--profile","files","--quality-profile","production16","--source",C/"source.vibe","--out",C/a.BUNDLE,"--export-dir",C/"export"]
    for i,(name,kind,path) in enumerate(entries):cmd.extend(("--input",f"input-{i}",kind,path))
    a.N(C,cmd,C/"native-package.log",timeout=480)
    for name,_,path in entries:assert a.pin(C/"export"/name)["sha256"]==a.pin(path)["sha256"],name

def handoff():
    physical=a.read(C/"cut-proof.json")["targets"]
    leaf=a.pin(C/"export"/a.LEAF)
    roles=dict(leaf=leaf,field=a.pin(C/"export"/a.FIELD),bundle=a.pin(C/a.BUNDLE),elementVault=a.pin(C/"element.q42"),structureVault=a.pin(C/(a.SLUG+".q42")))
    views={k:a.pin(C/"preview"/(f+"-view-assumed.png")) for k,f in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    strict=a.pin(C/"strict"/a.BUNDLE,roles["bundle"]["sha256"])
    evidence=[a.pin(C/k) for k in ("geometry-review.json","cut-proof.json","material-physical-readback.json","experimental-calibration.json","native-shapemap-controls.json","semantic-readback.json",
         "native-model-validation.json","native-output-verification.log","native-strict.log","preview/review-receipt.json")]
    targets={}
    for key,r in physical.items():
        targets[r["iri"]]=dict(member="outputs/sections/"+key+".json",sourceSha256=r["source"]["sha256"],fieldSha256=r["field"]["sha256"],
            mode="enclosed",genuineLumenTriangles=r["trueTriangles"],excludedBoundaryTriangles=r["rawLumen"]-r["trueTriangles"],
            offTargetComponents=0,boundaryComparison=a.pin(C/"cut-proof.json"),artifacts=evidence)
    planes={name:dict(planeABCD=plane,member="outputs/diagnostics/"+name+".json",
            reason="Exact whole-material control. Positive spaces remain neutral; qualified optical lumens use registered local sources.")
            for name,plane in a.EXACT.items()}
    row=dict(job=a.JOB,assetId=a.IRI,producer=a.PRODUCER,mode="repaired",scope=s.SCOPE,openScope=s.OPEN,files=roles,
             strictHmc=strict,threeViews=views,reviewEvidence=evidence)
    selector=a.ROOT/"selection.json"
    a.write(selector,a.licensed(rows=[row]))
    artifacts=[*roles.values(),*views.values(),strict,*evidence,a.pin(selector),a.pin(C/"source.vibe")]
    artifacts.extend(a.pin(f) for f in (C/"export").rglob("*") if f.is_file())
    out=a.ROOT/"producer-handoff.json"
    a.write(out,a.licensed(job=a.JOB,assetId=a.IRI,producer=a.PRODUCER,memberKey="outputs/"+a.LEAF,primarySha256=leaf["sha256"],
          hmc=roles["bundle"],strictHmc=strict,reopenMatch=True,targetReviews=targets,planeReviews=planes,
          reviewedScope=[s.SCOPE],openScope=[s.OPEN],artifacts=list({r["path"]:r for r in artifacts}.values())))
    print(a.pin(out),a.pin(selector),flush=True)

if __name__=="__main__":
    actions={"geometry":geometry,"preview":preview,"pack":pack,"verify":verify,"handoff":handoff}
    for k in sys.argv[1:]:actions[k]()

