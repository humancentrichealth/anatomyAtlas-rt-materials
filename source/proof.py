# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay exact native cuts, the true signed canal route and the retained articular slit."""
from collections import deque
from math import dist
from pathlib import Path
import importlib.util
import runpy
import sys
import author as a
import native_stage as n

W=a.PROD/"anatomy-wave77/ax-thoracic-t1-t12-complete-r4"
sys.path.insert(1,str(W))
# Load the earlier renderer oracle with its actual module dependencies.
old_author=sys.modules.pop("author")
base=importlib.util.spec_from_file_location("prior_cut_renderer",W/"cut_replay.py")
prior=importlib.util.module_from_spec(base)
try:
    tables=importlib.util.spec_from_file_location("author",W/"author.py")
    context=importlib.util.module_from_spec(tables)
    sys.modules["author"]=context
    tables.loader.exec_module(context)
    base.loader.exec_module(prior)
finally:
    sys.modules["author"]=old_author
    sys.path.remove(str(W))
B=runpy.run_path(str(a.PROD/"anatomy-wave68/found-ledger-ids-r2/author.py"))

def role(k):
    p=n.root_for(k)/"export"
    return p/(k+".10d"),p/(k+".sdfb")

def cut_review(key,k,plane):
    path,sdf=role(k)
    desc=path.parent/"sections"/(key+".json")
    native=a.read(desc)
    assert native["source_sha256"]==a.pin(path)["sha256"]
    sd,cs,w,steps,size,sp,_=prior.renderer_graph(sdf)
    vol=(size[0],w((0,0,0)),w(tuple(x-1 for x in size)),prior.Values(size[0],sd))
    raw=prior.aperture_report(vol,plane)
    assert len(set(size))==1 and raw["lumenTriangles"]==native["lumen_triangles"] and raw["tissueTriangles"]==native["cut_wall_triangles"],(raw["lumenTriangles"],native)
    f=a.A["cut_contours"](a.A["mesh_surface"](path),plane)
    loops=[p for p in f["loops"] if p["nestingDepth"]==1]
    assert len(loops)==1 and not f["openVertices"], f
    focus=loops[0]
    condition=prior.centroid_condition(focus["sectionCoordinates"],[0,2])
    groups=[]
    for g in raw["apertures"]:
        good=[t for t in g["nativeTriangles"] if condition(prior.world(t))]
        groups.append(dict(rawTriangles=len(g["nativeTriangles"]),realCentreTriangles=len(good),actualAreaMm2=sum(t[3] for t in good)*1e6))
    true=sum(g["realCentreTriangles"] for g in groups)
    assert true>=350 and all(g["realCentreTriangles"] for g in groups) and native["cut_wall_triangles"]>=200,(key,groups)
    return dict(source=a.pin(path),field=a.pin(sdf),descriptor=a.pin(desc),planeABCD=plane,rawLumen=native["lumen_triangles"],
                wall=native["cut_wall_triangles"],trueTriangles=true,groups=groups,actualNativeContour=focus)


def run():
    from checks import canonical_primary,measure_native_materials,measured_paths
    primary=canonical_primary()
    rows=measure_native_materials(primary)
    tris=a.A["mesh_surface"](primary)
    measured=measured_paths(primary,rows)
    authored={
        "biliary":[(-33,-1.1,.55),(-31,-.8,.3),(-27,-.5,0),(-23,0,0),(-20,.6,0),(-16,1.45,.2),(-12,2.5,.45),(-8,3.,.78),(-5,3.3,1.)],
        "arterial":[(-33,-1.05,.4),(-30,-.7,.2),(-26,-.25,0),(-20,0,0),(-15,.48,.15),(-10,1.,.33),(-6,1.4,.55)],
    }
    out={}
    for name,(k,iri,plane) in a.CUTS.items():
        report=cut_review(name,k,plane)
        path,field=role(k)
        lattice=B["field_lattice"](field)
        anchors=[(a.STATIONS[k][0]+x,y,z) for y,x,z in authored[k]]
        anchors=[(anchors[0][0],anchors[0][1]-.6,anchors[0][2]),*anchors,(anchors[-1][0],anchors[-1][1]+.6,anchors[-1][2])]
        signed=B["signed_series"](lattice,anchors,step=.12)
        x,y=measured[k]["rayXYMm"]
        lo,hi=measured[k]["segmentZMm"]
        wall_anchor=[x,y,(lo+hi)*.5]
        wall=float(B["sample_tetra"](lattice,wall_anchor))*1000
        assert wall < -.2,(k,wall)
        assert signed["positivePath"],(k,signed)
        keys={"biliary":{"biliary_0","biliary_1"},"arterial":{"arterial_phase_0_0","arterial_phase_2_1"}}[k]
        span=[face for row in rows if row["handle"] in keys for face in tris[row["firstTriangle"]:row["firstTriangle"]+row["triangles"]]]
        primary_loops=a.A["cut_contours"](span,plane)["loops"]
        local=report["actualNativeContour"]
        main=next(l for l in primary_loops if l["nestingDepth"]==1)
        delta=abs(main["areaMm2"]-local["areaMm2"])
        assert delta<.12,(k,delta)
        report.update(iri=iri,registration=dict(primary=a.pin(primary),transform="identity in native metres",areaDeltaMm2=delta,
                      nativeWholeContour=main),signedRoute= signed,routeAnchorsMm=anchors,negativeWallSampleMm=wall,
                      wallAnchorMm=wall_anchor,scope="Open teaching coupon with two real terminal rims and a contiguous intraluminal centerline.")
        out[name]=report
    a.write(a.C/"cut-proof.json",a.licensed(targets=out))
    print([(k,v["trueTriangles"],v["wall"]) for k,v in out.items()])
if __name__=="__main__":run()

