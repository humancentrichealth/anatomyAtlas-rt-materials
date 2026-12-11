# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read native MAT4 assignments and measure real tissue optical path thickness."""
from functools import lru_cache
from math import exp,log
from pathlib import Path
from struct import unpack_from
import ast
import json
import runpy
import sys
import author as a
import native_stage as stages
from transport import compare
B=runpy.run_path(str(a.PROD/"anatomy-wave68/found-ledger-ids-r2/author.py"))
sec=B["section_bytes"]
W=a.PROD/"anatomy-wave79/ax-craniovertebral-cruciform-r4/fit.py"
code=next(n for n in ast.parse(W.read_text(encoding="utf-8")).body if isinstance(n,ast.ClassDef) and n.name=="RayGrid")
exec(compile(ast.Module(body=[code],type_ignores=[]),str(W),"exec"))
def qhash(s):
    h=0xcbf29ce484222325
    for b in s.encode():h=((h^b)*0x100000001b3)&0xffffffffffffffff
    return h&0x0fffffffffffffff
def canonical_primary():return stages.root_for("whole")/"export"/a.LEAF
def native_collection(k):return a.ROOT/f"native-{k}/export"/(k+".10d")
def measure_native_materials(path):
    raw=sec(path,13)
    assert raw[:4]==b"MAT4",raw[:4]
    records,spans,width,stride=unpack_from("<IIII",raw,8)
    start=len(raw)-records*width-spans*stride
    assert start>=24 and stride==24
    materials={}
    for i in range(records):
        pos=start+i*width
        uid,mode,opacity=unpack_from("<QBB",raw,pos)
        rgba=unpack_from("<4f",raw,pos+12)
        metal,rough,spec=unpack_from("<3f",raw,pos+40)
        materials[uid]=dict(materialIdHex=f"{uid:016x}",linearRGBA=rgba,roughness=rough,metallic=metal,specularRecord=spec,
                            shadingModelCode=mode,opacityModeCode=opacity)
    structure=a.model()[1]
    expected={qhash("mat_part_"+k):(k,opt,ref) for k,opt,ref in structure}
    rows=[]; seen=set()
    for i in range(spans):
        first,count,mat,sem=unpack_from("<IIQQ",raw,start+records*width+i*stride)
        ident=expected.get(mat)
        assert ident is not None,(f"{sem:016x}",i)
        handle,role,node=ident
        p=materials[mat]
        rgb,rough,metal,*_=a.OPTICS[role]
        assert count>0 and all(abs(x-y)<1e-6 for x,y in zip(p["linearRGBA"],[*rgb,1]))
        assert abs(p["metallic"]-metal)<1e-6 and abs(p["roughness"]-rough)<1e-6
        seen.add(handle)
        rows.append(dict(handle=handle,opticalMaterial=role,stationSubject=node,
                         semanticIri=a.iri("surface-"+handle),nativeRangeSemanticIdHex=f"{sem:016x}",firstTriangle=first//3,triangles=count//3,**p))
    assert set(p[0] for p in structure)==seen
    return rows
def measured_paths(path,rows):
    tri=a.A["mesh_surface"](path)
    by={}
    for r in rows:
        by[r["handle"]]=tri[r["firstTriangle"]:r["firstTriangle"]+r["triangles"]]
    def path_with(family,xy,piece,mode="solid"):
        shell=[f for k in piece for f in by[k]]
        hits=RayGrid(shell,2).hits(*xy)
        if mode=="solid":assert len(hits)==2,(family,xy,hits)
        if mode=="front-wall":assert len(hits)==4,(family,xy,hits)
        lo,hi=hits[-2:]
        return dict(tissue=family,rayXYMm=xy,boundaryZMm=hits,segmentZMm=[lo,hi],nativeGeometricThicknessMm=hi-lo,
                    instanceSourceHandles=piece)
    values={
       "cortical":path_with("cortical",(-57.,20.),["cortical"]),
       "trabecular":path_with("trabecular",(-14.3,20.0),[*[k for k in by if k.startswith("trabecular")]]),
       "myocardium":path_with("myocardium",(19.,21.),["myocardium"]),
       "parenchyma":path_with("hepatic",(51.25,21.),["hepatic"]),
       "renal":path_with("renal",(64.25,19.),["renal"]),
       "biliary":path_with("biliary",(-56.37,-19.85),[k for k in by if k.startswith("biliary_")],"front-wall"),
       "arterial":path_with("arterial",(-18.98,-19.85),["arterial_phase_0_0","arterial_phase_2_1"],"front-wall"),
       "nerve":path_with("nerve",(19.,-20.1),["myelin_1_0","myelin_1_1"],"front-wall"),
    }
    skin=("reticular-dermis","papillary-dermis","basal-epidermis","suprabasal-epidermis","stratum-corneum")
    skin_paths=[path_with(layer,(57.0,-20.0),[a.name(layer)]) for layer in skin]
    compiled_skin=sum(p["nativeGeometricThicknessMm"] for p in skin_paths)
    assert all(abs(u["segmentZMm"][1]-v["segmentZMm"][0])<.002 for u,v in zip(skin_paths,skin_paths[1:]))
    values["skin"]=dict(tissue="skin",rayXYMm=(57.,-20.),nativeGeometricThicknessMm=compiled_skin,actualLayers=skin_paths)
    assert all(v["nativeGeometricThicknessMm"]>.45 for v in values.values())
    return values
def models(path,values):
    out={}
    for k,p in values.items():
        color,rough,metal,ior,mu_a,mu_s=a.OPTICS[k]
        t=p["nativeGeometricThicknessMm"]
        def response(t,a,s):
            return dict(absorptionOpticalDepth=a*t,reducedScatteringOpticalDepth=s*t,transportOpticalDepth=(a+s)*t,
                        illustrativeTransportFactor=exp(-(a+s)*t),transportMeanFreePathMm=1/(a+s))
        baseline=response(t,mu_a,mu_s)
        controls={"halfThickness":response(t*.5,mu_a,mu_s),"plus25PercentAbsorption":response(t,1.25*mu_a,mu_s),
                  "plus25PercentReducedScattering":response(t,mu_a,1.25*mu_s)}
        assert controls["halfThickness"]["transportOpticalDepth"]==.5*baseline["transportOpticalDepth"]
        assert controls["plus25PercentAbsorption"]["reducedScatteringOpticalDepth"]==baseline["reducedScatteringOpticalDepth"]
        assert controls["plus25PercentReducedScattering"]["absorptionOpticalDepth"]==baseline["absorptionOpticalDepth"]
        controls_files={}
        root=a.ROOT/"optical-controls/export"
        for closure in ("pbr","sss"):
            opts=root/(k+"-"+closure+".json")
            image=opts.with_suffix(".png")
            closure_payload=a.read(opts)
            assert closure_payload["ior"]==ior and closure_payload["base_color"]==list(color) and closure_payload["roughness"]==rough
            assert closure_payload["energy_conservation_status"]=="not measured"
            controls_files[closure]={"nativeClosure":a.pin(opts),"nativePNG":a.pin(image),"previewModel":closure_payload["preview_model"]}
        assert controls_files["pbr"]["nativePNG"]["sha256"]!=controls_files["sss"]["nativePNG"]["sha256"]
        if k=="skin":
            layered=[]
            for item in p["actualLayers"]:
                _,_,_,_,absorb,scatter=a.OPTICS[item["tissue"]]
                layered.append(dict(tissue=item["tissue"],nativeGeometricThicknessMm=item["nativeGeometricThicknessMm"],
                                    illustrativeMuAMmInverse=absorb,illustrativeMuSPrimeMmInverse=scatter,
                                    coefficientProvenance="illustrative layer setup",**response(item["nativeGeometricThicknessMm"],absorb,scatter)))
            p["integratedLayeredTransportDepth"]=sum(row["transportOpticalDepth"] for row in layered)
            p["homogeneousComparisonAbsorptionMmInverse"]=mu_a
            p["homogeneousComparisonScatteringMmInverse"]=mu_s
            p["layerSpecificIllustrativeOptics"]=layered
        layers=[(layer["nativeGeometricThicknessMm"],layer["illustrativeMuAMmInverse"],
                 layer["illustrativeMuSPrimeMmInverse"]) for layer in p["layerSpecificIllustrativeOptics"]] if k=="skin" else [(t,mu_a,mu_s)]
        out[k]=dict(independentExecutedTransport=compare(layers),measurement=p,coefficientSource="illustrative engineering condition; no population inference",
                    wavelengthNm=633,muAMmInverse=mu_a,muSPrimeMmInverse=mu_s,scalarIorIllustrative=ior,
                    baseline=baseline,controls=controls,nativeSurfacePreviewComparison=controls_files)
    return out
def run():
    a.C.mkdir(exist_ok=True)
    path=canonical_primary()
    table=measure_native_materials(path)
    checks=measured_paths(path,table)
    optics=models(path,checks)
    rig=sec(path,16);cbld=sec(path,8)
    expected=stages.read_rig(a.model()[1])
    assert rig[:4]==b"SKL2" and unpack_from("<H",rig,8)[0]==len(expected)
    rr=[]
    for i,(key,parent) in enumerate(expected):
        token,base=unpack_from("<QH",rig,32+i*64)
        assert qhash(key)==token and base==(65535 if parent is None else parent),key
        assert key.encode() in cbld
        rr.append(dict(iri=key,slot=i,parent=base))
    from hashlib import sha256
    a.write(a.C/"material-physical-readback.json",a.licensed(primary=a.pin(path),mat4Sha256=sha256(sec(path,13)).hexdigest(),
        nativeAssignments=table,materialRigs=rr,renderedSurfaceModel="Native MAT4 linear RGBA, metallic, roughness and stored specular scalar. MAT4 has no volume transport or spectral thickness field.",
        opticalModels=optics,literatureReferences=a.LITERATURE,provenanceMethod="Thickness measured on the actual quantized native geometry with two-sided ray/triangle intersections in the common source chart. Internal occupied phases remain in the primary mesh. The second field-sampling geometry omits duplicate interphase surfaces only.",
        opticalDefinition="tau_tr=(mu_a+mu_s_prime)*geometric thickness. The dimensionless exp(-tau_tr) comparison is an illustrative reduced-transport factor, without a radiative-transfer or measured transmittance claim.",
        geometryUnits="millimetres for recorded linear dimensions, converted from native metres",
        closureScope="Native analytic diffuse/rim preview uses matched surface inputs, independent of the illustrative coefficients. It does not solve spatial random walks. Separate fixed-seed plane-parallel analog transport executes each measured thickness and its illustrative absorption/scattering controls."))
    print([(k,x["nativeGeometricThicknessMm"]) for k,x in checks.items()],flush=True)
if __name__=="__main__":run()
