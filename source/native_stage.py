# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Seal native chart materials and signed fields, plus independent optical controls."""
from concurrent.futures import ThreadPoolExecutor
import sys
import author as a

PARENTS={"hepatic":"parenchyma","renal":"parenchyma","biliary-mucosa":"biliary",
         "arterial-intima":"arterial","arterial-adventitia":"arterial","axon":"nerve",
         "reticular-dermis":"skin","papillary-dermis":"skin","basal-epidermis":"skin",
         "suprabasal-epidermis":"skin","stratum-corneum":"skin"}
def root_for(k):return a.ROOT/("native-whole-selected" if k=="whole" else "native-"+k)
def read_rig(parts):
    joints=[(a.IRI,None)]
    for k in a.STATIONS:joints.append((a.iri(k),0))
    def index(k):return next(i for i,(iri,_) in enumerate(joints) if iri==a.iri(k))
    for k,p in PARENTS.items():joints.append((a.iri(k),index(p)))
    for k,_,role in parts:joints.append((a.iri("surface-"+k),index(role)))
    joints.extend(((a.BILE,index("biliary")),(a.ARTERY,index("arterial"))))
    return joints
def native_role(stage):
    rows,parts,sample,local=a.model()
    whole=stage=="whole"
    draw=parts if whole else local[stage]
    a.group(rows,"subject",draw)
    if whole:
        a.group(rows,"sampler",sample)
        fieldsource="sampler.mesh"
    else:fieldsource="subject.mesh"
    target={"whole":a.NEUTRAL,"biliary":a.BILE,"arterial":a.ARTERY}[stage]
    rows.append(a.invoke("sealed","manifold.seal_sdf_brick_10d",f'{{mesh:{fieldsource},base_10d:subject.container_10d,wall_iri:"{a.WALL}",lumen_iri:"{target}",resolution:{56 if whole else 48},padding:0.003,narrow_band_voxels:4.0}}'))
    refs={stage+".10d":"sealed.asset",stage+".sdfb":"sealed.field","native-material-source.10d":"subject.container_10d"}
    cuts=a.EXACT if whole else {k:p for k,(role,_,p) in a.CUTS.items() if role==stage}
    for i,(k,plane) in enumerate(cuts.items()):
        rows.append(a.invoke(f"cut_{i}","manifold.configure_interactive_cutaway",f'{{source:sealed.asset,plane_abcd:{a.q(plane)}}}'))
        refs[("diagnostics/" if whole else "sections/")+k+".json"]=f"cut_{i}.descriptor"
    if whole:
        bindings=[]
        for iri,parent in read_rig(parts):
            lineage=f",parent:{parent}" if parent is not None else ""
            bindings.append(f'{{iri:"{iri}"{lineage},swing_twist_rad:[0,0,0,0],bone_length_m:0.004,observation_method:0,epistemic_tier:6,confidence_q8:151}}')
        rows.append(a.invoke("rig","kinetics.compile_skl2_rig",f'{{source:sealed.asset,joints:[{",".join(bindings)}]}}'))
        refs[a.LEAF]="rig.container_10d"
    out=a.A["run_native_source"](root_for(stage),a.A["file_bank"](rows,refs))
    print(out,flush=True)
def optical():
    rows=a.HEADER.copy(); files={}
    roles=[*a.STATIONS,"renal"]
    for role in roles:
        rgb,rough,metal,n,*_=a.OPTICS[role]
        for opt,native in (("pbr","principled_v2"),("sss","random_walk_sss")):
            k=role+"_"+opt
            rows.append(a.invoke(k,"surface.compile_bsdf_graph",f'{{closure:"{native}",base_color:{a.q(rgb)},roughness:{rough},metallic:{metal},ior:{n},coat_weight:0.0,thin_film_nm:0.0,preview_size:160}}'))
            rows.append(a.invoke(k+"_image","radiance.encode_rgba_png",f'{{image:{k}.preview_rgba,profile:"8-bit"}}'))
            files[k.replace("_","-")+".json"]=k+".bsdf_json"
            files[k.replace("_","-")+".png"]=k+"_image"
    out=a.A["run_native_source"](a.ROOT/"optical-controls",a.A["file_bank"](rows,files))
    print(out,flush=True)
if __name__=="__main__":
    jobs=sys.argv[1:] or ["biliary","arterial","whole","optics"]
    with ThreadPoolExecutor(len(jobs)) as pool:list(pool.map(lambda k:optical() if k=="optics" else native_role(k),jobs))
