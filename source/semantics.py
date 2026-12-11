# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical, source-bound craniovertebral ontology and native readbacks."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import author as a
import native_stage as n
from checks import canonical_primary
D="http://purl.org/dc/terms/"
V="https://schema.qualiadb.org/medical-atlas#"
RDF="http://www.w3.org/1999/02/22-rdf-syntax-ns#type"
LABEL="http://www.w3.org/2000/01/rdf-schema#label"
F="http://purl.org/sig/ont/fma/fma"
U="http://purl.obolibrary.org/obo/UBERON_"
HEAD="# Copyright (c) 2026 Timothy Charles Holborn\n# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/\n"
RIGHTS={D+"creator":"Timothy Charles Holborn",D+"rights":"Copyright (c) 2026 Timothy Charles Holborn",D+"license":"https://creativecommons.org/licenses/by-nc-nd/4.0/"}
def query(path,text):
    cmd=a.N(a.C,["sparql","--vault",path,"--query",text,"--limit",300],timeout=150)
    return json.loads(cmd.stdout)["bindings"]
SCOPE="Eight native optical teaching stations: compact and porous trabecular bone, myocardium, hepatic and renal parenchyma, biliary serosa and mucosa, three-layer artery, occupied myelinated nerve fascicles and five skin strata."
OPEN="Geometry represents local teaching coupons. Native MAT4 stores surface data and native previews use an analytic diffuse and rim approximation. All eight stations have source-wavelength comparisons tied to actual native material ranges, alongside a separate illustrative 633 nm bench. Composite specimens, cross-species cases, absorption or scattering brackets, and unresolved sublayers are flagged by case. Experimental apparatus-level transfer, individual donor matching and clinical validation remain open."
FMA={
"cortical":("24018","Compact bone"),"trabecular":("24019","Trabecular bone"),
"myocardium":("9462","Myocardium"),"parenchyma":("45732","Parenchyma"),
"hepatic":("17540","Liver parenchyma"),"renal":("15574","Parenchyma of kidney"),
"biliary":("14659","Serosa of gallbladder"),"arterial-intima":("55589","Tunica intima"),
"arterial":("55590","Tunica media"),"nerve":("62983","Myelin sheath"),
"reticular-dermis":("70323","Dermis"),"basal-epidermis":("70596","Epidermis")}
UBERON={
"cortical":("0001439","compact bone tissue"),"myocardium":("0002349","myocardium"),
"parenchyma":("0000353","parenchyma"),"hepatic":("0001280","liver parenchyma"),
"biliary":("0002110","gallbladder"),"arterial-intima":("0002523","tunica intima"),
"arterial":("0002522","tunica media"),"reticular-dermis":("0002067","dermis"),
"skin":("0002097","skin of body")}

def run():
    data=set()
    def add(s,p,o,link=False):
        if not p.startswith("http"):p=V+p
        data.add((s,p,"<"+o+">" if link else json.dumps(str(o),ensure_ascii=False)))
    model=a.read(a.C/"material-physical-readback.json")
    cut=a.read(a.C/"cut-proof.json")
    ir=a.iri
    for key,val in RIGHTS.items():add(a.IRI,key,val,key==D+"license")
    add(a.IRI,RDF,V+"TissueOpticsTeachingAsset",True)
    add(a.IRI,LABEL,"Native multitissue calibrated optical and PBR reference")
    add(a.IRI,"engineeringScope",SCOPE)
    add(a.IRI,"sourceLimitations",OPEN)
    add(a.IRI,"clinicalStatus","held-pending-qualified-review")
    add(a.IRI,"nativePrimarySha256",a.pin(canonical_primary())["sha256"])
    add(a.IRI,"materialReadbackSha256",a.pin(a.C/"material-physical-readback.json")["sha256"])
    for station,xyz in a.STATIONS.items():
        add(a.IRI,"hasOpticalStation",ir(station),True)
        add(ir(station),"nominalStationPositionMm",a.q(xyz))
    for part in ("hepatic","renal"):add(ir("parenchyma"),"hasNativeSubform",ir(part),True)
    for node in model["materialRigs"]:add(a.IRI,"hasRigNode",node["iri"],True)
    for r in model["nativeAssignments"]:
        node=r["semanticIri"]
        station=ir(r["stationSubject"])
        add(a.IRI,"hasNativeMaterialRange",node,True)
        add(node,"nativeMaterialOf",station,True)
        for k,v in r.items():
            if k in ("semanticIri","stationSubject"):continue
            add(node,k,a.q(v) if isinstance(v,(tuple,list)) else v)
    for key,r in model["opticalModels"].items():
        subject=ir(key)
        measurement=r["measurement"]
        for k,v in (("thicknessMm",measurement["nativeGeometricThicknessMm"]),("thicknessRay",a.q(measurement["rayXYMm"])),
                    ("muAPerMm",r["muAMmInverse"]),("muSPrimePerMm",r["muSPrimeMmInverse"]),("wavelengthNm",r["wavelengthNm"]),
                    ("coefficientProvenance",r["coefficientSource"]),("illustrativeIor",r["scalarIorIllustrative"])):
            add(subject,k,v)
        transport=r["independentExecutedTransport"]
        for key2,v in transport["cases"].items():
            subj=ir(key+"-transport-"+key2)
            add(subject,"hasMeasuredGeometryTransportCase",subj,True)
            add(subj,"transportLayerInputs",a.q(v["inputLayersThicknessMmAndMuAMuSPrimePerMm"]))
            add(subj,"transportPhotonCount",transport["photonCountPerCase"])
            add(subj,"transportSeed",transport["pseudorandomSeed"])
            for result,value in v["counts"].items():add(subj,"transport-"+result+"Count",value)
    for k,plane in a.EXACT.items():
        add(a.IRI,"hasExactMorphologySection",ir(k),True)
        add(ir(k),"planeABCD",a.q(plane))
    for k,r in cut["targets"].items():
        add(a.IRI,"hasCavity",r["iri"],True)
        add(r["iri"],"hasRegisteredSection",ir(k),True)
        add(r["iri"],"compartmentOccupancy","open-teaching-coupon-two-terminal-rims")
        add(ir(k),"planeABCD",a.q(r["planeABCD"]))
        add(ir(k),"nativeSourceSha256",r["source"]["sha256"])
        add(ir(k),"genuineLumenTriangles",r["trueTriangles"])
    refs=[]
    for vocab,terms,base,pred in (("FMA",FMA,F,"fmaTerminologicalCorrespondence"),("UBERON",UBERON,U,"uberonTerminologicalCorrespondence")):
        for key,(code,label) in terms.items():
            p=pred if key not in {"biliary","skin","reticular-dermis","basal-epidermis"} or (key=="biliary" and vocab=="FMA") else vocab.lower()+"BroaderTerminologicalCorrespondence"
            add(ir(key),p,base+code,True)
            refs.append((vocab,ir(key),V+p,base+code,label))
    for ref in model["literatureReferences"]:add(ir(ref["role"]),D+"references",ref["citation"],True)
    for layer in model["opticalModels"]["skin"]["measurement"]["layerSpecificIllustrativeOptics"]:
        node=ir(layer["tissue"])
        add(ir("skin"),"hasNativeOpticalStratum",node,True)
        for k,v in layer.items():
            if k!="tissue":add(node,k,v)
    def dump(rows):return HEAD+"".join(f"<{s}> <{p}> {o} .\n" for s,p,o in sorted(rows))
    calibration=a.read(a.C/"experimental-calibration.json")
    add(a.IRI,"experimentalCalibrationReceiptSha256",a.pin(a.C/"experimental-calibration.json")["sha256"])
    for station,cases in calibration["stationComparisons"].items():
        add(a.IRI,"hasExperimentallyReferencedStation",ir(station),True)
        for case in cases:
            item=ir(case["caseId"])
            add(ir(station),"hasExperimentalOpticalComparison",item,True)
            ref=case["reference"]
            add(item,D+"references",ref["primarySource"],True)
            for k,v in ref.items():
                if k!="primarySource":add(item,"comparison-"+k,a.q(v) if isinstance(v,(list,dict)) else v)
            for k in ("couponApplicability","randomSeed","photonCount","integratedAbsorptionOpticalDepth","integratedScatteringOpticalDepth"):
                add(item,"comparison-"+k,case[k])
            for i,layer in enumerate(case["layerThicknessAndCoefficients"]):
                node=ir(case["caseId"]+"-layer-"+str(i+1))
                add(item,"hasComparisonLayer",node,True)
                for k,v in layer.items():add(node,"comparison-"+k,v)
            for mat in case["nativeMaterialRanges"]:
                add(item,"comparisonUsesNativeMaterialRange",mat["semanticIri"],True)
                add(item,"comparisonNativeMat4Id",mat["materialIdHex"])
            for k,v in case["sourceWavelengthSimulatedResponse"]["counts"].items():add(item,"comparisonSimulated-"+k+"Count",v)
            if "simulatedInputPairDiffusionDepthMm" in case:
                add(item,"comparisonSimulatedDepthMm",case["simulatedInputPairDiffusionDepthMm"])
    a.text(a.C/"element.n3",dump(data))
    a.text(a.C/"authorship.n3",dump(r for r in data if r[1] in RIGHTS))
    counts={"hasExperimentallyReferencedStation":8,"hasOpticalStation":8,"hasCavity":2,"hasExactMorphologySection":3,"hasNativeMaterialRange":73}
    shape=HEAD+f"@prefix sh: <http://www.w3.org/ns/shacl#> .\n@prefix atlas: <{V}> .\n"
    shape+="atlas:OpticalShape a sh:NodeShape ; sh:targetClass atlas:TissueOpticsTeachingAsset ; sh:property "+", ".join(f"atlas:Property_{k}" for k in counts)+" .\n"
    for k,v in counts.items():
        shape+=f"atlas:Property_{k} a sh:PropertyShape ; sh:path atlas:{k} ; sh:minCount {v} ; sh:maxCount {v} ; sh:nodeKind sh:IRI .\n"
    a.text(a.C/"element.shacl.ttl",shape)
    a.text(a.C/"element.shex",HEAD+f"PREFIX atlas: <{V}>\n<Optical> {{ "+" ; ".join(
        f"atlas:{key} IRI {{{count}}}" for key,count in counts.items())+" }\n")
    a.text(a.C/"partonomy-rules.n3",HEAD+f"@prefix atlas: <{V}> .\n{{ ?m atlas:nativeMaterialOf ?p . ?whole atlas:hasNativeSubform ?p . }} => {{ ?m atlas:inParenchymaStation ?whole . }} .\n")
    a.text(a.C/"species.md",HEAD+"# Homo sapiens\n\n"+SCOPE+"\n\n"+OPEN+"\n")
    vaults=[a.C/"element.q42",a.C/(a.SLUG+".q42")]
    vocab=Path("C:/github/ontology/biomedical")
    sources={"FMA":vocab/"FMA/fma.q42","UBERON":vocab/"uberon/uberon.q42"}
    def labels(ref):
        kind,subject,p,iri,expected=ref
        actual=[r["?o"] for r in query(sources[kind],f"SELECT ?o WHERE {{ <{iri}> <{LABEL}> ?o . }}")]
        assert actual==[expected+("@en" if kind=="FMA" else "")],(expected,actual,iri)
        return dict(vocabulary=kind,subject=subject,predicate=p,object=iri,label=expected)
    def seal(vault):
        if not vault.is_file():a.N(a.C,["compile","--source",a.C/"element.n3","--out",vault,"--format","n3"],a.C/(vault.stem[:12]+"-compile.log"),timeout=220)
        projections={}
        for pred in sorted({*[p for _,_,p,_,_ in refs],*[V+x for x in counts],*RIGHTS,V+"nativeMaterialOf",V+"thicknessMm",V+"muAPerMm",V+"muSPrimePerMm",V+"transport-reflectedCount",V+"transport-transmittedCount",V+"transport-absorbedCount",V+"experimentalCalibrationReceiptSha256",V+"hasExperimentalOpticalComparison",
                V+"comparison-wavelengthNm",V+"comparison-couponApplicability",V+"comparison-samplePreparation",V+"comparison-species",
                V+"hasComparisonLayer",V+"comparison-thicknessMm",V+"comparison-muAMmInverse",V+"comparison-muSPrimeMmInverse",
                V+"comparisonUsesNativeMaterialRange",V+"comparisonNativeMat4Id",V+"comparisonSimulated-reflectedCount",
                V+"comparisonSimulated-transmittedCount",V+"comparisonSimulated-absorbedCount",V+"comparisonSimulatedDepthMm"}):
            expected={(s,(o[1:-1] if o.startswith("<") else json.loads(o))) for s,p,o in data if p==pred}
            result={(r["?s"],r["?o"]) for r in query(vault,f"SELECT ?s ?o WHERE {{ ?s <{pred}> ?o . }}")}
            assert expected==result,(pred,expected-result,result-expected)
            projections[pred]=len(result)
        return dict(vault=a.pin(vault),exactNativeProjectionCounts=projections,rights=RIGHTS)
    with ThreadPoolExecutor(2) as pool:probes=list(pool.map(seal,vaults))
    with ThreadPoolExecutor(5) as pool:terms=list(pool.map(labels,refs))
    a.write(a.C/"semantic-readback.json",a.licensed(compiled=probes,verifiedAssociations=terms,
        sourceVocabularies={k:a.pin(p) for k,p in sources.items()}))
if __name__=="__main__":run()
