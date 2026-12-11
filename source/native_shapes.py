# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Run loaded HMC ShapeMap and negative controls against frozen selected inputs."""
from struct import unpack_from
import json
import os
import subprocess
import author as a
import semantics as s
import release as r

def run():
    C=a.C
    shape=(C/"element.shacl.ttl").read_text(encoding="utf-8")
    graph=(C/"element.n3").read_text(encoding="utf-8")
    projected=f"@prefix atlas: <{s.V}> .\n"+graph.replace(
        f"<{a.IRI}> <{s.RDF}> <{s.V}TissueOpticsTeachingAsset> .",
        f"<{a.IRI}> a atlas:TissueOpticsTeachingAsset .")
    for pred in ("hasOpticalStation","hasCavity","hasExactMorphologySection","hasNativeMaterialRange","hasExperimentallyReferencedStation"):
        projected=projected.replace(f" <{s.V+pred}> ",f" atlas:{pred} ")
    assert projected != graph
    raw=r.PRIMARY.read_bytes()
    table,count=unpack_from("<II",raw,56)
    fieldpos=next(unpack_from("<I",raw,table+24*i+4)[0] for i in range(count) if raw[table+24*i]==24)
    sample=dict(node_id=a.IRI,did=a.IRI,shape="Optical",stream_state="LoadedHmcPayload",
                ontology_ref=s.F+"24018",ten_d_vector_ref="outputs/"+a.LEAF,sdf_buffer_offset=fieldpos)
    def validate(data,node):
        requests=[
            dict(id=1,method="initialize",params=dict(protocolVersion="2025-03-26",capabilities={},clientInfo=dict(name=a.PRODUCER,version="1"))),
            dict(method="notifications/initialized"),
            dict(id=2,method="tools/call",params=dict(name="synth_validate_model",
                 arguments=dict(subject_class="HumanAnatomy",data_ttl=data,shapes_ttl=shape,shex_nodes=[node]))),
        ]
        reply=subprocess.run([str(a.A["SYNTH"]),"mcp"],cwd=C,env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=a.ROOT.as_posix()),
                  input="".join(json.dumps(dict(jsonrpc="2.0",**req))+"\n" for req in requests),
                  capture_output=True,encoding="utf-8",timeout=120,check=True)
        return next(reply["result"]["structuredContent"] for reply in map(json.loads,reply.stdout.splitlines()) if reply.get("id")==2)
    yes=validate(projected,sample)
    shapemap=yes["shex_shapemap_and_cyclic_topology"]
    assert yes["shacl_extension_validation"]["conforms"] and shapemap["shex_nodes_evaluated"]==shapemap["loaded_hmc_payloads"]==1,yes
    link=f"<{a.IRI}> atlas:hasOpticalStation <{a.iri('cortical')}> ."
    assert link in projected
    absent=validate(projected.replace(link,"",1),sample)
    assert not absent["shacl_extension_validation"]["conforms"],absent
    bad=validate(projected,{**sample,"ontology_ref":"http://www.w3.org/2002/07/owl#Thing"})
    assert any("ShEx ingestion gate violation" in x for x in bad["qudt_and_citation_violations"]),bad
    a.write(a.C/"native-shapemap-controls.json",a.licensed(primary=a.pin(r.PRIMARY),graph=a.pin(C/"element.n3"),
           shapes=a.pin(C/"element.shacl.ttl"),shex=a.pin(C/"element.shex"),loadedHmcPayload=sample,
           dataSyntax="Semantically identical explicit atlas prefix and Turtle type abbreviation to activate the native target-class compiler.",selectedShapeMap=shapemap,selectedShacl=yes["shacl_extension_validation"],
           withheldStationShacl=absent["shacl_extension_validation"],genericOwlTerm=bad["qudt_and_citation_violations"]))
if __name__=="__main__":run()

