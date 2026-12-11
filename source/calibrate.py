# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Source-specific experimental comparisons for the existing optical teaching geometry."""
from math import sqrt
from statistics import mean
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from checks import a, canonical_primary, RayGrid
from transport import trace, SEED

PHOTONS = 24000
ALALI = "https://doi.org/10.1117/1.JBO.17.4.045004"
SWAMY = "https://doi.org/10.1117/1.JBO.24.1.017002"
GRAAFF = "https://doi.org/10.1364/AO.32.000435"
BONE_DATA = "https://zenodo.org/records/14170681"
BONE_SHA = "72660c70a8e9b957521a3b92adc69dfe45212d029a88d69f58e87c867f456f1a"
NERVE_DATA = "https://doi.org/10.6084/m9.figshare.22216954"
NERVE_SHA = "9afe97e9f6d64e458bdbcf966d1de8a47f0ce6e0bfeb3d21245d55423b1d9e62"

def bone_values():
    # Published worksheet numbers in reciprocal centimetres.
    val=([.04,.05,.04],[48.11,49.75,49.20],[.06,.06,.06],[7.62,7.47,7.53])
    p=a.ROOT/"calibration-references/bone.zip"
    if p.is_file():
        a.pin(p,BONE_SHA)
        with ZipFile(p) as f:
            row=next(line for line in f.read("Data/Bone Constituents.txt").decode().splitlines() if line.startswith("800\t"))
        cells=row.split("\t")
        data=tuple([float(x) for x in cells[i:i+3]] for i in (1,5,9,13))
        assert data==val
    return val

def nerve_values():
    values=(.17308,2.3536,.091734,.8591)
    p=a.ROOT/"calibration-references/nerve.xlsx"
    if p.is_file():
        a.pin(p,NERVE_SHA)
        with ZipFile(p) as f:
            cells=[]
            for i in (1,2,4,5):
                data=ET.fromstring(f.read(f"xl/worksheets/sheet{i}.xml"))
                row=next(x for x in data.findall(".//{*}row") if x.get("r")=="185")
                entries={c.get("r"):c.findtext("{*}v") for c in row}
                assert entries["A185"]=="1084"
                cells.append(float(entries["E185"]))
            assert all(abs(x-y)<1e-12 for x,y in zip(values,cells))
    return values

def reference(uri, locator, nm, species, preparation, kind, **values):
    return dict(primarySource=uri, sourceLocator=locator, wavelengthNm=nm, species=species,
                samplePreparation=preparation, targetKind=kind, **values)

def run():
    primary = canonical_primary()
    bench = a.read(a.C/"material-physical-readback.json")
    rows = {r["handle"]:r for r in bench["nativeAssignments"]}
    sweep = bench["opticalModels"]
    mesh = a.A["mesh_surface"](primary)
    results = {}
    def ranges(handles):
        return [dict(handle=h, materialIdHex=rows[h]["materialIdHex"], semanticIri=rows[h]["semanticIri"],
                     firstTriangle=rows[h]["firstTriangle"], triangleCount=rows[h]["triangles"]) for h in handles]
    def raw_faces(handles):
        return [face for r in ranges(handles) for face in mesh[r["firstTriangle"]:r["firstTriangle"]+r["triangleCount"]]]
    def w(key):
        return sweep[key]["measurement"]["nativeGeometricThicknessMm"]
    def result(key, case, ref, layers, handles, condition):
        meta = dict(caseId=case, reference=ref, couponApplicability=condition, nativeMaterialRanges=ranges(handles),
                    layerThicknessAndCoefficients=layers, randomSeed=SEED, photonCount=PHOTONS)
        inputs = [(x["thicknessMm"], x["muAMmInverse"], x["muSPrimeMmInverse"]) for x in layers]
        simulated = trace(inputs, PHOTONS, SEED)
        meta["sourceWavelengthSimulatedResponse"] = simulated
        meta["integratedAbsorptionOpticalDepth"] = sum(x*y for x,y,z in inputs)
        meta["integratedScatteringOpticalDepth"] = sum(x*z for x,y,z in inputs)
        results.setdefault(key,[]).append(meta)
    def layer(role, thickness, mua, musp, absorption_basis, scattering_basis):
        return dict(role=role, thicknessMm=thickness, muAMmInverse=mua, muSPrimeMmInverse=musp,
                    absorptionBasis=absorption_basis, reducedScatteringBasis=scattering_basis)
    def homogeneous(key, case, ref, mua, musp, condition, thickness=None, absorption_basis="experimental inverse estimate",
                    scattering_basis="experimental inverse estimate", handles=None):
        if handles is None:
            handles = sweep[key]["measurement"]["instanceSourceHandles"]
        result(key,case,ref,[layer(key,w(key) if thickness is None else thickness,mua,musp,absorption_basis,scattering_basis)],
               handles,condition)
    human = "Homo sapiens"
    swamy = "Unembalmed refrigerated human cadaver vertebrae. Diffuse reflectance with tissue classes assigned by anatomic location and inverse spectral fitting."
    for key, scattering in (("cortical",5.0),("trabecular",10.5)):
        ref = reference(SWAMY,"Eq. 2 and Results 3.1, Fig. 4",800,human,swamy,"measured-scattering-only",
                        reportedMuSPrimePerCm=scattering, reportedSummary="median")
        for m, name in ((.02,"low"),(.06,"high")):
            homogeneous(key,key+"-vertebral-800-"+name,ref,m,scattering/10,
                "Native selected path uses a worked absorption bracket. Cortical/whole cancellous scattering is from vertebrae. "
                "Native cancellous bridge lacks marrow and differs from the bulk marrow-containing measurement; the 800 nm run is an effective comparison.",
                absorption_basis="unmatched absorption: engineering bracket, not a Swamy coefficient")
    ca,cs,ta,ts=bone_values()
    for key,site,absorb,scatter in (("cortical","CBP",ca,cs),("trabecular","TB",ta,ts)):
        ref=reference("https://doi.org/10.1038/s41598-025-06138-y",
            "Protocol 3 and experimental workbook Data/Bone Constituents.txt, 800 nm, itr1 through itr3 ("+site+")",800,human,
            "Histologically distinct samples from fresh cadaveric tibia of an 89-year-old female donor. "
            "The CBP sample is compressed cortical powder measured in transmission. The TB sample is cancellous bone end measured in reflectance.",
            "measured-bulk-absorption-and-scattering",sourceDataset=BONE_DATA,sourceDatasetSha256=BONE_SHA,
            reportedMuAPerCmTriplicate=absorb,reportedMuSPrimePerCmTriplicate=scatter)
        homogeneous(key,key+"-human-tibial-800",ref,mean(absorb)/10,mean(scatter)/10,
            "Cortical powder and original intact coupon have different packing. The human trabecular value is for marrow-containing bulk tissue "
            "and the native ray crosses a solid strut in an open preparation. Both runs are explicit effective material comparisons.")
    compact = reference("https://doi.org/10.1088/0031-9155/38/4/002","Abstract and methods, 650 nm endpoint",650,
        "Sus scrofa domesticus", "Excised porcine skull bone slabs; goniometer, integrating spheres, inverse Monte Carlo.",
        "measured-bulk-absorption-and-scattering", reportedMuAMmInverse=.04, reportedMuSMmInverse=35, reportedAnisotropy=.925)
    homogeneous("cortical","porcine-skull-bulk-650",compact,.04,35*(1-.925),
        "Bulk porcine skull comparator for solid compact teaching coupon. Human compact-matrix absorption remains unmatched.",
        scattering_basis="derived by multiplying measured total scattering by (1 minus reported g)")
    porcine = "Fresh abattoir swine tissue characterized within 3 h of sacrifice, kept hydrated with phosphate-buffered saline."
    for key, row, muacm, muscm, muasd, mussd in (
        ("myocardium","Myocardium muscle",1.62,8.22,.35,.40),
        ("parenchyma","Liver",4.10,6.90,.11,.10),
        ("renal","Kidney cortex",1.20,6.00,.20,.10)):
        ref=reference(ALALI,"Table 1: "+row,635,"Sus scrofa domesticus",porcine,
                      "measured-bulk-absorption-and-scattering",reportedMuAPerCm=muacm,reportedMuSPrimePerCm=muscm,
                      reportedPlusMinusMuAPerCm=muasd,reportedPlusMinusMuSPrimePerCm=mussd)
        homogeneous(key,key+"-porcine-635",ref,muacm/10,muscm/10,
            "Porcine effective bulk coefficients applied to the matching human teaching tissue geometry. Species and in-vivo perfusion remain unmatched."+
            (" Isotropic transport does not model cardiac fiber birefringence." if key=="myocardium" else ""))
    gall=reference("https://doi.org/10.1364/AO.32.000586",
        "Published gallbladder wall measurements; 633 nm numerical readout transcribed in Welch and van Gemert tissue-optics table.",
        633,human,"Ex-vivo human cholecystectomy wall specimens. Diffuse remittance/transmission and collimated transmission with one-dimensional inverse diffusion.",
        "measured-bulk-absorption-and-scattering",reportedMuAPerCm=4.0,reportedMuSPerCm=182,reportedAnisotropy=.94,
        valueReadbackLocator="https://citeseerx.ist.psu.edu/document?doi=299aa23f60e6c83d66d91b320018ede9161b276c&repid=rep1&type=pdf",
        originalFigure="https://www.researchgate.net/figure/Optical-properties-of-gallbladder-tissue-m-a-and-m-s_fig1_46037031")
    homogeneous("biliary","human-gallbladder-wall-633",gall,.4,18.2*(1-.94),
        "Source comparator covers composite gallbladder wall. Native optical path uses the measured wall thickness. Isolated serosa and mucosa coefficients remain unmatched.",
        scattering_basis="derived from published total scattering and anisotropy")
    vessel=reference("https://doi.org/10.1364/AO.28.004286","Table I, sample I at 600 nm, columns intima/media/adventitia",600,human,
        "Ex-vivo human aorta, layer-resolved observations. The published experimental-inverse optical values were inputs to their fluorescence calculation.",
        "layer-measured-absorption-and-scattering",reportedMuAPerCm=[4.1,2.5,5.1],
        reportedMuSPerCm=[178,323,212],reportedAnisotropy=[.84,.88,.79],publishedLayerThicknessMicrometres=[250,650,275])
    handles=["arterial_phase_2_1","arterial_phase_1_1","arterial_phase_0_1","arterial_phase_0_0"]
    x,y = sweep["arterial"]["measurement"]["rayXYMm"]
    stations=[]
    for handle in handles:
        hits=RayGrid(raw_faces([handle]),2).hits(x,y)
        assert len(hits)==2,(handle,hits)
        stations.append(hits[-1])
    layers=[]
    for i,label in enumerate(("intima","media","adventitia")):
        av,sv,g=(vessel[k][i] for k in ("reportedMuAPerCm","reportedMuSPerCm","reportedAnisotropy"))
        dt=stations[i+1]-stations[i]
        assert dt>0
        layers.append(layer(label,dt,av/10,sv*(1-g)/10,"experimental inverse estimate",
                            "derived from measured total scattering and anisotropy"))
    assert abs(sum(z["thicknessMm"] for z in layers)-w("arterial"))<.002
    result("arterial","human-aortic-layer-600",vessel,layers,handles,
           "Separate native intimal, medial and adventitial thicknesses with same-specimen source layer inputs. Native path starts at luminal face. "
           "Elastic-lamella substructure, pulsation, flow and polarization remain outside this model.")
    nerve=reference("https://doi.org/10.1364/BOE.488761","Sec. 3.3, Eq. 7, Fig. 4A, 1084 nm",1084,
        "Rattus norvegicus, Sprague-Dawley","Freshly resected sciatic nerve, hydrated in cold PBS before measurement. Reflection and transmission inverted using two-stage adding-doubling.",
        "measurement-derived-effective-penetration-depth",publishedEffectivePenetrationMm=.878,
        sourceSpectralData="https://doi.org/10.6084/m9.figshare.22216954")
    x,y=sweep["nerve"]["measurement"]["rayXYMm"]
    nh=["myelin_1_0","myelin_1_1","axon_1"]
    outer=RayGrid(raw_faces(nh[:1]),2).hits(x,y)
    assert len(outer)==2
    td=outer[-1]-outer[0]
    for nominal, suffix in ((.8,"lower-scattering"),(1.6,"higher-scattering")):
        d=nerve["publishedEffectivePenetrationMm"]
        av=(sqrt(nominal*nominal+4/(3*d*d))-nominal)/2
        homogeneous("nerve","bulk-rat-nerve-depth-1084-"+suffix,nerve,av,nominal,
              "Two different coefficient pairs exactly reproduce the reported diffuse-depth equation. The selected ray crosses the occupied native fascicle. "
              "This constrains a bulk nerve comparator. Human fascicle-specific, axon-specific and isolated myelin coefficients remain unmatched.",
              td,"fitted solely to measured-derived depth", "assumed identification bracket",nh)
        results["nerve"][-1]["simulatedInputPairDiffusionDepthMm"]=1/sqrt(3*av*(av+nominal))
    r_a,r_s,h_a,h_s=nerve_values()
    for label,species,absorb,scatter,preparation,sheets in (
        ("rat","Rattus norvegicus, Sprague-Dawley",r_a,r_s,
         "Freshly excised sciatic nerve stored cold and moistened with PBS before integrating sphere measurements.",
         "Rat Absorption E185 and Rat Reduced Scattering E185"),
        ("human",human,h_a,h_s,
         "Antebrachial nerve from thawed human cadaver arms, held frozen after dissection and thawed for integrating sphere measurement.",
         "Human Absorption E185 and Human Reduced Scattering E185")):
        ref=reference("https://doi.org/10.1364/BOE.488761","Dataset 1, row 185 (1084 nm): "+sheets,1084,species,preparation,
            "measured-bulk-absorption-and-scattering",sourceDataset=NERVE_DATA,sourceDatasetSha256=NERVE_SHA,
            reportedMuAMmInverse=absorb,reportedMuSPrimeMmInverse=scatter)
        homogeneous("nerve","bulk-"+label+"-nerve-measured-1084",ref,absorb,scatter,
            "Whole specimen response compared to the full occupied native path. Axon, myelin and fascia compartments lack separately matched observations.",
            td,handles=nh)
    dermis=reference(GRAAFF,"Table 1, homogeneous inversion of original Jacques reflectance and transmittance data",633,human,
        "Human dermal sample reflectometry/transmittance reanalyzed with Monte Carlo and homogeneous dermis assumption.",
        "measurement-reanalysis-bulk-two-coefficients",reportedMuAMmInverse=.19, reportedMuSPrimeMmInverse=2.38,
        reportedAbsorptionSDMmInverse=.06,reportedScatteringSDMmInverse=.33)
    skin_layers=sweep["skin"]["measurement"]["actualLayers"]
    dh=[a.name(x["tissue"]) for x in skin_layers[:2]]
    result("skin","human-bulk-dermis-633",dermis,[layer("bulk-dermis",sum(x["nativeGeometricThicknessMm"] for x in skin_layers[:2]),
        .19,2.38,"experiment-based homogeneous inverse estimate","experiment-based homogeneous inverse estimate")],dh,
        "Measured reticular and papillary thicknesses combine for the bulk comparator. It does not independently identify either dermal stratum.")
    epidermis=reference("https://doi.org/10.1117/1.2398928","Fig. 2(a), 600 nm, approximate published-curve sampled values",600,human,
        "Seven fair-skinned human surgical epidermis specimens, separated from adjacent tissue and saline-rinsed. Integrating sphere with inverse Monte Carlo.",
        "measurement-reanalysis-bulk-two-coefficients",reportedApproximateMuAPerCm=3.08,reportedApproximateMuSPrimePerCm=51.4,
        valueReadbackLocator="https://www.researchgate.net/publication/327177658_Tissue_optical_properties")
    eh=[a.name(x["tissue"]) for x in skin_layers[2:]]
    result("skin","human-bulk-epidermis-600",epidermis,[layer("bulk-epidermis",sum(x["nativeGeometricThicknessMm"] for x in skin_layers[2:]),
        .308,5.14,"approximate experiment-based plotted coefficient","approximate experiment-based plotted coefficient")],eh,
        "Native basal, suprabasal and corneum thicknesses combine for the bulk comparator. Independent coefficients for these three strata remain unmatched. "
        "The five-layer 633 nm illustrative benchmark is retained as a separate calculation.")
    stations={**{k:v for k,v in results.items() if k!="renal"}}
    stations["parenchyma"]=[*stations["parenchyma"],*results["renal"]]
    assert set(stations)==set(a.STATIONS)
    a.write(a.C/"experimental-calibration.json",a.licensed(
        primary=a.pin(primary),nativeIllustrativeBench=a.pin(a.C/"material-physical-readback.json"),
        stationComparisons=stations, separateCalculatedObservations="Each comparator runs at its source wavelength and actual native thickness. Source optical coefficients or depth are distinct from the simulated exit/absorption fractions. No ex-vivo apparatus or population is reproduced.",
        solver="Fixed-seed index-matched isotropic analog planar transport using reduced scattering. Fresnel surfaces, tissue polarization, spectral extrapolation and clinical inference remain outside scope. Native surface preview remains diffuse/rim.",
        units="Nanometres, millimetres and reciprocal millimetres. Values in reciprocal centimetres are converted by dividing by 10."))
    print({k:[(r["caseId"],r["sourceWavelengthSimulatedResponse"]["counts"]) for r in v] for k,v in stations.items()},flush=True)
if __name__=="__main__":run()
