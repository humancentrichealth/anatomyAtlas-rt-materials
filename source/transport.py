# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Analog isotropic transport in native-measured, plane-parallel tissue layers."""
from math import log1p, sqrt
from random import Random

SEED = 71408633
PHOTONS = 12000

def trace(layers, photons=PHOTONS, seed=SEED):
    outcomes = dict(reflected=0, transmitted=0, absorbed=0, capped=0)
    absorption = [0 for _ in layers]
    pos = [0.0]
    for d, _, _ in layers:
        assert d > 0
        pos.append(pos[-1] + d)
    random = Random(seed).random
    for _ in range(photons):
        z, iz, mu = 0.0, 0, 1.0
        outcome = "capped"
        for _ in range(12000):
            tau = -log1p(-random())
            while True:
                _, absorb, scatter = layers[iz]
                rate = absorb + scatter
                step = 1 if mu > 0 else -1
                boundary = pos[iz + (step > 0)]
                cost = ((boundary - z) / mu) * rate if mu else float("inf")
                if tau < cost:
                    z += mu * tau / rate
                    break
                tau -= cost
                z = boundary
                iz += step
                if not 0 <= iz < len(layers):
                    break
            if iz < 0:
                outcome = "reflected"
                break
            if iz == len(layers):
                outcome = "transmitted"
                break
            if random() * rate < absorb:
                outcome = "absorbed"
                absorption[iz] += 1
                break
            mu = 2 * random() - 1
        outcomes[outcome] += 1
    assert sum(outcomes.values()) == photons and outcomes["capped"] == 0
    fractions = {k: v / photons for k, v in outcomes.items()}
    return dict(counts=outcomes, fractions=fractions, absorbedCountsByLayer=absorption,
                marginalMonteCarloStandardErrors={k: sqrt(v*(1-v)/photons) for k,v in fractions.items()})

def compare(layers):
    inputs = [(d, a, s) for d,a,s in layers]
    cases = {
        "asAssigned": inputs,
        "plus25PercentAbsorption": [(d, 1.25*a, s) for d,a,s in layers],
        "plus25PercentReducedScattering": [(d, a, 1.25*s) for d,a,s in layers],
        "halfMeasuredThickness": [(d*.5, a, s) for d,a,s in layers],
    }
    results = {key: dict(inputLayersThicknessMmAndMuAMuSPrimePerMm=v, **trace(v))
               for key,v in cases.items()}
    base = results["asAssigned"]["fractions"]
    for key, result in results.items():
        result["changeFromAssigned"] = {k: v-base[k] for k,v in result["fractions"].items()}
        if key != "asAssigned":
            assert any(result["changeFromAssigned"].values()), key
    return dict(wavelengthNm=633, photonCountPerCase=PHOTONS, pseudorandomSeed=SEED,
                model="Plane-parallel analog random walk, normal unit-power entry. Isotropic events use the transport approximation mu_s=mu_s_prime and g=0. Index-matched interfaces omit Fresnel reflection and no energies come from the native preview. Reported outcomes are photon fractions at the two faces or absorption inside the model.",
                cases=results)
