# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Refreeze only semantic and optical comparison evidence, retaining all geometry bytes."""
import shutil
import author as a

earlier=a.C
a.C=a.ROOT/"canonical-calibrated"
import calibrate
import native_shapes
import semantics
import release

def run():
    a.C.mkdir(exist_ok=True)
    for name in ("material-physical-readback.json","cut-proof.json","geometry-review.json"):
        if not (a.C/name).exists():shutil.copy2(earlier/name,a.C/name)
        assert a.pin(a.C/name)["sha256"]==a.pin(earlier/name)["sha256"]
    shutil.copytree(earlier/"preview",a.C/"preview",dirs_exist_ok=True)
    calibrate.run()
    semantics.run()
    native_shapes.run()
    release.pack()
    release.verify()
    prior = a.ROOT/"prior-illustrative-selection"
    prior.mkdir(exist_ok=True)
    for x in ("selection.json","producer-handoff.json"):
        source=a.ROOT/x
        if source.exists():
            assert not (prior/x).exists()
            source.rename(prior/x)
    release.handoff()
    for n in (a.LEAF,a.FIELD):
        assert a.pin(earlier/"export"/n)["sha256"]==a.pin(a.C/"export"/n)["sha256"]
if __name__=="__main__":run()
