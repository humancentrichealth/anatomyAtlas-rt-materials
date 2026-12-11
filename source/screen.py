# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from collections import Counter
from pathlib import Path
from struct import unpack_from
from time import monotonic,sleep
import subprocess
import sys
import author as a

def decode(path):
    p,f,lo,hi=a.A["mesh_sections"](path)
    return [tuple(t+(u-t)*n/65535 for t,u,n in zip(lo,hi,v)) for v in p],f

def screen(folder,leaf):
    folder.mkdir(exist_ok=True,parents=True)
    p,f=decode(leaf)
    a.write(folder/"native-surface-decode.json",a.licensed(source=a.pin(leaf),p=p,f=f))
    subprocess.run(["node",str(a.ROOT/"screen_native_surface.mjs"),str(folder)],check=True,cwd=a.ROOT)

