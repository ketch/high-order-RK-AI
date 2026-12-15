"""Pack the real interval factors as compressed JSON, or build their local matrices."""
import shutil
import sys
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from physical import signed

def pack(directory,archive):
    with ZipFile(archive,"w") as z:
        for side in ("forward","adjoint"):
            name=side+".moves"
            info=ZipInfo(name,(1980,1,1,0,0,0))
            info.compress_type=ZIP_DEFLATED
            with (directory/name).open("rb") as src,z.open(info,"w") as dst:
                shutil.copyfileobj(src,dst)

def prepare(archive,directory):
    directory.mkdir(parents=True,exist_ok=True)
    with ZipFile(archive) as z:
        for side in ("forward","adjoint"):
            name=side+".moves"
            path=directory/name
            with z.open(name) as src,path.open("wb") as dst:
                shutil.copyfileobj(src,dst)
            signed(directory/side)

if __name__=="__main__":
    op,src,dst=sys.argv[1:]
    if op=="pack": pack(Path(src),Path(dst))
    elif op=="prepare": prepare(Path(src),Path(dst))
    else: raise ValueError(op)
