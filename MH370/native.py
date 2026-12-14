"""Build small local numeric kernels for ctypes. No binary artifacts tracked."""
from pathlib import Path
import os,sys,ctypes,subprocess,shutil,hashlib
def library(source,parallel=False):
    src=Path(source).resolve()
    home=src.parent
    out=home/'.cache'
    out.mkdir(exist_ok=True)
    win=os.name=='nt'
    filename=src.stem+'_'+hashlib.sha256(src.read_bytes()+bytes([parallel])).hexdigest()[:10]
    lib=out/(filename+('.dll' if win else '.so'))
    if not lib.exists():
        if win:
            args=['cl.exe','/nologo','/std:c++17','/LD','/O2','/MD','/EHsc','/fp:precise',
                  '/Fe:'+lib.name,'/Fo:'+filename+'.obj']+(['/openmp'] if parallel else [])+['../'+src.name]
            if not shutil.which('cl.exe'):
                roots=[Path(os.environ.get(env,'C:/Program Files'))/'Microsoft Visual Studio' for env in ('ProgramFiles','ProgramFiles(x86)')]
                candidates=[q for p in roots for q in sorted(p.glob('*/*/Common7/Tools/VsDevCmd.bat'),reverse=True)]
                if not candidates:raise RuntimeError('MSVC x64 required. Run from a Developer PowerShell session.')
                cmd='call "'+str(candidates[0])+'" -arch=amd64 -host_arch=amd64 -no_logo && '+subprocess.list2cmdline(args)
                args='cmd.exe /d /s /c "'+cmd+'"'
        else:
            args=[os.environ.get('CXX','c++'),'-std=c++17','-O3','-fPIC','-shared','-o',lib.name]
            if parallel:args.append('-fopenmp')
            args.append('../'+src.name)
        subprocess.run(args,cwd=out,check=True)
    return ctypes.CDLL(str(lib))
def ptr(array):
    assert array.flags.c_contiguous
    return ctypes.c_void_p(array.ctypes.data)
