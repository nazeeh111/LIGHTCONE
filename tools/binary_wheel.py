"""Assemble a Python-ABI-independent wheel from the tested C ABI libraries.

Useful on offline machines. No Python development headers or editable installs.
"""
from base64 import urlsafe_b64encode
import csv
import hashlib
import io
from pathlib import Path
import platform
import re
import subprocess
import sysconfig
import tomllib
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED

ROOT=Path(__file__).resolve().parents[1]


def build():
    subprocess.run(['make','all'],cwd=ROOT,check=True)
    project=tomllib.loads((ROOT/'pyproject.toml').read_text())['project']
    version=project['version']
    package=project['name'].replace('-','_')+'-'+version
    files={'engine':'liblightcone.so','wave':'wave.so','cpu':'relax.so'}
    if platform.system()=='Darwin':
        files.update(meter='meter.dylib',metal='metal.dylib')
        target=[]
        for filename in files.values():
            cmds=subprocess.check_output(['otool','-l',str(ROOT/'build'/filename)],text=True)
            target.extend(map(int,re.findall(r'minos (\d+)',cmds)))
        major=max(target)
        tag=f'macosx_{major}_0_{platform.machine()}'
    else:
        tag=sysconfig.get_platform().replace('-','_').replace('.','_')
    tag='py3-none-'+tag
    dest=ROOT/'dist'
    dest.mkdir(exist_ok=True)
    wheel=dest/(package+'-'+tag+'.whl')
    dist=package+'.dist-info/'
    ledger=io.StringIO()
    writer=csv.writer(ledger,lineterminator='\n')
    with ZipFile(wheel,'w') as z:
        def add(name,data,mode=0o644):
            if isinstance(data,str):
                data=data.encode()
            info=ZipInfo(name,date_time=(2026,12,30,0,0,0))
            info.external_attr=(0o100000|mode)<<16
            z.writestr(info,data,compress_type=ZIP_DEFLATED,compresslevel=6)
            if name!=dist+'RECORD':
                digest=urlsafe_b64encode(hashlib.sha256(data).digest()).decode().rstrip('=')
                writer.writerow((name,'sha256='+digest,len(data)))
        for pattern in ['lightcone/*.py','lightcone/web/*']:
            for p in sorted(ROOT.glob(pattern)):
                if p.is_file() and p.suffix in ['.py','.js','.css','.html','.svg','.txt','.ttf','.json']:
                    add(str(p.relative_to(ROOT)),p.read_bytes())
        for key,file in files.items():
            add('lightcone/_'+key+'.so',(ROOT/'build'/file).read_bytes(),0o755)
        requires=''.join('Requires-Dist: '+value+'\n' for value in project['dependencies'])
        add(dist+'METADATA',f"""Metadata-Version: 2.4
Name: {project['name']}
Version: {version}
Summary: {project['description']}
Requires-Python: {project['requires-python']}
License-Expression: AGPL-3.0-or-later
License-File: LICENSE
License-File: NOTICE.md
{requires}
""")
        add(dist+'WHEEL',f'Wheel-Version: 1.0\nGenerator: lightcone-offline\nRoot-Is-Purelib: false\nTag: {tag}\n')
        add(dist+'entry_points.txt','[console_scripts]\n'+''.join(k+' = '+v+'\n' for k,v in project['scripts'].items()))
        for filename in ('LICENSE','NOTICE.md'):
            add(dist+'licenses/'+filename,(ROOT/filename).read_bytes())
        writer.writerow((dist+'RECORD','',''))
        add(dist+'RECORD',ledger.getvalue())
    with ZipFile(wheel) as z:
        if z.testzip() is not None:
            raise ValueError("wheel failed integrity check")
    print(wheel)


if __name__=='__main__':
    build()
