"""Build the offline wheel and NGSMe bundle without installing into this Python.

Run from any directory: python tools/build_release.py
Build requirements (only): pip and setuptools>=61 with wheel build support.
"""
from pathlib import Path
import argparse
import hashlib
import os
import shutil
import re
import subprocess
import sys
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

root = Path(__file__).resolve().parents[1]
version = re.search(r'^VERSION=(\d+\.\d+\.\d+(?:-post[1-9]\d*)?)$', (root / 'ngsme.sh').read_text(encoding='utf-8'), re.M).group(1)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--suffix',default='',help='Optional maintenance suffix, e.g. post1')
args = parser.parse_args()
if args.suffix and not re.fullmatch(r'post[1-9][0-9]*',args.suffix):parser.error('suffix must be postN')
release = version.split('-')[0] + '-' + args.suffix if args.suffix else version
mapme = root / 'third_party/mapme/mapme-linux-x86_64'
checksum = (mapme.parent / 'mapme.sha256').read_text().split()[0]
if hashlib.sha256(mapme.read_bytes()).hexdigest() != checksum:
    raise ValueError('Bundled MapMe failed its SHA-256 check')
dist = root / 'dist'
dist.mkdir(exist_ok=True)
scratch = root / 'tests' / '.package-check'
scratch.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory(dir=scratch, prefix='build-' + version + '-') as tmp:
    source = Path(tmp)
    shutil.copytree(root / 'fastqc_analyzer', source / 'fastqc_analyzer', ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copytree(root / 'ngsme_history', source / 'ngsme_history', ignore=shutil.ignore_patterns('__pycache__'))
    (source / 'docs').mkdir()
    shutil.copyfile(root / 'docs/fastqc-analyzer.md', source / 'docs/fastqc-analyzer.md')
    shutil.copyfile(root / 'pyproject.toml', source / 'pyproject.toml')
    subprocess.run([sys.executable, '-m', 'pip', 'wheel', '--no-index', '--no-deps', '--no-build-isolation',
                    '--wheel-dir', str(dist), str(source)], check=True)
wheel = dist / 'fastqc_analyzer-0.1.0-py3-none-any.whl'
with ZipFile(wheel) as archive:
    for package in ('fastqc_analyzer', 'ngsme_history'):
        for path in (root / package).iterdir():
            if path.suffix in ('.py', '.json'):
                assert archive.read(package + '/' + path.name) == path.read_bytes(), path
files = [root / 'ngsme.sh', root / 'README.md', root / 'pyproject.toml']
for directory in ('fastqc_analyzer', 'ngsme_history', 'lib', 'docs', 'tests', 'tools', 'third_party/mapme'):
    for parent, children, names in os.walk(root / directory):
        children[:] = [name for name in children if not name.startswith('.') and name != '__pycache__']
        files.extend(Path(parent) / name for name in names if not name.startswith('.'))
bundle = dist / f'NGSMe-{release}.zip'
with ZipFile(bundle, 'w', ZIP_DEFLATED) as archive:
    for path in sorted(set(files)):
        name = f'NGSMe-{release}/' + path.relative_to(root).as_posix()
        info = ZipInfo(name)
        executable = path.suffix == '.sh' or path in (mapme, mapme.parent / 'mapme-launch')
        info.create_system = 3
        info.external_attr = (0o100755 if executable else 0o100644) << 16
        info.compress_type = ZIP_DEFLATED
        archive.writestr(info, path.read_bytes())
    archive.write(wheel, f'NGSMe-{release}/wheels/' + wheel.name)
bundle.with_suffix('.zip.sha256').write_bytes(
    f'{hashlib.sha256(bundle.read_bytes()).hexdigest()}  {bundle.name}\n'.encode('ascii'))
print(f'Wheel verified against source: {wheel}')
print(f'Release: {bundle} ({bundle.stat().st_size} bytes)')
