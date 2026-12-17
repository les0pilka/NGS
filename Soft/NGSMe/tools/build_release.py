"""Build the offline wheel and NGSMe bundle, refreshing the installer's wheels/ copy.

Run from any directory: python tools/build_release.py
Build requirements (only): pip and setuptools>=61 with wheel build support.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil
import re
import subprocess
import sys
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

root = Path(__file__).resolve().parents[1]
entrypoint = (root / 'ngsme.sh').read_text(encoding='utf-8')
version = re.search(r'^VERSION=(\d+\.\d+\.\d+(?:-post[1-9]\d*)?)$', entrypoint, re.M).group(1)
mapme_version = re.search(r'^MAPME_VERSION=(\d+\.\d+\.\d+)$', entrypoint, re.M).group(1)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--suffix', default='', help='Require the source release to carry this maintenance suffix, e.g. post1')
parser.add_argument('--dist', type=Path, default=root / 'dist', help='Output directory for the wheel and ZIP')
args = parser.parse_args()
if args.suffix and args.suffix != version.partition('-')[2]:
    parser.error('suffix must match the version in ngsme.sh and the Python packages')
release = version
mapme = root / 'third_party/mapme/mapme-linux-x86_64'
launcher = mapme.parent / 'mapme-launch'
if f'exec "$prefix/libexec/mapme-{mapme_version}" "$@"' not in launcher.read_text().splitlines():
    raise ValueError('MapMe launcher and installer disagree on the binary name')
checksum = hashlib.sha256(mapme.read_bytes()).hexdigest()
if (mapme.parent / 'mapme.sha256').read_text().split() != [checksum, mapme.name]:
    raise ValueError('Bundled MapMe failed its SHA-256 check')
manifest = json.loads((mapme.parent / 'BUILD.json').read_text(encoding='utf-8'))
if manifest['version'] != mapme_version or manifest['elf_sha256'] != checksum:
    raise ValueError('Bundled MapMe differs from the release manifest')
dist = args.dist.resolve()
dist.mkdir(exist_ok=True, parents=True)
with tempfile.TemporaryDirectory(dir=dist, prefix='.build-' + version + '-') as tmp:
    source = Path(tmp)
    shutil.copytree(root / 'fastqc_analyzer', source / 'fastqc_analyzer', ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copytree(root / 'ngsme_history', source / 'ngsme_history', ignore=shutil.ignore_patterns('__pycache__'))
    (source / 'docs').mkdir()
    shutil.copyfile(root / 'docs/fastqc-analyzer.md', source / 'docs/fastqc-analyzer.md')
    shutil.copyfile(root / 'pyproject.toml', source / 'pyproject.toml')
    # Wheels preserve permissions on package data. A checkout and an extracted
    # ZIP can have different permissions even though their contents match.
    for path in source.rglob('*'):
        if path.is_file():
            path.chmod(0o644)
    env = os.environ.copy()
    env.setdefault('SOURCE_DATE_EPOCH', '946684800')
    subprocess.run([sys.executable, '-m', 'pip', 'wheel', '--no-index', '--no-deps', '--no-build-isolation',
                    '--wheel-dir', str(source), str(source)], check=True, env=env,
                   umask=0o022 if os.name == 'posix' else -1)
    built = source / 'fastqc_analyzer-0.1.0-py3-none-any.whl'
    with ZipFile(built) as archive:
        for package in ('fastqc_analyzer', 'ngsme_history'):
            for path in (root / package).rglob('*'):
                if path.is_file() and (path.suffix in ('.py', '.json') or path.parent.name == 'fonts'):
                    if archive.read(path.relative_to(root).as_posix()) != path.read_bytes():
                        raise ValueError(f'Wheel differs from source: {path}')
        for path, key, expected in (
            ('fastqc_analyzer/__init__.py', '__build__', 'ngsme-' + version),
            ('ngsme_history/__init__.py', 'NGSME_VERSION', version),
            ('ngsme_history/mapme_adapter.py', 'VERSION', mapme_version),
            ('ngsme_history/mapme_adapter.py', 'MODEL_SHA256', manifest['model_sha256']),
        ):
            if not re.search(rf"""^{key} = ['"]{re.escape(expected)}['"]$""", archive.read(path).decode(), re.M):
                raise ValueError(f'Version mismatch in {path}: expected {key} = {expected}')
    wheel = built.replace(dist / built.name)
# The installer prefers wheels/ to dist/ when launched from a checkout.
installed = root / 'wheels' / wheel.name
installed.parent.mkdir(exist_ok=True)
if wheel != installed:
    with tempfile.TemporaryDirectory(dir=installed.parent) as temp:
        Path(shutil.copyfile(wheel, Path(temp) / wheel.name)).replace(installed)
files = [root / 'ngsme.sh', root / 'README.md', root / 'pyproject.toml']
for directory in ('fastqc_analyzer', 'ngsme_history', 'lib', 'docs', 'tests', 'tools', 'third_party/mapme'):
    for parent, children, names in os.walk(root / directory):
        children[:] = [name for name in children if not name.startswith('.') and name != '__pycache__']
        files.extend(Path(parent) / name for name in names if not name.startswith('.'))
bundle = dist / f'NGSMe-{release}.zip'
with ZipFile(bundle, 'w', ZIP_DEFLATED) as archive:
    for path in sorted(set(files + [installed])):
        name = f'NGSMe-{release}/' + path.relative_to(root).as_posix()
        info = ZipInfo(name)
        executable = path.suffix == '.sh' or path in (mapme, mapme.parent / 'mapme-launch')
        info.create_system = 3
        info.external_attr = (0o100755 if executable else 0o100644) << 16
        info.compress_type = ZIP_DEFLATED
        archive.writestr(info, path.read_bytes())
bundle.with_suffix('.zip.sha256').write_bytes(
    f'{hashlib.sha256(bundle.read_bytes()).hexdigest()}  {bundle.name}\n'.encode('ascii'))
print(f'Wheel verified against source: {wheel}')
print(f'Release: {bundle} ({bundle.stat().st_size} bytes)')
