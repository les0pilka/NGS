"""A fake environment interpreter backed by the real test Python and built wheel.

Only Conda/pip installation is simulated. Imports, CLI, JSON and rules are real.
"""
import os
from pathlib import Path
import runpy
import sys
import tempfile
import zipfile

prefix, wheel, *args = sys.argv[1:]
if os.environ.get('MOCK_ROOT'):
    mock_root = os.environ['MOCK_ROOT']
    if sys.platform == 'win32' and mock_root.startswith('/') and mock_root[2:3] == '/':
        mock_root = mock_root[1] + ':' + mock_root[2:]
    with (Path(mock_root) / 'analyzer-calls.tsv').open('a', encoding='utf-8') as stream:
        stream.write('\t'.join([prefix, *args]) + '\n')
marker = Path(prefix) / 'analyzer-installed'
if args and args[0] == '-I':
    args.pop(0)
if args[:2] == ['-m', 'pip']:
    if os.environ.get('MOCK_PIP_FAIL') == '1':
        sys.exit(42)
    assert '--no-index' in args and '--no-deps' in args
    marker.write_text('installed', encoding='utf-8')
    sys.exit(0)
if marker.is_file():
    # Real pip unpacks package data. The MAPQ models also use normal filesystem paths.
    wheel_info = Path(wheel).stat()
    installed = Path(prefix)/f'.test-site-{wheel_info.st_size}-{wheel_info.st_mtime_ns}'
    if not installed.is_dir():
        with tempfile.TemporaryDirectory(dir=prefix) as staging:
            unpacked = Path(staging)/'site'
            with zipfile.ZipFile(wheel) as archive:
                archive.extractall(unpacked)
            try: unpacked.rename(installed)
            except OSError:
                if not installed.is_dir(): raise
    sys.path.insert(0, str(installed))
else:
    # A test Python may itself have the real analyzer installed. A missing mock
    # installation must not silently import that unrelated host installation.
    class MissingMockPackage:
        def find_spec(self, fullname, path=None, target=None):
            if fullname.split('.')[0] in ('fastqc_analyzer', 'ngsme_history'):
                raise ModuleNotFoundError('Analyzer is not installed in this test environment')
            return None
    sys.meta_path.insert(0, MissingMockPackage())
if args[0] == '-c':
    source = args[1]
    sys.argv = ['-c', *args[2:]]
    exec(compile(source, '<test interpreter>', 'exec'), {'__name__': '__main__'})
elif args[0] == '-m':
    module = args[1]
    sys.argv = [module, *args[2:]]
    runpy.run_module(module, run_name='__main__', alter_sys=True)
elif args[0] == '-':
    sys.argv = args
    exec(compile(sys.stdin.read(), '<stdin>', 'exec'), {'__name__': '__main__'})
else:
    raise RuntimeError(args)
