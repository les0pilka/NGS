"""Freeze known-sites resources and check their coordinates against the selected FASTA."""
import gzip
from pathlib import Path
import re
import subprocess
import tempfile

from . import calling
from .validation import require


def candidates(project):
    return sorted(p for d in (project/'KnownSites', project/'FASTA'/'KnownSites')
                  if d.is_dir() for p in d.rglob('*') if p.is_file() and p.name.lower().endswith(('.vcf','.vcf.gz')))


def bgzf(path):
    with path.open('rb') as stream:
        head=stream.read(12)
        if len(head)!=12 or head[:3]!=b'\x1f\x8b\x08' or not head[3]&4: return False
        extra=stream.read(int.from_bytes(head[10:12],'little'))
    offset=0
    while offset+4<=len(extra):
        size=int.from_bytes(extra[offset+2:offset+4],'little')
        if offset+4+size>len(extra): return False
        if extra[offset:offset+2]==b'BC' and size==2: return True
        offset+=4+size
    return False


def resources(project, base, cfg, reference, sam):
    mode = cfg.get('bqsr', 'required')
    require(mode in ('required','skip'), 'bqsr: required или skip')
    sources = cfg.get('known_sites')
    require(sources is None or isinstance(sources,list) and all(isinstance(s,str) and s for s in sources),
            'known_sites должен быть списком путей к VCF')
    if mode == 'skip':
        require(not sources,'При bqsr=skip не задавайте known_sites')
        return []
    files = [calling.local_file(s,base) for s in sources] if sources is not None else candidates(project)
    require(files, 'Для BaseRecalibrator укажите known_sites или поместите VCF в KnownSites проекта. Явный пропуск: bqsr=skip.')
    files = [p.resolve(strict=True) for p in files]
    require(len(files)==len(set(files)),'Один VCF known-sites указан дважды')
    reference = Path(reference).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='ngsme-known-sites-') as d:
        alias = Path(d)/'reference.fa'
        alias.symlink_to(reference)
        fai = calling.sidecar(reference,'.fai')
        if fai: Path(str(alias)+'.fai').symlink_to(fai)
        else: subprocess.run([sam,'faidx',alias],check=True)
        sizes = {v[0]:int(v[1]) for v in (s.split('\t') for s in Path(str(alias)+'.fai').read_text().splitlines())}
        for p in files:
            require(p.name.lower().endswith(('.vcf','.vcf.gz')),'Нужен VCF или BGZF VCF: '+p.name)
            opener = gzip.open if p.name.lower().endswith('.gz') else open
            if opener is gzip.open: require(bgzf(p),'Для .vcf.gz требуется BGZF (bgzip): '+p.name)
            with opener(p,'rt',encoding='utf-8') as f:
                require(f.readline().startswith('##fileformat=VCF'), 'Неверный заголовок VCF: '+p.name)
                header = False
                first = None
                for line in f:
                    if line.startswith('##contig=<'):
                        ident = re.search(r'[<,]ID=([^,>]+)',line)
                        length = re.search(r'[,<]length=(\d+)',line,re.I)
                        require(ident and ident[1] in sizes and (not length or int(length[1])==sizes[ident[1]]),
                                'Словарь known-sites несовместим с FASTA: '+line.strip())
                    elif line.startswith('#CHROM\t'): header=True
                    elif not line.startswith('#'):
                        first=line.rstrip().split('\t'); break
                require(header and first and len(first)>=8,'В known-sites нет заголовка или вариантов: '+p.name)
                chrom, pos, _, allele = first[:4]
                require(chrom in sizes and pos.isdecimal() and re.fullmatch('[ACGTNacgtn]+',allele) and
                        1<=int(pos)<=int(pos)+len(allele)-1<=sizes[chrom], 'Некорректная координата known-sites: '+p.name)
                region=f'{chrom}:{pos}-{int(pos)+len(allele)-1}'
                observed=subprocess.check_output([sam,'faidx',alias,region],text=True).splitlines()[1:]
                require(''.join(observed).upper()==allele.upper(), 'REF первой записи known-sites расходится с FASTA: '+region)
    return list(map(str,files))
