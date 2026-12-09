"""Explicit file/pair selection, with non-binding filename pair suggestions."""
import argparse
import json
from pathlib import Path
import re
import sys

from .io import atomic, encoded, read_json
from .validation import HistoryError, require


def read_names(roles, base=None):
    """Display original read filenames, retaining subdirectories below FastQ."""
    names = []
    for role in ('SE', 'R1', 'R2'):
        if role in roles:
            path = Path(roles[role])
            name = path.name
            if base is not None:
                try:
                    name = str(path.relative_to(base))
                except ValueError:
                    pass
            names.append(f'{role} {name}')
    return '  '.join(names)


def mapping_roles(settings):
    if settings.get('r2'):
        return {'R1': settings['r1'], 'R2': settings['r2']}
    return {'SE': settings['r1']}


def stem(path):
    return re.sub(r'(?i)\.(?:fastq|fq|fas)(?:\.gz)?$','',Path(path).name)


def suggest(paths):
    groups={};unmatched=[]
    for index,path in enumerate(paths,1):
        name=stem(path)
        matches=list(re.finditer(r'(?i)([._-])R([12])(?=[._-]|$)',name))
        if not matches:matches=list(re.finditer(r'([._-])([12])$',name))
        if len(matches)!=1:unmatched.append(index);continue
        m=matches[0];role=int(m[2]);key=(str(Path(path).parent),name[:m.start()]+name[m.end():])
        groups.setdefault(key,{1:[],2:[]})[role].append(index)
    pairs=[]
    for (_,name),roles in sorted(groups.items()):
        if len(roles[1])==len(roles[2])==1:
            pairs.append({'r1_index':roles[1][0],'r2_index':roles[2][0],'label':name or 'sample'})
        else:unmatched.extend(roles[1]+roles[2])
    return {'files':paths,'pairs':pairs,'unmatched_indices':sorted(unmatched)}


def indices(answer,maximum):
    if answer.strip().lower()=='a':return list(range(1,maximum+1))
    result=[]
    for token in answer.replace(',',' ').split():
        require(re.fullmatch(r'[1-9][0-9]*(?:-[1-9][0-9]*)?',token),'Введите номера, диапазоны или a')
        ends=list(map(int,token.split('-')));start=ends[0];end=ends[-1]
        require(1<=start<=end<=maximum,'Номер вне списка')
        result.extend(range(start,end+1))
    require(result and len(result)==len(set(result)),'Пустой выбор или повторные номера')
    return result


def select(catalog,mode,answer,manual=False):
    files=catalog['files'];jobs=[]
    if mode=='se':
        for i in indices(answer,len(files)):jobs.append({'r1':files[i-1],'label':stem(files[i-1])})
    elif manual:
        for token in answer.replace(',',' ').split():
            require(re.fullmatch(r'[1-9][0-9]*:[1-9][0-9]*',token),'Пары задаются как 1:2 3:4 (R1:R2)')
            a,b=map(int,token.split(':'));require(1<=a<=len(files) and 1<=b<=len(files),'Номер вне списка')
            jobs.append({'r1':files[a-1],'r2':files[b-1],'label':stem(files[a-1])})
    else:
        for i in indices(answer,len(catalog['pairs'])):
            pair=catalog['pairs'][i-1]
            jobs.append({'r1':files[pair['r1_index']-1],'r2':files[pair['r2_index']-1],'label':pair['label']})
    require(jobs,'Не выбраны файлы или пары')
    selected=[str(Path(j[k]).resolve()) for j in jobs for k in ('r1','r2') if k in j]
    require(len(selected)==len(set(selected)),'Один файл нельзя включить дважды или назначить обеим сторонам пары')
    names=set()
    for i,job in enumerate(jobs,1):
        name=job['label'] or f'sample{i}'
        job['label']=name if name not in names else f'{name}__{i}'
        names.add(job['label'])
    return {'jobs':jobs}


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='action',required=True)
    c=sub.add_parser('catalog');c.add_argument('--output',required=True);c.add_argument('files',nargs='+')
    s=sub.add_parser('select');s.add_argument('--catalog',required=True);s.add_argument('--mode',choices=['se','pe'],required=True)
    s.add_argument('--answer',required=True);s.add_argument('--manual',action='store_true');s.add_argument('--output',required=True)
    a=p.parse_args(argv)
    try:
        result=suggest(a.files) if a.action=='catalog' else select(read_json(a.catalog),a.mode,a.answer,a.manual)
        atomic(a.output,encoded(result,True));return 0
    except (HistoryError,OSError,ValueError) as e:print(str(e),file=sys.stderr);return 2


if __name__=='__main__':sys.exit(main())
