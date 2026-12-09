"""Generate the PDF, editable DOCX and command appendix from one frozen project history."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
from zipfile import ZipFile

from .pdf_data import read_project
from .io import atomic, digest, locked
from .pdf_format import DEFAULT_FORMAT, load_format
from .report_commands import appendix, history_directory
from .validation import HistoryError, require
from .writer import History


def project_format(root, style):
    project_style=Path(root)/'report-format.json'
    return load_format(style if style is not None else (project_style if project_style.exists() else DEFAULT_FORMAT))


def publish(model, theme, pdf, word, commands, pdf_copy, word_copy, content, command_hash, word_hash):
    # Publish the PDF last. Preserve an editable Word document at the same name.
    # The project lock serializes concurrent brief/full generations sharing an appendix.
    history=History(model['project'])
    with locked(history.lock):
        for path in (pdf,word):
            require(not path.is_symlink() and (not path.exists() or path.is_file()) and
                    path not in model['protected'] and path!=theme['path'], 'Путь результата занят: '+str(path))
        require(not commands.is_symlink() and commands!=theme['path'], 'Путь журнала команд занят')
        exists=commands.exists()
        if exists:
            require(commands.is_file() and digest(commands)==command_hash, 'Файл журнала команд с таким именем изменён')
        else:
            require(commands not in model['protected'], 'Путь журнала команд занят материалом проекта')
        word_exists=word.exists()
        if word_exists:
            require(digest(word)==word_hash, 'DOCX по этому пути уже существует и отличается. Выберите новое имя --output: '+str(word))
        identical_pdf=pdf.exists() and digest(pdf)==digest(pdf_copy)
        if pdf.exists() and not identical_pdf:
            # A later event may already have registered this destination, even during
            # rendering or when the caller selects an earlier --through snapshot.
            try: current=history.read()[0]
            except HistoryError: current=history.read(prefix=True)[0]
            for artifact in current.artifacts.values():
                path=history_directory(history.root,artifact['location'])
                require(not path or Path(path).resolve()!=pdf, 'Путь PDF зарегистрирован в истории проекта')
        word_published=False
        try:
            if not exists: atomic(commands,content)
            if not word_exists:
                os.replace(word_copy,word)
                word_published=True
            if not identical_pdf: os.replace(pdf_copy,pdf)
        except OSError:
            if word_published: word.unlink(missing_ok=True)
            if not exists: commands.unlink(missing_ok=True)
            raise


def generate(project, mode='brief', *, style=None, output=None, run_id=None, through=None):
    require(mode in ('brief','full'), 'Режим отчёта: brief или full')
    model=read_project(project,run_id,through)
    root=model['project']
    theme=project_format(root,style)
    snap=model['snapshot']
    if output is None:
        reports=root/'Reports'
        if (root/'Results').is_dir():
            from .io import local_path
            require(not (root/'Results').is_symlink(),'Results должен быть обычным каталогом проекта')
            reports=local_path(root,'Results/'+run_id+'/reports' if run_id and
                               (root/'Results'/run_id/'manifest.json').is_file() else 'Results/Reports')
        require(not reports.is_symlink(), 'Каталог Reports не должен быть символической ссылкой')
        name=f"NGSMe-{mode}-coursework-{snap['last_seq']}-{snap['prefix_sha256'][:10]}"
        output=reports/(name+('-'+run_id if run_id else '')+'.pdf')
    target=Path(output)
    require(not target.is_symlink() and target.suffix.lower()=='.pdf','Выход должен быть обычным PDF-файлом')
    target=target.resolve()
    word=target.with_suffix('.docx')
    require(not word.is_symlink() and all(p not in model['protected'] and p!=theme['path'] for p in (target,word)),
            'Путь документа занят входным материалом')
    target.parent.mkdir(parents=True,exist_ok=True)
    content,command_count=appendix(model)
    command_hash=hashlib.sha256(content).hexdigest()
    commands=target.parent/f"NGSMe-commands-{snap['last_seq']}-{command_hash[:16]}.txt"
    from .pdf_layout import Document
    from .course_docx import save_docx
    with tempfile.TemporaryDirectory(dir=target.parent,prefix='.ngsme-report-') as tmp:
        pdf_copy,word_copy=Path(tmp)/'report.pdf',Path(tmp)/'report.docx'
        pages=Document(model,mode,theme).save(pdf_copy)
        with pdf_copy.open('rb+') as f:
            require(pages>0 and f.read(5)==b'%PDF-', 'Неполный PDF')
            os.fsync(f.fileno())
        save_docx(model,mode,theme,word_copy)
        with word_copy.open('rb+') as f, ZipFile(f) as docx:
            require({'word/document.xml','[Content_Types].xml'}<=set(docx.namelist()) and docx.testzip() is None,
                    'Неполный DOCX')
            os.fsync(f.fileno())
        checksum,word_checksum=digest(pdf_copy),digest(word_copy)
        publish(model,theme,target,word,commands,pdf_copy,word_copy,content,command_hash,word_checksum)
    return dict(output=str(target),mode=mode,pages=pages,pdf_sha256=checksum,snapshot=snap,
                docx_output=str(word),docx_sha256=word_checksum,
                commands_output=str(commands),commands_sha256=command_hash,command_count=command_count,
                format_sha256=theme['sha256'],format_file=str(theme['path']),run_ids=[r['id'] for r in model['runs']],
                warnings=[{'run_id':r['id'],'text':v} for r in model['runs'] for v in r['warnings']])


def main(argv=None):
    p=argparse.ArgumentParser(prog='ngsme-report',description='Курсовой отчёт в PDF и DOCX с отдельным журналом команд.')
    p.add_argument('--project',type=Path,required=True,help='Каталог проекта с project_history.jsonl')
    p.add_argument('--mode',choices=('brief','full'),default='brief',help='Краткий или полный отчёт')
    p.add_argument('--style',type=Path,help='JSON оформления. По умолчанию report-format.json проекта или встроенный формат')
    p.add_argument('--output',type=Path,help='Путь PDF. DOCX и журнал команд сохраняются рядом.')
    p.add_argument('--run-id',help='Ограничить отчёт одним запуском. По умолчанию вся история проекта')
    p.add_argument('--through',type=int,help='Номер последнего события подтверждённого снимка')
    p.add_argument('--check-style',action='store_true',help='Проверить JSON и шрифты до запуска анализа')
    args=p.parse_args(argv)
    try:
        if args.through is not None:
            require(args.through>0,'Номер события должен быть положительным')
        if args.check_style:
            from . import course_docx  # Validate the mandatory Word renderer before a long cycle.
            theme=project_format(args.project,args.style)
            result=dict(format_file=str(theme['path']),format_sha256=theme['sha256'])
        else:
            result=generate(args.project,args.mode,style=args.style,output=args.output,run_id=args.run_id,through=args.through)
        print(json.dumps(result,ensure_ascii=False))
        return 0
    except ImportError as exc:
        print('Для формирования PDF и DOCX установите зависимости отчётов в окружение анализатора. '+str(exc),file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        print('Отчёт не сформирован: '+str(exc),file=sys.stderr)
        return 3
    except Exception as exc:
        print('Ошибка построения PDF: '+str(exc),file=sys.stderr)
        return 4


if __name__=='__main__':
    sys.exit(main())
