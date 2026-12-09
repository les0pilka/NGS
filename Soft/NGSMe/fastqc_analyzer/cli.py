"""Stable process contract: result on stdout, diagnostics on stderr, codes 0/2/3/4."""
from __future__ import annotations

import argparse
import logging
try:
    from ngsme_history.validation import HistoryError
except ModuleNotFoundError:
    # Legacy JSON mode can still be copied as the analyzer package alone.
    class HistoryError(Exception):
        pass
import sys
from pathlib import Path

from . import __version__, __build__
from .config import load_config, read_json, validate_metadata
from .engine import analyze_reports
from .errors import AnalyzerError, ArgumentError
from .reporting import atomic_write, json_text, text_report
from .variants import make_variant_plan, export_variant

LOG = logging.getLogger("fastqc_analyzer")


def build_parser():
    parser = argparse.ArgumentParser(prog="fastqc-analyzer", description="Интерпретация отчётов FastQC без чтения FASTQ и без сети")
    parser.add_argument("--version", action="version", version=f"FastQC Analyzer {__version__} ({__build__})")
    commands = parser.add_subparsers(dest="command", required=True)
    quality = commands.add_parser('quality', help='Собрать метрики FastQC, Qualimap, Picard, BQSR и MultiQC')
    for name in ('fastqc','qualimap','markduplicates','bqsr','multiqc'):
        quality.add_argument('--'+name, action='append', type=Path, default=[], metavar='REPORT')
    quality.add_argument('--output', type=Path)
    quality.add_argument('--format', choices=('text','json'), default='text')
    analyze = commands.add_parser("analyze", help="Проанализировать SE или явно заданную пару отчётов")
    analyze.add_argument("--r1", required=True, type=Path, help="ZIP, директория или fastqc_data.txt для R1/SE")
    analyze.add_argument("--r2", type=Path, help="ZIP, директория или fastqc_data.txt для R2")
    analyze.add_argument("--mode", choices=("se", "pe"), help="По умолчанию pe с --r2, иначе se; учитывается metadata.mode")
    analyze.add_argument("--sample-id", help="Идентификатор образца; по умолчанию metadata.sample_id или sample")
    analyze.add_argument("--metadata", type=Path, help="JSON с контекстом эксперимента")
    analyze.add_argument("--config", type=Path, help="JSON с переопределением порогов правил")
    analyze.add_argument("--output", type=Path, help="Атомарно сохранить полный JSON, независимо от stdout")
    analyze.add_argument("--format", choices=("json", "text"), default="text", help="Формат stdout (по умолчанию text)")
    analyze.add_argument('--dataset-id')
    analyze.add_argument('--text-output', type=Path)
    analyze.add_argument('--summary-output', type=Path)
    analyze.add_argument('--attempt-id', help='ID текущей попытки, заданный оркестратором')
    analyze.add_argument('--figures-dir', type=Path)
    analyze.add_argument('--detail', choices=('summary', 'full'), default='full')
    analyze.add_argument('--color', choices=('auto', 'always', 'never'), default='auto')
    analyze.add_argument('--education', choices=('off', 'suggest'), default='suggest')
    analyze.add_argument('--legacy-json', action='store_true', help='Переходный формат 0.4.3; без нового контракта истории')
    analyze.add_argument('--project-root', type=Path, help='Необязательная база переносимых ссылок на артефакты')
    analyze.add_argument('--artifact-ids', type=Path, help='JSON {SE/R1/R2: artifact_id}, передаётся оркестратором')
    analyze.add_argument("--variants", type=int, help="Число экспериментальных вариантов триммирования (1–21)")
    from .variants import TRIMMERS
    analyze.add_argument("--trimmer", choices=TRIMMERS, default="fastp", help="Программа для плана вариантов")
    analyze.add_argument('--execution-tool', choices=TRIMMERS, default='trimmomatic', help='Инструмент основного плана; версия должна быть подтверждена в metadata')
    export = commands.add_parser("export-variant", help="Сохранить настройки одного варианта и подтверждённые адаптеры")
    export.add_argument("--analysis", type=Path, required=True)
    export.add_argument("--index", type=int, required=True, help="Номер варианта, начиная с 1")
    export.add_argument("--output", type=Path, required=True)
    render = commands.add_parser('render', help='Показать сохранённый JSON без повторного анализа')
    render.add_argument('--input', type=Path, required=True)
    render.add_argument('--detail', choices=('summary', 'full'), default='summary')
    render.add_argument('--color', choices=('auto', 'always', 'never'), default='auto')
    render.add_argument('--pager', action='store_true', help='Навигация по страницам конечного терминала')
    render.add_argument('--window', action='store_true', help='Просмотр внутри открытой рамки NGSMe')
    count = commands.add_parser('count', help='Отдельный точный подсчёт FASTQ для сравнения')
    count.add_argument('--dataset', required=True, type=Path)
    count.add_argument('--output', required=True, type=Path)
    compare = commands.add_parser('compare', help='Сравнить два сохранённых анализа и статистику наборов')
    for name in ('before','after','output'):
        compare.add_argument('--'+name, type=Path, required=True)
    for name in ('before-id','after-id'):
        compare.add_argument('--'+name, required=True)
    for name in ('before-stats','after-stats','project','figures-dir'):
        compare.add_argument('--'+name, type=Path)
    compare.add_argument('--processing-step')
    compare.add_argument('--format', choices=('json','text'), default='text')
    return parser


def main(argv=None):
    logging.basicConfig(stream=sys.stderr, level=logging.WARNING, format="%(levelname)s: %(message)s")
    # Portable Russian output, including Windows and redirected streams.
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    args = build_parser().parse_args(argv)
    try:
        if args.command == 'quality':
            from .quality import interpret, text_report as quality_text
            sources = [(s, p) for s in ('fastqc','qualimap','markduplicates','bqsr','multiqc') for p in getattr(args,s)]
            if not sources or (args.output and args.output.resolve() in {p.resolve() for _,p in sources}):
                raise ArgumentError('Нужен входной отчёт и отдельный путь результата')
            result = interpret(sources)
            if args.output:
                atomic_write(args.output, json_text(result))
            sys.stdout.write(json_text(result) if args.format=='json' else quality_text(result))
            return 0
        if args.command == 'count':
            from .statistics import count_dataset
            result = count_dataset(args.dataset)
            if args.output.resolve() in {args.dataset.resolve(), *(Path(f['path']) for f in result['files'].values())}:
                raise ArgumentError('Выход совпадает со входом')
            atomic_write(args.output, json_text(result)); return 0
        if args.command == 'compare':
            from .comparison import compare, save_comparison
            inputs = {p.resolve() for p in (args.before,args.after,args.before_stats,args.after_stats) if p}
            if args.figures_dir and any(args.figures_dir.resolve()==p or args.figures_dir.resolve() in p.parents for p in inputs | {args.output.resolve()}):
                raise ArgumentError('Графики должны сохраняться отдельно от входов и JSON')
            if any(p in inputs for p in (args.output.resolve(),args.output.with_suffix('.txt').resolve(),args.output.with_suffix('.summary.txt').resolve())):
                raise ArgumentError('Сравнение не должно перезаписывать входные файлы')
            result = compare(args.before,args.after,args.before_id,args.after_id,before_stats=args.before_stats,after_stats=args.after_stats,
                             project=args.project,processing_step=args.processing_step,figures_dir=args.figures_dir)
            save_comparison(result,args.output)
            from .rendering import render
            sys.stdout.write(json_text(result) if args.format=='json' else render(result)); return 0
        if args.command == 'render':
            from ngsme_history.validation import validate_result
            from ngsme_history.io import read_json as saved_json
            from .rendering import display
            if not args.input.is_file(): raise ArgumentError('JSON результата отсутствует')
            display(validate_result(saved_json(args.input)), args.detail, args.color, args.pager, args.window)
            return 0
        if args.command == "export-variant":
            sys.stdout.write(json_text(export_variant(args.analysis, args.index, args.output)))
            return 0
        if args.sample_id is not None and not args.sample_id.strip():
            raise ArgumentError("sample-id не может быть пустым")
        rules_path = args.output.with_suffix('.rules.json') if args.output and not args.legacy_json else None
        output_files = [p.resolve() for p in (args.output, rules_path, args.text_output, args.summary_output) if p]
        if len(output_files) != len(set(output_files)):
            raise ArgumentError('JSON, текст и конфигурация должны сохраняться в разных файлах')
        if args.figures_dir and any(args.figures_dir.resolve() == p or args.figures_dir.resolve() in p.parents for p in output_files):
            raise ArgumentError('Графики должны сохраняться в отдельном каталоге от JSON и текста')
        for target in (args.output, rules_path, args.text_output, args.summary_output, args.figures_dir):
            if target is None:
                continue
            destination = target.resolve()
            for original in (args.r1, args.r2, args.metadata, args.config, args.artifact_ids):
                if original is not None:
                    resolved = original.resolve()
                    if (destination == resolved or (original.is_dir() and resolved in destination.parents)
                            or target == args.figures_dir and destination in resolved.parents):
                        raise ArgumentError("Результат не должен перезаписывать входные файлы или каталог отчёта")
        if args.output and args.text_output and args.output.resolve() == args.text_output.resolve():
            raise ArgumentError('JSON и текст должны сохраняться раздельно')
        config = load_config(args.config)
        metadata = validate_metadata(read_json(args.metadata)) if args.metadata else None
        if metadata and metadata.get('adapter_fasta'):
            metadata['adapter_fasta'] = str((args.metadata.resolve().parent / metadata['adapter_fasta']).resolve())
        if metadata and metadata.get('adapter_fasta'):
            fasta_path = Path(metadata['adapter_fasta']).resolve()
            for target in (args.output, rules_path, args.text_output, args.summary_output, args.figures_dir):
                if target and (target.resolve() == fasta_path or target == args.figures_dir and target.resolve() in fasta_path.parents):
                    raise ArgumentError('Результат не должен перезаписывать FASTA адаптеров')
        if args.legacy_json:
            result = analyze_reports(args.r1, args.r2, mode=args.mode, sample_id=args.sample_id, metadata=metadata, config=config)
            if args.variants is not None:
                result['variant_plan'] = make_variant_plan(result, args.variants, args.trimmer)
                result['schema_version'] = '1.1.0'
        else:
            from .explain import analyze
            result = analyze(args.r1, args.r2, mode=args.mode, sample_id=args.sample_id, metadata=metadata, config=config,
                             dataset_id=args.dataset_id, education=args.education, variants=args.variants, trimmer=args.trimmer,
                             figures_dir=args.figures_dir, project_root=args.project_root,
                             artifact_ids=read_json(args.artifact_ids) if args.artifact_ids else None, execution_tool=args.execution_tool)
        if args.attempt_id and not args.legacy_json:
            result['extensions']['ngsme.attempt_id'] = args.attempt_id
        rendered = json_text(result)
        if args.output and result.get('result_type') == 'fastqc.analysis':
            from .explain import descriptor
            import json
            rules_path = args.output.with_suffix('.rules.json')
            atomic_write(rules_path, json.dumps(result['provenance']['resolved_config'], sort_keys=True))
            item = descriptor(rules_path, 'rules.config', args.project_root)
            result['provenance']['config_artifact_id'] = item['artifact_id']
            result['provenance']['config_sha256'] = item['sha256']
            result['extensions']['ngsme.artifacts'].append(item)
            rendered = json_text(result)
        if args.output:
            atomic_write(args.output, rendered)
        if args.text_output:
            atomic_write(args.text_output, text_report(result, 'full', 'never'))
        if args.summary_output:
            atomic_write(args.summary_output, text_report(result, 'summary', 'never'))
        sys.stdout.write(rendered if args.format == "json" else text_report(result, args.detail, args.color, sys.stdout.isatty()))
        return 0
    except AnalyzerError as error:
        LOG.error("%s", error)
        return error.exit_code
    except FileNotFoundError as error:
        LOG.error('%s', error)
        return 2
    except (OSError, UnicodeError) as error:
        LOG.error('%s', error)
        return 3
    except HistoryError as error:
        LOG.error('%s', error)
        return 3
    except Exception:
        LOG.exception("Внутренняя ошибка FastQC Analyzer")
        return 4
