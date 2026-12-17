"""Native MultiQC custom tables for NGSMe's verified alignment and variant reports."""
from . import mapme_adapter
from .validation import require


def variant_table(report):
    """Classify verified VCF records, including valid outputs with zero records."""
    require(report.get('status') == 'succeeded' and report.get('results'), 'Нет проверенных результатов коллинга')
    labels = {'records':'Всего записей', 'snv':'SNV', 'insertion':'Вставки', 'deletion':'Делеции',
              'multiallelic':'Мультиаллельные', 'substitution':'Многонуклеотидные замены',
              'complex':'Сложные', 'reference':'Референсные', 'symbolic':'Символьные', 'uncertain':'Неоднозначные'}
    data = {}
    for name, result in sorted(report['results'].items()):
        counts = result['variant_classes']
        require(set(counts) <= labels.keys() - {'records'} and all(type(n) is int and n >= 0 for n in counts.values())
                and type(result['records']) is int and sum(counts.values()) == result['records'],
                f'Некорректные счётчики VCF для MultiQC: {name}')
        data[name] = {'records':result['records'], **counts}
    used = [key for key in labels if any(key in row for row in data.values())]
    return dict(id='ngsme_variants', section_name='Коллинг вариантов', plot_type='table',
                description='Число записей в каждом проверенном VCF, независимо от генотипа и FILTER. '
                            'Каждая запись относится к одному классу по REF/ALT.',
                pconfig={'id':'ngsme_variants','title':'Коллинг вариантов: записи VCF','col1_header':'VCF'},
                headers={k:{'title':labels[k], 'format':'{:,.0f}'} for k in used},
                data={name:{k:row.get(k,0) for k in used} for name,row in data.items()})


def mapme_table(reports):
    """One row per pair of FASTQ files, with native counters independent of BAM retention."""
    rows = {}
    for r1,r2,work in reports:
        native = mapme_adapter.read_summary(work)
        row = {key:native[key] for key in ('version','mapq_policy','pairs_read','mapped_reads',
                                           'mapped_mapq0','mapped_ge20','mapped_ge30')}
        row['r2'] = r2.as_posix()
        if native.get('model_id'):
            row['model_id'] = native['model_id']
        if native.get('reference_sha256'):
            row['reference_sha256'] = native['reference_sha256']
        if native.get('accelerator'):
            row['accelerator'] = native['accelerator']
        if type(native.get('gpu_used')) is bool:
            row['gpu_used'] = 'Да' if native['gpu_used'] else 'Нет'
        rows[r1.as_posix()] = row
    return dict(id='ngsme_mapme',section_name='MapMe',plot_type='table',
                description='Каждая строка описывает одну пару файлов R1/R2. Столбцы картирования считают отдельные '
                            'концы прочтений. Пороги MAPQ применены к каждому картированному концу. '
                            'В режиме calibrated качество размещения рассчитывает модель, в режиме zero все MAPQ равны 0.',
                pconfig={'id':'ngsme_mapme','title':'MapMe: результаты картирования','col1_header':'R1'},
                headers={'r2':{'title':'R2'}, 'version':{'title':'Версия MapMe'}, 'mapq_policy':{'title':'Режим MAPQ'},
                         'model_id':{'title':'Модель MAPQ'}, 'reference_sha256':{'title':'SHA-256 референса модели'},
                         'pairs_read':{'title':'Прочитано пар','format':'{:,.0f}'},
                         'mapped_reads':{'title':'Картировано концов','format':'{:,.0f}'},
                         'mapped_mapq0':{'title':'Из них с MAPQ 0','format':'{:,.0f}'},
                         'mapped_ge20':{'title':'Из них с MAPQ ≥ 20','format':'{:,.0f}'},
                         'mapped_ge30':{'title':'Из них с MAPQ ≥ 30','format':'{:,.0f}'},
                         'accelerator':{'title':'Режим ускорения'}, 'gpu_used':{'title':'Задания на GPU'}},
                data=rows)
