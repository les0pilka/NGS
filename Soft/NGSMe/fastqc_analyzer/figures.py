"""Dependency-free SVGs, retaining observed bin spans and original table values."""
from html import escape
from pathlib import Path

from .reporting import atomic_write

PALETTE = ('#1565c0', '#c62828', '#2e7d32', '#7b1fa2', '#ef6c00', '#00838f')


def series(key, rows):
    """Return (label, [x_start,x_end,y], units). No invented within-bin values."""
    traces = {}
    xunit, yunit = 'read position (1-based inclusive)', '% position calls'
    if key == 'quality':
        fields = ('mean', 'median', 'q1', 'q3', 'p10', 'p90')
        yunit = 'Phred'
        for field in fields:
            traces[field] = [(r['start'], r['end'], r[field]) for r in rows if r.get(field) is not None]
    elif key == 'adapter':
        for field in rows[0]['values']:
            traces[field] = [(r['start'], r['end'], r['values'][field]) for r in rows]
        yunit = '% reads (cumulative, separate traces)'
    elif key in ('n_content', 'base_content'):
        for field in ('percent',) if key == 'n_content' else ('A', 'T', 'G', 'C'):
            traces[field] = [(r['start'], r['end'], r[field]) for r in rows]
    elif key in ('length', 'gc', 'sequence_quality'):
        fields = {'length': ('start', 'end', 'length bin (nt)'), 'gc': ('gc_percent', 'gc_percent', 'read GC (%)'),
                  'sequence_quality': ('quality', 'quality', 'mean read quality (Phred)')}
        start, end, xunit = fields[key]
        traces['count'] = [(r[start], r[end], r['count']) for r in rows]
        yunit = 'reads'
    elif key == 'tile':
        for r in rows:
            traces.setdefault('tile ' + r['tile'], []).append((r['start'], r['end'], r['deviation_q']))
        yunit = 'Phred difference from position mean'
    return traces, xunit, yunit


def svg_plot(title, traces, xunit, yunit):
    points = [p for values in traces.values() for p in values]
    if not points:
        return None
    left, top, width, height = 90, 60, 760, 350
    xmin, xmax = min(p[0] for p in points), max(p[1] for p in points)
    ymin, ymax = min(0, min(p[2] for p in points)), max(p[2] for p in points)
    def x(v): return left + (v - xmin) / max(1, xmax - xmin) * width
    def y(v): return top + height - (v - ymin) / max(1, ymax - ymin) * height
    legend_count = len(traces)
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="940" height="{490 + legend_count * 17}" viewBox="0 0 940 {490 + legend_count * 17}">',
           '<rect width="100%" height="100%" fill="white"/>', '<g font-family="sans-serif" font-size="12" fill="#222">',
           f'<text x="20" y="25">{escape(title)}</text>',
           f'<path d="M{left} {top} V{top+height} H{left+width}" fill="none" stroke="#222"/>']
    for i in range(6):
        xx, yy = xmin + (xmax - xmin) * i / 5, ymin + (ymax - ymin) * i / 5
        svg += [f'<text x="{x(xx):.2f}" y="435" text-anchor="middle">{xx:.3g}</text>',
                f'<text x="80" y="{y(yy):.2f}" text-anchor="end">{yy:.3g}</text>']
    svg += [f'<text x="470" y="460" text-anchor="middle">{escape(xunit)}</text>',
            f'<text x="20" y="45">{escape(yunit)}</text>']
    for i, (label, values) in enumerate(traces.items()):
        color = PALETTE[i % len(PALETTE)]
        # Disconnected horizontal segments retain bin intervals; no interpolation.
        for start, end, value in values:
            svg.append(f'<path d="M{x(start):.3f} {y(value):.3f} H{x(end):.3f}" stroke="{color}" stroke-width="2"/>')
            if start == end:
                svg.append(f'<circle cx="{x(start):.3f}" cy="{y(value):.3f}" r="2" fill="{color}"/>')
        svg.append(f'<text x="90" y="{485+i*17}" fill="{color}">{escape(label)}</text>')
    return '\n'.join(svg + ['</g></svg>'])


def table_svg(title, raw):
    rows = [raw['columns']] + raw['rows']
    if not rows:
        return None
    # Tables can be large; preserve values, declare first 100-row display limit.
    rows = rows[:101]
    width = max(940, max(sum(len(str(v)) for v in row) for row in rows) * 8 + 60)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{80+len(rows)*22}">',
           '<rect width="100%" height="100%" fill="white"/>', '<g font-family="monospace" font-size="12">',
           f'<text x="20" y="25">{escape(title)} (table; first 100 rows)</text>']
    for i, row in enumerate(rows):
        out.append(f'<text x="20" y="{55+i*22}">{escape(" | ".join(map(str, row)))}</text>')
    return '\n'.join(out + ['</g></svg>'])


def create_figures(result, directory, project_root=None):
    from .explain import descriptor, stable
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    by_id = {f['finding_id']: f for f in result['findings']}
    tables = result['extensions']['ngsme.normalized_tables']
    for module in result['module_assessments']:
        key, side = module['module_key'], module['read']
        if key == 'basic':
            continue
        figure_id = stable('figure', side, key, result['provenance']['config_sha256'])
        main_finding = by_id.get(next(iter(module['finding_ids']), None))
        evidence = main_finding['evidence'] if main_finding else []
        fig = {'figure_id': figure_id, 'artifact_id': None, 'status': 'missing', 'module_key': key, 'read': side,
               'title': side + ' — ' + module['name'], 'caption': module['summary'], 'alt_text': module['summary'],
               'axes': {'x': None, 'y': None}, 'origin': 'planned', 'evidence': evidence,
               'finding_ids': module['finding_ids'], 'limitations': []}
        svg = None
        if module['availability'] == 'present':
            data = tables[side][key]
            if key in ('duplication', 'kmer', 'overrepresented'):
                raw = result['extensions']['ngsme.raw_modules'][side][module['name']]
                svg = table_svg(fig['title'], raw)
                fig['limitations'].append('Табличная иллюстрация: первые 100 экспортированных строк; полный набор в JSON.')
            elif data:
                traces, xunit, yunit = series(key, data)
                svg = svg_plot(fig['title'], traces, xunit, yunit)
                fig['axes'] = {'x': xunit, 'y': yunit}
                fig['caption'] += f' Оси: {xunit}; {yunit}. Горизонтальные отрезки сохраняют границы бинов.'
                fig['limitations'].append('Перерисовка таблиц NGSMe; не оригинальное изображение FastQC. Значения внутри бина не восстановлены.')
        if svg:
            path = directory / (side + '-' + key + '.svg')
            atomic_write(path, svg)
            item = descriptor(path, 'figure', project_root, stable(figure_id, svg))
            result['extensions']['ngsme.artifacts'].append(item)
            fig.update(artifact_id=item['artifact_id'], status='available', origin='redrawn')
        else:
            fig['limitations'].append('Нет поддержанной числовой таблицы для построения изображения.')
        result['figures'].append(fig)
        module['figure_ids'].append(figure_id)
