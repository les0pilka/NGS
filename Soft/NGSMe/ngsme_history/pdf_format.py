"""Load a complete, versioned JSON stylesheet and register its Unicode fonts."""
import hashlib
import math
from pathlib import Path
import re

from .validation import loads, require

DEFAULT_FORMAT = Path(__file__).with_name('report_format.json')
ROLES = ('title', 'section', 'subheading', 'body', 'note', 'table_head', 'table_cell',
         'chart_label', 'running_head', 'footer')


def keys(obj, names, optional=False):
    require(isinstance(obj, dict) and (set(obj) <= set(names) if optional else set(obj) == set(names)),
            'Неверные поля формата отчёта. Допустимые поля: ' + ', '.join(sorted(names)))


def number(x, low, high):
    require(type(x) in (int, float) and math.isfinite(x) and low <= x <= high,
            f'Число в формате отчёта должно быть в диапазоне {low}–{high}')


def color(x):
    require(isinstance(x, str) and re.fullmatch(r'#[a-fA-F0-9]{6}', x), 'Нужен цвет вида #RRGGBB')


def load_format(path):
    from reportlab.lib.colors import HexColor
    from reportlab.lib.enums import TA_CENTER, TA_LEFT, TA_RIGHT, TA_JUSTIFY
    from reportlab.lib.pagesizes import A4, LETTER
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont

    path = Path(path).resolve()
    with path.open('rb') as f:
        raw = f.read(256 * 1024 + 1)
    require(len(raw) <= 256 * 1024, 'Слишком большой файл оформления')
    cfg = loads(raw)
    keys(cfg, ('schema_version', 'page', 'text', 'charts'))
    require(cfg['schema_version'] == '1.0', 'Неизвестная версия формата отчёта')
    page, text, charts = cfg['page'], cfg['text'], cfg['charts']
    keys(page, ('size','margin_mm','rule_color','table_header_fill','table_row_fill'))
    sizes = {'A4': A4, 'Letter': LETTER}
    require(page['size'] in sizes, 'Размер страницы: A4 или Letter')
    keys(page['margin_mm'], ('left','right','top','bottom'))
    for v in page['margin_mm'].values():
        number(v, 15, 32)
    for name in ('rule_color','table_header_fill','table_row_fill'):
        color(page[name])
    keys(text, ('fonts','defaults','styles'))
    require(isinstance(text['fonts'], dict) and 0 < len(text['fonts']) <= 12, 'Нужен набор шрифтов')
    fonts = {}
    for key, source in text['fonts'].items():
        require(isinstance(source,str) and source, 'Нужен путь к файлу TTF')
        if source.startswith('bundled:'):
            name = source.split(':', 1)[1]
            require(name in ('DejaVuSans.ttf','DejaVuSans-Bold.ttf'), 'Неизвестный встроенный шрифт')
            font = DEFAULT_FORMAT.parent/'fonts'/name
        else:
            font = (path.parent / source).resolve()
        require(font.suffix.lower() == '.ttf' and font.is_file() and font.stat().st_size <= 32*1024*1024,
                'Шрифт TTF недоступен: ' + str(font))
        face = 'NGSMe-' + hashlib.sha256(font.read_bytes()).hexdigest()
        if face not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont(face, str(font)))
        fonts[key] = face
    attrs = ('font','size_pt','leading_pt','color','align','space_before_pt','space_after_pt')
    keys(text['defaults'], attrs)
    # Version 1.0 stylesheets predate the separate terminal-command style.
    require(isinstance(text['styles'],dict),'Стили текста должны быть объектом JSON')
    text['styles'].setdefault('command',dict(text['styles'].get('note',{})))
    keys(text['styles'], (*ROLES,'command'))
    align = {'left':TA_LEFT,'right':TA_RIGHT,'center':TA_CENTER,'justify':TA_JUSTIFY}
    styles = {}
    for role in (*ROLES,'command'):
        override = text['styles'][role]
        keys(override, attrs, optional=True)
        s = {**text['defaults'], **override}
        require(s['font'] in fonts and s['align'] in align, 'Неизвестный шрифт или выравнивание для ' + role)
        number(s['size_pt'], 6, 12 if role in ('chart_label','running_head','footer') else 34)
        number(s['leading_pt'], s['size_pt'], 48)
        number(s['space_before_pt'], 0, 30)
        number(s['space_after_pt'], 0, 30)
        color(s['color'])
        styles[role] = ParagraphStyle(role,fontName=fonts[s['font']],fontSize=s['size_pt'],leading=s['leading_pt'],
                                     textColor=HexColor(s['color']),alignment=align[s['align']],
                                     spaceBefore=s['space_before_pt'],spaceAfter=s['space_after_pt'],
                                     splitLongWords=True,keepWithNext=role=='title')
    keys(charts, ('quality','retention','grid','background'))
    color(charts['background'])
    keys(charts['grid'], ('visible','color','width_pt'))
    require(type(charts['grid']['visible']) is bool, 'grid.visible должен быть true или false')
    color(charts['grid']['color'])
    number(charts['grid']['width_pt'], 0.1, 3)
    for name, types, width in [('quality',('line','points','step'),'line_width_pt'),
                               ('retention',('bars','dots'),'bar_width_pt')]:
        obj = charts[name]
        keys(obj, ('type','height_mm','colors',width,'point_radius_pt'))
        require(obj['type'] in types, f'Допустимые виды графика {name}: ' + ', '.join(types))
        number(obj['height_mm'], 25 if name == 'retention' else 40, 78)
        number(obj[width], 0.25, 12)
        number(obj['point_radius_pt'], 0.5, 5)
        require(isinstance(obj['colors'],list) and 2 <= len(obj['colors']) <= 12, 'Нужны 2–12 цветов рядов')
        for item in obj['colors']:
            color(item)
    return dict(page=page, size=sizes[page['size']], margins={k:v*mm for k,v in page['margin_mm'].items()},
                styles=styles,charts=charts,sha256=hashlib.sha256(raw).hexdigest(),path=path)
