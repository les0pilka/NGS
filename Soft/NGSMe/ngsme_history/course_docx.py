"""Editable Word rendering of the common coursework narrative."""
from io import BytesIO
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, RGBColor
from docx.table import Table
from reportlab.pdfbase import pdfmetrics

from .course_layout import coursework
from .word_chart import figure_image


def tag(parent, name, **attrs):
    child=OxmlElement('w:'+name)
    for key,value in attrs.items():
        child.set(qn('w:'+key),str(value))
    parent.append(child)
    return child


STYLES={'title':'Title','section':'Heading 1','subheading':'Heading 2','body':'Normal',
        'note':'NGSMe Note','table_head':'NGSMe Table Header','table_cell':'NGSMe Table Text'}


class WordReport:
    def __init__(self, model, mode, theme):
        self.model,self.mode,self.theme=model,mode,theme
        self.table_number=self.figure_number=0
        self.document=Document()
        props=self.document.core_properties
        props.title='Отчёт по курсовой работе'
        props.author='NGSMe'
        props.last_modified_by='NGSMe'
        props.comments=''
        page=self.document.sections[0]
        width,height=theme['size']
        page.page_width,page.page_height=Pt(width),Pt(height)
        margins=theme['margins']
        for edge,points in margins.items(): setattr(page,edge+'_margin',Pt(points))
        self.width=width-margins['left']-margins['right']
        for role,name in STYLES.items():
            styles=self.document.styles
            style=styles[name] if name in styles else styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
            src=theme['styles'][role]
            face=pdfmetrics.getFont(src.fontName).face
            family=face.familyName
            style.font.name=family.decode() if isinstance(family,bytes) else str(family)
            style.font.size=Pt(src.fontSize)
            style.font.bold=bool(face.flags & 262144) or role in ('title','section','subheading','table_head')
            style.font.color.rgb=RGBColor.from_string('000000' if role=='title' else src.textColor.hexval()[2:])
            pf=style.paragraph_format
            pf.alignment={0:WD_ALIGN_PARAGRAPH.LEFT,1:WD_ALIGN_PARAGRAPH.CENTER,
                          2:WD_ALIGN_PARAGRAPH.RIGHT,4:WD_ALIGN_PARAGRAPH.JUSTIFY}[src.alignment]
            pf.space_before, pf.space_after=Pt(src.spaceBefore), Pt(src.spaceAfter)
            pf.line_spacing=Pt(src.leading)
            pf.keep_with_next=role in ('subheading','section','title')
            pf.widow_control=True
            # Override the Word template's decorative title border and Latin theme fonts.
            for element in style.element.xpath('./w:pPr/w:pBdr'): element.getparent().remove(element)
            fonts=style.element.get_or_add_rPr().rFonts
            for attr in ('asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme'):
                fonts.attrib.pop(qn('w:'+attr),None)
        footer=page.footer.paragraphs[0]
        footer.alignment=WD_ALIGN_PARAGRAPH.RIGHT
        footer.style=STYLES['note']
        footer.add_run('Страница ')
        tag(footer._p,'fldSimple',instr='PAGE')

    @staticmethod
    def para(text,role):
        return str(text),role

    def add(self,text,role='body'):
        return self.document.add_paragraph(str(text),style=STYLES[role])

    def room(self,points):
        # Word repaginates locally; headings and captions keep their first data row with them.
        pass

    def table(self,headers,rows,fractions):
        t=self.document.add_table(rows=0,cols=len(headers))
        t.style='Table Grid'
        t.autofit=False
        widths=[Pt(self.width*f) for f in fractions]
        for col,width in zip(t.columns,widths): col.width=width
        borders=tag(t._tbl.tblPr,'tblBorders')
        for edge in ('top','left','bottom','right','insideH','insideV'):
            tag(borders,edge,val='single',sz=4,color='D9D9D9')
        for i,values in enumerate([headers,*rows]):
            row=t.add_row()
            tr=row._tr.get_or_add_trPr()
            if not i: tag(tr,'tblHeader')
            tag(tr,'cantSplit')
            for cell,width,value in zip(row.cells,widths,values):
                cell.width=width
                cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
                shade=self.theme['page']['table_header_fill'] if not i else self.theme['page']['table_row_fill'] if i%2==0 else '#FFFFFF'
                tag(cell._tc.get_or_add_tcPr(),'shd',fill=shade.lstrip('#'))
                lines=value if isinstance(value,list) else [(str(value),'table_cell' if i else 'table_head')]
                for j,(text,role) in enumerate(lines):
                    par=cell.add_paragraph() if j else cell.paragraphs[0]
                    par.style=STYLES[role]
                    par.add_run(text)
                    par.paragraph_format.keep_with_next=(not i or j+1<len(lines))

    def figure(self,title,kind,data,caption):
        self.add(title,'subheading')
        par=self.document.add_paragraph()
        par.paragraph_format.keep_with_next=True
        par.paragraph_format.line_spacing=1.0
        par.add_run().add_picture(figure_image(self.width,kind,data,self.theme),width=Pt(self.width))
        self.add(caption,'note')


def keep_brief_conclusions(document, first_paragraph):
    """Keep the final discussion together when the whole block fits on a normal page."""
    paragraphs=document.paragraphs[first_paragraph:]
    idx=next((i for i in reversed(range(len(paragraphs))) if paragraphs[i].style.name=='Heading 1'
              and paragraphs[i].text=='Выводы'),None)
    if idx is None: return
    conclusions=paragraphs[idx:]
    if len(conclusions)>10 or sum(len(p.text) for p in conclusions)>1500: return
    start=idx
    if idx>=2 and paragraphs[idx-2].text=='Источники результатов':
        start-=2
    for p in paragraphs[start:-1]:
        p.paragraph_format.keep_with_next=True
        p.paragraph_format.keep_together=True
    paragraphs[-1].paragraph_format.keep_together=True
    paragraphs[-1].paragraph_format.keep_with_next=False
    # Attach a small final-files table, keeping the outputs and their interpretation together.
    prev=paragraphs[start]._p.getprevious()
    if prev is not None and prev.tag==qn('w:tbl') and start and paragraphs[start-1].text.endswith('Итоговые файлы'):
        t=Table(prev,document)
        if len(t.rows)<=4:
            for row in t.rows:
                for cell in row.cells:
                    for p in cell.paragraphs: p.paragraph_format.keep_with_next=True


def save_docx(model,mode,theme,path):
    report=WordReport(model,mode,theme)
    for i,run in enumerate(model['runs']):
        if i: report.document.add_page_break()
        first=len(report.document.paragraphs)
        coursework(report,run)
        if mode=='brief': keep_brief_conclusions(report.document,first)
    if not model['runs']:
        report.add('Отчёт по курсовой работе','title')
        report.add('В выбранном снимке истории ещё нет запусков обработки.')
    # Stable bytes let repeated exports identify an unedited document.
    buf=BytesIO()
    report.document.save(buf)
    with ZipFile(buf) as original, ZipFile(path,'w',compression=ZIP_DEFLATED) as output:
        for name in sorted(original.namelist()):
            info=ZipInfo(name)
            info.compress_type=ZIP_DEFLATED
            output.writestr(info,original.read(name))
