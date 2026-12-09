"""Russian report layouts; both views consume the same journal-derived model."""
from datetime import datetime, timezone
from html import escape

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Frame, KeepTogether, PageBreak, PageTemplate,
                                Paragraph, Table, TableStyle)

from .pdf_charts import HistoryChart

STATUS = {'recorded':'Зарегистрировано','succeeded':'Завершён', 'failed':'Ошибка', 'cancelled':'Отменён', 'running':'Незавершён',
          'partial':'Частично', 'skipped':'Пропущен', 'blocked':'Заблокирован'}
TOOLS = {'hisat-3n':'HISAT-3N','hisat2':'HISAT2','cutadapt':'Cutadapt','freebayes':'FreeBayes','samtools':'SAMtools','fastqc':'FastQC'}
TOOLS.update(qualimap='Qualimap',picard='Picard MarkDuplicates',gatk4='GATK',multiqc='MultiQC')


def localized(n):
    return STATUS.get(n, n)


def stamp(s):
    return datetime.fromisoformat(s.replace('Z','+00:00')).astimezone(timezone.utc).strftime('%Y-%m-%d %H:%M:%S') if s else '—'




class Document:
    def __init__(self, model, mode, theme):
        self.model,self.theme,self.mode = model,theme,mode
        self.story = []
        self.figure_number = 0
        self.table_number = 0
        m=theme['margins']
        self.width=theme['size'][0]-m['left']-m['right']
        self.mode_label='Краткий отчёт' if mode=='brief' else 'Полный отчёт'

    def para(self, value, role='body'):
        return Paragraph(escape(str(value)).replace('\n','<br/>'),self.theme['styles'][role])

    def add(self, text, role='body'):
        if role in ('section','subheading'):
            self.story.append(CondPageBreak(self.theme['styles'][role].leading+3*self.theme['styles']['table_cell'].leading+16))
        self.story.append(self.para(text,role))

    def table(self, headers, rows, fractions):
        if not rows: return
        data=[[self.para(s,'table_head') for s in headers]]
        data.extend([s if isinstance(s,list) else self.para(s,'table_cell') for s in row] for row in rows)
        theme=self.theme['page']
        widths=[self.width*f for f in fractions]
        frame_height=self.theme['size'][1]-sum(self.theme['margins'][k] for k in ('top','bottom'))
        def cell_height(cell,width):
            elems=cell if isinstance(cell,list) else [cell]
            return sum(p.wrap(width-12,frame_height)[1]+p.getSpaceBefore()+p.getSpaceAfter() for p in elems)
        oversized=any(cell_height(cell,w)>frame_height-72 for row in data[1:] for cell,w in zip(row,widths))
        t=Table(data,colWidths=widths,repeatRows=1,splitInRow=int(oversized),hAlign='LEFT',
                spaceAfter=self.theme['styles']['body'].spaceAfter)
        t.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),6),
                               ('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),4),
                               ('BOTTOMPADDING',(0,0),(-1,-1),4),
                               ('BACKGROUND',(0,0),(-1,0),HexColor(theme['table_header_fill'])),
                               ('ROWBACKGROUNDS',(0,1),(-1,-1),[None,HexColor(theme['table_row_fill'])])]))
        self.story.append(t)


    def room(self, points):
        self.story.append(CondPageBreak(points))

    def figure(self, title, kind, data, caption):
        self.story.append(KeepTogether([self.para(title,'subheading'),HistoryChart(kind,data,self.theme),
                                        self.para(caption,'note')]))

    def header(self,c,doc):
        width,height=self.theme['size']
        m,styles=self.theme['margins'],self.theme['styles']
        def pair(role,y,left,right):
            st=styles[role]
            c.setFont(st.fontName,st.fontSize)
            c.setFillColor(st.textColor)
            c.drawString(m['left'],y,left)
            c.drawRightString(width-m['right'],y,right)
        c.saveState()
        pair('running_head',height-m['top']*.58,'Биоинформатика  /  Курсовая работа',self.mode_label+'  ·  NGSMe')
        c.setStrokeColor(HexColor(self.theme['page']['rule_color']))
        c.setLineWidth(.6)
        c.line(m['left'],height-m['top']*.78,width-m['right'],height-m['top']*.78)
        c.line(m['left'],m['bottom']*.78,width-m['right'],m['bottom']*.78)
        pair('footer',m['bottom']*.44,f"История проекта  ·  снимок {self.model['snapshot']['last_seq']}",f'Страница {doc.page}')
        c.restoreState()


    def sources(self):
        self.add('Источник отчёта','subheading')
        self.add('SHA-256 истории: '+self.model['snapshot']['prefix_sha256'],'note')
        self.add('SHA-256 файла оформления: '+self.theme['sha256'],'note')

    def save(self,path):
        m=self.theme['margins']
        doc=BaseDocTemplate(str(path),pagesize=self.theme['size'],title=self.mode_label+' NGSMe · '+self.model['name'],
                            author='NGSMe',leftMargin=m['left'],rightMargin=m['right'],topMargin=m['top'],bottomMargin=m['bottom'])
        frame=Frame(m['left'],m['bottom'],doc.width,doc.height,leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)
        doc.addPageTemplates(PageTemplate(id='project',frames=[frame],onPage=self.header))
        from .course_layout import coursework
        for index,r in enumerate(self.model['runs']):
            if index: self.story.append(PageBreak())
            coursework(self,r)
        if not self.model['runs']:
            self.add(self.model['name'],'title')
            self.add('Проект зарегистрирован. Запусков в выбранном снимке пока нет.')
            self.sources()
        def canvas(*args,**kwargs):
            kwargs['invariant']=1
            return Canvas(*args,**kwargs)
        doc.build(self.story,canvasmaker=canvas)
        return doc.page
