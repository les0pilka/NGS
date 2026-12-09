"""Vector charts drawn from recorded counts and FastQC position bins."""
import math

from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.platypus import Flowable


def grouped(n):
    return f'{n:,}'.replace(',', ' ') if type(n) is int else '—'


class HistoryChart(Flowable):
    def __init__(self, kind, data, theme):
        super().__init__()
        self.kind, self.data = kind, data
        self.conf = theme['charts'][kind]
        self.grid = theme['charts']['grid']
        self.background = theme['charts']['background']
        self.label = theme['styles']['chart_label']
        self.height = self.conf['height_mm'] * mm
        if kind == 'quality':
            self.height = max(self.height, 7*self.label.leading + 25)
        else:
            self.height = max(self.height, len(data)*(self.label.leading+8)+16)

    def wrap(self, width, height):
        self.width = width
        return width, self.height

    def text(self, x, y, s, align='left'):
        c, st = self.canv, self.label
        c.setFillColor(st.textColor)
        c.setFont(st.fontName,st.fontSize)
        {'left':c.drawString, 'right':c.drawRightString, 'center':c.drawCentredString}[align](x,y,str(s))

    def guide(self, x1, y1, x2, y2):
        if self.grid['visible']:
            c = self.canv
            c.setStrokeColor(HexColor(self.grid['color']))
            c.setLineWidth(self.grid['width_pt'])
            c.line(x1,y1,x2,y2)

    def draw(self):
        c = self.canv
        c.setFillColor(HexColor(self.background))
        c.rect(0,0,self.width,self.height,fill=1,stroke=0)
        if self.kind == 'retention':
            self.count_plot()
        else:
            self.quality_plot()

    def count_plot(self):
        st,c = self.label,self.canv
        def display_label(label):
            budget = .44*self.width
            if stringWidth(label,st.fontName,st.fontSize) <= budget:
                return label
            lo,hi = 0,len(label)
            while lo < hi:
                mid = (lo+hi+1)//2
                if stringWidth(label[:mid]+'…',st.fontName,st.fontSize) <= budget:
                    lo = mid
                else:
                    hi = mid-1
            return label[:lo].rstrip()+'…'
        labels = [display_label(s) for s,_ in self.data]
        left = max(stringWidth(s,st.fontName,st.fontSize) for s in labels) + 10
        right = self.width - max(stringWidth(grouped(n),st.fontName,st.fontSize) for _,n in self.data) - 12
        maximum = max(1,max(n for _,n in self.data))
        for i,(_, n) in enumerate(self.data):
            y = self.height * (1-(i+0.5)/len(self.data))
            self.text(0,y-st.fontSize/3,labels[i])
            self.guide(left,y,right,y)
            x = left+(right-left)*n/maximum
            ink = HexColor(self.conf['colors'][i % len(self.conf['colors'])])
            c.setFillColor(ink)
            if self.conf['type'] == 'dots':
                c.circle(x,y,self.conf['point_radius_pt'],fill=1,stroke=0)
            else:
                height=self.conf['bar_width_pt']
                c.rect(left,y-height/2,x-left,height,fill=1,stroke=0)
            self.text(self.width-1,y-st.fontSize/3,grouped(n),'right')

    def quality_plot(self):
        st,c = self.label,self.canv
        left, right = max(29, st.fontSize*3), self.width-14
        bottom,top = 2.7*st.leading,self.height-1.6*st.leading
        values=[(start,end,q) for _,bins in self.data for start,end,q in bins if q is not None]
        xmax=max(end for _,end,_ in values)
        lo=min(0,10*math.floor(min(q for _,_,q in values)/10))
        hi=max(40,10*math.ceil(max(q for _,_,q in values)/10))
        def xx(n): return left+(right-left)*(n-1)/max(1,xmax-1)
        def yy(n): return bottom+(top-bottom)*(n-lo)/(hi-lo)
        for q in range(lo,hi+1,10):
            self.guide(left,yy(q),right,yy(q))
            self.text(left-5,yy(q)-st.fontSize/3,q,'right')
        for n in sorted({1, max(1,round(xmax/2)),xmax}):
            self.text(xx(n),bottom-st.leading,n,'center')
        self.text((left+right)/2,1,'Позиция в прочтении, нт','center')
        legend=left
        for k,(name,bins) in enumerate(self.data):
            ink=HexColor(self.conf['colors'][k % len(self.conf['colors'])])
            c.setStrokeColor(ink)
            c.setLineWidth(self.conf['line_width_pt'])
            c.line(legend, self.height-st.fontSize/2,legend+12,self.height-st.fontSize/2)
            self.text(legend+16,self.height-st.fontSize,name)
            legend+=stringWidth(name,st.fontName,st.fontSize)+30
            prev=None
            for start,end,q in bins:
                if q is None:
                    prev=None
                    continue
                x,y=xx((start+end)/2),yy(q)
                c.setStrokeColor(ink)
                c.setFillColor(ink)
                if self.conf['type']=='points':
                    c.circle(x,y,self.conf['point_radius_pt'],fill=1,stroke=0)
                elif self.conf['type']=='step':
                    c.line(xx(start),y,xx(end),y)
                    if prev and start==prev[2]+1:
                        c.line(xx(start),prev[1],xx(start),y)
                        c.line(xx(prev[2]),prev[1],xx(start),prev[1])
                elif prev and start==prev[2]+1:
                    c.line(prev[0],prev[1],x,y)
                elif self.conf['type']=='line':
                    c.circle(x,y,self.conf['line_width_pt']/2,fill=1,stroke=0)
                prev=x,y,end
