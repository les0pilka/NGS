"""Paint the same chart primitives used in the PDF into a high-resolution Word figure."""
from io import BytesIO

from PIL import Image, ImageDraw, ImageFont
from reportlab.pdfbase import pdfmetrics

from .pdf_charts import HistoryChart


class ChartCanvas:
    scale = 3

    def __init__(self, width, height):
        self.height = height
        self.image = Image.new('RGB', (round(width*self.scale), round(height*self.scale)), 'white')
        self.draw = ImageDraw.Draw(self.image)
        self.fonts = {}

    def point(self, x, y):
        return (round(x*self.scale), round((self.height-y)*self.scale))

    def setFillColor(self, color):
        self.fill = tuple(round(255*v) for v in color.rgb())

    def setStrokeColor(self, color):
        self.stroke = tuple(round(255*v) for v in color.rgb())

    def setLineWidth(self, width):
        self.pen = max(1,round(width*self.scale))

    def line(self, x1, y1, x2, y2):
        self.draw.line([self.point(x1,y1), self.point(x2,y2)], fill=self.stroke, width=self.pen)

    def rect(self, x, y, width, height, fill, stroke):
        self.draw.rectangle([self.point(x,y+height),self.point(x+width,y)],fill=self.fill)

    def circle(self, x, y, radius, fill, stroke):
        self.draw.ellipse([self.point(x-radius,y+radius),self.point(x+radius,y-radius)],fill=self.fill)

    def setFont(self, name, size):
        key = (name, size)
        if key not in self.fonts:
            self.fonts[key] = ImageFont.truetype(pdfmetrics.getFont(name).face.filename,
                                                 max(1,round(self.scale*size)))
        self.font = self.fonts[key]

    def drawString(self, x, y, text):
        self.draw.text(self.point(x,y),text,font=self.font,fill=self.fill,anchor='ls')

    def drawRightString(self, x, y, text):
        self.draw.text(self.point(x,y),text,font=self.font,fill=self.fill,anchor='rs')

    def drawCentredString(self, x, y, text):
        self.draw.text(self.point(x,y),text,font=self.font,fill=self.fill,anchor='ms')


def figure_image(width, kind, data, theme):
    chart=HistoryChart(kind,data,theme)
    chart.wrap(width,0)
    surface=ChartCanvas(width,chart.height)
    chart.canv=surface
    chart.draw()
    stream=BytesIO()
    surface.image.save(stream,format='PNG')
    stream.seek(0)
    return stream
