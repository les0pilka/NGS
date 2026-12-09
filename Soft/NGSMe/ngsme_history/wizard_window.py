"""Questions and paged details inside the existing NGSMe terminal frame."""
import codecs
from contextlib import contextmanager
import os
import select
import sys
import unicodedata


class WindowResized(Exception):
    """The current question or report page needs to fit a new frame."""


def cells(char):
    if unicodedata.combining(char):
        return 0
    return 2 if unicodedata.east_asian_width(char) in ('W', 'F') else 1


def safe_line(value):
    return ''.join(c if c.isprintable() else ' ' for c in str(value))


def rows(value, width):
    line, used = [], 0
    for char in safe_line(value):
        advance = cells(char)
        if used + advance > width:
            yield ''.join(line)
            line, used = [], 0
        line.append(char)
        used += advance
    yield ''.join(line)


class WizardWindow:
    def __init__(self, title):
        self.title = title
        self.fd = sys.stdin.fileno()
        self.frame = self.terminal_frame()
        self.small_visible = False
        self.pending_edit = None
        try:
            self.frame = int(os.environ['NGSME_WINDOW_COLS']), int(os.environ['NGSME_WINDOW_ROWS'])
        except (KeyError, ValueError):
            pass

    @classmethod
    def open(cls, enabled, title):
        if enabled and sys.stdin.isatty() and sys.stdout.isatty():
            return cls(title)
        return None

    def line(self, row, value, width):
        line = next(rows(value, width))
        padding = width - sum(map(cells, line))
        sys.stdout.write(f'\033[{row};3H' + line + ' ' * padding)

    def terminal_frame(self):
        columns, height = os.get_terminal_size(sys.stdout.fileno())
        return max(1, min(100, columns - 2)), max(1, height)

    def draw_frame(self, width, height):
        out = sys.stdout
        out.write('\033[?25l\033[2J\033[H')
        if width < 2 or height < 3:
            out.write('N')
            out.flush()
            return
        full = width >= 58 and height >= 24
        rules = {1, height} | ({9, height-3} if full else set())
        for row in range(1, height + 1):
            if row in rules:
                out.write(f'\033[{row};1H+' + '-' * (width-2) + '+')
            else:
                out.write(f'\033[{row};1H|\033[{row};{width}H|')
        version = os.getenv('NGSME_WINDOW_VERSION', '')
        if width >= 5:
            self.line(2, 'NGSMe' + ('  |  v' + version if version else ''), width-4)
            if full:
                for row, text in enumerate(('NN   NN  GGGGG   SSSSS   MM   MM',
                        'NNN  NN GG      SS       MMM MMM   eeeee',
                        'NN N NN GG GGG   SSSSS   MM M MM  ee   ee',
                        'NN  NNN GG   GG      SS  MM   MM  eeeeeee',
                        'NN   NN  GGGGG   SSSSS   MM   MM   eeeee'), 4):
                    self.line(row, text, width-4)
            elif height >= 4:
                for row, text in enumerate(rows('Увеличьте окно до 60×24. q — выход.', width-4), 3):
                    if row >= height: break
                    self.line(row, text, width-4)
        out.flush()

    def size(self):
        # The Bash menu owns the initial frame. Redraw it only after a resize.
        while True:
            width, height = self.terminal_frame()
            small = width < 58 or height < 24
            if (width, height) != self.frame or (small and not self.small_visible):
                self.draw_frame(width, height)
            self.frame = width, height
            self.small_visible = small
            if not small:
                return width - 4, height
            if select.select([self.fd], [], [], .2)[0] and os.read(self.fd, 1) in (b'', b'\x04', b'q', b'Q'):
                raise EOFError

    def paint(self, prompt, default='', choices=(), notice='', details=(), page=0, *, running=False):
        width, height = self.size()
        self.line(10, self.title, width)
        heading = []
        for value in (notice, prompt + (f' [{default}]' if default else '')):
            if value:
                heading.extend(rows(value, width))
        body = []
        for index, item in enumerate(choices, 1):
            body.extend(rows(f'[{index}] {item}', width))
        for detail in details:
            body.extend(rows(detail, width))
        count = max(1, height - 14)
        if len(heading) >= count:
            body = heading + body
            heading = []
        per_page = count - len(heading)
        pages = max(1, (len(body) + per_page - 1) // per_page)
        page = min(page, pages - 1)
        visible = heading + body[page * per_page:(page + 1) * per_page]
        for offset in range(count):
            self.line(11 + offset, visible[offset] if offset < len(visible) else '', width)
        hint = f'Страница {page + 1}/{pages}  < > + Enter   ' if pages > 1 else ''
        self.line(height - 2, '' if running else hint + 'Enter — принять   q — отмена', width)
        self.line(height - 1, '', width)
        sys.stdout.write('\033[?25l')
        sys.stdout.flush()
        return width, height, page, pages

    @contextmanager
    def input_mode(self):
        import termios
        original = termios.tcgetattr(self.fd)
        editing = termios.tcgetattr(self.fd)
        editing[3] &= ~(termios.ECHO | termios.ICANON)
        editing[6][termios.VMIN], editing[6][termios.VTIME] = 1, 0
        termios.tcsetattr(self.fd, termios.TCSANOW, editing)
        try:
            yield
        finally:
            termios.tcsetattr(self.fd, termios.TCSANOW, original)
            sys.stdout.write('\033[?25l')
            sys.stdout.flush()

    def read(self, prompt, default='', choices=(), notice='', details=()):
        with self.input_mode():
            page = 0
            while True:
                width, height, page, pages = self.paint(prompt, default, choices, notice, details, page)
                try:
                    value = self.edit(height - 1, width)
                except WindowResized:
                    continue
                if pages > 1 and value.strip() in ('<', '>'):
                    page = max(0, min(pages - 1, page + (1 if value.strip() == '>' else -1)))
                    continue
                return value

    def edit(self, row, width):
        label = 'Ответ > '
        if self.pending_edit is None:
            value, cursor = [], 0
            decoder = codecs.getincrementaldecoder(sys.stdin.encoding or 'utf-8')(errors='replace')
        else:
            value, cursor, decoder = self.pending_edit
            self.pending_edit = None
        while True:
            left = cursor
            used = 0
            while left and used + cells(value[left - 1]) < width - len(label):
                left -= 1
                used += cells(value[left])
            self.line(row, label + ''.join(value[left:]), width)
            sys.stdout.write(f'\033[{row};{3 + len(label) + used}H\033[?25h')
            sys.stdout.flush()
            while True:
                if self.terminal_frame() != self.frame:
                    self.pending_edit = value, cursor, decoder
                    raise WindowResized
                if select.select([self.fd], [], [], .2)[0]:
                    break
            byte = os.read(self.fd, 1)
            if not byte or byte == b'\x04':
                raise EOFError
            if byte in (b'\r', b'\n'):
                return ''.join(value)
            if byte in (b'\x7f', b'\x08'):
                if cursor:
                    cursor -= 1
                    del value[cursor]
            elif byte == b'\x15':
                del value[:cursor]
                cursor = 0
            elif byte == b'\x1b':
                seq = bytearray()
                while len(seq) < 12 and select.select([self.fd], [], [], 0.04)[0]:
                    seq.extend(os.read(self.fd, 1))
                    if len(seq) > 1 and 64 <= seq[-1] <= 126:
                        break
                if seq == b'[D': cursor = max(0, cursor - 1)
                elif seq == b'[C': cursor = min(len(value), cursor + 1)
                elif seq in (b'[H', b'[1~'): cursor = 0
                elif seq in (b'[F', b'[4~'): cursor = len(value)
                elif seq == b'[3~' and cursor < len(value): del value[cursor]
            else:
                char = decoder.decode(byte)
                if char and char.isprintable():
                    value.insert(cursor, char)
                    cursor += 1
