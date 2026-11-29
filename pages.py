"""
pages.py - a drawing of several pages, each shown as a tab under the canvas (as sheets in a spreadsheet). Each page
keeps its own drawing, undo / redo, zoom and place; the page style (paper size, ACS ...) is per page.

File format (.sed): the first page is the file as before (so older Kekulex versions and the phone open it); the
others ride along:   {...first page..., "page_name": "Page 1", "more_pages": [{"name": "Page 2", "doc": {...}}, ...]}
"""
from dataclasses import dataclass, field

from PyQt6 import QtCore, QtWidgets

from model import Doc


@dataclass
class Page:
    doc: Doc
    name: str
    undo: list = field(default_factory=list)
    redo: list = field(default_factory=list)
    zoom: float | None = None                               # None: fit the page when first shown
    origin: QtCore.QPointF | None = None


def to_file(pages):
    """The .sed data of a list of Pages."""
    first = pages[0]
    data = first.doc.to_dict()
    if len(pages) > 1 or first.name != 'Page 1':
        data['page_name'] = first.name
    if len(pages) > 1:
        data['more_pages'] = [dict(name=p.name, doc=p.doc.to_dict()) for p in pages[1:]]
    return data


def from_file(data):
    """[Page] from .sed data (one page for a file written before pages, or by another program)."""
    out = [Page(Doc.from_dict(data), data.get('page_name') or 'Page 1')]
    for k, extra in enumerate(data.get('more_pages') or [], 2):
        out.append(Page(Doc.from_dict(extra.get('doc') or {}), extra.get('name') or f'Page {k}'))
    return out


def next_name(pages):
    names = {p.name for p in pages}
    k = len(pages) + 1
    while f'Page {k}' in names:
        k += 1
    return f'Page {k}'


class PageBar(QtWidgets.QWidget):
    """The tabs under the drawing: one per page, a + to add one. Double-click a tab to rename it, drag it to move
    it, right-click it for New / Duplicate / Rename / Delete."""
    picked = QtCore.pyqtSignal(int)
    moved = QtCore.pyqtSignal(int, int)
    add = QtCore.pyqtSignal()
    duplicate = QtCore.pyqtSignal(int)
    rename = QtCore.pyqtSignal(int)
    delete = QtCore.pyqtSignal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(4, 0, 4, 2)
        lay.setSpacing(2)
        self.bar = QtWidgets.QTabBar()
        self.bar.setMovable(True)
        self.bar.setExpanding(False)
        self.bar.setDocumentMode(True)
        self.bar.setShape(QtWidgets.QTabBar.Shape.RoundedSouth)
        self.bar.setContextMenuPolicy(QtCore.Qt.ContextMenuPolicy.CustomContextMenu)
        self.bar.customContextMenuRequested.connect(self._menu)
        self.bar.currentChanged.connect(lambda i: i >= 0 and not self._quiet and self.picked.emit(i))
        self.bar.tabMoved.connect(lambda a, b: self.moved.emit(a, b))
        self.bar.tabBarDoubleClicked.connect(lambda i: i >= 0 and self.rename.emit(i))
        self.bar.setToolTip('Pages: double-click to rename, drag to move, right-click for more')
        plus = QtWidgets.QToolButton()
        plus.setText('+')
        plus.setAutoRaise(True)
        plus.setToolTip('New page (Ctrl+T)')
        plus.clicked.connect(self.add.emit)
        lay.addWidget(self.bar)
        lay.addWidget(plus)
        lay.addStretch(1)
        self._quiet = False

    def show_pages(self, names, current):
        self._quiet = True
        while self.bar.count():
            self.bar.removeTab(0)
        for n in names:
            self.bar.addTab(n)
        self.bar.setCurrentIndex(current)
        self._quiet = False

    def _menu(self, pos):
        i = self.bar.tabAt(pos)
        m = QtWidgets.QMenu(self)
        m.addAction('New page', self.add.emit)
        if i >= 0:
            m.addAction('Duplicate page', lambda: self.duplicate.emit(i))
            m.addAction('Rename page…', lambda: self.rename.emit(i))
            d = m.addAction('Delete page', lambda: self.delete.emit(i))
            d.setEnabled(self.bar.count() > 1)
        m.exec(self.bar.mapToGlobal(pos))
