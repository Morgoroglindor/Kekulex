"""Pages: each a tab under the drawing, with its own drawing, undo, zoom and style; saved together in a .sed (the
first page as before, the others alongside), printed one per sheet."""
import json
import re

import pytest

import chem
import pages
from model import Doc


@pytest.fixture
def win(qapp):
    from kekulex import MainWindow
    w = MainWindow()
    w.show()
    yield w
    w.dirty = False
    w.close()


def draw(win, smiles):
    c = win.canvas
    c.snapshot()
    c.doc.insert_rdkit(chem.mol_from_text(smiles), (6, 6))
    c.edited()


def formulas(doc):
    return sorted(chem.analyse(doc, f).formula for f in doc.fragments())


def test_new_page_is_a_tab_with_its_own_drawing_and_undo(win):
    draw(win, 'CCO')
    assert win.page_bar.bar.count() == 1
    win.new_page()
    assert win.page_bar.bar.count() == 2 and win.page == 1
    assert win.page_bar.bar.tabText(1) == 'Page 2'
    assert win.canvas.doc.is_empty() and not win.canvas.undo_stack
    draw(win, 'c1ccccc1')
    draw(win, 'CC(=O)O')
    win.show_page(0)
    assert formulas(win.canvas.doc) == ['C2H6O']
    win.canvas.undo()                                       # undo on page 1 touches page 1 only
    assert win.canvas.doc.is_empty()
    win.show_page(1)
    assert formulas(win.canvas.doc) == ['C2H4O2', 'C6H6']
    win.canvas.undo()
    assert formulas(win.canvas.doc) == ['C6H6']
    assert win.dirty


def test_new_page_takes_this_pages_style(win):
    win.canvas.doc.style = {'sheet': 'RSC', 'page': 'A5'}
    win.new_page()
    assert win.canvas.doc.style.get('page') == 'A5'


def test_rename_move_duplicate_delete(win, monkeypatch):
    from PyQt6 import QtWidgets
    draw(win, 'CCO')
    win.new_page()
    draw(win, 'CCN')
    monkeypatch.setattr(QtWidgets.QInputDialog, 'getText', lambda *a, **k: ('Products', True))
    win.rename_page(1)
    assert win.page_bar.bar.tabText(1) == 'Products'
    win.duplicate_page(1)
    assert [p.name for p in win.pages] == ['Page 1', 'Products', 'Products (copy)']
    assert formulas(win.pages[2].doc) == ['C2H7N'] and win.page == 2
    win.page_bar.bar.moveTab(2, 0)                          # dragging a tab moves the page
    assert [p.name for p in win.pages] == ['Products (copy)', 'Page 1', 'Products']
    assert formulas(win.canvas.doc) == ['C2H7N']
    monkeypatch.setattr(QtWidgets.QMessageBox, 'question', lambda *a, **k: QtWidgets.QMessageBox.StandardButton.Yes)
    on_screen = win.pages[win.page]
    win.delete_page(win.page)
    assert len(win.pages) == 2 and on_screen not in win.pages
    assert win.page_bar.bar.count() == 2
    win.delete_page(0)
    win.delete_page(0)                                      # the last page stays
    assert len(win.pages) == 1


def test_pages_save_and_open(win, tmp_path):
    draw(win, 'CCO')
    win.new_page()
    draw(win, 'c1ccccc1')
    win.pages[1].name = 'Aromatics'
    path = str(tmp_path / 'two.sed')
    win.path = path
    assert win.save()
    data = json.loads(open(path, encoding='utf-8').read())
    assert data['page_name'] == 'Page 1' and data['more_pages'][0]['name'] == 'Aromatics'
    assert formulas(Doc.from_dict(data)) == ['C2H6O']       # older versions and the phone still read page 1
    w2 = win.new()                                          # a new window, as in ChemDraw
    assert w2 is not win and len(w2.pages) == 1 and w2.page_bar.bar.count() == 1
    w3 = w2.open(path)                                      # the new, empty window takes the file
    assert w3 is w2
    assert [p.name for p in w2.pages] == ['Page 1', 'Aromatics']
    assert formulas(w2.canvas.doc) == ['C2H6O']
    w2.show_page(1)
    assert formulas(w2.canvas.doc) == ['C6H6']
    assert not w2.dirty
    w2.close()


def test_new_reuses_an_empty_untouched_window(win):
    assert win.new() is win                                 # nothing drawn yet: no second window
    draw(win, 'CCO')
    w2 = win.new()
    assert w2 is not win and w2.canvas.doc.is_empty()
    assert formulas(win.canvas.doc) == ['C2H6O']            # the first drawing stays where it was
    w3 = win.new_window()
    w3.new_from_style_sheet('Wiley Document')
    import render
    assert render.style_of(w3.canvas.doc)['bond_length'] == 17.0
    for w in (w2, w3):
        w.dirty = False
        w.close()


def test_single_page_file_is_unchanged(win, tmp_path):
    draw(win, 'CCO')
    path = str(tmp_path / 'one.sed')
    win.path = path
    win.save()
    data = json.loads(open(path, encoding='utf-8').read())
    assert 'more_pages' not in data and 'page_name' not in data


def test_autosave_keeps_every_page(win):
    import autosave
    draw(win, 'CCO')
    win.new_page()
    draw(win, 'CCN')
    win.autosave_now()
    with open(win.autosave.sed, encoding='utf-8') as f:
        back = pages.from_file(json.load(f))
    assert len(back) == 2 and formulas(back[1].doc) == ['C2H7N']


def test_printing_puts_each_page_on_its_own_sheet(win, tmp_path):
    from PyQt6.QtPrintSupport import QPrinter
    draw(win, 'CCO')
    win.new_page()
    draw(win, 'CCN')
    win.new_page()                                          # an empty page is not printed
    printer = win._printer()
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    out = str(tmp_path / 'pages.pdf')
    printer.setOutputFileName(out)
    win._print_on(printer)
    raw = open(out, 'rb').read()
    assert len(re.findall(rb'/Type\s*/Page[^s]', raw)) == 2


def test_file_helpers():
    a, b = Doc(), Doc()
    b.insert_rdkit(chem.mol_from_text('O'), (1, 1))
    data = pages.to_file([pages.Page(a, 'A'), pages.Page(b, 'B')])
    back = pages.from_file(data)
    assert [p.name for p in back] == ['A', 'B'] and formulas(back[1].doc) == ['H2O']
    assert pages.next_name([pages.Page(a, 'Page 1'), pages.Page(b, 'Page 2')]) == 'Page 3'
