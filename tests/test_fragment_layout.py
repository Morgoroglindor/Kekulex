"""Drawn fragments, mechanisms and cleavages never land on earlier drawings; a drawn fragment can be edited atom by
atom (its caption group does not swallow the click); the Fragments tab stays on the analysed structure."""
import pytest
from PyQt6.QtCore import QPointF, QRectF

import chem
import fragments
from model import Doc
from test_drag_wrap import drag, send


@pytest.fixture
def win(qapp):
    from kekulex import MainWindow
    w = MainWindow()
    w.resize(1300, 850)
    w.show()
    yield w
    w.dirty = False
    w.close()


def setup(win, smiles='CCCCC(C)=O', mode='EI'):
    d = Doc()
    d.insert_rdkit(chem.mol_from_text(smiles), (8, 5))
    win.canvas.set_doc(d)
    win.show_fragments()
    tab = win.info.frag_tab
    tab.mode.setCurrentIndex(tab.mode.findData(mode))
    tab.level.setCurrentIndex(2)
    win.info.refresh(keep_choice=True)
    return win.canvas, tab, set(d.atoms)


def pick(tab, mz):
    for r in range(tab.table.rowCount()):
        if tab.table.item(r, 0).text().startswith(mz):
            tab.table.selectRow(r)
            return
    raise AssertionError(mz)


def block_rect(c, atoms, texts=()):
    rend = c.renderer()
    r = QRectF()
    for kind, ids in (('atom', atoms), ('text', texts)):
        for i in ids:
            ir = rend.item_rect(kind, i)
            r = ir if r.isNull() else r.united(ir)
    return r


def test_fragments_drawn_one_after_another_sit_side_by_side(win):
    c, tab, parent = setup(win)
    blocks = []
    for mz in ('85.06', '58.04', '43.01'):
        win.info.refresh()                                    # as the panel's timer does after each edit
        assert tab.pre.ion == 'C6H12O•+'                       # the list stays the molecule's
        pick(tab, mz)
        before = set(c.doc.atoms)
        tab.draw()
        assert set(c.selected_atoms()) == parent              # the analysed structure is selected again
        new = set(c.doc.atoms) - before
        texts = [i for i in c.doc.texts if c.doc.group_of(('text', i)) is not None
                 and c.doc.group_of(('text', i)) == c.doc.group_of(('atom', next(iter(new))))]
        blocks.append(block_rect(c, new, texts))
    tops = [round(b.top(), 1) for b in blocks]
    for k in range(len(blocks)):
        for j in range(k):
            assert not blocks[k].intersects(blocks[j]), (k, j)
    mol = block_rect(c, parent)
    assert all(b.top() > mol.bottom() for b in blocks)
    assert max(b.top() for b in blocks) - min(b.top() for b in blocks) < c.renderer().BL * 1.5   # one row
    labels = [t for t in c.doc.texts.values() if t.text.startswith('−') or t.text.startswith('-')]
    rend = c.renderer()
    rects = [rend.text_rect(i) for i, t in c.doc.texts.items() if t in labels]
    for k in range(len(rects)):
        for j in range(k):
            assert not rects[k].intersects(rects[j])


def test_two_mechanisms_do_not_overlap(win):
    c, tab, parent = setup(win)
    groups = []
    for mz in ('58.04', '43.01'):
        win.info.refresh()
        pick(tab, mz)
        before = set(c.doc.atoms)
        tab.draw_mechanism()
        groups.append(block_rect(c, set(c.doc.atoms) - before))
    assert not groups[0].intersects(groups[1])
    assert groups[1].top() > groups[0].bottom() - 1


def test_cleaving_twice_does_not_overlap(win):
    import ms
    d = Doc()
    d.insert_rdkit(chem.mol_from_text('CCCCC(C)=O'), (8, 5))
    c = win.canvas
    c.set_doc(d)
    bonds = [b for b in d.bonds if ms.options(d, b)]
    before = set(c.doc.atoms)
    c.cleave_bond(bonds[0], 0)
    first = set(c.doc.atoms) - before
    before = set(c.doc.atoms)
    c.cleave_bond(bonds[2], 0)
    second = set(c.doc.atoms) - before
    assert not block_rect(c, first).intersects(block_rect(c, second))


def test_a_drawn_fragment_is_edited_atom_by_atom(win):
    c, tab, parent = setup(win)
    pick(tab, '85.06')
    before = set(c.doc.atoms)
    tab.draw()
    new = sorted(set(c.doc.atoms) - before)
    g = c.doc.group_of(('atom', new[0]))
    assert g is not None and c.doc.caption_group(g)           # the fragment and its m/z travel together ...
    win.set_tool('select')
    c.set_selection([])
    at = c.doc.atoms[new[0]]
    p = c.to_px(at.x, at.y)
    send(c, 'press', p)
    send(c, 'release', p)
    assert c.sel == {('atom', new[0])}                        # ... but a click picks just the atom
    x0 = c.doc.atoms[new[1]].x
    drag(c, p, p + QPointF(30, 0))                            # and dragging it moves that atom alone
    assert c.doc.atoms[new[1]].x == pytest.approx(x0)


def test_caption_group_is_only_a_structure_with_its_captions():
    d = Doc()
    d.insert_rdkit(chem.mol_from_text('CCO'), (2, 2))
    d.insert_rdkit(chem.mol_from_text('CC'), (8, 2))
    a, b = (sorted(f) for f in d.fragments())
    t = d.add_text(2, 4, 'x')
    g = d.make_group([('atom', i) for i in a] + [('text', t)])
    assert d.caption_group(g)
    g2 = d.make_group([('atom', i) for i in a + b])          # two structures grouped: a real group
    assert not d.caption_group(g2)


def test_hand_cut_labels_sit_by_their_piece_and_cover_nothing(win):
    import math
    smi = 'COC(=O)C1Cc2cc(OC3OC(CO)C(O)C(O)C3O)c(O)cc2N1/C=C/c1cc(C(=O)OC)[nH+]c(C(=O)OC)c1'
    d = Doc()
    d.insert_rdkit(chem.mol_from_text(smi), (9, 8))
    c = win.canvas
    c.set_doc(d)
    atoms = set(d.atoms)
    c.add_caption_below(atoms, chem.live_caption(d, atoms, ['exact']), formula=True, live=['exact'])
    mol, order, _e = chem.to_mol(d)
    m = mol.GetSubstructMatch(chem.Chem.MolFromSmarts('c[OX2][CX4;R]([OX2;R])'))
    b = d.bond_between(order[m[1]], order[m[2]])
    bd = d.bonds[b]
    pa, pb = d.atoms[bd.a], d.atoms[bd.b]
    mx, my = (pa.x + pb.x) / 2, (pa.y + pb.y) / 2
    L = math.hypot(pb.x - pa.x, pb.y - pa.y)
    nx, ny = -(pb.y - pa.y) / L * 0.6, (pb.x - pa.x) / L * 0.6
    before = set(c.doc.texts)
    c.snapshot()
    assert c._cut('massfrag', [(mx - nx, my - ny), (mx + nx, my + ny)])
    c.edited()
    new = [i for i in c.doc.texts if i not in before]
    assert len(new) == 2
    rend = c.renderer()
    rects = {i: rend.text_rect(i) for i in c.doc.texts}
    for i in new:                                            # over no other caption and no atom
        assert not any(rects[i].intersects(rects[j]) for j in rects if j != i)
        assert c._spot_free(i)
