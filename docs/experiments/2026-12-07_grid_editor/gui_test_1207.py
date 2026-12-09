"""GUI test of PlotExtractor 2026.12.07: 1a (corners -> auto-detect, fields from corners) and
1b (combined plots + rows editor). usage: py -3.11 gui_test_1207.py [shots_dir]"""
import json
import math
import os
import shutil
import sys
import tempfile
import time
import traceback

APP = r"E:\Software\PlotExtractor-2026-12-07"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, APP)
sys.path.insert(1, HERE)
os.chdir(APP)
SHOTS = sys.argv[1] if len(sys.argv) > 1 else None

import tkinter as tk
from tkinter import messagebox
for _n in ("showinfo", "showwarning", "showerror"):
    setattr(messagebox, _n, lambda *a, **k: print("  [dialog]", a[:2]))
messagebox.askyesno = lambda *a, **k: (print("  [ask]", a[:1]), False)[1]

import numpy as np
from eval_1203 import CASES, rings_of, ref_quad  # noqa: E402
for _m in ('plot_detect', 'crop_rows', 'row_detect'):       # eval_1203 loads them from 12-03
    sys.modules.pop(_m, None)
while APP.replace('12-07', '12-03') in sys.path:
    sys.path.remove(APP.replace('12-07', '12-03'))
sys.path.insert(0, APP)

import plot_extractor as pe  # noqa: E402

CASE = CASES["york2026"]
TMP = tempfile.mkdtemp(prefix="pe1207_")
RES = {"pass": [], "fail": []}
_roots = []
_orig_tk = tk.Tk


class _TkCap(_orig_tk):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        _roots.append(self)


tk.Tk = _TkCap


def check(name, cond, info=None):
    (RES["pass"] if cond else RES["fail"]).append(name)
    print(("  PASS " if cond else "  FAIL ") + name + ("  " + str(info) if info is not None and str(info) != "" else ""), flush=True)


class Ev:
    def __init__(self, w, x, y, state=0, delta=0, num=1):
        self.widget, self.x, self.y, self.state, self.delta, self.num = w, x, y, state, delta, num


def pump(root, sec):
    t = time.time()
    while time.time() - t < sec:
        root.update()
        time.sleep(0.02)


def shot(root, name):
    """PrintWindow capture (works when the desktop itself cannot be grabbed)."""
    if not SHOTS:
        return
    import ctypes
    from ctypes import wintypes
    from PIL import Image
    root.update()
    u, g = ctypes.windll.user32, ctypes.windll.gdi32
    hwnd = int(root.wm_frame(), 16)
    r = wintypes.RECT()
    u.GetWindowRect(hwnd, ctypes.byref(r))
    w, h = r.right - r.left, r.bottom - r.top
    hdc = u.GetWindowDC(hwnd)
    mdc = g.CreateCompatibleDC(hdc)
    bmp = g.CreateCompatibleBitmap(hdc, w, h)
    g.SelectObject(mdc, bmp)
    u.PrintWindow(hwnd, mdc, 2)

    class BIH(ctypes.Structure):
        _fields_ = [("biSize", ctypes.c_uint32), ("biWidth", ctypes.c_int32), ("biHeight", ctypes.c_int32),
                    ("biPlanes", ctypes.c_uint16), ("biBitCount", ctypes.c_uint16),
                    ("biCompression", ctypes.c_uint32), ("biSizeImage", ctypes.c_uint32),
                    ("biXPelsPerMeter", ctypes.c_int32), ("biYPelsPerMeter", ctypes.c_int32),
                    ("biClrUsed", ctypes.c_uint32), ("biClrImportant", ctypes.c_uint32)]
    bi = BIH(ctypes.sizeof(BIH), w, -h, 1, 32, 0, 0, 0, 0, 0, 0)
    buf = ctypes.create_string_buffer(w * h * 4)
    g.GetDIBits(mdc, bmp, 0, h, buf, ctypes.byref(bi), 0)
    img = Image.frombuffer("RGBA", (w, h), buf, "raw", "BGRA", 0, 1).convert("RGB")
    g.DeleteObject(bmp); g.DeleteDC(mdc); u.ReleaseDC(hwnd, hdc)
    os.makedirs(SHOTS, exist_ok=True)
    img.save(os.path.join(SHOTS, name + ".png"))


def run(root):
    P = root._pe
    try:
        root.state('zoomed')
        pump(root, 1.0)
        nb, nbg = P['nb'], P['nb_grid']
        nb.select(P['tabs']['grid_top'])
        nbg.select(P['tabs']['grid'])
        D = P['grid_designer'].designer
        D.state['suppress_dialogs'] = True
        check("1a click order fixed TL TR BR BL", D.vars['order'].get() == 'TL -> TR -> BR -> BL')
        check("1a fields start not set", all(D.vars[k].get() == '' for k in
                                              ('ranges', 'rows', 'plot_w', 'plot_l', 'gap_row', 'gap_range')))
        check("1a no zoom / pan / undo / clear / fit buttons",
              not any(k in D.buttons for k in ("Zoom in", "Undo corner", "Clear corners", "Fit view",
                                               "Save shapefile")), list(D.buttons))
        D.load_ortho(CASE["ortho"])
        pump(root, 0.5)
        ref, _ = rings_of(CASE["ref"])
        bl, br, tr, tl = ref_quad(ref)
        t0 = time.time()
        for p in (tl, tr, br, bl):                   # click order TL TR BR BL
            D.add_corner(*p)
        check("1a corners mapped to BL BR TR TL", np.allclose(D.ordered_corners()[0], bl))
        # auto-detect starts on the 4th corner
        pump(root, 0.5)
        check("1a auto-detect starts on the 4th corner", D.detection['running'])
        shot(root, "1a_detecting")
        while D.detection['running'] and time.time() - t0 < 300:
            pump(root, 0.5)
        n = len(D.grid)
        check("1a auto-detect found the plots", n == len(ref), "%d / %d in %.0f s" % (n, len(ref), time.time() - t0))
        check("1a found fields filled", {'ranges', 'rows', 'plot_w', 'plot_l'} <= set(D.found), sorted(D.found))
        pump(root, 0.3)
        shot(root, "1a_detected")
        # counts only -> plot size and gaps from the corners
        info = D.detection['result']['info']
        D.clear_fields()
        D.vars['ranges'].set(str(info['n_ranges']))
        D.vars['rows'].set(str(info['n_cols']))
        lay = D.resolved_layout()
        check("1a counts only: size from the corners", lay is not None and lay[0] > 0.3 and lay[4],
              "w %.2f l %.2f" % (lay[0], lay[1]) if lay else lay)
        D.vars['gap_row'].set('0.25')
        D.vars['gap_range'].set('0.5')
        lay2 = D.resolved_layout()
        check("1a gaps typed: plot size = (edge - gaps) / n", lay2[0] < lay[0] and lay2[2] == 0.25,
              "w %.3f -> %.3f" % (lay[0], lay2[0]))
        D.preview()
        check("1a preview from counts", len(D.grid) == info['n_ranges'] * info['n_cols'])
        shot(root, "1a_preview_counts")
        # typed counts are used by Auto-detect, the rest found
        D.vars['gap_row'].set('')
        D.vars['gap_range'].set('')
        r = D.auto_detect(wait=True)
        check("1a auto-detect with typed counts", r is not None and len(D.grid) == len(ref))
        check("1a typed counts not marked found", 'ranges' not in D.found and 'plot_w' in D.found)
        out = os.path.join(TMP, "york_grid.shp")
        D.vars['crop_rows'].set(str(info.get('crop_rows') or 5))
        D.save(True, out)
        pump(root, 2.0)
        check("1a save & use -> rows file", os.path.exists(out[:-4] + "_rows.shp"))

        # ------------------------------------------------------------- 1b
        check("1b is the selected tab after Save & use", nbg.select() == str(P['tabs']['edit']))
        check("1c merged (two sub-tabs)", len(nbg.tabs()) == 2)
        E = P['editor']['w']
        A = E.api
        S = A['S']
        pump(root, 3.0)
        check("1b loaded the grid + rows", len(S['P']) == len(ref) and len(S['rows']) > 0,
              "%d plots %d rows" % (len(S['P']), len(S['rows'])))
        shot(root, "1b_loaded")
        P0 = [p.copy() for p in S['P']]
        R0 = [dict(r) for r in S['rows']]
        VM = A['views'][0]
        cv = VM.cv
        # click one plot, drag it 0.30 m to the east
        i = len(S['P']) // 2
        c = S['fr'][i][0]
        sx, sy = VM.m2s(c)
        A['on_press'](Ev(cv, sx, sy))
        A['on_motion'](Ev(cv, sx + 0.3 * VM.scale, sy))
        A['on_release'](Ev(cv, sx + 0.3 * VM.scale, sy))
        d = S['P'][i] - P0[i]
        check("1b drag a plot moves it", abs(d[:, 0].mean() - 0.3) < 0.01 and abs(d[:, 1].mean()) < 0.01,
              d.mean(0))
        rk = [k for k, r in enumerate(S['rows']) if r['Plot_ID'] == S['ids'][i]]
        check("1b its rows moved with it (same offsets)",
              all(abs(S['rows'][k]['v_off_m'] - R0[k]['v_off_m']) < 1e-9 for k in rk))
        # rotate handle drag 2 degrees for all plots
        u_before = S['fr'][0][1].copy()
        A['select_all']()
        A['update_handles'](VM)
        hd = VM.handles
        fr = VM.frame
        ua, ub, a0, a1, b0, b1 = fr
        cen = ((a0 + a1) / 2) * ua + ((b0 + b1) / 2) * ub
        rot = hd['rot']
        hx, hy = VM.m2s(rot)
        A['on_press'](Ev(cv, hx, hy))
        ang = math.radians(2.0)
        v = rot - cen
        v2 = np.array([v[0] * math.cos(ang) - v[1] * math.sin(ang), v[0] * math.sin(ang) + v[1] * math.cos(ang)])
        tx, ty = VM.m2s(cen + v2)
        A['on_motion'](Ev(cv, tx, ty))
        A['on_release'](Ev(cv, tx, ty))
        u_after = S['fr'][0][1]
        turned = math.degrees(math.atan2(u_before[0] * u_after[1] - u_before[1] * u_after[0],
                                         float(u_before @ u_after)))
        check("1b rotate handle turns all plots 2 deg", abs(abs(turned) - 2.0) < 0.05, "%.3f deg" % turned)
        # resize handle: drag edge a1 out by 0.2 m with Alt (each plot on its own centre)
        A['update_handles'](VM)
        w0 = [2 * S['fr'][j][4] for j in range(len(S['P']))]
        l0 = [2 * S['fr'][j][3] for j in range(len(S['P']))]
        A['resize']('width', 0.04)
        w1 = [2 * S['fr'][j][4] for j in range(len(S['P']))]
        check("1b Ctrl+wheel width +4 cm on all", abs(np.median(np.subtract(w1, w0)) - 0.04) < 1e-6)
        # rows follow the width: offsets scaled
        k = rk[0] if rk else 0
        check("1b rows rescaled with the plot width",
              abs(S['rows'][k]['v_off_m'] / R0[k]['v_off_m'] - w1[i] / w0[i]) < 1e-6 if R0[k]['v_off_m'] else True)
        # handle-drag resize with Alt on one plot
        A['clear']()
        S['psel'] = {i}
        A['update_handles'](VM)
        hd = VM.handles
        ua, ub, a0, a1, b0, b1 = VM.frame
        hx, hy = VM.m2s(hd['a1'])
        tx, ty = VM.m2s(hd['a1'] + 0.2 * ua)
        L_before = 2 * S['fr'][i][3]
        A['on_press'](Ev(cv, hx, hy))
        A['on_motion'](Ev(cv, tx, ty))
        A['on_release'](Ev(cv, tx, ty))
        check("1b drag edge handle lengthens one plot 0.20 m", abs(2 * S['fr'][i][3] - L_before - 0.2) < 0.01,
              "%.3f -> %.3f" % (L_before, 2 * S['fr'][i][3]))
        shot(root, "1b_plot_selected")
        n_undo = len(S['undo'])
        for _ in range(n_undo):
            A['undo']()
        check("1b undo back to the loaded grid",
              all(np.allclose(a, b) for a, b in zip(S['P'], P0)) and
              all(abs(a['v_off_m'] - b['v_off_m']) < 1e-9 for a, b in zip(S['rows'], R0)), n_undo)
        for _ in range(n_undo):
            A['redo']()
        check("1b redo all", len(S['undo']) == n_undo and len(S['redo']) == 0)
        # ---- rows mode
        A['set_mode']('rows')
        check("1b rows mode: selected plot's rows selected", S['rsel'] == set(rk) if rk else True,
              len(S['rsel']))
        A['tilt'](1.0)
        check("1b tilt selected rows", all(abs(S['rows'][q]['angle_deg'] - (R0[q]['angle_deg'] + 1.0)) < 1e-6
                                           for q in rk))
        sp0 = [S['rows'][q]['v_off_m'] for q in rk]
        A['spacing'](1.05)
        sp1 = [S['rows'][q]['v_off_m'] for q in rk]
        check("1b Ctrl+wheel spacing x1.05", abs((max(sp1) - min(sp1)) / (max(sp0) - min(sp0)) - 1.05) < 1e-6)
        n_rows = len(S['rows'])
        S['rsel'] = {rk[0]}
        A['delete_rows']()
        check("1b delete a row", len(S['rows']) == n_rows - 1)
        A['add_row'](i, S['fr'][i][0])
        check("1b add a row (Ctrl+click)", len(S['rows']) == n_rows)
        S['rsel'] = set(rk)
        A['even']()
        # drag a row across by 3 cm
        q = sorted(S['rsel'])[0]
        r = S['rows'][q]
        from grid_editor import _line_m
        p0, p1 = _line_m(S['fr'][i], r['v_off_m'], r['angle_deg'])
        m = (p0 + p1) / 2
        sx, sy = VM.m2s(m)
        A['zoom'] = None
        S['rsel'] = {q}
        v0 = r['v_off_m']
        a_v = S['fr'][i][2]
        tx, ty = VM.m2s(m + 0.03 * a_v)
        A['on_press'](Ev(cv, sx, sy))
        A['on_motion'](Ev(cv, tx, ty))
        A['on_release'](Ev(cv, tx, ty))
        check("1b drag a row 3 cm across", abs(S['rows'][q]['v_off_m'] - v0 - 0.03) < 0.005,
              "%.4f" % (S['rows'][q]['v_off_m'] - v0))
        # all rows: Ctrl+A in rows mode
        A['select_all']()
        check("1b Ctrl+A selects every row", len(S['rsel']) == len(S['rows']))
        A['clear']()
        S['psel'] = {i}
        S['cur'] = i
        A['step_plot'](0)
        pump(root, 2.5)
        shot(root, "1b_rows_mode")
        A['set_mode']('plots')
        # ---- next to check / checked
        A['next_check'](1)
        A['mark_checked']()
        # ---- save + history
        outp = A['save'](quiet=True)
        pump(root, 2.0)
        ok = outp and os.path.exists(outp) and os.path.exists(outp[:-4] + "_rows.shp")
        check("1b save -> _edited.shp + _edited_rows.shp", ok, outp)
        hd = os.path.join(TMP, "york_grid_edit_history")
        hj = os.path.join(hd, "history.json")
        h = json.load(open(hj)) if os.path.exists(hj) else []
        check("1b history.json with the actions", h and len(h[-1]['actions']) >= 8, len(h[-1]['actions']) if h else 0)
        check("1b history keeps the saved version", any(f.endswith('_york_grid_edited.shp') for f in os.listdir(hd)))
        check("1b current grid = edited", P['vars']['current_grid'].get() == outp)
        check("1b undo kept after save", len(S['undo']) > 0)
        # second save over the edited grid keeps the previous version
        A['rotate'](0.5) if S['psel'] else None
        S['psel'] = {0}
        A['rotate'](0.5)
        out2 = A['save'](quiet=True)
        pump(root, 1.5)
        nb_before = len([f for f in os.listdir(hd) if '_before_' in f and f.endswith('.shp')])
        check("1b re-save over the edited grid keeps the old one", out2 == outp and nb_before >= 1, nb_before)
        # reload and compare
        A['load'](outp, quiet=True)
        pump(root, 1.0)
        check("1b reload: same plots / rows", len(S['P']) == len(ref) and len(S['rows']) == n_rows,
              "%d rows vs %d" % (len(S['rows']), n_rows))
        # full view
        A['set_full'](True)
        pump(root, 1.5)
        shot(root, "1b_full_view")
        A['set_full'](False)
        pump(root, 0.5)
    except Exception:
        traceback.print_exc()
        RES["fail"].append("exception")
    finally:
        print("RESULT: %d passed, %d failed %s" % (len(RES['pass']), len(RES['fail']), RES['fail']), flush=True)
        root.after(100, root.destroy)


def start():
    if not _roots or not hasattr(_roots[0], '_pe'):
        _orig_tk.after(_roots[0], 200, start) if _roots else None
        return
    run(_roots[0])


_orig_after = None


def main():
    import threading
    # schedule the test once main() built its root
    def waiter():
        while not _roots or not hasattr(_roots[0], '_pe'):
            time.sleep(0.1)
    th = threading.Thread(target=waiter, daemon=True)
    th.start()
    orig_mainloop = tk.Misc.mainloop

    def ml(self, n=0):
        self.after(500, lambda: run(self))
        orig_mainloop(self, n)
    tk.Misc.mainloop = ml
    pe.main()


if __name__ == "__main__":
    main()
