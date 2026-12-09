"""grid_editor.py - tab 1b "Edit grid & rows" (PlotExtractor 2026.12.07).

One editor for the plots AND the crop rows inside them (the former tabs 1b "Edit grid"
and 1c "Review crop rows"), driven by the mouse as in PhenoFuse's Edit tab:

  Plots mode (P)  click a plot to select it (Shift / Ctrl+click adds, box-drag on empty
                  ground selects several, Ctrl+A = all). Drag a plot to move the selection;
                  drag a white square of the selection frame to resize (Shift = about the
                  centre, Alt = every plot on its own centre); drag the orange dot to rotate
                  (Shift = fine, Alt = every plot on its own centre). Ctrl+drag a corner of
                  one plot reshapes it. Shift+wheel rotates, Ctrl+wheel = width, Alt+wheel =
                  length. The crop rows move, turn and stretch with their plot.
  Rows mode (R)   click a row (Shift / Ctrl+click adds), double-click a plot = all its rows,
                  box-drag = the rows inside, Ctrl+A = every row. Drag = move across the
                  plot; Shift+wheel tilts, Ctrl+wheel changes the spacing; Ctrl+click in a
                  plot adds a row; Del deletes; E spaces a plot's rows evenly.
                  Switching to Rows with plots selected selects all their rows.
  Both            wheel = zoom, right / middle drag (or Space + drag) = pan, arrows nudge
                  the selection 1 cm (Shift 5 cm; nothing selected = pan), Ctrl+Z / Ctrl+Y =
                  undo / redo, N / K = next plot to check / checked, PgUp / PgDn = plot,
                  F = fit, C = close-up view on / off, F11 = full view, S = save & use.

Two views: the trial (left) and a close-up of the current plot (right); both edit.
Rows: make them from a count (fixed spacing) or detect them in the orthomosaic for the
selected plots (or all), as before.

Saving writes <grid>_edited.shp (over itself when the grid already is an edited one) and
<grid>_edited_rows.shp, and keeps the history in <grid>_edit_history/: every saved version
(timestamped copies) and history.json (what was done, when). An autosave of unsaved work
is kept there too and offered back when the grid is opened again.
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import os
import shutil
import threading
import time

import numpy as np

import crop_rows as cr

DETAIL_MAX_M = 40.0          # a view narrower than this reads the ortho at screen res
HPX = 9                      # handle size, screen px
ROT_PX = 30                  # rotate handle distance from the frame, screen px
UNDO_MAX = 300
AUTOSAVE_S = 60
COL = dict(plot='#5fae3f', plot_sel='#ffcc33', check='#ff8c1a', frame='#00c8ff',
           row_count='#33ddff', row_detect='#ffd23f', row_edit='#ff9933', row_sel='#ff44ff',
           text='#a0a0a0', text_sel='#ffffff')
ALT = 0x20000                # Alt in Tk's event.state on Windows
SHIFT, CTRL = 0x1, 0x4

HELP = {
    'plots': ("PLOTS mode (R = rows)   click = select · Shift/Ctrl+click = add · drag empty = box select · "
              "Ctrl+A = all · Esc = none   |   drag plot = move · drag white square = resize (Shift: about "
              "centre, Alt: each plot) · drag orange dot = rotate (Shift: fine, Alt: each plot) · Ctrl+drag "
              "corner = reshape one plot"),
    'rows': ("ROWS mode (P = plots)   click row = select · Shift/Ctrl+click = add · double-click plot = all "
             "its rows · drag empty = box select · Ctrl+A = all rows   |   drag = move across plot · "
             "Ctrl+click in plot = add row · Del = delete · E = even spacing · Shift+wheel = tilt · "
             "Ctrl+wheel = spacing"),
    'both': ("wheel = zoom · right/middle drag or Space+drag = pan · arrows = nudge 1 cm (Shift 5 cm) · "
             "Ctrl+Z / Ctrl+Y = undo / redo · N / Shift+N = next / previous to check · K = checked · "
             "PgUp/PgDn = plot · F = fit · C = close-up · F11 = full view · S = save & use"),
    'plots_wheel': "Shift+wheel = rotate (Ctrl+Shift fine) · Ctrl+wheel = width ±1 cm · Alt+wheel = length ±5 cm",
}


def _read_ortho(path, grid_crs, bounds, out_w, out_h, geographic):
    """RGB uint8 (out_h, out_w, 3) of the orthomosaic inside bounds (grid CRS)."""
    import rasterio
    from rasterio.crs import CRS
    from rasterio.enums import Resampling
    from rasterio.vrt import WarpedVRT
    from rasterio.windows import from_bounds
    want = None
    if grid_crs:
        for fn in (CRS.from_wkt, CRS.from_user_input):
            try:
                want = fn(grid_crs)
                break
            except Exception:
                pass
    if want is None and geographic:
        want = CRS.from_epsg(4326)
    with rasterio.open(path) as src:
        same = (want is None or src.crs is None or src.crs == want
                or (want.to_epsg() is not None and want.to_epsg() == src.crs.to_epsg()))
        vrt = None if same else WarpedVRT(src, crs=want, resampling=Resampling.bilinear)
        ds = vrt or src
        try:
            w = from_bounds(*bounds, ds.transform)
            bands = [1, 2, 3] if ds.count >= 3 else [1, 1, 1]
            a = ds.read(bands, window=w, out_shape=(3, out_h, out_w), boundless=True,
                        fill_value=0, resampling=Resampling.bilinear)
        finally:
            if vrt is not None:
                vrt.close()
        src_crs = src.crs
    a = a.astype(np.float32)
    if a.max() > 255 or (0 < a.max() <= 1.0):
        v = a[a > 0]
        lo, hi = (np.percentile(v, [2, 99.5]) if v.size else (0.0, 1.0))
        a = (a - lo) / max(hi - lo, 1e-9) * 255.0
    return np.ascontiguousarray(np.clip(a, 0, 255).astype(np.uint8).transpose(1, 2, 0)), src_crs


def _frame(P, along='long', ref=None):
    """(c, a_u, a_v, hl, hw) of a metric ring, a_u turned to agree with ref."""
    c, a_u, a_v, hl, hw = cr.plot_frame(P, along)
    if ref is not None and float(a_u @ ref) < 0:
        a_u, a_v = -a_u, -a_v
    return (c, a_u, a_v, hl, hw)


def _line_m(fr, v, angle_deg):
    c, a_u, a_v, hl, hw = fr
    t = math.tan(math.radians(angle_deg or 0.0))
    return c + a_v * (v - t * hl) - a_u * hl, c + a_v * (v + t * hl) + a_u * hl


def _seg_dist(px, py, ax, ay, bx, by):
    dx, dy = bx - ax, by - ay
    L2 = dx * dx + dy * dy or 1e-9
    t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / L2))
    return math.hypot(px - (ax + t * dx), py - (ay + t * dy))


def _pip(x, y, P):
    inside = False
    n = len(P)
    for i in range(n):
        x1, y1 = P[i]
        x2, y2 = P[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / ((y2 - y1) or 1e-12) + x1:
            inside = not inside
    return inside


def build_grid_editor(parent, grid_var, ortho_var, epsg_var, rows_n_var, on_saved,
                      log=print, helpers=None, on_crs=None, on_fix_grid=None, on_full=None):
    """The tab. grid_var / ortho_var / epsg_var / rows_n_var: the host's tk variables
    (grid file, RGB orthomosaic, output EPSG, crop rows per plot). on_saved(path) after a
    save; helpers: read_plot_file, pick_id_field, safe_name, reproject_rings,
    prj_wkt_for_epsg from the host. Returns the frame; frame.api drives it (tests)."""
    import tkinter as tk
    from tkinter import ttk, messagebox, filedialog
    from PIL import Image, ImageTk
    H = helpers or {}

    frm = ttk.Frame(parent)
    S = dict(path='', crs=None, recs=None, fields=None, ids=[], fidx={}, M=None, P=[], P0=[],
             fr=[], ref=None, rows=[], psel=set(), rsel=set(), mode='plots', undo=[], redo=[],
             actions=[], dirty=False, base=None, busy=False, chk={'rep': {}, 'order': [], 'done': set()},
             cur=None, last_wheel=0.0, autosave_t=time.time(), along='long', saved_path=None,
             report=None)
    ui = {}

    # ------------------------------------------------------------------ layout
    top = ttk.Frame(frm, padding=(6, 4, 6, 0))
    top.pack(fill='x')
    top.columnconfigure(1, weight=3)
    top.columnconfigure(5, weight=2)

    def browse(var, title, types):
        v = filedialog.askopenfilename(title=title, filetypes=types)
        if v:
            var.set(os.path.normpath(v))
            if var is grid_var:
                load()
            else:
                load_base()
    ttk.Label(top, text="Grid").grid(row=0, column=0, sticky='w')
    ttk.Entry(top, textvariable=grid_var).grid(row=0, column=1, sticky='ew', padx=(4, 2))
    ttk.Button(top, text="…", width=3, command=lambda: browse(
        grid_var, "Plot grid to edit", [("Plot boundaries", "*.shp *.geojson *.json")])).grid(row=0, column=2)
    ttk.Button(top, text="Load", width=6, command=lambda: load()).grid(row=0, column=3, padx=(2, 10))
    ttk.Label(top, text="RGB ortho").grid(row=0, column=4, sticky='w')
    ttk.Entry(top, textvariable=ortho_var).grid(row=0, column=5, sticky='ew', padx=(4, 2))
    ttk.Button(top, text="…", width=3, command=lambda: browse(
        ortho_var, "RGB orthomosaic GeoTIFF", [("GeoTIFF", "*.tif *.tiff")])).grid(row=0, column=6)
    ttk.Label(top, text="  save in EPSG").grid(row=0, column=7, sticky='w')
    ttk.Entry(top, textvariable=epsg_var, width=6).grid(row=0, column=8, padx=(4, 0))

    tb = ttk.Frame(frm, padding=(6, 3, 6, 2))
    tb.pack(fill='x')
    mode_var = tk.StringVar(value='plots')
    mf = ttk.Frame(tb)
    mf.pack(side='left')
    ttk.Label(mf, text="Edit:").pack(side='left')
    ttk.Radiobutton(mf, text="Plots (P)", value='plots', variable=mode_var,
                    command=lambda: set_mode(mode_var.get())).pack(side='left', padx=(4, 0))
    ttk.Radiobutton(mf, text="Rows (R)", value='rows', variable=mode_var,
                    command=lambda: set_mode(mode_var.get())).pack(side='left', padx=(4, 0))
    ttk.Separator(tb, orient='vertical').pack(side='left', fill='y', padx=8)
    ui['next'] = ttk.Button(tb, text="Next to check ▶", command=lambda: next_check(1))
    ui['next'].pack(side='left')
    ttk.Button(tb, text="Checked ✓", width=10, command=lambda: mark_checked()).pack(side='left', padx=(3, 0))
    ui['chk'] = ttk.Label(tb, text="", foreground='#c05a00')
    ui['chk'].pack(side='left', padx=(6, 0))
    ttk.Separator(tb, orient='vertical').pack(side='left', fill='y', padx=8)
    ttk.Label(tb, text="Rows/plot").pack(side='left')
    ttk.Spinbox(tb, from_=0, to=60, width=4, textvariable=rows_n_var).pack(side='left', padx=(3, 0))
    pitch_var = tk.StringVar(value='')
    ttk.Label(tb, text=" spacing cm").pack(side='left')
    ttk.Entry(tb, textvariable=pitch_var, width=5).pack(side='left', padx=(3, 4))
    ttk.Button(tb, text="Fixed rows", command=lambda: make_rows('count')).pack(side='left')
    ui['detect'] = ttk.Button(tb, text="Detect rows", command=lambda: make_rows('detect'))
    ui['detect'].pack(side='left', padx=(3, 0))
    ui['fix'] = ttk.Button(tb, text="Correct grid to rows…",
                           command=lambda: on_fix_grid() if on_fix_grid else None)
    ui['fix'].pack(side='left', padx=(3, 0))
    ttk.Separator(tb, orient='vertical').pack(side='left', fill='y', padx=8)
    ttk.Button(tb, text="Save & use (S)", command=lambda: save()).pack(side='right')
    full_var = tk.BooleanVar(value=False)
    ttk.Checkbutton(tb, text="Full view (F11)", variable=full_var,
                    command=lambda: set_full(full_var.get())).pack(side='right', padx=(0, 8))
    close_var = tk.BooleanVar(value=True)
    ttk.Checkbutton(tb, text="Close-up (C)", variable=close_var,
                    command=lambda: set_closeup(close_var.get())).pack(side='right', padx=(0, 6))

    body = ttk.Panedwindow(frm, orient='horizontal')
    body.pack(fill='both', expand=True, padx=4, pady=(0, 2))
    left = ttk.Frame(body)
    lst = tk.Listbox(left, width=17, exportselection=False, selectmode='extended',
                     font=('Consolas', 9), activestyle='none')
    lsb = ttk.Scrollbar(left, command=lst.yview)
    lst.configure(yscrollcommand=lsb.set)
    lst.pack(side='left', fill='both', expand=True)
    lsb.pack(side='left', fill='y')
    body.add(left, weight=0)
    cv_main = tk.Canvas(body, bg='#181818', highlightthickness=0, takefocus=1)
    body.add(cv_main, weight=5)
    cv_close = tk.Canvas(body, bg='#141414', highlightthickness=0, takefocus=1, width=380)
    body.add(cv_close, weight=2)

    status = ttk.Label(frm, anchor='w', padding=(6, 1))
    status.pack(fill='x')
    helpbar = tk.Label(frm, anchor='w', justify='left', fg='#556', font=('Segoe UI', 8),
                       padx=6, pady=1, wraplength=1500)
    helpbar.pack(fill='x')
    pbar = ttk.Progressbar(frm, mode='determinate')

    # ------------------------------------------------------------------ views
    class View(object):
        def __init__(self, cv, close=False):
            self.cv, self.close = cv, close
            self.scale, self.ox, self.oy = 1.0, 0.0, 0.0
            self.detail, self.dkey, self.dtimer = None, None, None
            self.photo = self.dphoto = None
            self.handles, self.frame = {}, None
            self.drag = None
            self.fitted = False

        def m2s(self, q):
            return q[0] * self.scale + self.ox, self.oy - q[1] * self.scale

        def s2m(self, sx, sy):
            return np.array([(sx - self.ox) / self.scale, (self.oy - sy) / self.scale])

        def size(self):
            return max(self.cv.winfo_width(), 50), max(self.cv.winfo_height(), 50)

        def fit_box(self, box, pad=30):
            x0, y0, x1, y1 = box
            w, h = self.size()
            if w < 60 or h < 60:
                w, h = (380, 500) if self.close else (1000, 620)
            else:
                self.fitted = True
            self.scale = min((w - 2 * pad) / max(x1 - x0, 1e-6), (h - 2 * pad) / max(y1 - y0, 1e-6))
            self.ox = w / 2 - (x0 + x1) / 2 * self.scale
            self.oy = h / 2 + (y0 + y1) / 2 * self.scale

        def bounds_m(self):
            w, h = self.size()
            a, b = self.s2m(0, h), self.s2m(w, 0)
            return a[0], a[1], b[0], b[1]

    VM, VC = View(cv_main), View(cv_close, close=True)
    views = (VM, VC)

    def view_of(cv):
        return VM if cv is cv_main else VC

    # ------------------------------------------------------------------ helpers
    def say(m, to_log=False):
        status.config(text=m)
        if to_log:
            log(m)

    def update_help():
        helpbar.config(text=HELP[S['mode']] + "\n" + HELP['both']
                       + ("   ·   " + HELP['plots_wheel'] if S['mode'] == 'plots' else ''))

    def bbox(idxs=None):
        idxs = range(len(S['P'])) if idxs is None else idxs
        pts = np.concatenate([S['P'][i] for i in idxs]) if len(idxs) else np.zeros((1, 2))
        (x0, y0), (x1, y1) = pts.min(0), pts.max(0)
        return x0, y0, x1, y1

    def rows_of(i):
        pid = S['ids'][i]
        return [k for k, r in enumerate(S['rows']) if r['Plot_ID'] == pid]

    def refresh_frame(i):
        old = S['fr'][i]
        S['fr'][i] = _frame(S['P'][i], S['along'], old[1] if old is not None else S['ref'])
        return S['fr'][i]

    def counts():
        c = {}
        for r in S['rows']:
            c[r['Plot_ID']] = c.get(r['Plot_ID'], 0) + 1
        return c

    # ------------------------------------------------------------------ history
    def snap():
        return ([p.copy() for p in S['P']], [dict(r) for r in S['rows']], list(S['fr']))

    def restore(sn):
        S['P'] = [p.copy() for p in sn[0]]
        S['rows'] = [dict(r) for r in sn[1]]
        S['fr'] = list(sn[2])
        S['rsel'] = {k for k in S['rsel'] if k < len(S['rows'])}

    def push(label):
        S['undo'].append((label, snap()))
        del S['undo'][:-UNDO_MAX]
        S['redo'] = []
        S['actions'].append(dict(t=_dt.datetime.now().isoformat(timespec='seconds'), action=label))
        S['dirty'] = True

    def undo(*_):
        if not S['undo']:
            say("Nothing to undo")
            return
        label, sn = S['undo'].pop()
        S['redo'].append((label, snap()))
        restore(sn)
        S['actions'].append(dict(t=_dt.datetime.now().isoformat(timespec='seconds'), action='undo: ' + label))
        S['dirty'] = True
        fill_list()
        redraw()
        say("Undone: %s  (%d more to undo, Ctrl+Y = redo)" % (label, len(S['undo'])))

    def redo(*_):
        if not S['redo']:
            say("Nothing to redo")
            return
        label, sn = S['redo'].pop()
        S['undo'].append((label, snap()))
        restore(sn)
        S['actions'].append(dict(t=_dt.datetime.now().isoformat(timespec='seconds'), action='redo: ' + label))
        S['dirty'] = True
        fill_list()
        redraw()
        say("Redone: " + label)

    # ------------------------------------------------------------------ loading
    def hist_dir(path=None):
        p = path or S['path']
        b = os.path.splitext(p)[0]
        if b.endswith('_edited'):
            b = b[:-len('_edited')]
        return b + '_edit_history'

    def load(path=None, quiet=False):
        p = (path or grid_var.get()).strip()
        if path:
            grid_var.set(path)
        if not (p and os.path.exists(p)):
            S.update(P=[], rows=[], ids=[])
            redraw()
            say("Choose a plot grid (made in 1a, or any .shp / .geojson) and press Load.")
            return False
        if S['dirty'] and S['P'] and p != S['path'] and not quiet:
            if not messagebox.askyesno("Edit grid & rows", "Discard the unsaved changes to\n%s?" % S['path']):
                return False
        try:
            plots, crs, fields = H['read_plot_file'](p)
        except Exception as e:
            messagebox.showerror("Edit grid & rows", "Could not read the plots:\n%s" % e)
            return False
        plots = [pl for pl in plots if len(pl['ring']) >= 3]
        if not plots:
            messagebox.showerror("Edit grid & rows", "No polygons in the file.")
            return False
        rings = []
        for pl in plots:
            r = [tuple(q[:2]) for q in pl['ring']]
            if len(r) > 3 and r[0] == r[-1]:
                r = r[:-1]
            rings.append(r)
        idf = H['pick_id_field'](fields)
        S['ids'] = [H['safe_name'](pl['props'].get(idf, i + 1)) if idf else str(i + 1)
                    for i, pl in enumerate(plots)]
        S['fidx'] = {pid: i for i, pid in enumerate(S['ids'])}
        S['path'], S['crs'], S['fields'] = p, crs, fields
        S['recs'] = None
        try:
            import shapefile
            with shapefile.Reader(p) as rdr:          # closed: the file may be saved over
                S['recs'] = (rdr.fields[1:], [list(rr) for rr in rdr.records()])
        except Exception:
            pass
        M = cr.Metric(rings)
        S['M'] = M
        S['P'] = [np.array([M.to_m(q) for q in r]) for r in rings]
        S['P0'] = [q.copy() for q in S['P']]
        S['fr'] = [None] * len(rings)
        S['ref'] = None
        for i in range(len(rings)):
            S['fr'][i] = _frame(S['P'][i], S['along'], S['ref'])
            if S['ref'] is None:
                S['ref'] = S['fr'][i][1]
        S.update(rows=[], psel=set(), rsel=set(), undo=[], redo=[], actions=[], dirty=False, cur=None,
                 report=None)
        # rows: <grid>_rows.shp
        rp = cr.rows_path_for(p)
        if os.path.exists(rp):
            try:
                S['rows'] = attach(cr.read_rows(rp))
            except Exception as e:
                log("[!] rows not read (%s): %s" % (rp, e))
        load_checks(p)
        fill_list()
        for v in views:
            v.detail = v.dkey = None
            v.fitted = False
        VM.fit_box(bbox())
        VC.fit_box(bbox())
        redraw()
        load_base()
        say("%d plots, %d crop rows from %s" % (len(S['P']), len(S['rows']), os.path.basename(p)), True)
        offer_autosave()
        return True

    def attach(rows):
        """v_off_m / angle_deg of row lines (world) in this editor's plot frames."""
        keep, lost = [], 0
        M = S['M']
        for r in rows:
            i = S['fidx'].get(str(r['Plot_ID']))
            if i is None:
                lost += 1
                continue
            c, a_u, a_v, hl, hw = S['fr'][i]
            p0, p1 = (M.to_m(q) for q in r['line'])
            mid, d = (p0 + p1) / 2 - c, p1 - p0
            if float(d @ a_u) < 0:
                d = -d
            r = dict(r)
            r['Plot_ID'] = str(r['Plot_ID'])
            r['v_off_m'] = float(mid @ a_v)
            r['angle_deg'] = math.degrees(math.atan2(float(d @ a_v), float(d @ a_u)))
            keep.append(r)
        if lost:
            log("[!] %d row line(s) belong to plots not in this grid - left out" % lost)
        cr.renumber(keep)
        return keep

    def load_checks(p):
        import plot_detect
        chk = {'rep': {}, 'order': [], 'done': set()}
        q = p
        for _ in range(8):
            chk['rep'] = plot_detect.read_report(plot_detect.report_path_for(q))
            b, e = os.path.splitext(q)
            if chk['rep'] or not b.endswith('_edited'):
                break
            q = b[:-len('_edited')] + e
        chk['order'] = [i for i, pid in enumerate(S['ids'])
                        if pid in chk['rep'] and chk['rep'][pid][0] < plot_detect.FLAG_BELOW]
        S['chk'] = chk
        upd_chk()

    def load_base():
        for v in views:
            v.detail = v.dkey = None
        S['base'] = None
        o = ortho_var.get().strip()
        if not (o and os.path.exists(o) and S['P']):
            redraw()
            return
        M = S['M']
        x0, y0, x1, y1 = bbox()
        mx, my = 0.08 * (x1 - x0) + 2, 0.08 * (y1 - y0) + 2
        bm = (x0 - mx, y0 - my, x1 + mx, y1 + my)
        b = (bm[0] / M.mx, bm[1] / M.my, bm[2] / M.mx, bm[3] / M.my)
        f = 3000.0 / max(bm[2] - bm[0], bm[3] - bm[1])
        ow, oh = max(1, int((bm[2] - bm[0]) * f)), max(1, int((bm[3] - bm[1]) * f))
        say("Reading the orthomosaic …")

        def job():
            try:
                img, src_crs = _read_ortho(o, S['crs'], b, ow, oh, M.geographic)
                S['base'] = (Image.fromarray(img), bm)
                frm.after(0, redraw)
                frm.after(0, lambda: say("Orthomosaic shown: %s" % os.path.basename(o)))
                if on_crs is not None and src_crs is not None:
                    try:
                        from rasterio.warp import transform as _tf
                        from rasterio.crs import CRS
                        gc = None
                        if S['crs']:
                            try:
                                gc = CRS.from_user_input(S['crs'])
                            except Exception:
                                gc = None
                        cx, cy = (b[0] + b[2]) / 2, (b[1] + b[3]) / 2
                        lo, la = _tf(gc or src_crs, 'EPSG:4326', [cx], [cy])
                        frm.after(0, lambda: on_crs(src_crs, (lo[0], la[0])))
                    except Exception:
                        pass
            except Exception as e:
                frm.after(0, lambda m=str(e): say("[!] orthomosaic: " + m, True))
        threading.Thread(target=job, daemon=True).start()

    def schedule_detail(v):
        if v.dtimer:
            frm.after_cancel(v.dtimer)
        v.dtimer = frm.after(200, lambda: update_detail(v))

    def update_detail(v):
        v.dtimer = None
        o = ortho_var.get().strip()
        if not (o and os.path.exists(o) and S['M']):
            return
        x0, y0, x1, y1 = v.bounds_m()
        if x1 - x0 > DETAIL_MAX_M:
            v.detail = None
            return
        M = S['M']
        key = tuple(round(q, 4) for q in (x0, y0, x1, y1))
        if v.dkey == key:
            return
        v.dkey = key
        w, h = v.size()
        b = (x0 / M.mx, y0 / M.my, x1 / M.mx, y1 / M.my)

        def job():
            try:
                img, _ = _read_ortho(o, S['crs'], b, w, h, M.geographic)
                if v.dkey == key:
                    v.detail = (Image.fromarray(img), (x0, y0, x1, y1))
                    frm.after(0, lambda: draw_view(v))
            except Exception:
                pass
        threading.Thread(target=job, daemon=True).start()

    # ------------------------------------------------------------------ drawing
    def sel_frame(idxs):
        """Oriented frame around the plots idxs: axis a along the first plot's long side."""
        P = S['P'][idxs[0]]
        best = (0.0, np.array([1.0, 0.0]))
        for j in range(len(P)):
            d = P[(j + 1) % len(P)] - P[j]
            L = math.hypot(*d)
            if L > best[0]:
                best = (L, d / L)
        ua = best[1]
        ub = np.array([-ua[1], ua[0]])
        pts = np.concatenate([S['P'][i] for i in idxs])
        A, B = pts @ ua, pts @ ub
        return ua, ub, A.min(), A.max(), B.min(), B.max()

    def update_handles(v):
        v.handles, v.frame = {}, None
        if S['mode'] != 'plots' or not S['psel']:
            return
        idxs = sorted(S['psel'])
        ua, ub, a0, a1, b0, b1 = fr = sel_frame(idxs)
        v.frame = fr
        Pm = lambda a, b: a * ua + b * ub
        am, bmid = (a0 + a1) / 2, (b0 + b1) / 2
        v.handles = {'a0b0': Pm(a0, b0), 'a1b0': Pm(a1, b0), 'a1b1': Pm(a1, b1), 'a0b1': Pm(a0, b1),
                     'a0': Pm(a0, bmid), 'a1': Pm(a1, bmid), 'b0': Pm(am, b0), 'b1': Pm(am, b1)}
        v.handles['rot'] = Pm(am, b0 - ROT_PX / v.scale)

    def draw_layer(v, layer):
        if layer is None:
            return None
        img, b = layer
        cw, ch = v.size()
        sx0, sy0 = v.m2s((b[0], b[3]))
        sx1, sy1 = v.m2s((b[2], b[1]))
        fw, fh = sx1 - sx0, sy1 - sy0
        iw, ih = img.size
        vx0, vy0, vx1, vy1 = max(sx0, 0), max(sy0, 0), min(sx1, cw), min(sy1, ch)
        if not (fw > 1 and fh > 1 and vx1 > vx0 and vy1 > vy0):
            return None
        box = (max(0, int((vx0 - sx0) / fw * iw)), max(0, int((vy0 - sy0) / fh * ih)),
               min(iw, max(int(math.ceil((vx1 - sx0) / fw * iw)), 1)),
               min(ih, max(int(math.ceil((vy1 - sy0) / fh * ih)), 1)))
        if not (box[2] > box[0] and box[3] > box[1]):
            return None
        dx0, dy0 = sx0 + box[0] / iw * fw, sy0 + box[1] / ih * fh
        dx1, dy1 = sx0 + box[2] / iw * fw, sy0 + box[3] / ih * fh
        dw, dh = max(1, int(round(dx1 - dx0))), max(1, int(round(dy1 - dy0)))
        if dw > 6 * cw or dh > 6 * ch:
            return None
        try:
            ph = ImageTk.PhotoImage(img.crop(box).resize((dw, dh), Image.BILINEAR))
        except (MemoryError, OSError, ValueError):
            return None
        v.cv.create_image(int(round(dx0)), int(round(dy0)), anchor='nw', image=ph)
        return ph

    def draw_view(v):
        cv = v.cv
        cv.delete('all')
        if not S['P']:
            cv.create_text(16, 16, anchor='nw', fill='#bbb', text=(
                "Choose a plot grid (1a saves one here) and the RGB orthomosaic." if not v.close
                else "Close-up of the current plot"))
            return
        v.photo = draw_layer(v, S['base'])
        if v.detail is not None:
            v.dphoto = draw_layer(v, v.detail)
        left = set(chk_left())
        x0, y0, x1, y1 = v.bounds_m()
        pad = 5.0
        for i, P in enumerate(S['P']):
            c = S['fr'][i][0]
            if not (x0 - pad - 10 <= c[0] <= x1 + pad + 10 and y0 - pad - 10 <= c[1] <= y1 + pad + 10):
                continue
            pts = [q for p in P for q in v.m2s(p)]
            sel = i in S['psel']
            col = COL['plot_sel'] if sel else (COL['check'] if i in left else COL['plot'])
            cv.create_polygon(pts, outline=col, fill='', width=2 if (sel or i in left or i == S['cur']) else 1,
                              dash=(4, 2) if (i == S['cur'] and not sel) else None)
            if v.scale > 6:
                sx, sy = v.m2s(c)
                cv.create_text(sx, sy, text=S['ids'][i], fill=COL['text_sel'] if sel else COL['text'],
                               font=('Segoe UI', 8))
        wid = 3 if v.scale > 150 else 2 if v.scale > 40 else 1
        fi = S['fidx']
        for k, r in enumerate(S['rows']):
            i = fi.get(r['Plot_ID'])
            if i is None:
                continue
            c = S['fr'][i][0]
            if not (x0 - 10 <= c[0] <= x1 + 10 and y0 - 10 <= c[1] <= y1 + 10):
                continue
            p0, p1 = _line_m(S['fr'][i], r['v_off_m'], r.get('angle_deg'))
            a, b = v.m2s(p0), v.m2s(p1)
            sel = k in S['rsel']
            col = COL['row_sel'] if sel else COL.get('row_' + r.get('source', 'edit'), COL['row_edit'])
            cv.create_line(a[0], a[1], b[0], b[1], fill=col, width=wid + (1 if sel else 0))
        # one selected plot: its corners (Ctrl+drag reshapes)
        if S['mode'] == 'plots' and len(S['psel']) == 1:
            for p in S['P'][next(iter(S['psel']))]:
                sx, sy = v.m2s(p)
                cv.create_oval(sx - 3, sy - 3, sx + 3, sy + 3, outline='#ffcc33', fill='#3a2a00')
        update_handles(v)
        if v.handles:
            Vh = {k: v.m2s(p) for k, p in v.handles.items()}
            cv.create_polygon([q for k in ('a0b0', 'a1b0', 'a1b1', 'a0b1') for q in Vh[k]],
                              outline=COL['frame'], fill='', dash=(5, 3))
            cv.create_line(*Vh['b0'], *Vh['rot'], fill=COL['frame'])
            for k, (sx, sy) in Vh.items():
                h = HPX / 2
                if k == 'rot':
                    cv.create_oval(sx - h - 1, sy - h - 1, sx + h + 1, sy + h + 1, fill='#ff8c00',
                                   outline='#5a2a00')
                else:
                    cv.create_rectangle(sx - h, sy - h, sx + h, sy + h, fill='white', outline='#003c5a')
        d = v.drag
        if d and d.get('kind') == 'band' and d.get('band'):
            bx0, by0, bx1, by1 = d['band']
            cv.create_rectangle(bx0, by0, bx1, by1, outline='#66ccff', dash=(4, 3))
        if v.close:
            cv.create_text(8, 8, anchor='nw', fill='#88aacc', font=('Segoe UI', 8),
                           text="close-up" + (": plot %s" % S['ids'][S['cur']] if S['cur'] is not None else ''))
        else:
            cv.create_text(8, 8, anchor='nw', fill='#80ff80' if S['mode'] == 'rows' else '#ffcc33',
                           font=('Segoe UI', 9, 'bold'), text="ROWS mode" if S['mode'] == 'rows' else "PLOTS mode")

    def redraw(*_):
        for v in views:
            if v is VC and not close_var.get():
                continue
            draw_view(v)
        if not S['busy']:
            status.config(text=status_text())

    def status_text():
        if not S['P']:
            return "No grid loaded"
        txt = "%d plots · %d rows · " % (len(S['P']), len(S['rows']))
        if S['mode'] == 'plots':
            txt += "%d plot(s) selected" % len(S['psel'])
            if S['psel']:
                ws = [2 * S['fr'][i][4] for i in S['psel']]
                ls = [2 * S['fr'][i][3] for i in S['psel']]
                txt += (" · W %.3f × L %.3f m" % (ws[0], ls[0]) if len(ws) == 1 else
                        " · W %.2f–%.2f × L %.2f–%.2f m" % (min(ws), max(ws), min(ls), max(ls)))
        else:
            txt += "%d row(s) selected" % len(S['rsel'])
            sp = sel_spacing()
            if sp:
                txt += " · spacing %.2f cm" % (100 * sp)
        txt += " · zoom %.0f px/m" % VM.scale
        if S['dirty']:
            txt += " · unsaved changes (%d steps; Ctrl+Z undo)" % len(S['undo'])
        return txt

    def sel_spacing():
        by = {}
        for k in S['rsel']:
            r = S['rows'][k]
            by.setdefault(r['Plot_ID'], []).append(r['v_off_m'])
        d = [np.median(np.diff(sorted(v))) for v in by.values() if len(v) > 1]
        return float(np.median(d)) if d else None

    # ------------------------------------------------------------------ list
    def fill_list():
        lst.delete(0, 'end')
        c = counts()
        vals = [v for v in c.values() if v]
        usual = max(set(vals), key=vals.count) if vals else 0
        left = set(chk_left())
        for i, pid in enumerate(S['ids']):
            n = c.get(pid, 0)
            flag = ' !' if i in left else ('  <' if (S['rows'] and n != usual) else '')
            lst.insert('end', "%-8s %2d%s" % (pid[:8], n, flag))
            if i in left:
                lst.itemconfig('end', foreground='#c05a00')
            elif flag:
                lst.itemconfig('end', foreground='#2060c0')
        sync_list()

    def sync_list():
        lst.selection_clear(0, 'end')
        for i in sorted(S['psel'])[:2000]:
            lst.selection_set(i)
        if S['cur'] is not None:
            lst.see(S['cur'])

    def on_list(_e=None):
        sel = [int(i) for i in lst.curselection()]
        if not sel:
            return
        S['psel'] = set(sel)
        if S['mode'] == 'rows':
            S['rsel'] = {k for i in sel for k in rows_of(i)}
        S['cur'] = sel[-1] if len(sel) == 1 or S['cur'] not in sel else S['cur']
        focus_close()
        if len(sel) == 1:
            zoom_main_to(sel[0])
        redraw()
    lst.bind('<<ListboxSelect>>', on_list)

    def focus_close():
        """Close-up view: the current plot (or the selection) with a margin."""
        if S['cur'] is None and not S['psel']:
            return
        idx = [S['cur']] if S['cur'] is not None else sorted(S['psel'])
        x0, y0, x1, y1 = bbox(idx)
        m = 0.15 * max(x1 - x0, y1 - y0) + 0.3
        VC.fit_box((x0 - m, y0 - m, x1 + m, y1 + m), pad=10)
        schedule_detail(VC)

    def zoom_main_to(i, span_plots=4.0):
        x0, y0, x1, y1 = bbox([i])
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        s = span_plots * max(x1 - x0, y1 - y0) / 2
        VM.fit_box((cx - s, cy - s, cx + s, cy + s))
        schedule_detail(VM)

    def step_plot(d):
        n = len(S['P'])
        if not n:
            return
        i = ((S['cur'] if S['cur'] is not None else -1) + d) % n
        S['cur'] = i
        S['psel'] = {i}
        if S['mode'] == 'rows':
            S['rsel'] = set(rows_of(i))
        focus_close()
        x0, y0, x1, y1 = VM.bounds_m()
        c = S['fr'][i][0]
        if not (x0 < c[0] < x1 and y0 < c[1] < y1):
            zoom_main_to(i)
        sync_list()
        redraw()

    # ------------------------------------------------------------------ checks
    def chk_left():
        return [i for i in S['chk']['order'] if i not in S['chk']['done']]

    def upd_chk():
        o = S['chk']['order']
        ui['chk'].config(text=("%d of %d to check" % (len(chk_left()), len(o))) if o else "")

    def next_check(d=1):
        left = chk_left()
        upd_chk()
        if not left:
            say("No plots left to check" if S['chk']['order'] else
                "This grid has no Auto-detect list (1a writes <grid>_detect.csv)")
            return
        cur = S['cur']
        j = (left.index(cur) + d) % len(left) if cur in left else (0 if d > 0 else len(left) - 1)
        i = left[j]
        S['cur'] = i
        S['psel'] = {i}
        if S['mode'] == 'rows':
            S['rsel'] = set(rows_of(i))
        zoom_main_to(i, 3.0)
        focus_close()
        sync_list()
        redraw()
        conf, why = S['chk']['rep'].get(S['ids'][i], (0.0, ''))
        say("Plot %s (%d of %d to check, confidence %.2f): %s - fix it, then Checked (K)"
            % (S['ids'][i], j + 1, len(left), conf, why or 'low confidence'))

    def mark_checked():
        targets = S['psel'] or ({S['cur']} if S['cur'] is not None else set())
        n = 0
        for i in targets:
            if i in S['chk']['order'] and i not in S['chk']['done']:
                S['chk']['done'].add(i)
                n += 1
        if n:
            S['actions'].append(dict(t=_dt.datetime.now().isoformat(timespec='seconds'),
                                     action='checked %s' % ','.join(S['ids'][i] for i in targets)))
            S['dirty'] = True
        upd_chk()
        fill_list()
        next_check(1)

    # ------------------------------------------------------------------ geometry edits
    def begin_geom(idxs):
        """Origins for a plot gesture: rings, frames and the rows' lines / offsets."""
        o = {}
        for i in idxs:
            rk = rows_of(i)
            o[i] = dict(P=S['P'][i].copy(), fr=S['fr'][i],
                        rows={k: (S['rows'][k]['v_off_m'], S['rows'][k].get('angle_deg') or 0.0) for k in rk})
        return o

    def apply_rows(i, o):
        """After plot i changed from origin o: its rows follow (offsets scaled to the new width)."""
        fr0 = o['fr']
        fr = _frame(S['P'][i], S['along'], fr0[1])
        S['fr'][i] = fr
        ratio = fr[4] / fr0[4] if fr0[4] > 1e-9 else 1.0
        for k, (v0, a0) in o['rows'].items():
            if k < len(S['rows']):
                S['rows'][k]['v_off_m'] = v0 * ratio
                S['rows'][k]['length_m'] = 2 * fr[3]

    def transform_plots(origins, fn):
        """fn(i, P0) -> new P for every plot in origins; rows follow."""
        for i, o in origins.items():
            S['P'][i] = fn(i, o['P'])
            apply_rows(i, o)

    def rot_about(P, c, t):
        ct, st = math.cos(t), math.sin(t)
        d = P - c
        return c + np.stack([d[:, 0] * ct - d[:, 1] * st, d[:, 0] * st + d[:, 1] * ct], 1)

    def targets_plots():
        return sorted(S['psel']) if S['psel'] else []

    def rotate_sel(deg, label=None, push_it=True):
        idx = targets_plots()
        if not idx:
            say("Select plots first (Ctrl+A = all)")
            return
        if push_it:
            push(label or "rotate %d plot(s)" % len(idx))
        pts = np.concatenate([S['P'][i] for i in idx])
        c = (pts.min(0) + pts.max(0)) / 2
        o = begin_geom(idx)
        t = math.radians(deg)
        transform_plots(o, lambda i, P: rot_about(P, c, t))
        redraw()

    def resize_axis(which, d, push_it=True):
        """Width (across the rows) or length of every selected plot + d metres, centred."""
        idx = targets_plots()
        if not idx:
            say("Select plots first (Ctrl+A = all)")
            return
        if push_it:
            push("%s %+.2f m, %d plot(s)" % (which, d, len(idx)))
        o = begin_geom(idx)

        def fn(i, P):
            c, a_u, a_v, hl, hw = o[i]['fr']
            ax, half = (a_v, hw) if which == 'width' else (a_u, hl)
            f = max(0.02, half + d / 2) / max(half, 1e-9)
            comp = (P - c) @ ax
            return P + np.outer(comp * (f - 1), ax)
        transform_plots(o, fn)
        redraw()

    def move_sel(dm, push_it=True, label='move'):
        if S['mode'] == 'plots':
            idx = targets_plots()
            if not idx:
                return False
            if push_it:
                push("%s %d plot(s)" % (label, len(idx)))
            o = begin_geom(idx)
            transform_plots(o, lambda i, P: P + dm)
        else:
            if not S['rsel']:
                return False
            if push_it:
                push("%s %d row(s)" % (label, len(S['rsel'])))
            for k in S['rsel']:
                r = S['rows'][k]
                a_v = S['fr'][S['fidx'][r['Plot_ID']]][2]
                r['v_off_m'] += float(dm @ a_v)
                if r.get('source') != 'edit':
                    r['source'] = 'edit'
        redraw()
        return True

    # ------------------------------------------------------------------ rows edits
    def tilt_rows(deg, push_it=True):
        if not S['rsel']:
            return
        if push_it:
            push("tilt %d row(s)" % len(S['rsel']))
        for k in S['rsel']:
            r = S['rows'][k]
            r['angle_deg'] = (r.get('angle_deg') or 0.0) + deg
            r['source'] = 'edit'
        redraw()

    def scale_spacing(f, push_it=True):
        if not S['rsel']:
            return
        if push_it:
            push("row spacing x%.3f" % f)
        by = {}
        for k in S['rsel']:
            by.setdefault(S['rows'][k]['Plot_ID'], []).append(k)
        for ks in by.values():
            m = float(np.mean([S['rows'][k]['v_off_m'] for k in ks]))
            for k in ks:
                r = S['rows'][k]
                r['v_off_m'] = m + (r['v_off_m'] - m) * f
                r['source'] = 'edit'
        redraw()

    def delete_rows():
        if S['mode'] != 'rows' or not S['rsel']:
            return
        push("delete %d row(s)" % len(S['rsel']))
        S['rows'] = [r for k, r in enumerate(S['rows']) if k not in S['rsel']]
        S['rsel'] = set()
        cr.renumber(S['rows'])
        fill_list()
        redraw()

    def add_row(i, q):
        c, a_u, a_v, hl, hw = S['fr'][i]
        pid = S['ids'][i]
        same = [S['rows'][k] for k in rows_of(i)]
        ang = float(np.median([r.get('angle_deg') or 0.0 for r in same])) if same else 0.0
        push("add row in plot %s" % pid)
        S['rows'].append(dict(Plot_ID=pid, row_idx=0, v_off_m=float((q - c) @ a_v), length_m=2 * hl,
                              angle_deg=ang, source='edit', contrast=float('nan'), line=[]))
        cr.renumber(S['rows'])
        S['rsel'] = {len(S['rows']) - 1}
        fill_list()
        redraw()

    def even():
        pids = {S['rows'][k]['Plot_ID'] for k in S['rsel']}
        if not pids:
            pids = {S['ids'][i] for i in S['psel']}
        if not pids:
            say("Select rows (or plots) first")
            return
        push("even spacing in %d plot(s)" % len(pids))
        for pid in pids:
            cr.even_spacing([r for r in S['rows'] if r['Plot_ID'] == pid])
        cr.renumber(S['rows'])
        redraw()

    def target_plot_idx():
        return sorted(S['psel']) if S['psel'] else list(range(len(S['P'])))

    def world_rings(idxs=None):
        M = S['M']
        idxs = range(len(S['P'])) if idxs is None else idxs
        return [[M.from_m(q) for q in S['P'][i]] for i in idxs]

    def make_rows(method):
        if not S['P'] or S['busy']:
            return
        idx = target_plot_idx()
        try:
            n = int(float(rows_n_var.get() or 0))
            pitch = float(pitch_var.get()) / 100.0 if pitch_var.get().strip() else None
        except ValueError:
            messagebox.showerror("Rows", "Rows per plot and spacing must be numbers.")
            return
        scope = ("the %d selected plot(s)" % len(idx)) if S['psel'] else "all %d plots" % len(idx)
        if method == 'count':
            if n <= 0:
                messagebox.showerror("Fixed rows", "Set the number of crop rows per plot.")
                return
            push("fixed rows (%d per plot) in %s" % (n, scope))
            ids = [S['ids'][i] for i in idx]
            S['rows'] = [r for r in S['rows'] if r['Plot_ID'] not in set(ids)]
            for i in idx:
                c, a_u, a_v, hl, hw = S['fr'][i]
                p = pitch or 2.0 * hw / n
                for kk in range(n):
                    S['rows'].append(dict(Plot_ID=S['ids'][i], row_idx=kk + 1,
                                          v_off_m=(kk - (n - 1) / 2.0) * p, length_m=2 * hl, angle_deg=0.0,
                                          source='count', contrast=float('nan'), line=[]))
            cr.renumber(S['rows'])
            S['rsel'] = set()
            fill_list()
            redraw()
            say("%d rows per plot in %s (%s)" % (n, scope, "spacing %.1f cm" % (pitch * 100) if pitch
                                                  else "spacing = plot width / rows"), True)
            return
        o = ortho_var.get().strip()
        if not (o and os.path.exists(o)):
            messagebox.showerror("Detect rows", "Detecting rows needs the RGB orthomosaic.")
            return
        S['busy'] = True
        ui['detect'].state(['disabled'])
        pbar.pack(fill='x', padx=6, pady=(0, 2), before=helpbar)
        pbar.configure(value=0, maximum=len(idx))
        rings, ids, crs = world_rings(idx), [S['ids'][i] for i in idx], S['crs']

        def job():
            try:
                rows, rep = cr.detect_rows_in_grid(
                    rings, ids, o, crs, rows_expected=n, pitch_m=pitch, along=S['along'],
                    log=lambda m: frm.after(0, lambda: say(m)),
                    progress=lambda a, b: frm.after(0, lambda: pbar.configure(value=a)))
                frm.after(0, lambda: detected(rows, rep, ids, scope))
            except Exception as e:
                frm.after(0, lambda m=str(e): (messagebox.showerror("Detect rows", m),
                                               detected(None, None, ids, scope)))
        threading.Thread(target=job, daemon=True).start()

    def detected(rows, rep, ids, scope):
        S['busy'] = False
        ui['detect'].state(['!disabled'])
        pbar.pack_forget()
        if rows is None:
            return
        push("detect rows in %s" % scope)
        keep = set(ids)
        S['rows'] = [r for r in S['rows'] if r['Plot_ID'] not in keep] + attach(rows)
        cr.renumber(S['rows'])
        S['report'] = rep
        S['rsel'] = set()
        ok = [d for d in rep if d['ok']]
        pit = [d['pitch_m'] for d in ok if d['pitch_m'] != '']
        fill_list()
        redraw()
        say(("Rows detected in %d/%d plots, median spacing %.1f cm" % (len(ok), len(rep), np.median(pit) * 100))
            if pit else "No rows detected.", True)

    # ------------------------------------------------------------------ hit tests
    def plot_at(q):
        for i in range(len(S['P']) - 1, -1, -1):
            c, a_u, a_v, hl, hw = S['fr'][i]
            d = q - c
            if abs(d @ a_u) <= hl * 1.05 + 0.02 and abs(d @ a_v) <= hw * 1.05 + 0.02 and \
                    _pip(q[0], q[1], S['P'][i]):
                return i
        return None

    def row_at(v, sx, sy, tol=7):
        best, bd = None, tol
        fi = S['fidx']
        for k, r in enumerate(S['rows']):
            i = fi.get(r['Plot_ID'])
            if i is None:
                continue
            p0, p1 = _line_m(S['fr'][i], r['v_off_m'], r.get('angle_deg'))
            (ax, ay), (bx, by) = v.m2s(p0), v.m2s(p1)
            d = _seg_dist(sx, sy, ax, ay, bx, by)
            if d < bd:
                best, bd = k, d
        return best

    def handle_at(v, sx, sy):
        best = None
        for k, p in v.handles.items():
            hx, hy = v.m2s(p)
            d = math.hypot(hx - sx, hy - sy)
            if d <= HPX and (best is None or d < best[0]):
                best = (d, k)
        return best[1] if best else None

    def vertex_at(v, sx, sy):
        if len(S['psel']) != 1:
            return None
        i = next(iter(S['psel']))
        for j, p in enumerate(S['P'][i]):
            hx, hy = v.m2s(p)
            if abs(hx - sx) <= 7 and abs(hy - sy) <= 7:
                return (i, j)
        return None

    # ------------------------------------------------------------------ mouse
    space = {'v': False}

    def on_press(e):
        v = view_of(e.widget)
        v.cv.focus_set()
        if not S['P']:
            return
        q = v.s2m(e.x, e.y)
        if space['v']:
            v.drag = dict(kind='pan', xy=(e.x, e.y))
            return
        st = e.state
        if S['mode'] == 'plots':
            if st & CTRL:
                vx = vertex_at(v, e.x, e.y)
                if vx is not None:
                    push("reshape plot %s" % S['ids'][vx[0]])
                    v.drag = dict(kind='vertex', vx=vx, o=begin_geom([vx[0]]))
                    return
            h = handle_at(v, e.x, e.y) if v.handles else None
            if h is not None:
                idx = sorted(S['psel'])
                ua, ub, a0, a1, b0, b1 = v.frame
                push(("rotate" if h == 'rot' else "resize") + " %d plot(s)" % len(idx))
                v.drag = dict(kind='handle', name=h, start=q, frame=v.frame, o=begin_geom(idx),
                              centre=((a0 + a1) / 2) * ua + ((b0 + b1) / 2) * ub)
                return
            i = plot_at(q)
            if i is not None:
                if st & (SHIFT | CTRL):
                    S['psel'] ^= {i}
                    S['cur'] = i
                    v.drag = None
                    sync_list()
                    redraw()
                    return
                if i not in S['psel']:
                    S['psel'] = {i}
                S['cur'] = i
                if not v.close:
                    focus_close()
                idx = sorted(S['psel'])
                push("move %d plot(s)" % len(idx))
                v.drag = dict(kind='move', start=q, o=begin_geom(idx), moved=False)
                sync_list()
                redraw()
                return
            if not (st & (SHIFT | CTRL)):
                S['psel'] = set()
            v.drag = dict(kind='band', band=(e.x, e.y, e.x, e.y))
            sync_list()
            redraw()
            return
        # rows mode
        if st & CTRL and not (st & SHIFT):
            k = row_at(v, e.x, e.y)
            if k is None:
                i = plot_at(q)
                if i is not None:
                    add_row(i, q)
                return
        k = row_at(v, e.x, e.y)
        if k is not None:
            if st & (SHIFT | CTRL):
                S['rsel'] ^= {k}
                redraw()
                return
            if k not in S['rsel']:
                S['rsel'] = {k}
            i = S['fidx'].get(S['rows'][k]['Plot_ID'])
            S['cur'] = i
            push("move %d row(s)" % len(S['rsel']))
            v.drag = dict(kind='rows', last=q, moved=False)
            redraw()
            return
        if not (st & (SHIFT | CTRL)):
            S['rsel'] = set()
        v.drag = dict(kind='band', band=(e.x, e.y, e.x, e.y))
        redraw()

    def on_motion(e):
        v = view_of(e.widget)
        d = v.drag
        if not d:
            return
        q = v.s2m(e.x, e.y)
        kd = d['kind']
        if kd == 'pan':
            v.ox += e.x - d['xy'][0]
            v.oy += e.y - d['xy'][1]
            d['xy'] = (e.x, e.y)
            draw_view(v)
            return
        if kd == 'move':
            dm = q - d['start']
            d['moved'] = d['moved'] or float(np.hypot(*dm)) * v.scale > 1
            transform_plots(d['o'], lambda i, P: P + dm)
            say("Move %d plot(s) %.2f m" % (len(d['o']), float(np.hypot(*dm))))
            redraw_fast()
            return
        if kd == 'vertex':
            d['moved'] = True
            i, j = d['vx']
            S['P'][i] = d['o'][i]['P'].copy()
            S['P'][i][j] = q
            apply_rows(i, d['o'][i])
            redraw_fast()
            return
        if kd == 'handle':
            d['moved'] = True
            apply_handle(d, q, e.state)
            redraw_fast()
            return
        if kd == 'rows':
            dm = q - d['last']
            d['last'] = q
            d['moved'] = True
            for k in S['rsel']:
                r = S['rows'][k]
                a_v = S['fr'][S['fidx'][r['Plot_ID']]][2]
                r['v_off_m'] += float(dm @ a_v)
                r['source'] = 'edit'
            redraw_fast()
            return
        if kd == 'band':
            x0, y0 = d['band'][:2]
            d['band'] = (x0, y0, e.x, e.y)
            draw_view(v)

    def redraw_fast():
        # both views during a drag (the close-up follows); no ortho re-read
        for v in views:
            if v is VC and not close_var.get():
                continue
            draw_view(v)

    def on_release(e):
        v = view_of(e.widget)
        d, v.drag = v.drag, None
        if not d:
            return
        kd = d['kind']
        if kd == 'pan':
            schedule_detail(v)
            return
        if kd in ('move', 'rows', 'handle', 'vertex') and not d.get('moved'):
            S['undo'].pop()
            S['actions'].pop()
            redraw()
            return
        if kd == 'rows':
            cr.renumber(S['rows'])
        if kd == 'band':
            x0, y0, x1, y1 = d['band']
            if abs(x1 - x0) > 3 and abs(y1 - y0) > 3:
                a, b = v.s2m(x0, y0), v.s2m(x1, y1)
                xmn, xmx = min(a[0], b[0]), max(a[0], b[0])
                ymn, ymx = min(a[1], b[1]), max(a[1], b[1])
                if S['mode'] == 'plots':
                    for i in range(len(S['P'])):
                        c = S['fr'][i][0]
                        if xmn <= c[0] <= xmx and ymn <= c[1] <= ymx:
                            S['psel'].add(i)
                    sync_list()
                else:
                    for k, r in enumerate(S['rows']):
                        i = S['fidx'].get(r['Plot_ID'])
                        if i is None:
                            continue
                        p0, p1 = _line_m(S['fr'][i], r['v_off_m'], r.get('angle_deg'))
                        m = (p0 + p1) / 2
                        if xmn <= m[0] <= xmx and ymn <= m[1] <= ymx:
                            S['rsel'].add(k)
            redraw()
            return
        if kd in ('handle', 'vertex', 'move'):
            focus_close()
        redraw()
        schedule_detail(VC)

    def apply_handle(d, q, st):
        ua, ub, a0, a1, b0, b1 = d['frame']
        name = d['name']
        each = bool(st & ALT)
        sym = bool(st & SHIFT)
        o = d['o']
        if name == 'rot':
            c = d['centre']
            s0, s1 = d['start'] - c, q - c
            t = math.remainder(math.atan2(s1[1], s1[0]) - math.atan2(s0[1], s0[0]), 2 * math.pi)
            t *= 0.1 if sym else 1.0

            def fn(i, P):
                return rot_about(P, P.mean(0) if each else c, t)
            transform_plots(o, fn)
            say("Rotate %.2f° %s%s%s" % (abs(math.degrees(t)), 'anticlockwise' if t > 0 else 'clockwise',
                                         ' (each plot on its own centre)' if each else '', ' - fine' if sym else ''))
            return
        proj = lambda p: (float(p @ ua), float(p @ ub))
        (sa0, sb0), (ma, mb) = proj(d['start']), proj(q)
        ma, mb = ma - sa0, mb - sb0
        sa = sb = 1.0
        ancA = ancB = None
        if 'a' in name:
            side = name[name.index('a') + 1]
            edge, opp = (a1, a0) if side == '1' else (a0, a1)
            ancA = (a0 + a1) / 2 if sym else opp
            if abs(edge - ancA) > 1e-9:
                sa = (edge + ma - ancA) / (edge - ancA)
        if 'b' in name:
            side = name[name.index('b') + 1]
            edge, opp = (b1, b0) if side == '1' else (b0, b1)
            ancB = (b0 + b1) / 2 if sym else opp
            if abs(edge - ancB) > 1e-9:
                sb = (edge + mb - ancB) / (edge - ancB)
        sa, sb = max(sa, 0.02), max(sb, 0.02)

        def fn(i, P):
            A, B = P @ ua, P @ ub
            if each:
                oa, ob = A.mean(), B.mean()
            else:
                oa = ancA if ancA is not None else 0.0
                ob = ancB if ancB is not None else 0.0
            A2, B2 = oa + (A - oa) * sa, ob + (B - ob) * sb
            return np.outer(A2, ua) + np.outer(B2, ub)
        transform_plots(o, fn)
        if len(o) == 1:
            i = next(iter(o))
            say("Plot %s: W %.3f × L %.3f m%s" % (S['ids'][i], 2 * S['fr'][i][4], 2 * S['fr'][i][3],
                                                 ' - symmetric' if sym else ''))
        else:
            say("%d plots, size ×%.3f along / ×%.3f across%s" % (len(o), sa, sb,
                                                                 ' (each plot on its own centre)' if each else ''))

    def on_double(e):
        v = view_of(e.widget)
        if S['mode'] != 'rows' or not S['P']:
            return
        i = plot_at(v.s2m(e.x, e.y))
        if i is None:
            return
        ks = set(rows_of(i))
        if e.state & (SHIFT | CTRL):
            S['rsel'] |= ks
        else:
            S['rsel'] = ks
        S['cur'] = i
        v.drag = None
        if not v.close:
            focus_close()
        redraw()
        say("Plot %s: %d rows selected" % (S['ids'][i], len(ks)))

    def on_pan_start(e):
        v = view_of(e.widget)
        v.cv.focus_set()
        v.drag = dict(kind='pan', xy=(e.x, e.y))

    def on_wheel(e):
        v = view_of(e.widget)
        notches = (e.delta / 120.0) if e.delta else 0
        if not notches:
            return
        st = e.state
        now = time.monotonic()
        new_gesture = now - S['last_wheel'] > 1.0
        if st & (SHIFT | CTRL | ALT) and S['P']:
            if S['mode'] == 'plots' and S['psel']:
                S['last_wheel'] = now
                if st & SHIFT:
                    deg = notches * (0.1 if st & CTRL else 0.5)
                    rotate_sel(deg, "rotate (wheel)", push_it=new_gesture)
                    say("Rotated %d plot(s) %.1f° %s (Shift+wheel; Ctrl+Shift = 0.1°)"
                        % (len(S['psel']), abs(deg), 'anticlockwise' if deg > 0 else 'clockwise'))
                elif st & ALT:
                    resize_axis('length', 0.05 * notches, push_it=new_gesture)
                elif st & CTRL:
                    resize_axis('width', 0.01 * notches, push_it=new_gesture)
                return
            if S['mode'] == 'rows' and S['rsel']:
                S['last_wheel'] = now
                if st & SHIFT:
                    tilt_rows(0.2 * notches, push_it=new_gesture)
                elif st & CTRL:
                    scale_spacing(1.0 + 0.01 * notches, push_it=new_gesture)
                status.config(text=status_text())
                return
        f = 1.2 ** notches
        q = v.s2m(e.x, e.y)
        v.scale *= f
        v.ox = e.x - q[0] * v.scale
        v.oy = e.y + q[1] * v.scale
        draw_view(v)
        schedule_detail(v)
        status.config(text=status_text())

    # ------------------------------------------------------------------ modes / keys
    def set_mode(m):
        if m == S['mode']:
            return
        S['mode'] = m
        mode_var.set(m)
        if m == 'rows':
            if S['psel'] and not S['rsel']:
                S['rsel'] = {k for i in S['psel'] for k in rows_of(i)}
        else:
            if S['rsel'] and not S['psel']:
                S['psel'] = {S['fidx'][S['rows'][k]['Plot_ID']] for k in S['rsel']
                             if S['rows'][k]['Plot_ID'] in S['fidx']}
                sync_list()
        update_help()
        redraw()

    def select_all():
        if S['mode'] == 'plots':
            S['psel'] = set(range(len(S['P'])))
            sync_list()
        else:
            S['rsel'] = set(range(len(S['rows'])))
        redraw()

    def clear_sel():
        S['psel'], S['rsel'] = set(), set()
        sync_list()
        redraw()

    def arrow(e, dx, dy):
        step = 0.05 if e.state & SHIFT else 0.01
        dm = np.array([dx, dy], float) * step
        if not move_sel(dm, push_it=True, label='nudge'):
            v = view_of(e.widget)
            v.ox -= 60 * dx
            v.oy += 60 * dy
            draw_view(v)
            schedule_detail(v)
        return 'break'

    def fit_all():
        VM.fit_box(bbox())
        schedule_detail(VM)
        focus_close()
        redraw()

    def set_closeup(on):
        close_var.set(on)
        panes = body.panes()
        if on and str(cv_close) not in [str(p) for p in panes]:
            body.add(cv_close, weight=2)
            frm.after(50, lambda: (focus_close(), redraw()))
        elif not on and str(cv_close) in [str(p) for p in panes]:
            body.forget(cv_close)
        redraw()

    def set_full(on):
        full_var.set(on)
        if on:
            top.pack_forget()                     # the file row; the host hides its banner / log
        else:
            top.pack(fill='x', before=tb)
        if on_full is not None:
            try:
                on_full(on)
            except Exception:
                pass
        frm.after(80, redraw)

    for cv in (cv_main, cv_close):
        cv.bind('<Enter>', lambda e: e.widget.focus_set())
        cv.bind('<ButtonPress-1>', on_press)
        cv.bind('<B1-Motion>', on_motion)
        cv.bind('<ButtonRelease-1>', on_release)
        cv.bind('<Double-Button-1>', on_double)
        for b in ('2', '3'):
            cv.bind('<ButtonPress-%s>' % b, on_pan_start)
            cv.bind('<B%s-Motion>' % b, on_motion)
            cv.bind('<ButtonRelease-%s>' % b, on_release)
        cv.bind('<MouseWheel>', on_wheel)
        cv.bind('<Configure>', lambda e: (redraw(), schedule_detail(view_of(e.widget))))
        cv.bind('<KeyPress-space>', lambda e: space.__setitem__('v', True))
        cv.bind('<KeyRelease-space>', lambda e: space.__setitem__('v', False))
        cv.bind('<Control-a>', lambda e: select_all())
        cv.bind('<Control-A>', lambda e: select_all())
        cv.bind('<Escape>', lambda e: clear_sel())
        cv.bind('<Control-z>', undo)
        cv.bind('<Control-Z>', redo)                  # Ctrl+Shift+Z
        cv.bind('<Control-y>', redo)
        cv.bind('<Control-s>', lambda e: save())
        for k_, fn_ in (('p', lambda e: set_mode('plots')), ('r', lambda e: set_mode('rows')),
                        ('f', lambda e: fit_all()), ('k', lambda e: mark_checked()),
                        ('e', lambda e: even() if S['mode'] == 'rows' else None),
                        ('c', lambda e: set_closeup(not close_var.get())),
                        ('s', lambda e: save())):
            cv.bind('<KeyPress-%s>' % k_, fn_)
            cv.bind('<KeyPress-%s>' % k_.upper(), fn_)
        cv.bind('<KeyPress-n>', lambda e: next_check(1))
        cv.bind('<KeyPress-N>', lambda e: next_check(-1))
        cv.bind('<Tab>', lambda e: (set_mode('rows' if S['mode'] == 'plots' else 'plots'), 'break')[1])
        cv.bind('<Delete>', lambda e: delete_rows())
        cv.bind('<BackSpace>', lambda e: delete_rows())
        cv.bind('<Prior>', lambda e: step_plot(-1))
        cv.bind('<Next>', lambda e: step_plot(1))
        cv.bind('<F11>', lambda e: set_full(not full_var.get()))
        cv.bind('<Left>', lambda e: arrow(e, -1, 0))
        cv.bind('<Right>', lambda e: arrow(e, 1, 0))
        cv.bind('<Up>', lambda e: arrow(e, 0, 1))
        cv.bind('<Down>', lambda e: arrow(e, 0, -1))
        cv.bind('<Shift-Left>', lambda e: arrow(e, -1, 0))
        cv.bind('<Shift-Right>', lambda e: arrow(e, 1, 0))
        cv.bind('<Shift-Up>', lambda e: arrow(e, 0, 1))
        cv.bind('<Shift-Down>', lambda e: arrow(e, 0, -1))
    lst.bind('<Prior>', lambda e: (step_plot(-1), 'break')[1])
    lst.bind('<Next>', lambda e: (step_plot(1), 'break')[1])

    # ------------------------------------------------------------------ save / history
    def out_path():
        b, e = os.path.splitext(S['path'])
        return S['path'] if b.endswith('_edited') and e.lower() == '.shp' else b + '_edited.shp'

    def rows_world():
        M = S['M']
        out = []
        for r in S['rows']:
            i = S['fidx'].get(r['Plot_ID'])
            if i is None:
                continue
            p0, p1 = _line_m(S['fr'][i], r['v_off_m'], r.get('angle_deg'))
            rr = dict(r)
            rr['line'] = [M.from_m(p0), M.from_m(p1)]
            rr['v_off_m'] = round(float(r['v_off_m']), 4)
            rr['angle_deg'] = round(float(r.get('angle_deg') or 0.0), 3)
            rr['length_m'] = round(2 * S['fr'][i][3], 3)
            out.append(rr)
        cr.renumber(out)
        return out

    def snapshot_files(outp, hd, tag):
        os.makedirs(hd, exist_ok=True)
        b = os.path.splitext(outp)[0]
        rb = os.path.splitext(cr.rows_path_for(outp))[0]
        for base in (b, rb):
            for ext in ('.shp', '.shx', '.dbf', '.prj', '.cpg', '.csv'):
                if os.path.exists(base + ext):
                    shutil.copy2(base + ext, os.path.join(hd, tag + '_' + os.path.basename(base) + ext))

    def save(quiet=False):
        if not S['P']:
            return None
        import shapefile
        outp = out_path()
        hd = hist_dir()
        stamp = _dt.datetime.now().strftime('%Y%m%d_%H%M%S')
        try:
            if os.path.exists(outp):                 # keep the version being replaced
                snapshot_files(outp, hd, stamp + '_before')
            rings = world_rings()
            dst = str((epsg_var.get() if epsg_var is not None else '') or '').strip()
            src_crs = S['crs'] or ('EPSG:4326' if S['M'].geographic else None)
            wr, prj_txt = rings, None
            rows = rows_world()
            rlines = [r['line'] for r in rows]
            if dst.isdigit() and src_crs:
                from rasterio.crs import CRS as _C
                if _C.from_user_input(src_crs) != _C.from_epsg(int(dst)):
                    wr = H['reproject_rings'](rings, src_crs, dst)
                    rlines = H['reproject_rings'](rlines, src_crs, dst)
                prj_txt = H['prj_wkt_for_epsg'](dst)
            elif dst:
                log("[!] output CRS '%s' not used (input CRS unknown or not an EPSG number) - saved in "
                    "the input's CRS" % dst)
            tmp = outp if outp != S['path'] else os.path.splitext(outp)[0] + '__tmp.shp'
            w = shapefile.Writer(tmp, shapeType=shapefile.POLYGON)
            if S['recs'] is not None:
                for f in S['recs'][0]:
                    w.field(*f)
            else:
                w.field('Plot_ID', 'C', 40)
            for i, r in enumerate(wr):
                ring = [list(p) for p in r]
                s = sum(x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(ring, ring[1:] + ring[:1]))
                if s > 0:
                    ring.reverse()                   # shapefile outer rings are clockwise
                w.poly([ring + [ring[0]]])
                if S['recs'] is not None and i < len(S['recs'][1]):
                    w.record(*S['recs'][1][i])
                else:
                    w.record(S['ids'][i])
            w.close()
            prj_src = os.path.splitext(S['path'])[0] + '.prj'
            prj_old = open(prj_src).read() if os.path.exists(prj_src) else None
            if tmp != outp:
                for ext in ('.shp', '.shx', '.dbf'):
                    os.replace(os.path.splitext(tmp)[0] + ext, os.path.splitext(outp)[0] + ext)
            if prj_txt or prj_old:
                with open(os.path.splitext(outp)[0] + '.prj', 'w') as f:
                    f.write(prj_txt or prj_old)
            rp = cr.rows_path_for(outp)
            if rows:
                for r, ln in zip(rows, rlines):
                    r['line'] = [tuple(p) for p in ln]
                cr.write_rows(rp, rows, prj_from=outp, report=S.get('report'))
            elif os.path.exists(rp):
                for ext in ('.shp', '.shx', '.dbf', '.prj', '.csv'):
                    if os.path.exists(os.path.splitext(rp)[0] + ext):
                        os.remove(os.path.splitext(rp)[0] + ext)
            if S['chk']['rep']:
                import plot_detect
                outr = []
                for i, pid in enumerate(S['ids']):
                    conf, why = S['chk']['rep'].get(pid, (1.0, ''))
                    if i in S['chk']['done']:
                        conf, why = 1.0, 'checked in 1b'
                    outr.append({'props': {'Plot_ID': pid, 'Range': '', 'Row': ''}, 'conf': conf,
                                 'flags': [why] if why else [], 'cover': None,
                                 'shift_across_m': None, 'shift_along_m': None})
                plot_detect.write_report(plot_detect.report_path_for(outp), {'plots': outr})
            snapshot_files(outp, hd, stamp)
            hj = os.path.join(hd, 'history.json')
            try:
                with open(hj) as f:
                    hist = json.load(f)
            except Exception:
                hist = []
            hist.append(dict(saved=stamp, grid=outp, rows=rp if rows else None, source=S['path'],
                             plots=len(S['P']), rows_n=len(rows),
                             checked=[S['ids'][i] for i in sorted(S['chk']['done'])],
                             epsg=dst or None, actions=S['actions']))
            with open(hj, 'w') as f:
                json.dump(hist, f, indent=1)
            asv = os.path.join(hd, 'autosave.json')
            if os.path.exists(asv):
                os.remove(asv)
        except Exception as e:
            messagebox.showerror("Save", "Could not save:\n%s" % e)
            return None
        log("Edited grid saved: %s (%d plots%s; %s); history: %s"
            % (outp, len(S['P']), ", %d rows -> %s" % (len(rows), os.path.basename(rp)) if rows else '',
               ("EPSG:%s" % dst) if prj_txt else 'input CRS', hd))
        S['actions'] = []
        S['dirty'] = False
        S['saved_path'] = outp
        if outp != S['path']:
            # continue editing the saved file (its own records / CRS), keep the view
            keep = (VM.scale, VM.ox, VM.oy, S['mode'], set(S['psel']), set(S['chk']['done']),
                    S['undo'], S['redo'], S['cur'])
            same_space = wr is rings                 # not reprojected: undo steps stay valid
            S['dirty'] = False
            if on_saved is not None:
                on_saved(outp)
            grid_var.set(outp)
            load(outp, quiet=True)
            VM.scale, VM.ox, VM.oy, m, ps, done, und, red, cur = keep
            S['psel'], S['cur'] = ps, cur
            if same_space and len(S['P']) == len(und[-1][1][0] if und else S['P']):
                S['undo'], S['redo'] = und, red
            S['chk']['done'] |= done
            set_mode(m)
            upd_chk()
            fill_list()
            redraw()
        elif on_saved is not None:
            on_saved(outp)
        say("Saved %s (+ rows, history in %s)" % (os.path.basename(outp), os.path.basename(hd)))
        if not quiet:
            messagebox.showinfo("Edit grid & rows", "Saved:\n%s\n%s\n\nHistory (all versions + what was "
                                "done): %s\n\nPlot extraction (tab 3) now uses this grid."
                                % (outp, rp if rows else '(no crop rows)', hd))
        return outp

    def autosave_tick():
        try:
            if S['dirty'] and S['P'] and time.time() - S['autosave_t'] > AUTOSAVE_S:
                S['autosave_t'] = time.time()
                hd = hist_dir()
                os.makedirs(hd, exist_ok=True)
                with open(os.path.join(hd, 'autosave.json'), 'w') as f:
                    json.dump(dict(grid=S['path'], t=time.time(), rings=world_rings(),
                                   rows=[dict((k, v) for k, v in r.items() if k != 'contrast')
                                         for r in rows_world()],
                                   checked=[S['ids'][i] for i in S['chk']['done']], actions=S['actions']), f)
        except Exception as e:
            log("[!] autosave: %s" % e)
        frm.after(15000, autosave_tick)
    frm.after(15000, autosave_tick)

    def offer_autosave():
        asv = os.path.join(hist_dir(), 'autosave.json')
        if not os.path.exists(asv):
            return
        try:
            with open(asv) as f:
                a = json.load(f)
            if os.path.normcase(a.get('grid', '')) != os.path.normcase(S['path']) or \
                    len(a.get('rings', [])) != len(S['P']):
                return
            if a.get('t', 0) <= os.path.getmtime(S['path']):
                return
            when = _dt.datetime.fromtimestamp(a['t']).strftime('%d %b %H:%M')
            if not messagebox.askyesno("Unsaved edits found", "There are unsaved edits of this grid from %s "
                                       "(%d steps). Restore them?" % (when, len(a.get('actions', [])))):
                return
            push("restore autosave of %s" % when)
            M = S['M']
            S['P'] = [np.array([M.to_m(q) for q in r]) for r in a['rings']]
            for i in range(len(S['P'])):
                S['fr'][i] = _frame(S['P'][i], S['along'], S['fr'][i][1])
            rows = [dict(r, line=[tuple(p) for p in r['line']], contrast=float('nan')) for r in a.get('rows', [])]
            S['rows'] = attach(rows)
            S['chk']['done'] = {S['fidx'][p] for p in a.get('checked', []) if p in S['fidx']}
            S['actions'] = a.get('actions', []) + S['actions']
            upd_chk()
            fill_list()
            redraw()
            say("Unsaved edits restored - Save & use (S) to keep them", True)
        except Exception as e:
            log("[!] autosave not restored: %s" % e)

    update_help()
    frm.api = dict(S=S, load=load, save=save, set_mode=set_mode, select_all=select_all, clear=clear_sel,
                   rotate=rotate_sel, resize=resize_axis, move=move_sel, tilt=tilt_rows, spacing=scale_spacing,
                   make_rows=make_rows, even=even, delete_rows=delete_rows, add_row=add_row, undo=undo,
                   redo=redo, next_check=next_check, mark_checked=mark_checked, step_plot=step_plot,
                   views=(VM, VC), apply_handle=apply_handle, begin_geom=begin_geom, push=push,
                   fix_btn=ui['fix'], set_full=set_full, set_closeup=set_closeup, load_base=load_base,
                   rows_world=rows_world, world_rings=world_rings, redraw=redraw, on_press=on_press,
                   on_motion=on_motion, on_release=on_release, update_handles=update_handles)
    return frm
