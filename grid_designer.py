"""
Grid Designer — click the 4 corners of a field trial on an orthomosaic and
write a plot-wise grid shapefile.

Pure tkinter + rasterio + pyshp + numpy + PIL: no geopandas, no shapely, no
PyQt, so it drops straight into the PlotExtractor app without new deps.

The UI works in the RASTER's own CRS as world coordinates, so nothing is ever
reprojected — a corner clicked on screen is converted with the raster transform
and written out with the raster's WKT as the .prj sidecar.

Public API
----------
build_grid_designer(parent, on_saved=None, log=print, ortho_path='',
                    crs_hint='')   -> ttk.Frame (embeddable, e.g. Notebook tab)
open_grid_designer(parent, on_saved=None, log=print, ortho_path='',
                   crs_hint='')    -> Toplevel wrapping the same frame
"""

import json
import math
import os

# Label sequence for each supported click order. The dict keys are exactly the
# strings shown in the toolbar dropdown.
CLICK_ORDERS = {
    'BL -> BR -> TR -> TL': ('BL', 'BR', 'TR', 'TL'),
    'TL -> TR -> BR -> BL': ('TL', 'TR', 'BR', 'BL'),
}

# Anything below this many seconds for the display read is considered normal;
# slower usually means a striped GeoTIFF with no overviews.
SLOW_READ_S = 6.0

# Auto-detect confidence below this = "check this plot" (plot_detect.FLAG_BELOW)
CHECK_BELOW = 0.5


# --------------------------------------------------------------------------
# Grid maths (ported from phenoapp/core/grid_gen.py, shapely-free)
# --------------------------------------------------------------------------
def _slot_edges(n, size, gap):
    """Fractional [start, end] positions of each of `n` plots along [0, 1],
    given a repeating (plot `size`, `gap`) pattern. The alleys between plots
    keep their proportion of the total span, which is what lets fit-mode
    stretch to the clicked quad while still honouring the plot:gap ratio."""
    n = max(int(n), 1)
    size = max(float(size), 1e-9)
    gap = max(float(gap), 0.0)
    total = n * size + (n - 1) * gap
    if total <= 0:
        total = 1.0
    edges, pos = [], 0.0
    for _ in range(n):
        edges.append((pos / total, (pos + size) / total))
        pos += size + gap
    return edges


def _bilinear(bl, br, tr, tl, u, v):
    """Point at parametric (u, v) inside the quad; u runs BL->BR, v BL->TL."""
    return ((1 - u) * (1 - v) * bl[0] + u * (1 - v) * br[0]
            + u * v * tr[0] + (1 - u) * v * tl[0],
            (1 - u) * (1 - v) * bl[1] + u * (1 - v) * br[1]
            + u * v * tr[1] + (1 - u) * v * tl[1])


def _attrs(b, r):
    """Attribute dict for the plot at range index b, row index r (0-based)."""
    return {
        'Plot_ID': (b + 1) * 1000 + (r + 1),
        'B/R': "Rg%dRw%d" % (b + 1, r + 1),
        'Range': b + 1,
        'Row': r + 1,
        'Bank': b + 1,          # kept equal to Range for back-compatibility
    }


def generate_grid_from_corners(corners, n_ranges, n_rows, plot_w, plot_l,
                               gap_row, gap_range, fit_to_corners=False,
                               mpx=1.0, mpy=1.0):
    """Build the plot grid for a trial whose 4 corners are `corners`, given in
    BL, BR, TR, TL order and in world (raster CRS) coordinates.

    Returns a list of dicts: {'ring': [(x, y) x4], 'props': {...}} in
    range-major order, with props exactly Plot_ID / 'B/R' / Range / Row / Bank.

    mpx / mpy are metres per world unit on the x / y axis. They are 1.0 for a
    projected CRS; for a geographic one, pass the local metres-per-degree so
    the metre dimensions below stay true on the ground. The whole construction
    happens in that metric space and is mapped back at the end, which keeps the
    rotation a true rotation instead of a shear.

    fit_to_corners=True stretches the whole grid to fill the clicked quad
    (plot_w / plot_l / gaps then act only as ratios); False builds exact metre
    dimensions rotated onto the BL->BR direction and anchored at BL.
    """
    if corners is None or len(corners) != 4:
        raise ValueError("Need exactly 4 corners (BL, BR, TR, TL)")
    n_ranges = max(int(n_ranges), 1)
    n_rows = max(int(n_rows), 1)
    mpx = float(mpx) or 1.0
    mpy = float(mpy) or 1.0

    # Everything is computed in metres, then divided back into world units.
    bl, br, tr, tl = [(float(c[0]) * mpx, float(c[1]) * mpy) for c in corners]

    if fit_to_corners:
        u_edges = _slot_edges(n_rows, plot_w, gap_row)      # along BL->BR
        v_edges = _slot_edges(n_ranges, plot_l, gap_range)  # along BL->TL
        out = []
        for b, (v0, v1) in enumerate(v_edges):
            for r, (u0, u1) in enumerate(u_edges):
                ring = [_bilinear(bl, br, tr, tl, u0, v0),
                        _bilinear(bl, br, tr, tl, u1, v0),
                        _bilinear(bl, br, tr, tl, u1, v1),
                        _bilinear(bl, br, tr, tl, u0, v1)]
                out.append({'ring': [(p[0] / mpx, p[1] / mpy) for p in ring],
                            'props': _attrs(b, r)})
        return out

    # Exact-size mode: orientation comes from the bottom edge BL -> BR.
    rvx, rvy = br[0] - bl[0], br[1] - bl[1]
    row_len = math.hypot(rvx, rvy)
    if row_len <= 0:
        raise ValueError("BL and BR are the same point")
    bvx, bvy = tl[0] - bl[0], tl[1] - bl[1]
    if math.hypot(bvx, bvy) <= 0:
        raise ValueError("BL and TL are the same point")
    ca, sa = rvx / row_len, rvy / row_len       # cos/sin of the row bearing
    plot_w = float(plot_w)
    plot_l = float(plot_l)
    gap_row = float(gap_row)
    gap_range = float(gap_range)

    out = []
    for b in range(n_ranges):
        for r in range(n_rows):
            x0 = r * (plot_w + gap_row)
            y0 = b * (plot_l + gap_range)
            local = [(x0, y0), (x0 + plot_w, y0),
                     (x0 + plot_w, y0 + plot_l), (x0, y0 + plot_l)]
            ring = []
            for lx, ly in local:
                mx = bl[0] + lx * ca - ly * sa
                my = bl[1] + lx * sa + ly * ca
                ring.append((mx / mpx, my / mpy))
            out.append({'ring': ring, 'props': _attrs(b, r)})
    return out


def measure_plot_size(ring, mpx=1.0, mpy=1.0):
    """(width, length) of one plot ring in METRES: width across rows is the
    p00->p10 edge, length along the range is the p00->p01 edge. Averaged with
    the opposite edge so a slightly sheared fit-mode plot still reads sanely."""
    p = [(x * mpx, y * mpy) for x, y in ring[:4]]
    if len(p) < 4:
        return 0.0, 0.0

    def d(a, b):
        return math.hypot(p[b][0] - p[a][0], p[b][1] - p[a][1])
    return (d(0, 1) + d(3, 2)) / 2.0, (d(0, 3) + d(1, 2)) / 2.0


def metres_per_unit(crs, centre_lat):
    """Metres per CRS unit on (x, y). 1.0 / 1.0 for a projected CRS; for a
    geographic one, the local degree lengths at `centre_lat`."""
    try:
        geographic = bool(crs is not None and crs.is_geographic)
    except Exception:
        geographic = False
    if not geographic:
        return 1.0, 1.0
    lat = max(-89.5, min(89.5, float(centre_lat)))
    return 111320.0 * math.cos(math.radians(lat)), 110540.0


# --------------------------------------------------------------------------
# Writers
# --------------------------------------------------------------------------
def write_grid_shapefile(path, plots, crs=None):
    """Write `plots` (as returned by generate_grid_from_corners) to a polygon
    shapefile plus a .prj holding the CRS WKT. Rings are closed on write."""
    import shapefile
    w = shapefile.Writer(path, shapeType=shapefile.POLYGON)
    try:
        w.field('Plot_ID', 'N', 10, 0)
        w.field('B/R', 'C', 24)
        w.field('Range', 'N', 6, 0)
        w.field('Row', 'N', 6, 0)
        w.field('Bank', 'N', 6, 0)
        for pl in plots:
            ring = [list(pt) for pt in pl['ring']]
            # The shapefile spec wants outer rings CLOCKWISE; a counter-clockwise
            # ring is legally a hole, and some readers do treat it that way.
            s = 0.0
            for (x0, y0), (x1, y1) in zip(ring, ring[1:] + ring[:1]):
                s += x0 * y1 - x1 * y0
            if s > 0:                       # positive = counter-clockwise
                ring.reverse()
            if ring[0] != ring[-1]:
                ring.append(list(ring[0]))
            w.poly([ring])
            pr = pl['props']
            w.record(pr['Plot_ID'], pr['B/R'], pr['Range'],
                     pr['Row'], pr['Bank'])
    finally:
        w.close()
    if crs is not None:
        try:
            # Prefer ESRI-dialect WKT1: ArcGIS chokes on WKT2, and it matches the
            # .prj files this trial's other tools already write. But the ESRI
            # dialect renames datums ("D_WGS_1984"), and for a GEOGRAPHIC CRS
            # that no longer reads back as the same CRS - so only use it when it
            # actually round-trips, else keep the CRS's own WKT.
            wkt = crs.to_wkt()
            try:
                esri = crs.to_wkt(version="WKT1_ESRI")
                if esri and type(crs).from_wkt(esri) == crs:
                    wkt = esri
            except Exception:
                pass
            with open(os.path.splitext(path)[0] + '.prj', 'w') as f:
                f.write(wkt)
        except Exception:
            pass          # the .shp is still usable without a .prj


def write_grid_geojson(path, plots, crs=None):
    """Write the same plots as plain GeoJSON (no fiona/geopandas needed)."""
    feats = []
    for pl in plots:
        ring = [[float(x), float(y)] for x, y in pl['ring']]
        if ring[0] != ring[-1]:
            ring.append(list(ring[0]))
        feats.append({'type': 'Feature', 'properties': dict(pl['props']),
                      'geometry': {'type': 'Polygon', 'coordinates': [ring]}})
    doc = {'type': 'FeatureCollection', 'features': feats}
    if crs is not None:
        try:
            epsg = crs.to_epsg()
            name = 'urn:ogc:def:crs:EPSG::%d' % epsg if epsg else crs.to_wkt()
        except Exception:
            name = None
        if name:
            doc['crs'] = {'type': 'name', 'properties': {'name': name}}
    with open(path, 'w') as f:
        json.dump(doc, f)


def _to_uint8(arr):
    """Stretch any dtype to display bytes. 16-bit / float orthos would come out
    black under a plain astype, so scale off the 2-98 percentile."""
    import numpy as np
    a = np.asarray(arr)
    if a.dtype == np.uint8:
        return a
    a = a.astype('float32')
    finite = a[np.isfinite(a)]
    if finite.size == 0:
        return np.zeros(a.shape, dtype='uint8')
    lo, hi = np.percentile(finite, 2), np.percentile(finite, 98)
    if not (hi > lo):
        lo, hi = float(finite.min()), float(finite.max())
    if not (hi > lo):
        hi = lo + 1.0
    a = np.clip((a - lo) / (hi - lo), 0.0, 1.0) * 255.0
    return np.nan_to_num(a).astype('uint8')


class _Designer(object):
    """Handle on a built designer UI: state containers plus the callables the
    toolbar uses, so a host app (or a test) can drive it without a mouse.
    Supports attribute and dict-style access."""

    def __init__(self, **kw):
        self.__dict__.update(kw)

    def __getitem__(self, key):
        return self.__dict__[key]

    def __contains__(self, key):
        return key in self.__dict__


# --------------------------------------------------------------------------
# GUI
# --------------------------------------------------------------------------
def build_grid_designer(parent, on_saved=None, log=print, ortho_path='',
                        crs_hint='', out_epsg_var=None, on_crs=None):
    """Build the grid designer as a ttk.Frame child of `parent` and return it.

    The frame is NOT packed or gridded — the caller places it, so the same UI
    works as a Notebook tab or inside a Toplevel. Every key binding is on the
    frame's own canvas (which grabs focus on mouse-enter) rather than on the
    root window, so the shortcuts cannot collide with the host app's bindings.

    parent      : any tk container widget
    on_saved    : optional callback, called with the saved path by "Save & use"
    log         : message sink, defaults to print
    ortho_path  : optional GeoTIFF to load as soon as the frame is realised
    crs_hint    : shown in the status bar when the raster carries no CRS
    out_epsg_var: optional tk StringVar with the EPSG code the grid is saved in
                  (default 7850, GDA2020 / MGA zone 50); reprojected from the ortho CRS
    on_crs      : optional callback(rasterio CRS, (lon, lat)) after an ortho is loaded,
                  so the host can make the output CRS follow the orthomosaic

    Returns the frame with the controller attached as `frame.designer`.
    """
    import tkinter as tk
    from tkinter import ttk, messagebox, filedialog

    frame = ttk.Frame(parent)
    bar = ttk.Frame(frame, padding=5)
    bar.pack(fill='x')
    params = ttk.Frame(frame, padding=(6, 0, 6, 4))
    params.pack(fill='x')
    # takefocus so the canvas can own the keyboard while the pointer is over it
    cv = tk.Canvas(frame, bg='#181818', highlightthickness=0, takefocus=1)
    cv.pack(fill='both', expand=True)
    status = ttk.Label(frame, text="", anchor='w', padding=4)
    status.pack(fill='x')

    T = {'scale': 1.0, 'ox': 0.0, 'oy': 0.0}
    # k squashes the y axis on screen so a geographic ortho is not stretched.
    k = {'v': 1.0}
    bm = {'img': None, 'bounds': None, 'photo': None, 'key': None}
    src = {'path': '', 'crs': None, 'mpx': 1.0, 'mpy': 1.0,
           'geographic': False}
    corners = []                     # world coords, in click order
    grid = []                        # last previewed plots
    drag = {'kind': None, 'last': None}
    space_held = {'v': False}
    # close_cb lets "Save & use" dismiss a hosting Toplevel; embedded in a
    # Notebook there is nothing to close, so it stays None.
    st = {'msg': '', 'suppress_dialogs': False, 'close_cb': None}

    # 2026.12.07: one click order, TL -> TR -> BR -> BL (clockwise from top-left)
    order_var = tk.StringVar(value='TL -> TR -> BR -> BL')
    pan_mode = tk.BooleanVar(value=False)     # kept for old callers; Space / right drag pan
    fit_var = tk.BooleanVar(value=True)
    # every layout field starts "not set" (empty). Ranges and plots per range are needed
    # for a grid from the corners; plot size and gaps are worked out from the corners
    # when not set. Auto-detect fills the empty ones (shown as "found").
    v_ranges = tk.StringVar(value='')
    v_rows = tk.StringVar(value='')
    v_pw = tk.StringVar(value='')
    v_pl = tk.StringVar(value='')
    v_grow = tk.StringVar(value='')
    v_grange = tk.StringVar(value='')
    v_crop = tk.StringVar(value='')          # crop (seeder) rows inside each plot
    v_epsg = out_epsg_var if out_epsg_var is not None else tk.StringVar(value='7850')
    v_mine = tk.BooleanVar(value=False)       # unused since 12.07 (typed fields are always used)
    v_auto = tk.BooleanVar(value=True)        # Auto-detect when the 4th corner is placed
    det = {'result': None, 'running': False, 'cancel': False}
    FIELDS = (('ranges', v_ranges, int), ('rows', v_rows, int), ('plot_w', v_pw, float),
              ('plot_l', v_pl, float), ('gap_row', v_grow, float), ('gap_range', v_grange, float),
              ('crop', v_crop, int))
    found = set()                             # fields filled by Auto-detect (not typed)
    setting = {'v': False}

    def _err(title, msg):
        """Report a failure through both sinks; dialogs are skippable so the
        UI can be driven headlessly."""
        log("%s: %s" % (title, msg))
        if not st['suppress_dialogs']:
            try:
                messagebox.showerror(title, msg, parent=frame)
            except Exception:
                pass

    def _info(title, msg):
        log("%s: %s" % (title, msg))
        if not st['suppress_dialogs']:
            try:
                messagebox.showinfo(title, msg, parent=frame)
            except Exception:
                pass

    def _num(var, default, cast=float):
        try:
            return cast(float(str(var.get()).strip()))
        except (ValueError, TypeError):
            return default

    def _opt(key, typed_only=False):
        """A layout field's value, or None when it is not set (empty / not a number).
        typed_only: None also for values Auto-detect filled in."""
        for k_, var, cast in FIELDS:
            if k_ == key:
                if typed_only and key in found:
                    return None
                v = _num(var, None, cast)
                if v is None or (cast is int and v <= 0) or v < 0:
                    return None
                return v
        return None

    def _set_found(key, value):
        for k_, var, cast in FIELDS:
            if k_ == key:
                setting['v'] = True
                try:
                    var.set(('%d' % value) if cast is int else ('%.3f' % value))
                finally:
                    setting['v'] = False
                found.add(key)

    def _on_field(key):
        if not setting['v']:
            found.discard(key)            # typed by the user
        style_fields()
        show_layout()

    def clear_fields():
        setting['v'] = True
        try:
            for _k, var, _c in FIELDS:
                var.set('')
        finally:
            setting['v'] = False
        found.clear()
        style_fields()
        show_layout()
        say("Fields cleared: Ranges and Plots per range are needed for a grid from the corners; "
            "plot size and gaps are optional (from the corners). Auto-detect (D) finds them all.")

    def _forget_found():
        """New corners: the values Auto-detect found for the old ones go."""
        setting['v'] = True
        try:
            for k_, var, _c in FIELDS:
                if k_ in found:
                    var.set('')
        finally:
            setting['v'] = False
        found.clear()
        style_fields()

    def resolved_layout():
        """(plot_w, plot_l, gap_row, gap_range, stretch, notes) with every value not set
        worked out from the 4 corners: along an edge, span = n x plot + (n - 1) x gap, so
        one unknown follows from the other; with both unknown the plots fill the edge
        without a gap. Anything taken from the corners implies stretch mode."""
        quad = ordered_corners()
        n_r, n_c = _opt('ranges'), _opt('rows')
        if quad is None or not n_r or not n_c:
            return None
        bl, br, tr, tl = [(p[0] * src['mpx'], p[1] * src['mpy']) for p in quad]
        d = lambda a, b: math.hypot(a[0] - b[0], a[1] - b[1])
        span_w = (d(bl, br) + d(tl, tr)) / 2.0
        span_l = (d(bl, tl) + d(br, tr)) / 2.0
        notes = []
        derived = [False]

        def solve(span, n, size, gap, name_s, name_g):
            if size is not None and gap is not None:
                return size, gap
            derived[0] = True
            if size is None and gap is None:
                size, gap = span / n, 0.0
                notes.append("%s %.2f m (corners / %d, no %s)" % (name_s, size, n, name_g))
            elif size is None:
                size = (span - (n - 1) * gap) / n
                if size <= 0.02:
                    raise ValueError("The %s of %.2f m x %d is longer than the clicked edge (%.2f m): no "
                                     "room is left for the plots." % (name_g, gap, n - 1, span))
                notes.append("%s %.2f m (from the corners)" % (name_s, size))
            else:
                gap = (span - n * size) / (n - 1) if n > 1 else 0.0
                if gap < -0.02 * size:
                    raise ValueError("%d plots of %.2f m are longer than the clicked edge (%.2f m)."
                                     % (n, size, span))
                gap = max(gap, 0.0)
                notes.append("%s %.2f m (from the corners)" % (name_g, gap))
            return size, gap

        pw, gr = solve(span_w, n_c, _opt('plot_w'), _opt('gap_row'), "plot width", "gap between plots")
        pl, gb = solve(span_l, n_r, _opt('plot_l'), _opt('gap_range'), "plot length", "gap between ranges")
        return pw, pl, gr, gb, bool(fit_var.get() or derived[0]), notes

    def labels():
        return CLICK_ORDERS.get(order_var.get(), ('TL', 'TR', 'BR', 'BL'))

    def ordered_corners():
        """The 4 clicked points remapped to BL, BR, TR, TL, or None."""
        if len(corners) != 4:
            return None
        by = dict(zip(labels(), corners))
        try:
            return [by['BL'], by['BR'], by['TR'], by['TL']]
        except KeyError:
            return None

    # ---- world <-> screen -------------------------------------------------
    def w2s(x, y):
        return x * T['scale'] + T['ox'], T['oy'] - y * T['scale'] * k['v']

    def s2w(sx, sy):
        return ((sx - T['ox']) / T['scale'],
                (T['oy'] - sy) / (T['scale'] * k['v']))

    def bounds():
        if bm['bounds'] is not None:
            return bm['bounds']
        pts = list(corners) + [p for pl in grid for p in pl['ring']]
        if not pts:
            return 0.0, 0.0, 1.0, 1.0
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        return (min(xs), min(ys), max(xs) + 1e-9, max(ys) + 1e-9)

    def fit():
        x0, y0, x1, y1 = bounds()
        w = cv.winfo_width() or 1100
        h = cv.winfo_height() or 660
        pad = 40
        T['scale'] = min((w - 2 * pad) / max(x1 - x0, 1e-12),
                         (h - 2 * pad) / max((y1 - y0) * k['v'], 1e-12))
        T['ox'] = pad - x0 * T['scale']
        T['oy'] = pad + y1 * T['scale'] * k['v']

    def zoom_at(sx, sy, f):
        wx, wy = s2w(sx, sy)
        T['scale'] *= f
        T['ox'] = sx - wx * T['scale']
        T['oy'] = sy + wy * T['scale'] * k['v']
        redraw()

    def pan_by(dx, dy):
        T['ox'] += dx
        T['oy'] += dy
        redraw()

    # ---- drawing ---------------------------------------------------------
    def _draw_basemap():
        """Render ONLY the canvas-visible window of the raster, at canvas
        resolution. Scaling the whole ortho to the zoom level explodes (10x on
        a 5000 px image = 50000 px wide -> MemoryError)."""
        if bm['img'] is None or bm['bounds'] is None:
            return
        from PIL import Image as _I, ImageTk
        L, B, R, Tp = bm['bounds']
        sxL, syT = w2s(L, Tp)
        sxR, syB = w2s(R, B)
        fw, fh = sxR - sxL, syB - syT          # whole basemap at this zoom
        iw, ih = bm['img'].size
        cw = cv.winfo_width() or 1100
        chv = cv.winfo_height() or 660
        vx0, vy0 = max(sxL, 0.0), max(syT, 0.0)
        vx1, vy1 = min(sxR, float(cw)), min(syB, float(chv))
        if not (fw >= 1 and fh >= 1 and vx1 - vx0 >= 1 and vy1 - vy0 >= 1):
            return
        box = (max(0, int(math.floor((vx0 - sxL) / fw * iw))),
               max(0, int(math.floor((vy0 - syT) / fh * ih))),
               min(iw, int(math.ceil((vx1 - sxL) / fw * iw))),
               min(ih, int(math.ceil((vy1 - syT) / fh * ih))))
        if not (box[2] > box[0] and box[3] > box[1]):
            return
        # Destination rect comes from the SNAPPED source box, so the image
        # stays exactly registered to the grid outlines.
        dx0, dy0 = sxL + box[0] / iw * fw, syT + box[1] / ih * fh
        dx1, dy1 = sxL + box[2] / iw * fw, syT + box[3] / ih * fh
        dw = max(1, min(int(round(dx1 - dx0)), 4 * cw))
        dh = max(1, min(int(round(dy1 - dy0)), 4 * chv))
        if bm['key'] != (box, dw, dh):
            try:
                bm['photo'] = ImageTk.PhotoImage(
                    bm['img'].crop(box).resize((dw, dh), _I.BILINEAR))
                bm['key'] = (box, dw, dh)
            except (MemoryError, OSError, ValueError):
                bm['photo'] = None
                bm['key'] = None
        if bm['photo'] is not None:
            cv.create_image(int(round(dx0)), int(round(dy0)),
                            anchor='nw', image=bm['photo'])

    def redraw():
        try:
            cv.delete('all')
            _draw_basemap()
            for pl in grid:
                pts = []
                for x, y in pl['ring']:
                    sx, sy = w2s(x, y)
                    pts += [sx, sy]
                # Auto-detect: the plots to check (low confidence) in orange
                check = pl.get('conf', 1.0) < CHECK_BELOW
                cv.create_polygon(pts, outline='#ff8c1a' if check else '#33ddee', fill='',
                                  width=2 if check else 1)
            for a, b in crop_lines():
                (ax, ay), (bx, by) = w2s(*a), w2s(*b)
                cv.create_line(ax, ay, bx, by, fill='#ffd23f', width=1)
            lab = labels()
            if len(corners) >= 2:
                pts = []
                for x, y in corners:
                    sx, sy = w2s(x, y)
                    pts += [sx, sy]
                if len(corners) >= 3:
                    cv.create_polygon(pts, outline='#ffcc33', fill='',
                                      dash=(5, 3))
                else:
                    cv.create_line(pts, fill='#ffcc33', dash=(5, 3))
            for i, (x, y) in enumerate(corners):
                sx, sy = w2s(x, y)
                # Constant on-screen marker size: drawn in screen units, so it
                # never balloons when zoomed in.
                cv.create_oval(sx - 7, sy - 7, sx + 7, sy + 7,
                               outline='#ffcc33', fill='#7a4a00', width=2)
                cv.create_text(sx, sy, text=str(i + 1), fill='#ffffff',
                               font=('Segoe UI', 8, 'bold'))
                cv.create_text(sx + 14, sy - 12,
                               text=lab[i] if i < len(lab) else '',
                               fill='#ffcc33', anchor='w',
                               font=('Segoe UI', 8))
            status.config(text=status_text())
        except Exception as e:                 # never let a paint kill the UI
            log("Grid designer redraw failed: %s" % e)

    def status_text():
        who = os.path.basename(src['path']) if src['path'] else 'no ortho'
        if src['crs'] is not None:
            crs_s = str(src['crs'])
        else:
            crs_s = crs_hint or 'CRS unknown'
        units = ('geographic CRS (degrees) — metre sizes converted locally'
                 if src['geographic'] else 'projected CRS (metres)')
        base = ("%s   |   %s   |   %s   |   corners %d/4 (%s)   |   "
                "plots %d   |   zoom %.3g"
                % (who, crs_s, units, len(corners),
                   order_var.get(), len(grid), T['scale']))
        if st['msg']:
            base = st['msg'] + "   |   " + base
        return base

    def say(msg):
        st['msg'] = msg
        if msg:
            log(msg)
        status.config(text=status_text())

    # ---- ortho loading ---------------------------------------------------
    def load_ortho(path=None):
        """Load a GeoTIFF as the basemap and adopt its CRS as world space."""
        if not path:
            path = filedialog.askopenfilename(
                parent=frame, title="Orthomosaic (georeferenced GeoTIFF)",
                filetypes=[("GeoTIFF", "*.tif *.tiff"), ("All files", "*.*")])
        if not path:
            return False
        try:
            import time
            import numpy as np
            import rasterio
            from rasterio.enums import Resampling
            from PIL import Image as _I
            t0 = time.time()
            with rasterio.open(path) as ds:
                dec = max(1, int(max(ds.width, ds.height) / 2500))
                ow = max(1, ds.width // dec)
                oh = max(1, ds.height // dec)
                if ds.count >= 3:
                    idx = [1, 2, 3]           # first 3 bands = RGB
                elif ds.count == 2:
                    idx = [1, 1, 1]           # band 2 is an alpha, ignore it
                else:
                    idx = [1, 1, 1]           # single band -> greyscale
                arr = ds.read(idx, out_shape=(3, oh, ow),
                              resampling=Resampling.average)
                b = ds.bounds
                crs = ds.crs
            dt = time.time() - t0
            rgb = _to_uint8(arr)
            bm['img'] = _I.fromarray(np.transpose(rgb, (1, 2, 0)), 'RGB')
            bm['bounds'] = (b.left, b.bottom, b.right, b.top)
            bm['key'] = None
            bm['photo'] = None
            src['path'] = path
            src['crs'] = crs
            try:
                src['geographic'] = bool(crs is not None and crs.is_geographic)
            except Exception:
                src['geographic'] = False
            clat = (b.bottom + b.top) / 2.0
            src['mpx'], src['mpy'] = metres_per_unit(crs, clat)
            if on_crs is not None and crs is not None:
                try:
                    from rasterio.warp import transform as _tf
                    lon, lat = _tf(crs, 'EPSG:4326', [(b.left + b.right) / 2.0], [clat])
                    on_crs(crs, (lon[0], lat[0]))
                except Exception as e:
                    log("[!] could not take the output CRS from the ortho: %s" % e)
            k['v'] = src['mpy'] / src['mpx'] if src['mpx'] else 1.0
            del corners[:]
            del grid[:]
            det['result'] = None
            _forget_found()
            show_layout()
            if dt > SLOW_READ_S:
                log("Hint: that ortho took %.1fs to read for display — it is "
                    "probably striped with no overviews. Building overviews "
                    "(gdaladdo) or a tiled copy will make this snappier." % dt)
            log("Ortho loaded: %s  (%s)" % (os.path.basename(path),
                                            crs if crs else 'no CRS'))
            if crs is None:
                log("Warning: the raster has no CRS; the saved grid will have "
                    "no .prj sidecar.")
            fit()
            say("Ortho loaded — click the 4 trial corners in %s order"
                % order_var.get())
            redraw()
            return True
        except Exception as e:
            _err("Load orthomosaic", "Could not read the orthomosaic:\n%s" % e)
            return False

    # ---- corner picking --------------------------------------------------
    def add_corner(wx, wy):
        if len(corners) >= 4:
            say("Already have 4 corners — drag one to move it, right-click removes the last, "
                "Esc clears them")
            return
        corners.append((wx, wy))
        lab = labels()
        if len(corners) < 4:
            say("Corner %d (%s) placed - next: %s" % (len(corners), lab[len(corners) - 1],
                                                    lab[len(corners)]))
        else:
            _forget_found()
            say("4 corners placed" + (" - Auto-detect is finding the plots …" if
                                      (v_auto.get() and src['path']) else
                                      " - set Ranges and Plots per range and Preview (G), or Auto-detect (D)"))
        show_layout()
        redraw()
        if len(corners) == 4 and v_auto.get() and src['path'] and not det['running']:
            frame.after(50, auto_detect)

    def undo_corner():
        if corners:
            corners.pop()
            del grid[:]
            det['result'] = None
            _forget_found()
            say("Removed the last corner")
        show_layout()
        redraw()

    def clear_corners():
        del corners[:]
        del grid[:]
        det['result'] = None
        _forget_found()
        say("Corners cleared - click the trial corners TL → TR → BR → BL")
        show_layout()
        redraw()

    # ---- grid build ------------------------------------------------------
    def build_grid():
        """Generate plots from the current corners + parameters, or None."""
        quad = ordered_corners()
        if quad is None:
            _err("Preview grid", "Click all 4 trial corners first (TL → TR → BR → BL).")
            return None
        if not _opt('ranges') or not _opt('rows'):
            _err("Preview grid", "A grid from the 4 corners needs the number of plots: set 'Ranges' "
                                 "and 'Plots per range'.\n\nPlot width / length and the gaps can stay "
                                 "empty (they are then taken from the corners). Auto-detect (D) finds "
                                 "the counts itself.")
            return None
        try:
            pw, pl, gr, gb, stretch, _notes = resolved_layout()
            plots = generate_grid_from_corners(
                quad, _opt('ranges'), _opt('rows'), pw, pl, gr, gb,
                fit_to_corners=stretch, mpx=src['mpx'], mpy=src['mpy'])
        except Exception as e:
            _err("Preview grid", "Could not build the grid:\n%s" % e)
            return None
        return plots

    def crop_n():
        return _opt('crop') or 0

    def _along():
        # crop rows run along the plot LENGTH (p0 -> p3): the long side unless the
        # plots are wider than long
        try:
            pw, pl = resolved_layout()[:2]
        except Exception:
            pw, pl = _opt('plot_w') or 1.0, _opt('plot_l') or 4.0
        return 'long' if pl >= pw else 'short'

    def crop_lines():
        n = crop_n()
        if not (n and grid):
            return []
        import crop_rows
        rows, _ = crop_rows.rows_from_count([pl['ring'] for pl in grid],
                                            [pl['props']['Plot_ID'] for pl in grid], n,
                                            along=_along())
        return [r['line'] for r in rows]

    def preview():
        plots = build_grid()
        if not plots:
            return False
        del grid[:]
        grid.extend(plots)
        det['result'] = None                  # a regular grid replaces a detected one
        ws, ls = [], []
        for pl in plots:
            w, l = measure_plot_size(pl['ring'], src['mpx'], src['mpy'])
            ws.append(w)
            ls.append(l)
        n = crop_n()
        stretch = resolved_layout()[4]
        say("%d plots — mean plot %.3f m wide x %.3f m long (%s)%s"
            % (len(plots), sum(ws) / len(ws), sum(ls) / len(ls),
               'stretched to corners' if stretch else 'exact metres',
               ("; %d crop rows per plot at %.2f cm (width / rows)"
                % (n, 100.0 * sum(ws) / len(ws) / n)) if n else ''))
        redraw()
        return True

    # ---- Auto-detect -----------------------------------------------------
    def _apply_detection(res):
        """Show a plot_detect result: the plots (orange = check), the layout in the
        fields and the trial corners, so Preview / Save behave as after a manual grid."""
        info = res['info']
        del grid[:]
        grid.extend(res['plots'])
        det['result'] = res
        # what was found goes into the fields that were not typed (typed ones were used)
        for key, val in (('ranges', info['n_ranges']), ('rows', info['n_cols']),
                         ('plot_w', info['plot_w']), ('plot_l', info['plot_l']),
                         ('gap_row', max(0.0, info['gap_across'])),
                         ('gap_range', max(0.0, info['gap_along'])),
                         ('crop', info.get('crop_rows') or 0)):
            if _opt(key, typed_only=True) is None and val:
                _set_found(key, val)
        style_fields()
        # the trial corners in the click order (BL BR TR TL from the detector)
        by = dict(zip(('BL', 'BR', 'TR', 'TL'), res['quad']))
        del corners[:]
        corners.extend(by[k] for k in labels())
        show_layout()
        n_chk = info['n_flagged']
        say("Auto-detect: %d plots (%d ranges x %d), %.2f x %.2f m%s; %d to check (orange) "
            "- %.0f s. Save & use, then step through them in 1b (Next to check)."
            % (len(grid), info['n_ranges'], info['n_cols'], info['plot_w'], info['plot_l'],
               (", %d crop rows" % info['crop_rows']) if info.get('crop_rows') else '',
               n_chk, info['seconds']))
        redraw()

    def auto_detect(wait=False):
        """Find the plots in the loaded orthomosaic (plot_detect). With 4 corners
        clicked, only inside them (recommended: other trials stay out and the
        numbering starts at BL). Runs in a thread; wait=True blocks (tests)."""
        if det['running']:
            det['cancel'] = True                  # the button is "Cancel" while running
            say("Auto-detect: cancelling …")
            return None
        if not src['path']:
            _err("Auto-detect", "Load the orthomosaic first.")
            return None
        quad = ordered_corners()
        if corners and quad is None:
            _err("Auto-detect", "Click all 4 trial corners (TL → TR → BR → BL), or clear them "
                                "(Esc) to search the whole orthomosaic.")
            return None
        # the fields the user typed are used; the empty (or found) ones are found
        kw = dict(n_ranges=_opt('ranges', True) or 0, n_cols=_opt('rows', True) or 0,
                  plot_w=_opt('plot_w', True) or 0.0, plot_l=_opt('plot_l', True) or 0.0)
        kw = {k_: v for k_, v in kw.items() if v}
        import queue
        import threading
        q = queue.Queue()
        det['cancel'] = False

        def work():
            import plot_detect
            try:
                r = plot_detect.detect_plots(
                    src['path'], quad, log=lambda m: q.put(('log', m)),
                    progress=lambda f, m: q.put(('prog', (f, m))),
                    cancel=lambda: det['cancel'], **kw)
                q.put(('done', r))
            except Exception as e:                       # DetectError says what to do
                q.put(('error', str(e)))

        det['running'] = True
        btns["Auto-detect plots"].configure(text="Cancel auto-detect")
        say("Auto-detect: reading the orthomosaic%s%s..."
            % (" inside the 4 corners" if quad else " (no corners: the whole image)",
               (" using your " + ", ".join(sorted(kw))) if kw else ""))
        th = threading.Thread(target=work, daemon=True)
        th.start()
        out = {}

        def poll():
            while True:
                try:
                    kind, val = q.get_nowait()
                except queue.Empty:
                    break
                if kind == 'log':
                    log(val)
                elif kind == 'prog':
                    st['msg'] = "Auto-detect %d %%: %s" % (int(100 * val[0]), val[1])
                    status.config(text=status_text())
                else:
                    det['running'] = False
                    btns["Auto-detect plots"].configure(text="Auto-detect plots")
                    if kind == 'done':
                        out['r'] = val
                        _apply_detection(val)
                    elif val == 'cancelled':
                        say("Auto-detect cancelled")
                    else:
                        out['err'] = val
                        _err("Auto-detect", val + "\n\nTry: type the number of ranges / plots per "
                                                  "range (and the plot size) and press Auto-detect "
                                                  "again, or Preview (G) a grid from the corners.")
                    return
            frame.after(150, poll)
        if wait:
            th.join()
            poll()
            return out.get('r')
        frame.after(150, poll)
        return None

    # ---- saving ----------------------------------------------------------
    def default_out():
        base = os.path.dirname(src['path']) if src['path'] else os.getcwd()
        return os.path.join(base, 'plot_grid.shp')

    def save(and_use=False, path=None):
        """Write the grid; with and_use, also call on_saved(path) and close any
        hosting window (a Notebook tab has nothing to close)."""
        plots = grid if grid else build_grid()
        if not plots:
            return None
        if not path:
            d = default_out()
            path = filedialog.asksaveasfilename(
                parent=frame, title="Save plot grid",
                initialdir=os.path.dirname(d),
                initialfile=os.path.basename(d), defaultextension='.shp',
                filetypes=[("Shapefile", "*.shp"), ("GeoJSON", "*.geojson")])
        if not path:
            return None
        try:
            out_plots, out_crs = plots, src['crs']
            e = v_epsg.get().strip()
            if e.isdigit() and src['crs'] is not None:
                from rasterio.crs import CRS
                from rasterio.warp import transform
                dst = CRS.from_epsg(int(e))
                if dst != src['crs']:
                    out_plots = []
                    for pl in plots:
                        xs, ys = transform(src['crs'], dst, [p[0] for p in pl['ring']],
                                           [p[1] for p in pl['ring']])
                        out_plots.append({'ring': list(zip(xs, ys)), 'props': pl['props']})
                out_crs = dst
            elif e:
                log("[!] grid CRS '%s' not used (ortho has no CRS or not an EPSG "
                    "number) - saved in the ortho's CRS" % e)
            if os.path.splitext(path)[1].lower() in ('.geojson', '.json'):
                write_grid_geojson(path, out_plots, out_crs)
            else:
                if not path.lower().endswith('.shp'):
                    path += '.shp'
                write_grid_shapefile(path, out_plots, out_crs)
            n = crop_n()
            if n:
                import crop_rows
                rows, pit = crop_rows.rows_from_count(
                    [pl['ring'] for pl in out_plots],
                    [pl['props']['Plot_ID'] for pl in out_plots], n, along=_along())
                rp = crop_rows.write_rows(crop_rows.rows_path_for(path), rows,
                                          prj_from=path)
                log("Crop rows: %d per plot at %.2f cm -> %s (review / edit them in tab "
                    "1c)" % (n, 100.0 * sorted(pit)[len(pit) // 2], rp))
            if det['result'] is not None and plots is grid:
                import plot_detect
                rp = plot_detect.write_report(plot_detect.report_path_for(path),
                                              {'plots': plots})
                n_chk = sum(1 for pl in plots if pl.get('conf', 1.0) < CHECK_BELOW)
                log("Auto-detect confidence per plot -> %s (%d to check: tab 1b, "
                    "'Next to check')" % (rp, n_chk))
        except Exception as e:
            _err("Save grid", "Could not save the grid:\n%s" % e)
            return None
        del grid[:]
        grid.extend(plots)
        log("Grid saved: %s  (%d plots, %s)" % (
            path, len(plots), ('EPSG:%s' % out_crs.to_epsg()) if out_crs is not None
            and out_crs.to_epsg() else 'ortho CRS'))
        if and_use:
            if on_saved is not None:
                try:
                    on_saved(path)
                except Exception as e:
                    _err("Save & use", "The grid was saved but the caller "
                                       "could not use it:\n%s" % e)
            if st['close_cb'] is not None:
                try:
                    st['close_cb']()
                except Exception:
                    pass
            else:
                say("Saved %d plots to %s"
                    % (len(plots), os.path.basename(path)))
            return path
        _info("Save grid", "Saved %d plots:\n%s" % (len(plots), path))
        say("Saved %d plots to %s" % (len(plots), os.path.basename(path)))
        return path

    # ---- mouse / keys ----------------------------------------------------
    # left click = place the next corner; drag a corner = move it; drag elsewhere =
    # pan; right click = remove the last corner; right / middle drag = pan; wheel = zoom
    def corner_at(sx, sy):
        for i, (x, y) in enumerate(corners):
            px, py = w2s(x, y)
            if abs(px - sx) <= 9 and abs(py - sy) <= 9:
                return i
        return None

    def on_press(e):
        cv.focus_set()
        if pan_mode.get() or space_held['v']:
            drag['kind'] = 'pan'
            drag['last'] = (e.x, e.y)
            return
        ci = corner_at(e.x, e.y)
        if ci is not None:
            drag['kind'] = 'corner'
            drag['ci'] = ci
            drag['moved'] = False
            return
        drag['kind'] = 'click'                 # a click places a corner, a drag pans
        drag['last'] = (e.x, e.y)
        drag['start'] = (e.x, e.y)

    def on_motion(e):
        kd = drag['kind']
        if kd == 'click' and math.hypot(e.x - drag['start'][0], e.y - drag['start'][1]) > 4:
            drag['kind'] = kd = 'pan'
        if kd == 'pan' and drag['last']:
            lx, ly = drag['last']
            T['ox'] += e.x - lx
            T['oy'] += e.y - ly
            drag['last'] = (e.x, e.y)
            redraw()
        elif kd == 'corner':
            corners[drag['ci']] = s2w(e.x, e.y)
            drag['moved'] = True
            redraw()

    def on_release(e):
        kd = drag['kind']
        drag['kind'] = None
        if kd == 'click':
            wx, wy = s2w(e.x, e.y)
            add_corner(wx, wy)
        elif kd == 'corner' and drag.get('moved'):
            if grid:
                del grid[:]
                det['result'] = None
            _forget_found()
            show_layout()
            say("Corner %s moved - Preview (G) or Auto-detect (D) again" % labels()[drag['ci']])
            redraw()

    def on_mmb(e):
        cv.focus_set()
        drag['kind'] = 'pan'
        drag['last'] = (e.x, e.y)
        drag['start'] = (e.x, e.y)

    def on_rmb_release(e):
        drag['kind'] = None
        st0 = drag.get('start') or (e.x, e.y)
        if e.num == 3 and math.hypot(e.x - st0[0], e.y - st0[1]) <= 4:
            undo_corner()                       # a right click (no drag) removes a corner

    def on_wheel(e):
        zoom_at(e.x, e.y, 1.2 if e.delta > 0 else 1 / 1.2)

    # ---- toolbar: only what the mouse / keys cannot do ---------------------
    btns = {}

    def tool(label, cmd, w=None):
        b = ttk.Button(bar, text=label, command=cmd, width=w)
        b.pack(side='left', padx=3)
        btns[label] = b
        return b

    tool("Load orthomosaic…", lambda: load_ortho())
    ttk.Label(bar, text="  Click the trial corners:  TL → TR → BR → BL  (clockwise from top-left)",
              foreground='#0c4a7a', font=('Segoe UI', 9, 'bold')).pack(side='left', padx=(6, 10))
    tool("Auto-detect plots", lambda: auto_detect(), w=18)
    ttk.Checkbutton(bar, text="when the 4th corner is placed", variable=v_auto).pack(side='left')
    tool("Preview grid", preview)
    tool("Save & use", lambda: save(True))

    # ---- trial layout: * = needed for a grid from the corners; empty = not set ----
    lab_w = {}

    def field(key, label, var, col, row):
        ttk.Label(params, text=label, font=('Segoe UI', 8)).grid(row=row, column=col, sticky='e',
                                                                   padx=(8, 3))
        sp = ttk.Spinbox(params, textvariable=var, from_=0, to=100000,
                         increment=1 if key in ('ranges', 'rows', 'crop') else 0.05, width=7)
        sp.grid(row=row, column=col + 1, sticky='w')
        lw = ttk.Label(params, text='', font=('Segoe UI', 7))
        lw.grid(row=row, column=col + 2, sticky='w', padx=(2, 6))
        lab_w[key] = lw
        var.trace_add('write', lambda *_a, k_=key: _on_field(k_))

    field('ranges', "Ranges *", v_ranges, 0, 0)
    field('rows', "Plots per range *", v_rows, 0, 1)
    field('plot_w', "Plot width, across rows (m)", v_pw, 3, 0)
    field('plot_l', "Plot length, along rows (m)", v_pl, 3, 1)
    field('gap_row', "Gap between plots (m)", v_grow, 6, 0)
    field('gap_range', "Gap between ranges (m)", v_grange, 6, 1)
    field('crop', "Crop rows per plot", v_crop, 9, 0)
    fe = ttk.Frame(params)
    fe.grid(row=1, column=9, columnspan=3, sticky='w', padx=(8, 0))
    ttk.Label(fe, text="Save in EPSG", font=('Segoe UI', 8)).pack(side='left')
    ttk.Entry(fe, textvariable=v_epsg, width=6).pack(side='left', padx=(3, 0))
    ttk.Button(params, text="Clear all fields", command=clear_fields).grid(row=0, column=12, padx=(10, 0),
                                                                          sticky='w')
    ttk.Checkbutton(params, text="Stretch grid to fit the 4 corners", variable=fit_var,
                    command=lambda: show_layout()).grid(row=1, column=12, padx=(10, 0), sticky='w')
    layout_lbl = ttk.Label(params, text='', foreground='#355', font=('Segoe UI', 8))
    layout_lbl.grid(row=2, column=0, columnspan=13, sticky='w', padx=(8, 0), pady=(2, 0))

    def style_fields():
        for key, lw in lab_w.items():
            if key in found:
                lw.config(text='found', foreground='#1565c0')
            elif _opt(key) is None:
                lw.config(text='not set', foreground='#999')
            else:
                lw.config(text='', foreground='#999')

    def show_layout():
        """What 'Preview grid' would build now, with the values taken from the corners."""
        try:
            if len(corners) < 4:
                t = ("Click the 4 trial corners (TL → TR → BR → BL): Auto-detect then finds the ranges, "
                     "plots, plot size, gaps and crop rows. Or set Ranges * and Plots per range * - "
                     "the plot size and gaps are optional (taken from the corners).")
            elif not _opt('ranges') or not _opt('rows'):
                t = ("Corners set. Ranges * and Plots per range * are needed for a grid from the corners - "
                     "or press Auto-detect (D), which finds them.")
            else:
                pw, pl, gr, gb, stretch, notes = resolved_layout()
                t = ("Grid: %d ranges × %d plots · plot %.2f × %.2f m · gaps %.2f / %.2f m · %s%s"
                     % (_opt('ranges'), _opt('rows'), pw, pl, gr, gb,
                        'stretched to the corners' if stretch else 'exact metres',
                        ("  ·  from the corners: " + "; ".join(notes)) if notes else ''))
                if crop_n():
                    t += "  ·  %d crop rows, %.1f cm apart" % (crop_n(), 100.0 * pw / crop_n())
        except Exception as ex:
            t = "Layout: %s" % ex
        layout_lbl.config(text=t)

    style_fields()

    # ---- mouse & keyboard help (bottom) ----
    tk.Label(frame, anchor='w', justify='left', fg='#556', font=('Segoe UI', 8), padx=6, pady=1,
             text=("Mouse: left click = place the next corner · drag a corner = move it · drag the image "
                   "= pan · right click = remove the last corner · right / middle drag = pan · wheel = zoom\n"
                   "Keys: D = Auto-detect · G = Preview grid · S = Save & use · Ctrl+S = save only · "
                   "Ctrl+O = load ortho · Ctrl+Z = remove last corner · Esc = clear corners · F = fit · "
                   "arrows = pan · Space+drag = pan")
             ).pack(side='bottom', fill='x', before=status)

    # ---- bindings (canvas-local, so an embedded tab cannot steal the host
    # window's own shortcuts; the canvas takes focus on mouse-enter) -------
    cv.bind('<Enter>', lambda e: cv.focus_set())
    cv.bind('<ButtonPress-1>', on_press)
    cv.bind('<B1-Motion>', on_motion)
    cv.bind('<ButtonRelease-1>', on_release)
    for b_ in ('2', '3'):
        cv.bind('<ButtonPress-%s>' % b_, on_mmb)
        cv.bind('<B%s-Motion>' % b_, on_motion)
        cv.bind('<ButtonRelease-%s>' % b_, on_rmb_release)
    cv.bind('<MouseWheel>', on_wheel)
    cv.bind('<Configure>', lambda e: redraw())
    cv.bind('<Control-o>', lambda e: load_ortho())
    cv.bind('<Control-O>', lambda e: load_ortho())
    cv.bind('<Control-s>', lambda e: save(False))
    cv.bind('<Control-S>', lambda e: save(False))
    cv.bind('<Control-z>', lambda e: undo_corner())
    cv.bind('<Control-Z>', lambda e: undo_corner())
    cv.bind('<Escape>', lambda e: clear_corners())
    cv.bind('<KeyPress-space>', lambda e: space_held.__setitem__('v', True))
    cv.bind('<KeyRelease-space>', lambda e: space_held.__setitem__('v', False))
    for kk in ('<KeyPress-f>', '<KeyPress-F>'):
        cv.bind(kk, lambda e: (fit(), redraw()))
    for kk in ('<KeyPress-g>', '<KeyPress-G>'):
        cv.bind(kk, lambda e: preview())
    for kk in ('<KeyPress-d>', '<KeyPress-D>'):
        cv.bind(kk, lambda e: auto_detect())
    for kk in ('<KeyPress-s>', '<KeyPress-S>'):
        cv.bind(kk, lambda e: save(True))
    cv.bind('<Left>', lambda e: pan_by(60, 0))
    cv.bind('<Right>', lambda e: pan_by(-60, 0))
    cv.bind('<Up>', lambda e: pan_by(0, 60))
    cv.bind('<Down>', lambda e: pan_by(0, -60))

    designer = _Designer(
        frame=frame, canvas=cv, status=status, state=st, transform=T,
        corners=corners, grid=grid, src=src, basemap=bm, buttons=btns,
        vars={'order': order_var, 'pan_mode': pan_mode, 'fit': fit_var,
              'ranges': v_ranges, 'rows': v_rows, 'plot_w': v_pw,
              'plot_l': v_pl, 'gap_row': v_grow, 'gap_range': v_grange,
              'epsg': v_epsg, 'crop_rows': v_crop, 'use_mine': v_mine,
              'auto_on_corners': v_auto},
        clear_fields=clear_fields, resolved_layout=resolved_layout, found=found,
        show_layout=show_layout,
        load_ortho=load_ortho, preview=preview, save=save,
        auto_detect=auto_detect, detection=det,
        build_grid=build_grid, add_corner=add_corner,
        clear_corners=clear_corners, undo_corner=undo_corner,
        fit=fit, redraw=redraw, w2s=w2s, s2w=s2w, zoom_at=zoom_at,
        ordered_corners=ordered_corners, log=log)
    frame.designer = designer

    show_layout()
    say("Load an orthomosaic, then click the 4 trial corners TL → TR → BR → BL: Auto-detect "
        "finds the plots inside them")
    if ortho_path:
        frame.after(60, lambda: load_ortho(ortho_path))
    else:
        frame.after(60, lambda: (fit(), redraw()))
    return frame


def open_grid_designer(parent, on_saved=None, log=print, ortho_path='',
                       crs_hint=''):
    """Open the grid designer in its own window: click the 4 corners of a trial
    on an orthomosaic, set the plot layout, and save a plot-wise grid shapefile
    in the raster's own CRS.

    Thin wrapper over build_grid_designer. Returns the Toplevel;
    `win.designer` / `win.gd_state` are the same controller the frame carries.
    """
    import tkinter as tk

    win = tk.Toplevel(parent)
    win.title("Generate grid — click 4 trial corners on the orthomosaic")
    win.geometry("1340x880")
    frame = build_grid_designer(win, on_saved=on_saved, log=log,
                                ortho_path=ortho_path, crs_hint=crs_hint)
    frame.pack(fill='both', expand=True)
    # "Save & use" should dismiss the window it created, but not a Notebook tab
    frame.designer.state['close_cb'] = win.destroy
    win.designer = frame.designer
    win.gd_state = frame.designer
    win.grid_frame = frame
    return win


if __name__ == '__main__':
    import tkinter as tk

    _root = tk.Tk()
    _root.withdraw()
    _w = open_grid_designer(_root, on_saved=lambda p: print("saved:", p))
    _w.protocol('WM_DELETE_WINDOW', _root.destroy)
    _root.mainloop()
