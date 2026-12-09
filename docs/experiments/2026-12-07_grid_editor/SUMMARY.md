# 2026-12-07: tab 1a fields from the corners, tab 1b plots + rows editor

GUI test `gui_test_1207.py` (York 2026 calibration trial, 252 plots; reference-grid corners
+ 25 cm click error), run on the source of PlotExtractor 2026.12.07: **38 / 38 checks pass**.

| Area | Checked |
|---|---|
| 1a | click order fixed TL → TR → BR → BL; fields start *not set*; no zoom / pan / undo / clear / fit / save-shapefile buttons; Auto-detect starts on the 4th corner and finds 252 / 252 plots in 13 s, filling every field (*found*); counts only → plot 1.79 × 5.94 m from the corners (no gaps), with typed gaps 0.25 / 0.5 m → plot width (edge − gaps) / n = 1.55 m; Preview from counts = 252 plots; typed counts used by Auto-detect and not marked found; Save & use writes the rows file |
| 1b plots | drag moves one plot 0.30 m and its rows keep their offsets; rotate handle; Ctrl+wheel width +4 cm on all plots with rows rescaled to the new width; edge handle lengthens one plot 0.20 m; 4 undo steps restore the loaded grid and rows exactly; redo all |
| 1b rows | Rows mode selects the selected plot's 6 rows; tilt +1°; spacing ×1.05; delete; Ctrl+click add; even spacing; drag a row 3 cm across (0.0300 m); Ctrl+A = all 1512 rows |
| save / history | `_edited.shp` + `_edited_rows.shp`; `history.json` with 19 actions; saved version copied into `<grid>_edit_history\`; current grid = edited; undo kept after save; re-save over the edited grid keeps the replaced version (`*_before_*`); reload gives the same 252 plots / 1512 rows |
| full view | banner, file row and log hidden, window maximised |

Bug found and fixed on the way: `read_plot_file` left the pyshp reader open, so Windows
refused to save over a grid that had been read (`WinError 5`); it now closes the reader.

usage: `py -3.11 gui_test_1207.py [screenshots folder]` (test cases and scoring from
`eval_1203.py` next to it; screenshots via PrintWindow).
