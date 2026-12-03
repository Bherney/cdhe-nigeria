# Result maps (Figs 3-6) for the compound drought-heatwave paper, QGIS 3.x / 4.x.
# Run in the QGIS Python console:
#   exec(open(r"<path to cdhe-nigeria>\qgis\qgis_result_maps.py", encoding="utf-8").read())
# Optional: set ONLY = ["Fig3_frequency"] before running to rebuild one figure.
import os
from qgis.core import (QgsProject, QgsVectorLayer, QgsRasterLayer, QgsCoordinateReferenceSystem, QgsFillSymbol,
                       QgsLineSymbol, QgsMarkerSymbol, QgsSingleSymbolRenderer, QgsColorRampShader, QgsRasterShader,
                       QgsSingleBandPseudoColorRenderer, QgsTextFormat, QgsPrintLayout, QgsLayoutItemMap,
                       QgsLayoutItemMapGrid, QgsLayoutItemLegend, QgsLayoutItemScaleBar, QgsLayoutItemPicture,
                       QgsLayoutItemLabel, QgsLayoutPoint, QgsLayoutSize, QgsRectangle, QgsLayoutExporter,
                       QgsLayoutMeasurement, QgsLegendStyle, QgsGeometry, QgsFeature,
                       QgsMapLayerLegendUtils, QgsLegendRenderer)
from qgis.PyQt.QtGui import QColor, QFont
from qgis.core import QgsTextBufferSettings
import processing

REPO = r"C:\path\to\cdhe-nigeria"   # edit: folder where this repository was cloned
ROOT = os.path.join(REPO, "qgis")
os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
B = os.path.join(ROOT, "boundaries")
RAS = os.path.join(REPO, "results", "maps_for_arcgis")
OUT = os.path.join(ROOT, "figures")
FONT = "Arial"


def E(*paths):
    import qgis.core as qc
    for p in paths:
        obj = qc
        try:
            for part in p.split("."):
                obj = getattr(obj, part)
            return obj
        except AttributeError:
            continue
    raise AttributeError(paths)


MM = E("Qgis.LayoutUnit.Millimeters", "QgsUnitTypes.LayoutMillimeters")
proj = QgsProject.instance()
proj.setCrs(QgsCoordinateReferenceSystem("EPSG:4326"))
proj.setEllipsoid("EPSG:7030")


def fmt(size, color=(0, 0, 0), bold=False, italic=False):
    f = QgsTextFormat()
    font = QFont(FONT)
    font.setBold(bold)
    font.setItalic(italic)
    f.setFont(font)
    f.setSize(size)
    f.setColor(QColor(*color))
    return f


def vec(name, file, subset=None, add=True):
    vl = QgsVectorLayer(os.path.join(B, file), name, "ogr")
    if subset:
        vl.setSubsetString(subset)
    if add:
        proj.addMapLayer(vl, False)
    return vl


def mem(layer, name):
    layer.setName(name)
    proj.addMapLayer(layer, False)
    return layer


# ---------------- shared vector layers ----------------
states = vec("states", "nigeria_states.geojson")
states.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple({"style": "no", "outline_color": "110,110,110", "outline_width": "0.12"})))
nga = mem(processing.run("native:dissolve", {"INPUT": states, "FIELD": [], "OUTPUT": "memory:"})["OUTPUT"], "nga")
nga.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple({"style": "no", "outline_color": "0,0,0", "outline_width": "0.4"})))
neigh = vec("neigh", "africa.geojson", "\"nga\" = 0")
neigh.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple({"color": "232,232,232", "outline_color": "160,160,160", "outline_width": "0.15"})))
# mask: everything inside the view that is not Nigeria (hides raster cells that spill over the border and coast)
box = QgsVectorLayer("Polygon?crs=EPSG:4326", "box", "memory")
f = QgsFeature()
f.setGeometry(QgsGeometry.fromRect(QgsRectangle(-5, -5, 25, 25)))
box.dataProvider().addFeature(f)
outside = mem(processing.run("native:difference", {"INPUT": box, "OVERLAY": nga, "OUTPUT": "memory:"})["OUTPUT"], "outside")
outside.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple({"color": "214,234,248", "outline_style": "no"})))
zl_raw = vec("zl_raw", "zone_lines.geojson", add=False)
zlines = mem(processing.run("native:clip", {"INPUT": zl_raw, "OVERLAY": nga, "OUTPUT": "memory:"})["OUTPUT"], "zlines")
zlines.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple({"color": "70,70,70", "width": "0.18", "line_style": "dash"})))
sig_raw = vec("sig_raw", "trend_sig_points.geojson", add=False)
sig = mem(processing.run("native:clip", {"INPUT": sig_raw, "OVERLAY": nga, "OUTPUT": "memory:"})["OUTPUT"], "Significant trend (FDR q < 0.05)")
sig.setRenderer(QgsSingleSymbolRenderer(QgsMarkerSymbol.createSimple({"name": "circle", "color": "0,0,0", "outline_style": "no", "size": "0.55"})))

# ---------------- palettes and classes ----------------
YlOrRd = ["255,255,204", "255,237,160", "254,217,118", "254,178,76", "253,141,60", "252,78,42", "189,0,38", "128,0,38"]
RdBu_r = ["33,102,172", "67,147,195", "146,197,222", "209,229,240", "253,219,199", "244,165,130", "214,96,77", "178,24,43", "103,0,31"]
Blues_r = ["8,48,107", "8,81,156", "33,113,181", "66,146,198", "107,174,214", "158,202,225", "198,219,239", "222,235,247"]
Purp = ["247,252,253", "224,236,244", "191,211,230", "158,188,218", "140,150,198", "140,107,177", "136,65,157", "110,1,107"]


def classes(breaks, colors, fmt_="{:g}"):
    """breaks: upper bounds; the last class is open-ended."""
    items = []
    f0 = fmt_
    fmt_ = type("F", (), {"format": staticmethod(lambda v: f0.format(v).replace("-", "\u2212"))})
    for i, (b, c) in enumerate(zip(breaks, colors)):
        if i == 0:
            lab = "< " + fmt_.format(b)
        elif i == len(breaks) - 1:
            lab = "\u2265 " + fmt_.format(breaks[i - 1])
        else:
            lab = fmt_.format(breaks[i - 1]) + " \u2013 " + fmt_.format(b)
        val = float("inf") if i == len(breaks) - 1 else b
        items.append(QgsColorRampShader.ColorRampItem(val, QColor(*[int(v) for v in c.split(",")]), lab))
    return items


def raster(file, name, items):
    rl = QgsRasterLayer(os.path.join(RAS, file + ".tif"), name)
    fcn = QgsColorRampShader()
    fcn.setColorRampType(E("Qgis.ShaderInterpolationMethod.Discrete", "QgsColorRampShader.Discrete"))
    fcn.setColorRampItemList(items)
    sh = QgsRasterShader()
    sh.setRasterShaderFunction(fcn)
    rl.setRenderer(QgsSingleBandPseudoColorRenderer(rl.dataProvider(), 1, sh))
    proj.addMapLayer(rl, False)
    return rl


# ---------------- layout helpers ----------------
EXT = QgsRectangle(2.4, 3.9, 15.0, 14.2)
ASPECT = EXT.width() / EXT.height()
PAGE_W, ML, MR, MT, MB = 180, 10, 3, 3, 3
TITLE_H, ANNOT_H = 6.0, 6.5


def label_item(layout, text, x, y, size=7.5, bold=False):
    it = QgsLayoutItemLabel(layout)
    it.setText(text)
    it.setTextFormat(fmt(size, bold=bold))
    it.adjustSizeToText()
    it.attemptMove(QgsLayoutPoint(x, y, MM))
    layout.addLayoutItem(it)
    return it


def map_panel(layout, x, y, w, layers, left_labels, interval=4):
    h = w / ASPECT
    m = QgsLayoutItemMap(layout)
    m.attemptMove(QgsLayoutPoint(x, y, MM))
    m.attemptResize(QgsLayoutSize(w, h, MM))
    m.setCrs(QgsCoordinateReferenceSystem("EPSG:4326"))
    m.setLayers(layers)
    m.setKeepLayerSet(True)
    m.setExtent(EXT)
    m.setBackgroundColor(QColor(214, 234, 248))
    m.setFrameEnabled(True)
    m.setFrameStrokeWidth(QgsLayoutMeasurement(0.25, MM))
    layout.addLayoutItem(m)
    g = QgsLayoutItemMapGrid("Graticule", m)
    m.grids().addGrid(g)
    g.setIntervalX(interval)
    g.setIntervalY(interval)
    g.setOffsetX(0)
    g.setOffsetY(2)
    g.setLineSymbol(QgsLineSymbol.createSimple({"color": "120,120,120,90", "width": "0.08", "line_style": "dash"}))
    g.setFrameStyle(E("QgsLayoutItemMapGrid.Zebra", "Qgis.MapGridFrameStyle.Zebra"))
    g.setFrameWidth(0.8)
    g.setAnnotationEnabled(True)
    g.setAnnotationFormat(E("QgsLayoutItemMapGrid.DecimalWithSuffix", "Qgis.MapGridAnnotationFormat.DecimalWithSuffix"))
    g.setAnnotationPrecision(0)
    g.setAnnotationTextFormat(fmt(8))
    hide = E("QgsLayoutItemMapGrid.HideAll", "Qgis.MapGridComponentVisibility.HideAll")
    outside_pos = E("QgsLayoutItemMapGrid.OutsideMapFrame", "Qgis.MapGridAnnotationPosition.OutsideMapFrame")
    for side in ("Right", "Top"):
        g.setAnnotationDisplay(hide, E(f"QgsLayoutItemMapGrid.{side}", f"Qgis.MapGridBorderSide.{side}"))
    left = E("QgsLayoutItemMapGrid.Left", "Qgis.MapGridBorderSide.Left")
    bottom = E("QgsLayoutItemMapGrid.Bottom", "Qgis.MapGridBorderSide.Bottom")
    g.setAnnotationPosition(outside_pos, bottom)
    g.setAnnotationDirection(E("QgsLayoutItemMapGrid.Horizontal", "Qgis.MapGridAnnotationDirection.Horizontal"), bottom)
    if left_labels:
        g.setAnnotationPosition(outside_pos, left)
        g.setAnnotationDirection(E("QgsLayoutItemMapGrid.Vertical", "Qgis.MapGridAnnotationDirection.Vertical"), left)
    else:
        g.setAnnotationDisplay(hide, left)
    m.updateBoundingRect()
    return m, h


def north_scale(layout, m, x, y, w, h):
    na = QgsLayoutItemPicture(layout)
    na.setPicturePath(":/images/north_arrows/layout_default_north_arrow.svg")
    def px(lon): return x + (lon - EXT.xMinimum()) / EXT.width() * w
    def py(lat): return y + (EXT.yMaximum() - lat) / EXT.height() * h
    na.attemptResize(QgsLayoutSize(4.0, 6.0, MM))
    na.attemptMove(QgsLayoutPoint(px(14.8) - 4.0, py(7.4), MM))
    na.setLinkedMap(m)
    layout.addLayoutItem(na)
    sb = QgsLayoutItemScaleBar(layout)
    sb.setStyle("Single Box")
    sb.setLinkedMap(m)
    try:
        sb.setUnits(E("Qgis.DistanceUnit.Kilometers", "QgsUnitTypes.DistanceKilometers"))
    except Exception as e:
        print("scale units", e)
    sb.setUnitLabel("km")
    sb.setUnitsPerSegment(200)
    sb.setNumberOfSegments(1)
    sb.setNumberOfSegmentsLeft(0)
    sb.setHeight(1.2)
    tf = fmt(8)
    bf = QgsTextBufferSettings()
    bf.setEnabled(True)
    bf.setSize(0.7)
    bf.setColor(QColor(255, 255, 255, 230))
    tf.setBuffer(bf)
    sb.setTextFormat(tf)
    sb.setBackgroundEnabled(False)
    layout.addLayoutItem(sb)
    sb.update()
    sb.attemptMove(QgsLayoutPoint(px(14.85) - sb.rect().width(), y + h - 10.0, MM))
    print("  scalebar h", round(sb.rect().height(), 1))


def legend(layout, m, rl, x, y, cols, units, extra=()):
    t = label_item(layout, units, x, y, 8.5, bold=True)
    lg = QgsLayoutItemLegend(layout)
    lg.setLinkedMap(m)
    lg.setAutoUpdateModel(False)
    layout.addLayoutItem(lg)
    model = lg.model()
    root = model.rootGroup()
    keep_ids = {rl.id()} | {e.id() for e in extra}
    for node in list(root.findLayers()):
        if node.layerId() not in keep_ids:
            root.removeChildNode(node)
    for e in extra:
        en = root.findLayer(e.id()) or root.addLayer(e)
        en2 = en.clone()
        root.addChildNode(en2)
        root.removeChildNode(en)
    node = root.findLayer(rl.id())
    if node is None:
        node = root.addLayer(rl)
    try:
        QgsLegendRenderer.setNodeLegendStyle(node, E("QgsLegendStyle.Hidden", "Qgis.LegendComponent.Hidden"))
    except Exception as e:
        print("hide layer name", e)
    try:
        n = len(model.layerLegendNodes(node))
        QgsMapLayerLegendUtils.setLegendNodeOrder(node, list(range(1, n)))
        model.refreshLayerLegend(node)
    except Exception as e:
        print("drop band label", e)
    lg.setTitle("")
    for role, top in (("SymbolLabel", 0.7), ("Symbol", 0.7)):
        try:
            comp = E(f"QgsLegendStyle.{role}", f"Qgis.LegendComponent.{role}")
            st = lg.style(comp)
            st.setTextFormat(fmt(8))
            st.setMargin(E("QgsLegendStyle.Top", "QgsLegendStyle.Side.Top"), top)
            lg.setStyle(comp, st)
        except Exception as e:
            print("legend style", role, e)
    lg.setColumnCount(cols)
    lg.setSplitLayer(True)
    lg.setSymbolWidth(4.5)
    lg.setSymbolHeight(2.6)
    lg.setColumnSpace(2.0)
    lg.setBoxSpace(0)
    lg.setBackgroundEnabled(False)
    lg.setFrameEnabled(False)
    lg.adjustBoxSize()
    lg.refresh()
    lg.attemptMove(QgsLayoutPoint(x - 0.5, y + t.rect().height() - 2.6, MM))
    print("  legend", units, round(lg.rect().width(), 1), "x", round(t.rect().height() + lg.rect().height(), 1))
    return lg


def figure(name, cols, gap, panels, leg_h):
    for l in proj.layoutManager().layouts():
        if l.name() == name:
            proj.layoutManager().removeLayout(l)
    nrows = (len(panels) + cols - 1) // cols
    pw = (PAGE_W - ML - MR - (cols - 1) * gap) / cols
    ph = pw / ASPECT
    page_h = MT + sum(TITLE_H + ph + ANNOT_H + leg_h[r] for r in range(nrows)) + MB
    layout = QgsPrintLayout(proj)
    layout.initializeDefaults()
    layout.setName(name)
    proj.layoutManager().addLayout(layout)
    layout.pageCollection().page(0).setPageSize(QgsLayoutSize(PAGE_W, page_h, MM))
    y_row = MT
    for r in range(nrows):
        y_map = y_row + TITLE_H
        for c in range(cols):
            i = r * cols + c
            if i >= len(panels):
                break
            p = panels[i]
            x = ML + c * (pw + gap)
            rl = raster(p["raster"], p["units"], classes(p["breaks"], p["colors"], p.get("fmt", "{:g}")))
            lyrs = [nga, states, zlines] + ([sig] if p.get("stipple") else []) + [neigh, outside, rl]
            m, h = map_panel(layout, x, y_map, pw, lyrs, left_labels=(c == 0))
            label_item(layout, f"({p['label']}) {p['title']}", x - 0.5, y_row + 0.2, 9)
            if i == 0:
                north_scale(layout, m, x, y_map, pw, h)
            if p.get("legend", True):
                legend(layout, m, rl, x, y_map + ph + ANNOT_H, p.get("cols", 3), p["units"], extra=[sig] if p.get("stipple") else [])
        y_row = y_map + ph + ANNOT_H + leg_h[r]
    exp = QgsLayoutExporter(layout)
    ps = QgsLayoutExporter.ImageExportSettings()
    ps.dpi = 600
    r1 = exp.exportToImage(os.path.join(OUT, name + "_qgis.png"), ps)
    r2 = exp.exportToPdf(os.path.join(OUT, name + "_qgis.pdf"), QgsLayoutExporter.PdfExportSettings())
    print("exported", name, r1, r2, f"{PAGE_W} x {round(page_h, 1)} mm")


days_b = [10, 15, 20, 25, 30, 40, 50, 61]
chg_b = [-20, -10, -5, 0, 5, 10, 20, 30, 57]
coup_b = [-0.7, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0]
heat_b = [5, 10, 15, 20, 25, 30, 40, 63]
hchg_b = [-30, -20, -10, -5, 0, 5, 10, 20, 31]

FIGS = [
    ("Fig3_frequency", 3, 5, [
        dict(label="a", title="1981\u20132002", raster="cdhe_days_mean_1981_2002", breaks=days_b, colors=YlOrRd, units="Compound days per year (a, b)", cols=4),
        dict(label="b", title="2003\u20132025", raster="cdhe_days_mean_2003_2025", breaks=days_b, colors=YlOrRd, units="Compound days per year", legend=False),
        dict(label="c", title="Change (b \u2212 a)", raster="cdhe_days_change_2003_2025_minus_1981_2002", breaks=chg_b, colors=RdBu_r, units="Change (days per year)", cols=2),
    ], [29]),
    ("Fig4_trend_tau", 2, 8, [
        dict(label="a", title="Trend 1981\u20132025", raster="cdhe_days_trend_per_decade",
             breaks=[-2, -1, 0, 1, 2, 3, 4, 6, 8.2], colors=RdBu_r, units="Days per year per decade", cols=3, stipple=True),
        dict(label="b", title="Soil moisture\u2013Tmax dependence (Kendall's \u03c4)", raster="copula_kendall_tau_SM_T",
             breaks=[-0.40, -0.35, -0.30, -0.25, -0.20, -0.14], colors=Blues_r[1:7], fmt="{:.2f}", units="Kendall's \u03c4", cols=3),
    ], [23]),
    ("Fig5_heatled_share", 3, 5, [
        dict(label="a", title="1981\u20132002", raster="heatled_share_pct_1981_2002", breaks=heat_b, colors=Purp, units="Heat-led events, % (a, b)", cols=4),
        dict(label="b", title="2003\u20132025", raster="heatled_share_pct_2003_2025", breaks=heat_b, colors=Purp, units="Heat-led events (%)", legend=False),
        dict(label="c", title="Change (b \u2212 a)", raster="heatled_share_change_2003_2025_minus_1981_2002", breaks=hchg_b, colors=RdBu_r, units="Change (percentage points)", cols=2),
    ], [29]),
    ("Fig6_coupling", 2, 8, [
        dict(label="a", title="DJF", raster="coupling_SM_Tmax_DJF_all", breaks=coup_b, colors=Blues_r, fmt="{:.1f}", units="r", legend=False),
        dict(label="b", title="MAM", raster="coupling_SM_Tmax_MAM_all", breaks=coup_b, colors=Blues_r, fmt="{:.1f}", units="r", legend=False),
        dict(label="c", title="JJAS", raster="coupling_SM_Tmax_JJAS_all", breaks=coup_b, colors=Blues_r, fmt="{:.1f}",
             units="Correlation of daily SM and Tmax anomalies (r), 1981\u20132025", cols=8),
        dict(label="d", title="ON", raster="coupling_SM_Tmax_ON_all", breaks=coup_b, colors=Blues_r, fmt="{:.1f}", units="r", legend=False),
    ], [0, 13]),
]

ONLY = globals().get("ONLY")
for name, cols, gap, panels, leg_h in FIGS:
    if ONLY and name not in ONLY:
        continue
    try:
        figure(name, cols, gap, panels, leg_h)
    except Exception:
        import traceback
        print("FAILED", name)
        traceback.print_exc()
proj.write(os.path.join(ROOT, "CDHE_result_maps.qgz"))
print("done")
