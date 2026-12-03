# Study-area map for the compound drought-heatwave paper (QGIS 3.x / 4.x).
# Run in the QGIS Python console:
#   exec(open(r"<path to cdhe-nigeria>\qgis\qgis_study_area_map.py", encoding="utf-8").read())
import os
from qgis.core import (QgsProject, QgsVectorLayer, QgsCoordinateReferenceSystem, QgsFillSymbol, QgsLineSymbol,
                       QgsMarkerSymbol, QgsCategorizedSymbolRenderer, QgsRendererCategory, QgsSingleSymbolRenderer,
                       QgsPalLayerSettings, QgsTextFormat, QgsTextBufferSettings, QgsVectorLayerSimpleLabeling,
                       QgsPrintLayout, QgsLayoutItemMap, QgsLayoutItemMapGrid, QgsLayoutItemMapOverview,
                       QgsLayoutItemLegend, QgsLayoutItemScaleBar, QgsLayoutItemPicture, QgsLayoutItemLabel,
                       QgsLayoutPoint, QgsLayoutSize, QgsRectangle, QgsLayoutExporter, QgsFeature, QgsGeometry,
                       QgsPointXY, QgsField, QgsLayoutMeasurement, QgsLegendStyle, QgsApplication)
from qgis.PyQt.QtGui import QColor, QFont
from qgis.PyQt.QtCore import QVariant
import processing

REPO = r"C:\path\to\cdhe-nigeria"   # edit: folder where this repository was cloned
ROOT = os.path.join(REPO, "qgis")
os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
B = os.path.join(ROOT, "boundaries")
OUT = os.path.join(ROOT, "figures")
os.makedirs(OUT, exist_ok=True)
FONT = "Arial"
MM = None


def E(*paths):
    """Return the first enum/attribute that exists (QGIS 3 and 4 spell some enums differently)."""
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
proj.removeAllMapLayers()
for l in proj.layoutManager().layouts():
    if l.name() == "Study area":
        proj.layoutManager().removeLayout(l)
proj.setCrs(QgsCoordinateReferenceSystem("EPSG:4326"))
proj.setEllipsoid("EPSG:7030")


def load(name, file, subset=None):
    vl = QgsVectorLayer(os.path.join(B, file), name, "ogr")
    if subset:
        vl.setSubsetString(subset)
    if not vl.isValid():
        raise RuntimeError("could not load " + file)
    proj.addMapLayer(vl)
    return vl


def fmt(size, color="0,0,0", italic=False, bold=False, buffer=True):
    f = QgsTextFormat()
    font = QFont(FONT)
    font.setItalic(italic)
    font.setBold(bold)
    f.setFont(font)
    f.setSize(size)
    f.setColor(QColor(*[int(c) for c in color.split(",")]))
    if buffer:
        b = QgsTextBufferSettings()
        b.setEnabled(True)
        b.setSize(0.6)
        b.setColor(QColor(255, 255, 255, 220))
        f.setBuffer(b)
    return f


def label(layer, field, size, color="0,0,0", italic=False, bold=False, expression=False, placement=None, dist=1.2):
    s = QgsPalLayerSettings()
    s.fieldName = field
    s.isExpression = expression
    s.setFormat(fmt(size, color, italic, bold))
    if placement is not None:
        s.placement = placement
    s.dist = dist
    layer.setLabeling(QgsVectorLayerSimpleLabeling(s))
    layer.setLabelsEnabled(True)


# ---------------- layers ----------------
africa = load("Africa", "africa.geojson")
africa.setRenderer(QgsCategorizedSymbolRenderer("nga", [
    QgsRendererCategory(0, QgsFillSymbol.createSimple({"color": "225,225,225", "outline_color": "160,160,160", "outline_width": "0.15"}), "Other countries"),
    QgsRendererCategory(1, QgsFillSymbol.createSimple({"color": "200,40,40", "outline_color": "120,20,20", "outline_width": "0.15"}), "Nigeria")]))

neigh = load("Neighbours", "africa.geojson", "\"nga\" = 0")
neigh.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple(
    {"color": "232,232,232", "outline_color": "150,150,150", "outline_width": "0.2"})))

states = load("State boundary", "nigeria_states.geojson")
nga = processing.run("native:dissolve", {"INPUT": states, "FIELD": [], "OUTPUT": "memory:"})["OUTPUT"]
nga.setName("National boundary")
proj.addMapLayer(nga)
bands = load("bands", "zone_bands.geojson")
zones = processing.run("native:clip", {"INPUT": bands, "OVERLAY": nga, "OUTPUT": "memory:"})["OUTPUT"]
zones.setName("Climate zone")
proj.addMapLayer(zones)
proj.removeMapLayer(bands.id())

ZC = [("Coastal Forest", "26,152,80"), ("Derived Savanna", "102,189,99"), ("Southern Guinea", "166,217,106"),
      ("Northern Guinea", "217,239,139"), ("Sudan", "254,224,139"), ("Sahel", "253,174,97")]
zones.setRenderer(QgsCategorizedSymbolRenderer("zone", [
    QgsRendererCategory(n, QgsFillSymbol.createSimple({"color": c, "outline_style": "no"}), n) for n, c in ZC]))
states.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple(
    {"style": "no", "outline_color": "90,90,90", "outline_width": "0.15"})))
nga.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple(
    {"style": "no", "outline_color": "0,0,0", "outline_width": "0.5"})))

rivers = load("River", "rivers.geojson",
              "\"name\" IN ('Niger','Benue','Bénoué','Kaduna','Sokoto','Gongola','Komadugu Yobe','Hadejia')")
rivers.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple({"color": "40,110,180", "width": "0.45"})))
label(rivers, "CASE WHEN \"name\" IN ('Niger','Benue') THEN 'R. ' || \"name\" END", 8, "30,80,150", italic=True,
      expression=True, placement=E("Qgis.LabelPlacement.Curved", "QgsPalLayerSettings.Curved"))

lakes = load("Lake / reservoir", "lakes.geojson", "\"name\" IN ('Lake Chad','Kainji Reservoir')")
lakes.setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple(
    {"color": "160,200,230", "outline_color": "40,110,180", "outline_width": "0.2"})))

cities = load("City", "cities.geojson")
cities.setRenderer(QgsCategorizedSymbolRenderer("capital", [
    QgsRendererCategory(1, QgsMarkerSymbol.createSimple({"name": "star", "color": "200,0,0", "outline_color": "255,255,255", "outline_width": "0.2", "size": "3.2"}), "Federal capital"),
    QgsRendererCategory(0, QgsMarkerSymbol.createSimple({"name": "circle", "color": "0,0,0", "outline_color": "255,255,255", "outline_width": "0.2", "size": "1.6"}), "Major city")]))
label(cities, "name", 8, placement=E("Qgis.LabelPlacement.AroundPoint", "QgsPalLayerSettings.AroundPoint"), dist=0.8)

# annotation points: neighbouring countries and the sea
annot = QgsVectorLayer("Point?crs=EPSG:4326&field=txt:string&field=kind:integer", "annot", "memory")
for x, y, t, k in [(2.55, 10.4, "BENIN", 0), (8.6, 14.05, "NIGER", 0), (14.75, 13.55, "CHAD", 0),
                   (13.3, 6.6, "CAMEROON", 0), (5.2, 3.75, "Gulf of Guinea", 1)]:
    f = QgsFeature(annot.fields())
    f.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(x, y)))
    f.setAttributes([t, k])
    annot.dataProvider().addFeature(f)
annot.setRenderer(QgsSingleSymbolRenderer(QgsMarkerSymbol.createSimple({"name": "circle", "size": "0", "color": "0,0,0,0", "outline_style": "no"})))
label(annot, "txt", 8, "100,100,100", italic=True, placement=E("Qgis.LabelPlacement.OverPoint", "QgsPalLayerSettings.OverPoint"), dist=0)
s = annot.labeling().settings()
s.setFormat(fmt(8, "100,100,100", italic=True, buffer=False))
annot.setLabeling(QgsVectorLayerSimpleLabeling(s))
proj.addMapLayer(annot)

# ---------------- layout ----------------
W, H = 180, 121
layout = QgsPrintLayout(proj)
layout.initializeDefaults()
layout.setName("Study area")
proj.layoutManager().addLayout(layout)
layout.pageCollection().page(0).setPageSize(QgsLayoutSize(W, H, MM))

EXT = QgsRectangle(2.2, 3.3, 15.2, 14.4)
mx, my, mw = 10, 5, 122
mh = mw * EXT.height() / EXT.width()

main = QgsLayoutItemMap(layout)
main.attemptMove(QgsLayoutPoint(mx, my, MM))
main.attemptResize(QgsLayoutSize(mw, mh, MM))
main.setCrs(QgsCoordinateReferenceSystem("EPSG:4326"))
main.setLayers([annot, cities, lakes, rivers, nga, states, zones, neigh])
main.setKeepLayerSet(True)
main.setExtent(EXT)
main.setBackgroundColor(QColor(214, 234, 248))
main.setFrameEnabled(True)
main.setFrameStrokeWidth(QgsLayoutMeasurement(0.3, MM))
layout.addLayoutItem(main)

g = QgsLayoutItemMapGrid("Graticule", main)
main.grids().addGrid(g)
g.setIntervalX(2)
g.setIntervalY(2)
g.setOffsetX(0)
g.setOffsetY(0)
gl = QgsLineSymbol.createSimple({"color": "120,120,120,110", "width": "0.1", "line_style": "dash"})
g.setLineSymbol(gl)
g.setAnnotationEnabled(True)
g.setAnnotationFormat(E("QgsLayoutItemMapGrid.DecimalWithSuffix", "Qgis.MapGridAnnotationFormat.DecimalWithSuffix"))
g.setAnnotationPrecision(0)
g.setAnnotationTextFormat(fmt(8, buffer=False))
g.setFrameStyle(E("QgsLayoutItemMapGrid.Zebra", "Qgis.MapGridFrameStyle.Zebra"))
g.setFrameWidth(1.2)
for side, pos, dirn in (("Left", "OutsideMapFrame", "Vertical"), ("Right", "HideAll", None),
                        ("Top", "HideAll", None), ("Bottom", "OutsideMapFrame", "Horizontal")):
    border = E(f"QgsLayoutItemMapGrid.{side}", f"Qgis.MapGridBorderSide.{side}")
    if pos == "HideAll":
        g.setAnnotationDisplay(E("QgsLayoutItemMapGrid.HideAll", "Qgis.MapGridComponentVisibility.HideAll"), border)
    else:
        g.setAnnotationPosition(E("QgsLayoutItemMapGrid.OutsideMapFrame", "Qgis.MapGridAnnotationPosition.OutsideMapFrame"), border)
        g.setAnnotationDirection(E(f"QgsLayoutItemMapGrid.{dirn}", f"Qgis.MapGridAnnotationDirection.{dirn}"), border)
main.updateBoundingRect()

# locator inset (Africa)
rx, rw = mx + mw + 6, W - (mx + mw + 6) - 4
inset = QgsLayoutItemMap(layout)
inset.attemptMove(QgsLayoutPoint(rx, my, MM))
inset.attemptResize(QgsLayoutSize(rw, rw * 1.05, MM))
inset.setCrs(QgsCoordinateReferenceSystem("EPSG:4326"))
inset.setLayers([africa])
inset.setKeepLayerSet(True)
inset.setExtent(QgsRectangle(-19, -36, 53, 39))
inset.setBackgroundColor(QColor(214, 234, 248))
inset.setFrameEnabled(True)
inset.setFrameStrokeWidth(QgsLayoutMeasurement(0.3, MM))
layout.addLayoutItem(inset)
ov = QgsLayoutItemMapOverview("Main extent", inset)
inset.overviews().addOverview(ov)
ov.setLinkedMap(main)
ov.setFrameSymbol(QgsFillSymbol.createSimple({"style": "no", "outline_color": "0,0,0", "outline_width": "0.35"}))
tag = QgsLayoutItemLabel(layout)
tag.setText("Africa")
tag.setTextFormat(fmt(8, "80,80,80", italic=True, buffer=False))
tag.adjustSizeToText()
tag.attemptMove(QgsLayoutPoint(rx + 1.5, my + 1.5, MM))
layout.addLayoutItem(tag)

# legend
leg = QgsLayoutItemLegend(layout)
leg.setLinkedMap(main)
leg.setAutoUpdateModel(False)
layout.addLayoutItem(leg)
root = leg.model().rootGroup()
keep = {zones.id(), nga.id(), states.id(), rivers.id(), lakes.id(), cities.id()}
for node in list(root.findLayers()):
    if node.layerId() not in keep:
        root.removeChildNode(node)
order = [zones, nga, states, rivers, lakes, cities]
for i, lyr in enumerate(order):
    node = root.findLayer(lyr.id())
    if node is not None:
        clone = node.clone()
        root.insertChildNode(i, clone)
        root.removeChildNode(node)
leg.setTitle("")
for role, size, bold in (("Title", 9, True), ("Group", 8.5, True), ("Subgroup", 8, False), ("SymbolLabel", 8, False)):
    try:
        st = leg.style(E(f"QgsLegendStyle.{role}", f"Qgis.LegendComponent.{role}"))
        tf = fmt(size, bold=bold, buffer=False)
        st.setTextFormat(tf)
        leg.setStyle(E(f"QgsLegendStyle.{role}", f"Qgis.LegendComponent.{role}"), st)
    except Exception as e:
        print("legend style", role, e)
for role, top in (("Group", 2.2), ("Subgroup", 2.2), ("Symbol", 1.1), ("SymbolLabel", 1.1)):
    try:
        comp = E(f"QgsLegendStyle.{role}", f"Qgis.LegendComponent.{role}")
        st = leg.style(comp)
        st.setMargin(E("QgsLegendStyle.Top", "QgsLegendStyle.Side.Top"), top)
        leg.setStyle(comp, st)
    except Exception as e:
        print("legend margin", role, e)
leg.setSymbolWidth(5)
leg.setSymbolHeight(2.6)
leg.setBackgroundEnabled(False)
leg.setFrameEnabled(False)
leg.adjustBoxSize()
leg.refresh()
leg.attemptMove(QgsLayoutPoint(rx, my + rw * 1.05 + 3, MM))

# north arrow (inside the main map, top-left over Niger)
na = QgsLayoutItemPicture(layout)
na.setPicturePath(":/images/north_arrows/layout_default_north_arrow.svg")
na.attemptResize(QgsLayoutSize(7, 10, MM))
na.attemptMove(QgsLayoutPoint(mx + 3, my + 3, MM))
na.setLinkedMap(main)
layout.addLayoutItem(na)

# scale bar (inside the main map, bottom-right over Cameroon)
sb = QgsLayoutItemScaleBar(layout)
sb.setStyle("Single Box")
sb.setLinkedMap(main)
try:
    sb.setUnits(E("Qgis.DistanceUnit.Kilometers", "QgsUnitTypes.DistanceKilometers"))
except Exception as e:
    print("scale units", e)
sb.setUnitLabel("km")
sb.setUnitsPerSegment(100)
sb.setNumberOfSegments(2)
sb.setNumberOfSegmentsLeft(0)
sb.setHeight(1.5)
sb.setTextFormat(fmt(8, buffer=False))
sb.setBackgroundEnabled(False)
layout.addLayoutItem(sb)
sb.update()
sb.attemptMove(QgsLayoutPoint(mx + mw - 38, my + mh - 9, MM))

# CRS and source note
note = QgsLayoutItemLabel(layout)
note.setText("CRS: WGS 84 (EPSG:4326)\nBase data: Natural Earth\nZones: this study")
note.setTextFormat(fmt(8, "70,70,70", buffer=False))
note.adjustSizeToText()
note.attemptMove(QgsLayoutPoint(rx, H - 4 - note.rect().height(), MM))
layout.addLayoutItem(note)

# export
exp = QgsLayoutExporter(layout)
ps = QgsLayoutExporter.ImageExportSettings()
ps.dpi = 600
r1 = exp.exportToImage(os.path.join(OUT, "Fig1_study_area_qgis.png"), ps)
pp = QgsLayoutExporter.PdfExportSettings()
r2 = exp.exportToPdf(os.path.join(OUT, "Fig1_study_area_qgis.pdf"), pp)
proj.write(os.path.join(ROOT, "CDHE_study_area.qgz"))
print("legend bottom", round(my + rw * 1.05 + 3 + leg.rect().height(), 1), "note top", round(H - 4 - note.rect().height(), 1))
print("exported", r1, r2, "legend", round(leg.rect().width(), 1), "x", round(leg.rect().height(), 1), "mm; scalebar", round(sb.rect().width(), 1), "mm")
