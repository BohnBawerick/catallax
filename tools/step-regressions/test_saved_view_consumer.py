#!/usr/bin/env python3
"""Reopen the standalone saved-view fixtures in OpenCASCADE.

The fixtures are the writer's own output: the Rust test
saved_views_write_their_callouts_and_read_back compares them byte for byte.
Opening a file is not enough. Each view must come back with its camera, and
each callout it shows with its name, its drawing, the plane facing that camera
and the faces of its item. crates/catallax-step/TESTS.md records what
OpenCASCADE does not transfer.
"""
from collections import Counter
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest

# Required here, not an optional skip: CI must actually run the native reader.
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.collections import Sequence_TDF_Label
from OCP.GeomAbs import GeomAbs_BSplineCurve, GeomAbs_Cylinder, GeomAbs_Line, GeomAbs_Plane
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDF import TDF_AttributeIterator
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.XCAFDoc import (
    XCAFDoc_Datum, XCAFDoc_Dimension, XCAFDoc_DimTolTool, XCAFDoc_DocumentTool,
    XCAFDoc_GeomTolerance, XCAFDoc_ShapeTool, XCAFDoc_View,
)
from OCP.XCAFView import XCAFView_ProjectionType_Central, XCAFView_ProjectionType_Parallel

FIXTURES = Path(__file__).resolve().parents[2] / 'crates/catallax-step/tests/fixtures'
BORE = [('cylinder', (30, 25), 4)]
HOLES = [('cylinder', centre, 2) for centre in ((10, 12), (10, 32), (50, 12), (50, 32))]
BORE_CALLOUTS = {
    'Datum A': [('plane', (0, 0, 1), 0)],
    'Bore diameter': BORE,
    'Bore finish': BORE,
    'Bore position': BORE,
}


def attribute(label, kinds):
    attributes = TDF_AttributeIterator(label)
    while attributes.More():
        value = attributes.Value()
        if isinstance(value, kinds):
            return value.GetObject()
        attributes.Next()
    return None


def faces(label):
    first, second = Sequence_TDF_Label(), Sequence_TDF_Label()
    XCAFDoc_DimTolTool.GetRefShapeLabel_s(label, first, second)
    found = []
    for entry in [*first, *second]:
        surface = BRepAdaptor_Surface(TopoDS.Face(XCAFDoc_ShapeTool.GetShape_s(entry)))
        if surface.GetType() == GeomAbs_Cylinder:
            cylinder = surface.Cylinder()
            found.append(('cylinder', cylinder.Location().Coord()[:2], cylinder.Radius()))
        elif surface.GetType() == GeomAbs_Plane:
            plane = surface.Plane()
            normal = plane.Axis().Direction().Coord()
            distance = sum(a * b for a, b in zip(plane.Location().Coord(), normal))
            found.append(('plane', normal, round(distance, 8)))
        else:
            found.append(('other',))
    return sorted(found)


def point(coordinates):
    return tuple(round(value, 8) for value in coordinates)


def segment(a, b):
    return tuple(sorted((point(a), point(b))))


def transferred_strokes(shape):
    strokes = Counter()
    edges = TopExp_Explorer(shape, TopAbs_EDGE)
    while edges.More():
        curve = BRepAdaptor_Curve(TopoDS.Edge(edges.Current()))
        first, last = curve.FirstParameter(), curve.LastParameter()
        parameters = [first]
        if curve.GetType() == GeomAbs_BSplineCurve:
            spline = curve.BSpline()
            if spline.Degree() != 1:
                raise AssertionError("transferred stroke is curved")
            parameters.extend(knot for knot in spline.Knots() if first < knot < last)
        elif curve.GetType() != GeomAbs_Line:
            raise AssertionError(f"unexpected stroke curve {curve.GetType()}")
        parameters.append(last)
        points = [curve.Value(parameter).Coord() for parameter in parameters]
        strokes.update(segment(a, b) for a, b in zip(points, points[1:]))
        edges.Next()
    return strokes


def fixture_callouts(path):
    """Read the pinned STEP strokes and planes whose lettering the Rust test checks."""
    records = dict(re.findall(r"^(#\d+)=(.+);$", path.read_text(), re.MULTILINE))

    def refs(record):
        return re.findall(r"#\d+", record)

    def coordinates(entity):
        return tuple(map(float, records[entity].split('(', 2)[2].removesuffix('))').split(',')))

    plane_by_callout = {}
    for record in records.values():
        if record.startswith('ANNOTATION_PLANE('):
            _, surface, callout = refs(record)
            [frame] = refs(records[surface])
            plane_by_callout[callout] = tuple(point(coordinates(key)) for key in refs(records[frame]))

    callouts = {}
    for key, record in records.items():
        if record.startswith('DRAUGHTING_CALLOUT('):
            name = record.split("'")[1]
            [occurrence] = refs(record)
            _, geometry = refs(records[occurrence])
            strokes = Counter()
            for polyline in refs(records[geometry]):
                points = [coordinates(key) for key in refs(records[polyline])]
                strokes.update(segment(a, b) for a, b in zip(points, points[1:]))
            callouts[name] = (plane_by_callout[key], strokes)
    return callouts


class SavedViewConsumerTests(unittest.TestCase):
    def check(self, name, view_name, projection, direction, up, window, facing, shown, *, source=None):
        fixture = FIXTURES / name
        expected = fixture_callouts(fixture)
        self.assertEqual(set(expected), set(shown))
        reader = STEPCAFControl_Reader()
        reader.SetViewMode(True)
        reader.SetGDTMode(True)
        document = TDocStd_Document(TCollection_ExtendedString('BinXCAF'))
        self.assertEqual(reader.ReadFile(str(source or fixture)), IFSelect_RetDone, name)
        self.assertTrue(reader.Transfer(document), name)
        tool = XCAFDoc_DocumentTool.ViewTool_s(document.Main())

        # The one saved view and its camera.
        views = Sequence_TDF_Label()
        tool.GetViewLabels(views)
        [label] = list(views)
        view = attribute(label, XCAFDoc_View)
        self.assertEqual(view.Name().ToCString(), view_name)
        self.assertEqual(view.Type(), projection)
        self.assertEqual(view.ViewDirection().Coord(), direction)
        self.assertEqual(view.UpDirection().Coord(), up)
        self.assertEqual((view.WindowHorizontalSize(), view.WindowVerticalSize()), window)

        # Each callout the view shows: its name, drawing, plane and faces.
        callouts = Sequence_TDF_Label()
        self.assertTrue(tool.GetRefGDTLabel(label, callouts), name)
        seen = set()
        for callout in callouts:
            item = attribute(callout, (XCAFDoc_Dimension, XCAFDoc_GeomTolerance, XCAFDoc_Datum))
            shown_as = item.GetPresentationName().ToCString()
            self.assertIn(shown_as, shown, name)
            self.assertFalse(item.GetPresentation().IsNull(), (name, shown_as))
            self.assertTrue(item.HasPlane(), (name, shown_as))
            plane = item.GetPlane()
            self.assertEqual(plane.Direction().Coord(), facing, (name, shown_as))
            frame, strokes = expected[shown_as]
            self.assertEqual(
                (point(plane.Location().Coord()), plane.Direction().Coord(), plane.XDirection().Coord()),
                frame, (name, shown_as, 'plane placement'),
            )
            self.assertEqual(transferred_strokes(item.GetPresentation()), strokes,
                             (name, shown_as, 'drawing strokes'))
            self.assertEqual(faces(callout), sorted(shown[shown_as]), (name, shown_as, 'attached face'))
            seen.add(shown_as)
        self.assertEqual(seen, set(shown), name)

    def check_bore_view(self, source=None):
        self.check(
            'c4c-bore-view.step', 'Bore', XCAFView_ProjectionType_Parallel,
            (0, 1, 0), (0, 0, 1), (100, 60), (0, -1, 0),
            BORE_CALLOUTS, source=source)

    def test_bore_view(self):
        self.check_bore_view()

    def test_parallel_face_at_wrong_height_fails_attachment_check(self):
        fixture = (FIXTURES / 'c4c-bore-view.step').read_text()
        underside = "#779=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#780,#16,#23);"
        self.assertEqual(fixture.count(underside), 1)
        altered = fixture.replace(underside, underside.replace('#23', '#174'))
        with TemporaryDirectory() as directory:
            source = Path(directory) / 'wrong-datum-face.step'
            source.write_text(altered)
            with self.assertRaisesRegex(AssertionError, 'Datum A.*attached face'):
                self.check_bore_view(source)

    def test_top_view(self):
        self.check(
            'c4c-top-view.step', 'Top', XCAFView_ProjectionType_Central,
            (0, 0, -1), (0, 1, 0), (90, 60), (0, 0, 1),
            {'Datum B': [('plane', (0, -1, 0), 0)],
             'Datum C': [('plane', (-1, 0, 0), 0)],
             'Hole position': HOLES,
             'Bore position': BORE,
             'Bore finish': BORE})


if __name__ == '__main__':
    unittest.main()
