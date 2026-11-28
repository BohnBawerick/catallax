#!/usr/bin/env python3
"""Reopen the standalone saved-view fixtures in OpenCASCADE.

The fixtures are the writer's own output: the Rust test
saved_views_write_their_callouts_and_read_back compares them byte for byte.
Opening a file is not enough. Each view must come back with its camera, and
each callout it shows with its name, its drawing, the plane facing that camera
and the faces of its item. crates/catallax-step/TESTS.md records what
OpenCASCADE does not transfer.
"""
from pathlib import Path
import unittest

# Required here, not an optional skip: CI must actually run the native reader.
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.collections import Sequence_TDF_Label
from OCP.GeomAbs import GeomAbs_Cylinder, GeomAbs_Plane
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDF import TDF_AttributeIterator
from OCP.TDocStd import TDocStd_Document
from OCP.TopoDS import TopoDS
from OCP.XCAFDoc import (
    XCAFDoc_Datum, XCAFDoc_Dimension, XCAFDoc_DimTolTool, XCAFDoc_DocumentTool,
    XCAFDoc_GeomTolerance, XCAFDoc_ShapeTool, XCAFDoc_View,
)
from OCP.XCAFView import XCAFView_ProjectionType_Central, XCAFView_ProjectionType_Parallel

FIXTURES = Path(__file__).resolve().parents[2] / 'crates/catallax-step/tests/fixtures'
BORE = [('cylinder', (30, 25), 4)]
HOLES = [('cylinder', centre, 2) for centre in ((10, 12), (10, 32), (50, 12), (50, 32))]


def attribute(label, kinds):
    attributes = TDF_AttributeIterator(label)
    while attributes.More():
        value = attributes.Value()
        if isinstance(value, kinds):
            return value.GetObject()
        attributes.Next()
    return None


def faces(label):
    """The faces an item is on: a cylinder's axis point and radius, or a plane's normal."""
    first, second = Sequence_TDF_Label(), Sequence_TDF_Label()
    XCAFDoc_DimTolTool.GetRefShapeLabel_s(label, first, second)
    found = []
    for entry in [*first, *second]:
        surface = BRepAdaptor_Surface(TopoDS.Face(XCAFDoc_ShapeTool.GetShape_s(entry)))
        if surface.GetType() == GeomAbs_Cylinder:
            cylinder = surface.Cylinder()
            found.append(('cylinder', cylinder.Location().Coord()[:2], cylinder.Radius()))
        elif surface.GetType() == GeomAbs_Plane:
            found.append(('plane', surface.Plane().Axis().Direction().Coord()))
        else:
            found.append(('other',))
    return sorted(found)


class SavedViewConsumerTests(unittest.TestCase):
    def check(self, name, view_name, projection, direction, up, window, facing, shown):
        reader = STEPCAFControl_Reader()
        reader.SetViewMode(True)
        reader.SetGDTMode(True)
        document = TDocStd_Document(TCollection_ExtendedString('BinXCAF'))
        self.assertEqual(reader.ReadFile(str(FIXTURES / name)), IFSelect_RetDone, name)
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
            self.assertEqual(item.GetPlane().Direction().Coord(), facing, (name, shown_as))
            self.assertEqual(faces(callout), sorted(shown[shown_as]), (name, shown_as))
            seen.add(shown_as)
        self.assertEqual(seen, set(shown), name)

    def test_bore_view(self):
        self.check(
            'c4c-bore-view.step', 'Bore', XCAFView_ProjectionType_Parallel,
            (0, 1, 0), (0, 0, 1), (100, 60), (0, -1, 0),
            {'Datum A': [('plane', (0, 0, 1))],
             'Bore diameter': BORE,
             'Bore finish': BORE,
             'Bore position': BORE})

    def test_top_view(self):
        self.check(
            'c4c-top-view.step', 'Top', XCAFView_ProjectionType_Central,
            (0, 0, -1), (0, 1, 0), (90, 60), (0, 0, 1),
            {'Datum B': [('plane', (0, -1, 0))],
             'Datum C': [('plane', (-1, 0, 0))],
             'Hole position': HOLES,
             'Bore position': BORE,
             'Bore finish': BORE})


if __name__ == '__main__':
    unittest.main()
