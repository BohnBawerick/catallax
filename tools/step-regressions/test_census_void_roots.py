"""The P1 census raw check builds the cavity shells of a solid with voids."""
import sys
import tempfile
import unittest
from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.StepData import StepData_Factors
from OCP.StepShape import StepShape_BrepWithVoids
from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL
from OCP.TopoDS import TopoDS_Solid
from OCP.Transfer import Transfer_TransientProcess
from OCP.gp import gp_Pnt
from test_loopless_faces import unique

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'research'))
import opened_import_census  # noqa: E402


class CensusVoidRoots(unittest.TestCase):
    def test_a_solid_with_a_void_keeps_its_cavity_shell(self):
        # ABC 00002690: the positional builder call returned the outer shell
        # alone, so the file failed only the census's own count comparison.
        solid, builder = TopoDS_Solid(), BRep_Builder()
        builder.MakeSolid(solid)
        builder.Add(solid, BRepPrimAPI_MakeBox(10., 10., 10.).Shell())
        builder.Add(solid, BRepPrimAPI_MakeBox(gp_Pnt(4., 4., 4.), 2., 2., 2.).Shell().Reversed())
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'void.step'
            writer = STEPControl_Writer()
            writer.Transfer(solid, STEPControl_AsIs)
            self.assertEqual(writer.Write(str(path)), IFSelect_RetDone)
            reader = STEPControl_Reader()
            self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
        model = reader.StepModel()
        roots = [model.Value(index) for index in range(1, model.NbEntities() + 1)
                 if isinstance(model.Value(index), StepShape_BrepWithVoids)]
        self.assertEqual(len(roots), 1)
        process = Transfer_TransientProcess()
        process.SetModel(model)
        factors = StepData_Factors()
        factors.InitializeFactors(1., 1., 1.)
        shape = opened_import_census.raw_root(roots[0], process, factors, 1e-7, 'void')
        self.assertEqual((len(unique(shape, TopAbs_SHELL)), len(unique(shape, TopAbs_FACE))), (2, 12))


if __name__ == '__main__':
    unittest.main()
