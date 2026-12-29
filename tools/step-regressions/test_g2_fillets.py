"""Curvature-continuous fillets: STEP read by OpenCASCADE, raw where it can.

The Rust test `g2_fillets` writes the files. Each is a 20 x 20 x 10 block
with a G2 fillet on top edges along y. The removed volume is 20 mm times the
area between the quintic section and the edge, integrated here in the power
basis, a different method from the Rust test's quadrature.

The G2 check reads OpenCASCADE's own curvature of the blend surface at its
rails. At a rail on a plane both principal curvatures are zero, as the
plane's are, and the surface normal is the plane's. OpenCASCADE's circular
fillet of the same radius, built here for contrast, has curvature 1/r there:
it is tangent to the plane (G1) but its curvature jumps.
"""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from OCP.BRep import BRep_Tool
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GeomAbs import GeomAbs_BSplineSurface, GeomAbs_Cylinder
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepLProp import BRepLProp_SLProps
from OCP.ShapeAnalysis import ShapeAnalysis_Surface
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_SOLID
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools/checks'))
from raw_step import raw_shapes


def items(shape, kind):
    walk = TopExp_Explorer(shape, kind)
    while walk.More():
        yield walk.Current()
        walk.Next()


def step_fraction(fullness):
    """The quintic's control step over the contact distance for a right
    angle: 6 w sin(45) / (5 (1 + 2 sin(45))), SMLib's fairing rule."""
    sine = math.sqrt(0.5)
    return 6 * fullness * sine / (5 * (1 + 2 * sine))


def poly_mul(a, b):
    out = [0.0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def power_basis(controls):
    """Power-basis coefficients of a Bezier curve coordinate."""
    n = len(controls) - 1
    coefficients = [0.0] * (n + 1)
    for j, c in enumerate(controls):
        # B_j^n(t) = C(n, j) t^j (1 - t)^(n - j)
        for k in range(n - j + 1):
            coefficients[j + k] += math.comb(n, j) * math.comb(n - j, k) * (-1) ** k * c
    return coefficients


def removed_area(s, fullness):
    f = step_fraction(fullness)
    xs = [-s, -s * (1 - f), -s * (1 - 2 * f), 0.0, 0.0, 0.0]
    ys = [0.0, 0.0, 0.0, -s * (1 - 2 * f), -s * (1 - f), -s]
    x, y = power_basis(xs), power_basis(ys)
    dx = [k * c for k, c in enumerate(x)][1:]
    dy = [k * c for k, c in enumerate(y)][1:]
    integrand = [a - b for a, b in zip(poly_mul(x, dy), poly_mul(y, dx))]
    twice = sum(c / (k + 1) for k, c in enumerate(integrand))
    return abs(twice) / 2


def section_first_moment(s, fullness):
    """The section's first moment about the wall, the integral of |x| over
    the area between the section and the edge: Green's theorem gives the
    integral of x^2 / 2 dy along the section alone."""
    f = step_fraction(fullness)
    xs = [-s, -s * (1 - f), -s * (1 - 2 * f), 0.0, 0.0, 0.0]
    ys = [0.0, 0.0, 0.0, -s * (1 - 2 * f), -s * (1 - f), -s]
    x, y = power_basis(xs), power_basis(ys)
    dy = [k * c for k, c in enumerate(y)][1:]
    integrand = poly_mul(poly_mul(x, x), dy)
    return abs(sum(c / (k + 1) for k, c in enumerate(integrand))) / 2


def ring_volume(base, wall, s, sign):
    """Pappus: each meridian section of area A and first moment M about the
    wall, at radius wall from the axis, sweeps 2 pi (wall A + M)."""
    return base + sign * 2 * math.pi * (wall * removed_area(s, 1) + section_first_moment(s, 1))


# A hole of radius 5 through a 40 x 40 x 10 plate at (20, 20), its top rim
# rounded at 1, and a boss of radius 8 on a 60 x 40 x 10 plate at (30, 20),
# its root rounded at 2: the centre, the wall's radius and the volume.
RINGS = {
    'g2-hole-rim.step': ((20, 20), 5.0, ring_volume(16000 - 250 * math.pi, 5.0, 1.0, -1)),
    'g2-boss-root.step': ((30, 20), 8.0, ring_volume(24000 + 640 * math.pi, 8.0, 2.0, 1)),
}


def section_integral(s, length, steps=20000):
    """The integral of `length(y)` over the region a right-angle section of
    contact distance `s` removes, with `y` the distance from the first face:
    Simpson's rule along the section."""
    f = step_fraction(1)
    y = power_basis([s, s * (1 - f), s * (1 - 2 * f), 0.0, 0.0, 0.0])
    z = power_basis([0.0, 0.0, 0.0, s * (1 - 2 * f), s * (1 - f), s])
    dy = [k * c for k, c in enumerate(y)][1:]

    def value(poly, t):
        out = 0.0
        for c in reversed(poly):
            out = out * t + c
        return out

    total = 0.0
    for i in range(steps + 1):
        t = i / steps
        weight = 1 if i in (0, steps) else 4 if i % 2 else 2
        total += weight * value(z, t) * length(value(y, t)) * abs(value(dy, t))
    return total / (3 * steps)


# A block 40 x 10 x 15 joined to a rod of radius 10: the round on the block's
# top edge y = 5 runs from x = 40 to the rod's wall. A bar 40 x 16 x 10 with a
# half disc end and a peg of radius 8 on it: the round on its front top edge
# runs to the peg's wall. Faces and volume.
BLOCK_AND_ROD = (3000 * math.pi + 6000
                 - 15 * (5 * math.sqrt(75) + 100 * math.asin(0.5)))
BAR_AND_PEG = 6400 + 960 * math.pi
# A convex rim sweeps inwards from the rod wall.
RINGS['g2-rod-rim.step'] = ((0, 0), 10.0, BLOCK_AND_ROD - 2 * math.pi * (
    10 * removed_area(2, 1) - section_first_moment(2, 1)))
TO_THE_ROD = section_integral(2, lambda y: 40 - math.sqrt(100 - (5 - y) ** 2))
TO_THE_PEG = section_integral(2, lambda y: 40 - math.sqrt(64 - (8 - y) ** 2))
ENDS = {
    'g2-block-into-cylinder.step': (8, BLOCK_AND_ROD - TO_THE_ROD),
    'g2-peg-front.step': (8, BAR_AND_PEG - TO_THE_PEG),
}

# Corners of three rounds: faces, the rounds' radius, and the volume if each
# round ran whole to the vertex. A fitted patch has no closed form: it lies in
# the cube of side r at the vertex, so the volume is within r^3 of that.
BALL = 1 - math.pi / 4
CORNERS = {
    'g2-box-corner.step': (10, 3.0, 24000 - 90 * removed_area(3, 1)),
    'g2-pocket-corner.step': (15, 2.0, 21000 + 55 * removed_area(2, 1)),
    'g2-bar-corner.step': (11, 2.0, BAR_AND_PEG - TO_THE_PEG - 26 * removed_area(2, 1)),
    'rolling-corner-curvature.step': (10, 5.0, 48000 - 120 * BALL * 25),
    'rolling-corner-tight.step': (10, 3.0, 24000 - 90 * BALL * 9),
    'rolling-box-cut.step': (11, 3.0, 24000 - 90 * BALL * 9 - 80 * math.pi),
    'rolling-reduce.step': (10, 2.0, 12000 - 105 * BALL * 4),
    'rolling-taper.step': (10, 2.0, 12000 - 105 * BALL * 4),
    'g2-residue.step': (11, 2.0, BAR_AND_PEG - TO_THE_PEG - 26 * removed_area(2, 1)),
    'g2-residue-cut.step': (12, 2.0, BAR_AND_PEG - TO_THE_PEG - 26 * removed_area(2, 1) - 40 * math.pi),
    'rolling-bar.step': (11, 2.0, BAR_AND_PEG - 66 * BALL * 4),
    'rolling-bar-cut.step': (12, 2.0, BAR_AND_PEG - 66 * BALL * 4 - 40 * math.pi),
    'rolling-residue.step': (11, 2.0, BAR_AND_PEG - 66 * BALL * 4),
    'rolling-residue-cut.step': (12, 2.0, BAR_AND_PEG - 66 * BALL * 4 - 40 * math.pi),
}

# The bores of radius 2 in the drilled ones: centre and length. The wall is one
# face that goes all the way round.
BORES = {
    'rolling-box-cut.step': ((20, 15), 20),
    'g2-residue-cut.step': ((20, 8), 10),
    'rolling-bar-cut.step': ((20, 8), 10),
    'rolling-residue-cut.step': ((20, 8), 10),
}


def bore_walls(shape, centre):
    """The areas of the round walls of radius 2 upright on `centre`."""
    areas = []
    for face in items(shape, TopAbs_FACE):
        surface = BRepAdaptor_Surface(TopoDS.Face(face))
        if surface.GetType() != GeomAbs_Cylinder:
            continue
        axis = surface.Cylinder().Axis()
        at, way = axis.Location(), axis.Direction()
        if (abs(way.Z()) > 1 - 1e-12 and abs(surface.Cylinder().Radius() - 2) < 1e-9
                and math.hypot(at.X() - centre[0], at.Y() - centre[1]) < 1e-9):
            properties = GProp_GProps()
            BRepGProp.SurfaceProperties_s(face, properties)
            areas.append(properties.Mass())
    return areas


def read_step(path):
    """The standard reader: the raw builder's 1e-7 mm drops the pcurves of
    fitted faces farther than that."""
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, path
    assert reader.TransferRoots() > 0
    return reader.OneShape()


def volume_of(shape):
    properties = GProp_GProps()
    BRepGProp.VolumePropertiesGK_s(shape, properties, Eps=1e-10, OnlyClosed=True)
    return properties.Mass()


def second_form(face, point, frame):
    """The surface's unit normal at `point` and its second fundamental form
    on the two directions of `frame`: the normal curvature along each and
    the mixed term between them. A direction counts by its part in the
    tangent plane."""
    surface = BRep_Tool.Surface_s(face)
    uv = ShapeAnalysis_Surface(surface).ValueOfUV(point, 1e-7)
    props = BRepLProp_SLProps(BRepAdaptor_Surface(face), uv.X(), uv.Y(), 2, 1e-9)
    du, dv = props.D1U(), props.D1V()
    normal = du.Crossed(dv)
    normal.Normalize()
    e, f, g = du.Dot(du), du.Dot(dv), dv.Dot(dv)
    l, m, n = props.D2U().Dot(normal), props.DUV().Dot(normal), props.D2V().Dot(normal)

    def parts(w):
        return ((w.Dot(du) * g - w.Dot(dv) * f) / (e * g - f * f),
                (w.Dot(dv) * e - w.Dot(du) * f) / (e * g - f * f))

    def form(first, second):
        (a, b), (c, d) = parts(first), parts(second)
        return l * a * c + m * (a * d + b * c) + n * b * d

    along, across = frame
    return normal, (form(along, along), form(along, across), form(across, across))


def patch_seams(shape, count=1):
    """The biquintic patches, and for each of their
    edges the largest angle between the normals of the patch and the round
    beside it and the largest step in the second fundamental form across the
    edge. Both forms are taken on one frame, the edge's tangent and the
    direction across it in the patch's tangent plane, with the round's
    normal turned to the patch's side. A round that bends the other way, or
    twists differently along the edge, steps by the whole difference."""
    faces = [TopoDS.Face(f) for f in items(shape, TopAbs_FACE)]
    splines = [f for f in faces
               if BRepAdaptor_Surface(f).GetType() == GeomAbs_BSplineSurface]
    patches = [f for f in splines if BRepAdaptor_Surface(f).UDegree() == 5
               and BRepAdaptor_Surface(f).VDegree() == 5]
    assert len(patches) == count, len(patches)
    found = []
    for patch, edge in ((p, e) for p in patches for e in items(p, TopAbs_EDGE)):
        beside = [f for f in faces if not f.IsSame(patch)
                  and any(e.IsSame(edge) for e in items(f, TopAbs_EDGE))]
        assert len(beside) == 1, len(beside)
        curve = BRepAdaptor_Curve(TopoDS.Edge(edge))
        first, last = curve.FirstParameter(), curve.LastParameter()
        angle = step = 0.0
        for k in range(1, 24):
            t = first + (last - first) * k / 24
            point = curve.Value(t)
            tangent = curve.DN(t, 1)
            tangent.Normalize()
            normal, _ = second_form(patch, point, (tangent, tangent))
            frame = (tangent, normal.Crossed(tangent))
            n0, form0 = second_form(patch, point, frame)
            n1, form1 = second_form(beside[0], point, frame)
            side = 1.0 if n0.Dot(n1) > 0 else -1.0
            angle = max(angle, math.acos(min(1.0, side * n0.Dot(n1))))
            step = max(step, *(abs(a - side * b) for a, b in zip(form0, form1)))
        found.append((angle, step))
    return found


def check_end(case, path, faces, volume):
    shape = read_step(path)
    case.assertTrue(BRepCheck_Analyzer(shape).IsValid())
    case.assertEqual(len(list(items(shape, TopAbs_SOLID))), 1)
    case.assertEqual(len(list(items(shape, TopAbs_FACE))), faces)
    found = volume_of(shape)
    print(f'{path.name}: volume {found!r} mm^3, expected {volume!r}')
    case.assertAlmostEqual(found, volume, delta=1e-5)


def check_corner(case, path, faces, radius, whole):
    shape = read_step(path)
    case.assertTrue(BRepCheck_Analyzer(shape).IsValid())
    case.assertEqual(len(list(items(shape, TopAbs_SOLID))), 1)
    case.assertEqual(len(list(items(shape, TopAbs_FACE))), faces)
    found = volume_of(shape)
    print(f'{path.name}: volume {found!r} mm^3, {found - whole:+.6f} from whole rounds')
    case.assertLess(abs(found - whole), radius ** 3)
    # The agreed bound on a patch's seams: 0.5% of 1 / r.
    for angle, step in patch_seams(shape):
        print(f'{path.name}: seam normals {angle:.3e} rad apart, second form step {step:.3e} / mm')
        case.assertLess(angle, 1e-4)
        case.assertLess(step, 0.005 / radius)
    return found


CASES = {
    'g2-box.step': (7, 4000 - 20 * removed_area(2, 1)),
    'g2-box-radius-3.step': (7, 4000 - 20 * removed_area(3, 1)),
    'g2-box-thin.step': (7, 4000 - 20 * removed_area(3, 0.5)),
    'g2-two-edges.step': (8, 4000 - 40 * removed_area(2, 1.25)),
}


def rail_curvatures(face):
    """Largest principal curvature magnitude and the normal at the middle of
    each rail, and the curvature at the middle of the section. The section
    runs along the degree-5 parameter, the rails along the degree-1 one."""
    adaptor = BRepAdaptor_Surface(face)
    u0, u1 = adaptor.FirstUParameter(), adaptor.LastUParameter()
    v0, v1 = adaptor.FirstVParameter(), adaptor.LastVParameter()
    um, vm = (u0 + u1) / 2, (v0 + v1) / 2
    if adaptor.UDegree() == 5:
        points = {'rail0': (u0, vm), 'rail1': (u1, vm), 'middle': (um, vm)}
    else:
        assert adaptor.VDegree() == 5
        points = {'rail0': (um, v0), 'rail1': (um, v1), 'middle': (um, vm)}
    found = {}
    for name, (u, v) in points.items():
        props = BRepLProp_SLProps(adaptor, u, v, 2, 1e-9)
        assert props.IsCurvatureDefined()
        normal = props.Normal()
        found[name] = (max(abs(props.MaxCurvature()), abs(props.MinCurvature())),
                       (normal.X(), normal.Y(), normal.Z()))
    return found


class G2FilletOracles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory(prefix='catallax-g2-')
        cls.addClassCleanup(directory.cleanup)
        cls.proof = Path(directory.name)
        environment = dict(os.environ, CATALLAX_G2_PROOF=str(cls.proof))
        subprocess.run([
            'cargo', 'test', '--release', '-p', 'catallax-features', '--test', 'suite',
            'g2_fillets::', '--', '--nocapture',
        ], cwd=ROOT, env=environment, check=True, timeout=2400)

    def test_g2_fillets_read_raw_as_valid_with_volume_and_zero_rail_curvature(self):
        for name, (faces, volume) in CASES.items():
            with self.subTest(file=name):
                shapes = raw_shapes(self.proof / name)
                self.assertEqual(len(shapes), 1)
                shape = shapes[0]
                self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
                self.assertEqual(len(list(items(shape, TopAbs_SOLID))), 1)
                self.assertEqual(len(list(items(shape, TopAbs_FACE))), faces)
                properties = GProp_GProps()
                error = BRepGProp.VolumePropertiesGK_s(
                    shape, properties, Eps=1e-10, OnlyClosed=True,
                )
                self.assertTrue(math.isfinite(error))
                print(f'{name}: volume {properties.Mass()!r} mm^3, expected {volume!r}')
                self.assertAlmostEqual(properties.Mass(), volume, delta=1e-6)
                # A corner of the block's x_max top edge, nearer the edge
                # than any section passes, and the middle of the block.
                corner = BRepClass3d_SolidClassifier(shape, gp_Pnt(19.95, 10, 9.95), 1e-7)
                self.assertEqual(corner.State(), TopAbs_OUT)
                middle = BRepClass3d_SolidClassifier(shape, gp_Pnt(10, 10, 5), 1e-7)
                self.assertEqual(middle.State(), TopAbs_IN)
                blends = [TopoDS.Face(f) for f in items(shape, TopAbs_FACE)
                          if BRepAdaptor_Surface(TopoDS.Face(f)).GetType()
                          == GeomAbs_BSplineSurface]
                self.assertEqual(len(blends), faces - 6)
                for blend in blends:
                    found = rail_curvatures(blend)
                    rails = [found[k][0] for k in ('rail0', 'rail1')]
                    print(f'{name}: rail curvature {rails}, middle {found["middle"][0]}')
                    for k in rails:
                        self.assertLess(k, 1e-6)
                    # The section turns between its flat ends. A thin
                    # section turns hardest near its ends, not mid-way.
                    self.assertGreater(found['middle'][0], 0.1)
                    # G1: at each rail the normal is the adjoining plane's,
                    # +z on the top face or +-x on a side face.
                    for key in ('rail0', 'rail1'):
                        n = found[key][1]
                        axis = max(range(3), key=lambda i: abs(n[i]))
                        self.assertIn(axis, (0, 2))
                        self.assertAlmostEqual(abs(n[axis]), 1.0, delta=1e-9)

    def test_g2_rings_read_as_valid_with_volume_and_their_supports_curvature(self):
        for name, ((cx, cy), wall, volume) in RINGS.items():
            with self.subTest(file=name):
                # The standard reader: the raw builder's 1e-7 mm drops
                # the pcurves of fitted faces farther than that.
                reader = STEPControl_Reader()
                self.assertEqual(reader.ReadFile(str(self.proof / name)), IFSelect_RetDone)
                self.assertGreater(reader.TransferRoots(), 0)
                shape = reader.OneShape()
                self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
                self.assertEqual(len(list(items(shape, TopAbs_SOLID))), 1)
                properties = GProp_GProps()
                BRepGProp.VolumePropertiesGK_s(shape, properties, Eps=1e-10, OnlyClosed=True)
                print(f'{name}: volume {properties.Mass()!r} mm^3, expected {volume!r}')
                self.assertAlmostEqual(properties.Mass(), volume, delta=1e-5)
                blends = [TopoDS.Face(f) for f in items(shape, TopAbs_FACE)
                          if BRepAdaptor_Surface(TopoDS.Face(f)).GetType()
                          == GeomAbs_BSplineSurface]
                self.assertEqual(len(blends), 1)
                adaptor = BRepAdaptor_Surface(blends[0])
                u0, u1 = adaptor.FirstUParameter(), adaptor.LastUParameter()
                # G2: on the plane both principal curvatures are zero,
                # on the wall they are the cylinder's, 0 and 1 / radius.
                worst = {'plane': 0.0, 'wall': 0.0}
                for v in (adaptor.FirstVParameter(), adaptor.LastVParameter()):
                    for k in range(50):
                        u = u0 + (u1 - u0) * (k + 0.5) / 50
                        props = BRepLProp_SLProps(adaptor, u, v, 2, 1e-9)
                        self.assertTrue(props.IsCurvatureDefined())
                        point = props.Value()
                        rho = math.hypot(point.X() - cx, point.Y() - cy)
                        side = 'wall' if abs(rho - wall) < 1e-5 else 'plane'
                        expected = (0.0, 1 / wall) if side == 'wall' else (0.0, 0.0)
                        found = sorted(abs(c) for c in (props.MinCurvature(), props.MaxCurvature()))
                        worst[side] = max(worst[side], *(abs(a - b) for a, b in zip(found, expected)))
                print(f'{name}: rail curvature off its support\'s by {worst}')
                self.assertLess(worst['plane'], 1e-6)
                self.assertLess(worst['wall'], 5e-4)

    def test_section_fans(self):
        # Number of patch edges and unrounded volume. A mixed pocket lip
        # removes material above the rim and adds it at the inside bend.
        for name, edges, radius, volume in [
                ('g2-two-corners', 6, 2, 48000),
                ('g2-disjoint', 6, 2, 48000),
                ('g2-oblique', 3, 2, 16000),
                ('g2-four', 4, 0.5, 4000 / 3),
                ('g2-five', 5, 0.5, 4000 / 3 - 500 / 9),
                ('g2-cylinder-corner', 3, 2, 15 * (5 * math.sqrt(75) + 100 * math.asin(0.5))),
                ('g2-mixed', 4, 2, 21000)]:
            with self.subTest(case=name):
                shape = read_step(self.proof / f'{name}.step')
                self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
                self.assertEqual(len(list(items(shape, TopAbs_SOLID))), 1)
                found = volume_of(shape)
                print(f'{name}: volume {found!r} mm^3')
                self.assertLess(found, volume)
                self.assertGreater(found, volume * 0.9)
                seams = patch_seams(shape, 2 if edges == 6 else 1)
                self.assertEqual(len(seams), edges)
                print(f'{name}: max normal angle {max(a for a, _ in seams):.3e} rad, '
                      f'max second form step {max(s for _, s in seams):.3e} / mm')
                for angle, step in seams:
                    self.assertLess(angle, 1e-4)
                    self.assertLess(step, 0.005 / radius)

    def test_fitted_ends_and_corners_read_as_valid_with_curvature_continuous_seams(self):
        for name, (faces, volume) in ENDS.items():
            with self.subTest(file=name):
                check_end(self, self.proof / name, faces, volume)
        volumes = {}
        for name, (faces, radius, whole) in CORNERS.items():
            with self.subTest(file=name):
                volumes[name] = check_corner(self, self.proof / name, faces, radius, whole)
        for name, (centre, length) in BORES.items():
            with self.subTest(wall=name):
                walls = bore_walls(read_step(self.proof / name), centre)
                self.assertEqual(len(walls), 1, walls)
                self.assertAlmostEqual(walls[0], 4 * math.pi * length, delta=1e-6)
        # Only taper preserves the longer transitions, removing less stock.
        self.assertGreater(volumes['rolling-taper.step'], volumes['rolling-reduce.step'])
        removed = volumes['rolling-corner-tight.step'] - volumes['rolling-box-cut.step']
        self.assertAlmostEqual(removed, 80 * math.pi, delta=1e-5)
        for case in ('rolling-bar', 'rolling-residue', 'g2-residue'):
            with self.subTest(bore=case):
                removed = volumes[f'{case}.step'] - volumes[f'{case}-cut.step']
                self.assertAlmostEqual(removed, 40 * math.pi, delta=1e-5)


class CircularFilletControl(unittest.TestCase):
    def test_opencascade_circular_fillet_jumps_in_curvature_at_its_rail(self):
        box = BRepPrimAPI_MakeBox(20, 20, 10).Shape()
        fillet = BRepFilletAPI_MakeFillet(box)
        for edge in items(box, TopAbs_EDGE):
            edge = TopoDS.Edge(edge)
            ends = [BRep_Tool.Pnt_s(TopExp.FirstVertex_s(edge)),
                    BRep_Tool.Pnt_s(TopExp.LastVertex_s(edge))]
            if all(abs(p.X() - 20) < 1e-9 and abs(p.Z() - 10) < 1e-9 for p in ends):
                fillet.Add(2.0, edge)
        fillet.Build()
        self.assertTrue(fillet.IsDone())
        rounds = [TopoDS.Face(f) for f in items(fillet.Shape(), TopAbs_FACE)
                  if BRepAdaptor_Surface(TopoDS.Face(f)).GetType() == GeomAbs_Cylinder]
        self.assertEqual(len(rounds), 1)
        adaptor = BRepAdaptor_Surface(rounds[0])
        props = BRepLProp_SLProps(adaptor, adaptor.FirstUParameter(),
                                  (adaptor.FirstVParameter() + adaptor.LastVParameter()) / 2,
                                  2, 1e-9)
        self.assertTrue(props.IsCurvatureDefined())
        curvature = max(abs(props.MaxCurvature()), abs(props.MinCurvature()))
        print(f'OpenCASCADE circular fillet: rail curvature {curvature}')
        self.assertAlmostEqual(curvature, 0.5, delta=1e-9)


if __name__ == '__main__':
    unittest.main()
