"""The author's own wavy block (tests/tiny_bodies.rs), at the sizes the changed tests no longer cover."""
import json, os, sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)


def number(x):
    return f"{x:.12f}"


def wavy_block(lx, ly, lz, amp):
    lines = []

    def add(line):
        lines.append(line)
        return f"#{len(lines)}"

    def point(p):
        return add(f"CARTESIAN_POINT('',({number(p[0])},{number(p[1])},{number(p[2])}))")

    def direction(p):
        return add(f"DIRECTION('',({number(p[0])},{number(p[1])},{number(p[2])}))")

    def line_edge(ends, origin, way):
        axis = direction(way)
        step = add(f"VECTOR('',{axis},1.)")
        at = point(origin)
        line = add(f"LINE('',{at},{step})")
        return add(f"EDGE_CURVE('',{ends[0]},{ends[1]},{line},.T.)")

    def used(edge, forward):
        return add(f"ORIENTED_EDGE('',*,*,{edge},.{'T' if forward else 'F'}.)")

    def face(edges, origin, normal, along):
        row = add(f"EDGE_LOOP('',({','.join(edges)}))")
        bound = add(f"FACE_OUTER_BOUND('',{row},.T.)")
        at = point(origin)
        axis = direction(normal)
        reference = direction(along)
        placement = add(f"AXIS2_PLACEMENT_3D('',{at},{axis},{reference})")
        plane = add(f"PLANE('',{placement})")
        return add(f"ADVANCED_FACE('',({bound}),{plane},.T.)")

    corners = [(0, 0, 0), (0, 0, lz), (0, ly, 0), (0, ly, lz), (lx, 0, 0), (lx, 0, lz), (lx, ly, 0), (lx, ly, lz)]
    vertex = []
    for p in corners:
        at = point(p)
        vertex.append(add(f"VERTEX_POINT('',{at})"))
    a, c, e, g, f, b0, d, h = (vertex[i] for i in (0, 2, 4, 6, 5, 1, 3, 7))
    bottom_ab = line_edge((a, c), corners[0], (0, 1, 0))
    bottom_cg = line_edge((c, g), corners[2], (1, 0, 0))
    bottom_ge = line_edge((g, e), corners[6], (0, -1, 0))
    bottom_ea = line_edge((e, a), corners[4], (-1, 0, 0))
    ef = line_edge((e, f), corners[4], (0, 0, 1))
    fb = line_edge((f, b0), corners[5], (-1, 0, 0))
    ba = line_edge((b0, a), corners[1], (0, 0, -1))
    gh = line_edge((g, h), corners[6], (0, 0, 1))
    hf = line_edge((h, f), corners[7], (0, -1, 0))
    cd = line_edge((c, d), corners[2], (0, 0, 1))
    dh = line_edge((d, h), corners[3], (1, 0, 0))
    bd = line_edge((b0, d), corners[1], (0, 1, 0))
    row = [used(bottom_ab, True), used(bottom_cg, True), used(bottom_ge, True), used(bottom_ea, True)]
    faces = [face(row, (0, 0, 0), (0, 0, -1), (1, 0, 0))]
    row = [used(bottom_ea, False), used(ef, True), used(fb, True), used(ba, True)]
    faces.append(face(row, (0, 0, 0), (0, -1, 0), (1, 0, 0)))
    row = [used(bottom_ge, False), used(gh, True), used(hf, True), used(ef, False)]
    faces.append(face(row, (lx, 0, 0), (1, 0, 0), (0, 1, 0)))
    row = [used(bottom_cg, False), used(cd, True), used(dh, True), used(gh, False)]
    faces.append(face(row, (0, ly, 0), (0, 1, 0), (1, 0, 0)))
    row = [used(bottom_ab, False), used(ba, False), used(bd, True), used(cd, False)]
    faces.append(face(row, (0, 0, 0), (-1, 0, 0), (0, 1, 0)))
    count = 26
    controls = []
    for k in range(count):
        x = lx * k / (count - 1)
        y = 0.0 if k in (0, count - 1) else (-amp if k % 2 == 1 else amp)
        controls.append(point((x, y, lz)))
    knots = ["4"] + ["1"] * (count - 4) + ["4"]
    distinct = count - 2
    values = [number(k / (distinct - 1)) for k in range(distinct)]
    spline = add(f"B_SPLINE_CURVE_WITH_KNOTS('',3,({','.join(controls)}),.UNSPECIFIED.,.F.,.F.,({','.join(knots)}),({','.join(values)}),.UNSPECIFIED.)")
    bf = add(f"EDGE_CURVE('',{b0},{f},{spline},.T.)")
    row = [used(bf, True), used(hf, False), used(dh, False), used(bd, False)]
    bulk = face(row, (0, 0, lz), (0, 0, 1), (1, 0, 0))
    row = [used(fb, False), used(bf, False)]
    sliver = face(row, (0, 0, lz), (0, 0, 1), (1, 0, 0))
    shell = add(f"CLOSED_SHELL('',({','.join(faces + [bulk, sliver])}))")
    solid = add(f"MANIFOLD_SOLID_BREP('block',{shell})")
    length = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    angle = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
    round_ = add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")
    unc = add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),{length},'','')")
    context = add(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({unc}))GLOBAL_UNIT_ASSIGNED_CONTEXT(({length},{angle},{round_}))REPRESENTATION_CONTEXT('',''))")
    origin = point((0, 0, 0))
    up = direction((0, 0, 1))
    right = direction((1, 0, 0))
    frame = add(f"AXIS2_PLACEMENT_3D('',{origin},{up},{right})")
    rep = add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('block',({frame},{solid}),{context})")
    app = add("APPLICATION_CONTEXT('mechanical design')")
    add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})")
    pc = add(f"PRODUCT_CONTEXT('',{app},'mechanical')")
    product = add(f"PRODUCT('block','block','',({pc}))")
    formation = add(f"PRODUCT_DEFINITION_FORMATION('','',{product})")
    dc = add(f"PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')")
    definition = add(f"PRODUCT_DEFINITION('design','',{formation},{dc})")
    shape = add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
    data = "".join(f"#{k + 1}={line};\n" for k, line in enumerate(lines))
    return ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('block','2026-01-01T00:00:00',(''),(''),'','','');\n"
            f"FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n")


rows = []
for side in (10.0, 30.0, 100.0, 300.0, 1000.0):
    for name, amp in (("um", 0.001), ("a", 0.3e-4 * side), ("b", 1e-4 * side), ("c", 3e-4 * side), ("d", 1e-3 * side)):
        ident = f"wavy-{int(side)}-{name}"
        open(os.path.join(out, ident + ".step"), "w").write(wavy_block(side, 0.5 * side, 0.5 * side, amp))
        rows.append({"id": ident, "file": ident + ".step", "kind": "wavy", "volume": side ** 3 / 4,
                     "valid": True, "faces": 7, "formula": side ** 3 / 4})
open(os.path.join(out, "manifest.jsonl"), "w").write("".join(json.dumps(r) + "\n" for r in rows))
print("files", len(rows))
