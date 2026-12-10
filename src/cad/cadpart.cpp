// cadpart.cpp - exact parts from a feature list (see cadpart.h; GOALS.md G23 step 2)
#include "cadpart.h"

#include <BRepAdaptor_CompCurve.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_ListOfStatus.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GProp_GProps.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <Interface_Static.hxx>
#include <Poly_Triangulation.hxx>
#include <Message_ListOfMsg.hxx>
#include <Message_Msg.hxx>
#include <STEPConstruct_UnitContext.hxx>
#include <STEPControl_Reader.hxx>
#include <STEPControl_Writer.hxx>
#include <ShapeExtend.hxx>
#include <ShapeExtend_DataMapOfShapeListOfMsg.hxx>
#include <ShapeExtend_DataMapOfTransientListOfMsg.hxx>
#include <ShapeExtend_MsgRegistrator.hxx>
#include <ShapeFix_Shape.hxx>
#include <ShapeProcess.hxx>
#include <StepBasic_ConversionBasedUnit.hxx>
#include <StepBasic_ConversionBasedUnitAndLengthUnit.hxx>
#include <StepBasic_NamedUnit.hxx>
#include <StepBasic_SiUnit.hxx>
#include <StepBasic_SiUnitAndLengthUnit.hxx>
#include <StepData_Factors.hxx>
#include <StepData_StepModel.hxx>
#include <StepGeom_GeomRepContextAndGlobUnitAssCtxAndGlobUncertaintyAssCtx.hxx>
#include <StepGeom_GeometricRepresentationContextAndGlobalUnitAssignedContext.hxx>
#include <StepRepr_GlobalUnitAssignedContext.hxx>
#include <TCollection_AsciiString.hxx>
#include <TCollection_HAsciiString.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TColStd_HArray1OfBoolean.hxx>
#include <TColgp_Array1OfVec.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Trsf.hxx>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

#include "cadpreview.h"
extern "C" {
#include "../core/paths.h"
#include "../core/sha256.h"
}

namespace {

struct Refusal {
    std::string feature, op, message;
};

const double PI = 3.14159265358979323846;

[[noreturn]] void refuse(const std::string &msg) { throw Refusal{"", "", msg}; }

double num(const JsonValue *f, const char *key, bool need = true, double def = 0) {
    const JsonValue *v = json_get(f, key);
    if (!v) {
        if (need) refuse(std::string("\"") + key + "\" is needed");
        return def;
    }
    if (v->type != JSON_NUMBER) refuse(std::string("\"") + key + "\" must be a number");
    return v->u.number;
}

double positive(const JsonValue *f, const char *key) {
    double x = num(f, key);
    if (!(x > 0)) refuse(std::string("\"") + key + "\" must be above 0");
    return x;
}

gp_Pnt point(const JsonValue *f, const char *key, gp_Pnt def = gp_Pnt(0, 0, 0)) {
    const JsonValue *v = json_get(f, key);
    if (!v) return def;
    double x[3];
    if (!json_get_numbers(v, x, 3)) refuse(std::string("\"") + key + "\" must be three numbers [x, y, z] in mm");
    return gp_Pnt(x[0], x[1], x[2]);
}

/* "x", "-y", "+z" or [x, y, z] */
gp_Dir axis(const JsonValue *v, const char *key, gp_Dir def = gp_Dir(0, 0, 1)) {
    if (!v) return def;
    if (v->type == JSON_STRING) {
        std::string s = json_str(v);
        double sign = 1;
        if (!s.empty() && (s[0] == '+' || s[0] == '-')) sign = s[0] == '-' ? -1 : 1, s = s.substr(1);
        if (s == "x") return gp_Dir(sign, 0, 0);
        if (s == "y") return gp_Dir(0, sign, 0);
        if (s == "z") return gp_Dir(0, 0, sign);
    }
    double x[3];
    if (json_get_numbers(v, x, 3) && std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) > 1e-12) return gp_Dir(x[0], x[1], x[2]);
    refuse(std::string("\"") + key + "\" must be \"x\", \"y\", \"z\" (with + or -) or a direction [x, y, z]");
}

std::string text(const JsonValue *f, const char *key, bool need = true) {
    const char *s = json_get_str(f, key, nullptr);
    if (!s) {
        if (need) refuse(std::string("\"") + key + "\" is needed (text)");
        return "";
    }
    return s;
}

/* ---- measuring ---- */

double volume_of(const TopoDS_Shape &s) {
    GProp_GProps p;
    BRepGProp::VolumeProperties(s, p, 1e-10);
    return p.Mass();
}

double area_of(const TopoDS_Shape &s) {
    GProp_GProps p;
    BRepGProp::SurfaceProperties(s, p, 1e-10);
    return p.Mass();
}

gp_Pnt centre_of(const TopoDS_Shape &s) {
    GProp_GProps p;
    if (s.ShapeType() == TopAbs_EDGE) BRepGProp::LinearProperties(s, p);
    else BRepGProp::SurfaceProperties(s, p);
    return p.CentreOfMass();
}

int count_of(const TopoDS_Shape &s, TopAbs_ShapeEnum kind) {
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(s, kind, m);
    return m.Extent();
}

JsonValue *numbers(std::initializer_list<double> v) {
    JsonValue *a = json_array();
    for (double x : v) json_push(a, json_number(std::fabs(x) < 1e-12 ? 0 : x));
    return a;
}

JsonValue *measure(const TopoDS_Shape &s) {
    JsonValue *o = json_object();
    int solids = count_of(s, TopAbs_SOLID);
    json_set_number(o, "volume_mm3", solids ? volume_of(s) : 0);
    json_set_number(o, "area_mm2", area_of(s));
    Bnd_Box b;
    BRepBndLib::AddOptimal(s, b, Standard_False, Standard_False);
    if (!b.IsVoid()) {
        double x0, y0, z0, x1, y1, z1;
        b.Get(x0, y0, z0, x1, y1, z1);
        json_set(o, "box_mm", numbers({x0, y0, z0, x1, y1, z1}));
    }
    json_set_int(o, "solids", solids);
    json_set_int(o, "faces", count_of(s, TopAbs_FACE));
    json_set_bool(o, "valid", BRepCheck_Analyzer(s).IsValid() == Standard_True);
    return o;
}

/* the outward normal of a face at the middle of its parameters */
gp_Dir normal_of(const TopoDS_Face &f) {
    BRepAdaptor_Surface s(f);
    double u = 0.5 * (s.FirstUParameter() + s.LastUParameter()), v = 0.5 * (s.FirstVParameter() + s.LastVParameter());
    gp_Pnt p;
    gp_Vec du, dv;
    s.D1(u, v, p, du, dv);
    gp_Vec n = du.Crossed(dv);
    if (n.Magnitude() < 1e-15) return gp_Dir(0, 0, 1);
    if (f.Orientation() == TopAbs_REVERSED) n.Reverse();
    return gp_Dir(n);
}

const char *face_kind(const TopoDS_Face &f) {
    switch (BRepAdaptor_Surface(f).GetType()) {
    case GeomAbs_Plane: return "plane";
    case GeomAbs_Cylinder: return "cylinder";
    case GeomAbs_Cone: return "cone";
    case GeomAbs_Sphere: return "sphere";
    case GeomAbs_Torus: return "torus";
    case GeomAbs_SurfaceOfRevolution: return "revolution";
    case GeomAbs_SurfaceOfExtrusion: return "extrusion";
    case GeomAbs_BSplineSurface: return "bspline";
    default: return "surface";
    }
}

const char *edge_kind(const TopoDS_Edge &e) {
    switch (BRepAdaptor_Curve(e).GetType()) {
    case GeomAbs_Line: return "line";
    case GeomAbs_Circle: return "circle";
    case GeomAbs_BSplineCurve: return "bspline";
    default: return "curve";
    }
}

/* names given to faces (or, in a sketch, to the edges that will sweep them), carried from feature to feature through
 * each operation's history: a face cut in two keeps its name on both pieces, a face removed loses it */
using Labels = std::vector<std::pair<TopoDS_Shape, std::string>>;

/* the label of each face of s, by its position in Open CASCADE's map of s's faces (index 0 unused, "" unnamed) */
std::vector<std::string> face_labels(const TopoDS_Shape &s, const Labels *labels) {
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(s, TopAbs_FACE, m);
    std::vector<std::string> out((size_t)m.Extent() + 1);
    if (labels)
        for (auto &l : *labels) {
            int i = m.FindIndex(l.first);
            if (i > 0 && out[(size_t)i].empty()) out[(size_t)i] = l.second;
        }
    return out;
}

/* every face with its kind and parameters, F1, F2... in the order Open CASCADE maps them (the same for the same list),
 * and its label when the feature list gave it one */
JsonValue *faces_of(const TopoDS_Shape &s, const Labels *labels = nullptr) {
    std::vector<std::string> lab = face_labels(s, labels);
    JsonValue *list = json_array();
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(s, TopAbs_FACE, m);
    for (int i = 1; i <= m.Extent(); i++) {
        TopoDS_Face f = TopoDS::Face(m(i));
        BRepAdaptor_Surface a(f);
        JsonValue *o = json_object();
        char name[16];
        std::snprintf(name, sizeof name, "F%d", i);
        json_set_string(o, "name", name);
        if (!lab[(size_t)i].empty()) json_set_string(o, "label", lab[(size_t)i].c_str());
        json_set_string(o, "kind", face_kind(f));
        json_set_number(o, "area_mm2", area_of(f));
        gp_Pnt c = centre_of(f);
        json_set(o, "centroid_mm", numbers({c.X(), c.Y(), c.Z()}));
        switch (a.GetType()) {
        case GeomAbs_Plane: {
            gp_Dir n = normal_of(f);
            json_set(o, "normal", numbers({n.X(), n.Y(), n.Z()}));
            break;
        }
        case GeomAbs_Cylinder: {
            gp_Cylinder cy = a.Cylinder();
            gp_Dir d = cy.Axis().Direction();
            gp_Pnt p = cy.Axis().Location();
            json_set(o, "axis", numbers({d.X(), d.Y(), d.Z()}));
            json_set(o, "through_mm", numbers({p.X(), p.Y(), p.Z()}));
            json_set_number(o, "radius_mm", cy.Radius());
            break;
        }
        case GeomAbs_Cone: {
            gp_Cone co = a.Cone();
            gp_Dir d = co.Axis().Direction();
            gp_Pnt p = co.Apex();
            json_set(o, "axis", numbers({d.X(), d.Y(), d.Z()}));
            json_set(o, "apex_mm", numbers({p.X(), p.Y(), p.Z()}));
            json_set_number(o, "half_angle_deg", co.SemiAngle() * 180 / PI);
            break;
        }
        case GeomAbs_Sphere: {
            gp_Sphere sp = a.Sphere();
            gp_Pnt p = sp.Location();
            json_set(o, "centre_mm", numbers({p.X(), p.Y(), p.Z()}));
            json_set_number(o, "radius_mm", sp.Radius());
            break;
        }
        case GeomAbs_Torus: {
            gp_Torus t = a.Torus();
            gp_Dir d = t.Axis().Direction();
            gp_Pnt p = t.Location();
            json_set(o, "axis", numbers({d.X(), d.Y(), d.Z()}));
            json_set(o, "centre_mm", numbers({p.X(), p.Y(), p.Z()}));
            json_set_number(o, "major_radius_mm", t.MajorRadius());
            json_set_number(o, "minor_radius_mm", t.MinorRadius());
            break;
        }
        default: break;
        }
        json_push(list, o);
    }
    return list;
}

/* ---- choosing edges and faces by their geometry ---- */

bool parallel(const gp_Dir &a, const gp_Dir &b) { return std::fabs(a.Dot(b)) > 1 - 1e-9; }

std::vector<TopoDS_Shape> select_one(const TopoDS_Shape &s, TopAbs_ShapeEnum kind, const JsonValue *sel, const Labels *labels) {
    if (!sel || sel->type != JSON_OBJECT) refuse("a selector is an object such as {\"parallel\": \"z\", \"between\": \"planes\"}");
    static const char *known[] = {"parallel", "between", "extreme", "kind", "near_mm", "count", "label"};
    for (size_t i = 0; i < json_len(sel); i++) {
        const char *k = json_key_at(sel, i);
        if (std::none_of(std::begin(known), std::end(known), [&](const char *n) { return !std::strcmp(n, k); }))
            refuse(std::string("selector key \"") + k + "\" is not known: parallel, between, extreme, kind, near_mm, count, label");
    }
    const char *want_label = json_get_str(sel, "label", nullptr);
    if (json_get(sel, "label") && !want_label) refuse("\"label\" is a face's name, as text");
    if (want_label && kind != TopAbs_FACE) refuse("\"label\" chooses faces by the name the feature list gave them, not edges");
    TopTools_IndexedMapOfShape m;
    TopExp::MapShapes(s, kind, m);
    TopTools_IndexedDataMapOfShapeListOfShape faces_of_edge;
    if (kind == TopAbs_EDGE) TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, faces_of_edge);
    std::vector<TopoDS_Shape> out;
    for (int i = 1; i <= m.Extent(); i++) {
        const TopoDS_Shape &e = m(i);
        if (want_label && (!labels || std::none_of(labels->begin(), labels->end(), [&](const std::pair<TopoDS_Shape, std::string> &l) {
                               return l.second == want_label && l.first.IsSame(e);
                           })))
            continue;
        if (const char *k = json_get_str(sel, "kind", nullptr)) {
            const char *have = kind == TopAbs_EDGE ? edge_kind(TopoDS::Edge(e)) : face_kind(TopoDS::Face(e));
            if (std::strcmp(k, have)) continue;
        }
        if (const JsonValue *p = json_get(sel, "parallel")) {
            gp_Dir d = axis(p, "parallel");
            if (kind == TopAbs_EDGE) {
                BRepAdaptor_Curve c(TopoDS::Edge(e));
                if (c.GetType() != GeomAbs_Line || !parallel(c.Line().Direction(), d)) continue;
            } else {
                TopoDS_Face f = TopoDS::Face(e);
                if (BRepAdaptor_Surface(f).GetType() != GeomAbs_Plane || !parallel(normal_of(f), d)) continue;
            }
        }
        if (const char *b = json_get_str(sel, "between", nullptr)) {
            if (kind != TopAbs_EDGE || std::strcmp(b, "planes")) refuse("\"between\": \"planes\" chooses edges between two planar faces");
            const TopTools_ListOfShape &fl = faces_of_edge.FindFromKey(e);
            std::set<const void *> distinct;
            bool planes = true;
            for (TopTools_ListOfShape::Iterator it(fl); it.More(); it.Next()) {
                distinct.insert(it.Value().TShape().get());
                if (BRepAdaptor_Surface(TopoDS::Face(it.Value())).GetType() != GeomAbs_Plane) planes = false;
            }
            if (!planes || distinct.size() < 2) continue;
        }
        out.push_back(e);
    }
    if (const JsonValue *x = json_get(sel, "extreme")) { /* the furthest along a direction, by centroid or midpoint */
        gp_Dir d = axis(x, "extreme");
        double best = -1e300, size = 0;
        Bnd_Box b;
        BRepBndLib::Add(s, b);
        if (!b.IsVoid()) size = std::sqrt(b.SquareExtent());
        std::vector<double> at;
        for (auto &e : out) {
            gp_Pnt c = centre_of(e);
            at.push_back(c.X() * d.X() + c.Y() * d.Y() + c.Z() * d.Z());
            best = std::max(best, at.back());
        }
        std::vector<TopoDS_Shape> keep;
        for (size_t i = 0; i < out.size(); i++)
            if (at[i] >= best - 1e-7 * (size + 1)) keep.push_back(out[i]);
        out.swap(keep);
    }
    if (json_get(sel, "near_mm")) { /* the nearest to a point */
        gp_Pnt p = point(sel, "near_mm");
        int n = (int)num(sel, "count", false, 1);
        if (n < 1) refuse("\"count\" must be 1 or more");
        TopoDS_Shape v = BRepBuilderAPI_MakeVertex(p).Shape();
        std::vector<std::pair<double, size_t>> d;
        for (size_t i = 0; i < out.size(); i++) {
            BRepExtrema_DistShapeShape ds(v, out[i]);
            d.push_back({ds.IsDone() ? ds.Value() : 1e300, i});
        }
        std::stable_sort(d.begin(), d.end());
        std::vector<TopoDS_Shape> keep;
        for (int i = 0; i < n && i < (int)d.size(); i++) keep.push_back(out[d[i].second]);
        out.swap(keep);
    }
    return out;
}

std::vector<TopoDS_Shape> select(const TopoDS_Shape &s, TopAbs_ShapeEnum kind, const JsonValue *sel, const char *key, const Labels *labels = nullptr) {
    if (!sel) refuse(std::string("\"") + key + "\" is needed: a selector, or a list of them");
    std::vector<TopoDS_Shape> out;
    auto add = [&](const std::vector<TopoDS_Shape> &v) {
        for (auto &e : v)
            if (std::none_of(out.begin(), out.end(), [&](const TopoDS_Shape &o) { return o.IsSame(e); })) out.push_back(e);
    };
    if (sel->type == JSON_ARRAY)
        for (size_t i = 0; i < json_len(sel); i++) add(select_one(s, kind, json_at(sel, i), labels));
    else add(select_one(s, kind, sel, labels));
    if (out.empty()) refuse(std::string("\"") + key + "\" chose no " + (kind == TopAbs_EDGE ? "edge" : "face"));
    return out;
}

/* ---- the features ---- */

struct Part {
    std::map<std::string, TopoDS_Shape> shapes;
    std::map<std::string, gp_Dir> sketch_normal;
    std::map<std::string, Labels> labels; /* a solid's named faces; a sketch's named edges */
    std::map<std::string, TopoDS_Wire> paths; /* helix and path features, for sweeps */
    struct Helix {
        gp_Dir axis;
        double radius, pitch;
    };
    std::map<std::string, Helix> helices;
    const CadPartOptions *opt = nullptr; /* the read roots and size limit of step features */
};

/* what a feature gives besides its shape */
struct Out {
    int chosen = -1;
    Labels labels;
    JsonValue *extra = nullptr; /* more measures for its record, owned by the caller */
};

/* a name for a face, as the STL tag sidecar takes it (docs/contracts/stl-tags.md on improve/platform): 1 to 63
 * characters of A-Z a-z 0-9 _ - . : /, and not F1, F2... which name every face by its place */
std::string label_name(const char *s, const char *key) {
    std::string n = s ? s : "";
    bool ok = !n.empty() && n.size() < 64;
    for (char c : n)
        if (!(std::isalnum((unsigned char)c) || c == '_' || c == '-' || c == '.' || c == ':' || c == '/')) ok = false;
    if (!ok) refuse(std::string("\"") + key + "\" must be a name of 1 to 63 characters of A-Z a-z 0-9 _ - . : /");
    if (n.size() > 1 && n[0] == 'F' && std::all_of(n.begin() + 1, n.end(), [](char c) { return std::isdigit((unsigned char)c); }))
        refuse(std::string("\"") + key + "\": F followed by digits names a face by its place; choose another name");
    return n;
}

/* the labels of `in` on the result of an operation with a history: a face modified takes its name to what it became,
 * a face kept keeps it, a face deleted loses it */
void carry(const Labels &in, BRepBuilderAPI_MakeShape &op, const TopoDS_Shape &result, Labels &out) {
    TopTools_IndexedMapOfShape have;
    TopExp::MapShapes(result, TopAbs_FACE, have);
    for (auto &l : in) {
        bool any = false;
        try {
            if (op.IsDeleted(l.first)) continue;
            for (TopTools_ListOfShape::Iterator it(op.Modified(l.first)); it.More(); it.Next())
                if (it.Value().ShapeType() == TopAbs_FACE && have.Contains(it.Value())) out.push_back({it.Value(), l.second}), any = true;
        } catch (const Standard_Failure &) {
        }
        if (!any && have.Contains(l.first)) out.push_back(l);
    }
}

/* the faces swept from a sketch's named edges (or a profile's) by a prism, a revolution or a pipe */
template <class Mk> void generated(const Labels &edges, Mk &mk, Labels &out) {
    for (auto &l : edges) {
        try {
            for (TopTools_ListOfShape::Iterator it(mk.Generated(l.first)); it.More(); it.Next())
                if (it.Value().ShapeType() == TopAbs_FACE) out.push_back({it.Value(), l.second});
        } catch (const Standard_Failure &) {
        }
    }
}

const TopoDS_Shape &shape_of(Part &P, const JsonValue *f, const char *key) {
    std::string id = text(f, key);
    auto it = P.shapes.find(id);
    if (it == P.shapes.end()) refuse(std::string("\"") + key + "\": no feature \"" + id + "\" before this one");
    return it->second;
}

const Labels &labels_of(Part &P, const JsonValue *f, const char *key) { return P.labels[text(f, key)]; }

std::vector<std::string> ids_of(const JsonValue *f, const char *key, size_t at_least) {
    const JsonValue *l = json_get(f, key);
    if (!l || l->type != JSON_ARRAY || json_len(l) < at_least)
        refuse(std::string("\"") + key + "\" must list at least " + std::to_string(at_least) + " feature id(s)");
    std::vector<std::string> out;
    for (size_t i = 0; i < json_len(l); i++) {
        const char *id = json_str(json_at(l, i));
        out.push_back(id ? id : "?");
    }
    return out;
}

std::vector<TopoDS_Shape> shapes_of(Part &P, const JsonValue *f, const char *key, size_t at_least) {
    std::vector<TopoDS_Shape> out;
    for (auto &id : ids_of(f, key, at_least)) {
        auto it = P.shapes.find(id);
        if (it == P.shapes.end()) refuse(std::string("\"") + key + "\": no feature \"" + id + "\" before this one");
        out.push_back(it->second);
    }
    return out;
}

/* a boolean of a and b, the labels of both carried */
template <class Op> TopoDS_Shape boolean(const TopoDS_Shape &a, const TopoDS_Shape &b, const char *what, const Labels &la, const Labels &lb, Labels &out) {
    Op op(a, b);
    if (!op.IsDone() || op.HasErrors()) refuse(std::string("the ") + what + " could not be made");
    TopoDS_Shape r = op.Shape();
    carry(la, op, r, out);
    carry(lb, op, r, out);
    return r;
}

/* the sketch plane's 3D point for (u, v), and its normal */
gp_Pnt on_plane(const std::string &plane, double off, double u, double v) {
    if (plane == "xy") return gp_Pnt(u, v, off);
    if (plane == "xz") return gp_Pnt(u, off, v);
    return gp_Pnt(off, u, v);
}

gp_Dir plane_normal(const std::string &plane) {
    if (plane == "xy") return gp_Dir(0, 0, 1);
    if (plane == "xz") return gp_Dir(0, 1, 0);
    return gp_Dir(1, 0, 0);
}

TopoDS_Shape moved(const TopoDS_Shape &s, const gp_Trsf &t, const Labels &in, Labels &out) {
    BRepBuilderAPI_Transform mk(s, t, Standard_True);
    TopoDS_Shape r = mk.Shape();
    carry(in, mk, r, out);
    return r;
}

/* ---- smooth curves: arcs and splines in a sketch, the profile shell's contours ---- */

/* a B-spline through the points (at least two, consecutive ones apart), with the end tangents given (or not) */
Handle(Geom_BSplineCurve) interpolate(const std::vector<gp_Pnt> &pts, const gp_Vec *t0, const gp_Vec *t1, const char *what) {
    if (pts.size() < 2) refuse(std::string(what) + ": a spline needs at least two points");
    for (size_t i = 1; i < pts.size(); i++)
        if (pts[i].Distance(pts[i - 1]) < 1e-9) refuse(std::string(what) + ": two consecutive points of the spline are the same point");
    Handle(TColgp_HArray1OfPnt) a = new TColgp_HArray1OfPnt(1, (int)pts.size());
    for (size_t i = 0; i < pts.size(); i++) a->SetValue((int)i + 1, pts[i]);
    GeomAPI_Interpolate in(a, Standard_False, 1e-9);
    for (const gp_Vec *t : {t0, t1})
        if (t && t->Magnitude() < 1e-12) refuse(std::string(what) + ": a tangent must not be [0, 0]");
    /* only the tangents' directions are taken, at unit length and unscaled: the parameters are chord lengths, so the
     * curve's speed is about 1 everywhere. Open CASCADE's own scaling (Scale = true) set the exit end of a circle's
     * spline swinging by 4e-3 mm (cadparttest P9 (a), first run 2026-10-29); unit and unscaled, 2.6e-6 mm. */
    gp_Vec u0 = t0 ? t0->Normalized() : gp_Vec(), u1 = t1 ? t1->Normalized() : gp_Vec();
    t0 = t0 ? &u0 : nullptr, t1 = t1 ? &u1 : nullptr;
    if (t0 && t1) in.Load(*t0, *t1, Standard_False);
    else if (t0 || t1) {
        TColgp_Array1OfVec tg(1, (int)pts.size());
        Handle(TColStd_HArray1OfBoolean) flags = new TColStd_HArray1OfBoolean(1, (int)pts.size());
        for (int i = 1; i <= (int)pts.size(); i++) tg.SetValue(i, gp_Vec(0, 0, 0)), flags->SetValue(i, Standard_False);
        if (t0) tg.SetValue(1, *t0), flags->SetValue(1, Standard_True);
        if (t1) tg.SetValue((int)pts.size(), *t1), flags->SetValue((int)pts.size(), Standard_True);
        in.Load(tg, flags, Standard_False);
    }
    in.Perform();
    if (!in.IsDone()) refuse(std::string(what) + ": no spline passes through these points");
    return in.Curve();
}

TopoDS_Edge edge_on(const Handle(Geom_Curve) & c, const TopoDS_Vertex &a, const TopoDS_Vertex &b, const char *what) {
    BRepBuilderAPI_MakeEdge mk(c, a, b);
    if (!mk.IsDone()) refuse(std::string(what) + ": the curve does not run between its two ends");
    return mk.Edge();
}

TopoDS_Edge line_between(const TopoDS_Vertex &a, const TopoDS_Vertex &b, const char *what) {
    if (BRep_Tool::Pnt(a).Distance(BRep_Tool::Pnt(b)) < 1e-9) refuse(std::string(what) + ": a straight segment of no length");
    BRepBuilderAPI_MakeEdge mk(a, b);
    if (!mk.IsDone()) refuse(std::string(what) + ": the straight segment could not be made");
    return mk.Edge();
}

TopoDS_Vertex vertex(const gp_Pnt &p) { return BRepBuilderAPI_MakeVertex(p).Vertex(); }

bool uv(const JsonValue *v, double out[2]) { return v && json_get_numbers(v, out, 2); }

/* a closed outline of segments in a sketch plane: lines, arcs (through a point, or about a centre) and splines through
 * points, each from where the last ended, closed by a straight line back to the start when it does not end there */
TopoDS_Wire segments_wire(const std::string &plane, double off, const JsonValue *f, Labels &edge_labels) {
    double start[2], cur[2];
    if (!uv(json_get(f, "start_mm"), start)) refuse("\"start_mm\" must be [u, v] in mm: where the outline begins");
    const JsonValue *segs = json_get(f, "segments");
    if (!segs || segs->type != JSON_ARRAY || !json_len(segs)) refuse("\"segments\" must list the outline's segments");
    auto P3 = [&](const double q[2]) { return on_plane(plane, off, q[0], q[1]); };
    auto V3 = [&](double du, double dv) { return gp_Vec(on_plane(plane, 0, 0, 0), on_plane(plane, 0, du, dv)); };
    cur[0] = start[0], cur[1] = start[1];
    TopoDS_Vertex v0 = vertex(P3(start)), vcur = v0;
    BRepBuilderAPI_MakeWire wire;
    double size = 0; /* the outline's extent so far, for the closing tolerance */
    static const char *known[] = {"line_to_mm", "arc_to_mm", "via_mm", "centre_mm", "turn", "spline_through_mm", "start_tangent", "end_tangent", "name"};
    for (size_t i = 0; i < json_len(segs); i++) {
        const JsonValue *g = json_at(segs, i);
        std::string what = "segment " + std::to_string(i + 1);
        if (!g || g->type != JSON_OBJECT) refuse(what + " must be an object such as {\"line_to_mm\": [u, v]}");
        for (size_t k = 0; k < json_len(g); k++) {
            const char *key = json_key_at(g, k);
            if (std::none_of(std::begin(known), std::end(known), [&](const char *n) { return !std::strcmp(n, key); }))
                refuse(what + ": \"" + key + "\" is not known: line_to_mm, arc_to_mm (with via_mm, or centre_mm and turn), "
                                             "spline_through_mm (with start_tangent, end_tangent), name");
        }
        int kinds = !!json_get(g, "line_to_mm") + !!json_get(g, "arc_to_mm") + !!json_get(g, "spline_through_mm");
        if (kinds != 1) refuse(what + " must have exactly one of line_to_mm, arc_to_mm, spline_through_mm");
        double end[2];
        std::vector<std::array<double, 2>> through;
        if (const JsonValue *s = json_get(g, "spline_through_mm")) {
            if (s->type != JSON_ARRAY || !json_len(s)) refuse(what + ": \"spline_through_mm\" must list [u, v] points, the last its end");
            for (size_t k = 0; k < json_len(s); k++) {
                std::array<double, 2> q;
                if (!uv(json_at(s, k), q.data())) refuse(what + ": each point of \"spline_through_mm\" is [u, v] in mm");
                through.push_back(q);
            }
            end[0] = through.back()[0], end[1] = through.back()[1];
        } else if (!uv(json_get(g, json_get(g, "line_to_mm") ? "line_to_mm" : "arc_to_mm"), end))
            refuse(what + ": the end must be [u, v] in mm");
        size = std::max({size, std::fabs(end[0] - start[0]), std::fabs(end[1] - start[1])});
        bool last = i + 1 == json_len(segs);
        double gap = std::hypot(end[0] - start[0], end[1] - start[1]);
        bool closes = last && gap <= 1e-6 * std::max(1.0, size);
        if (closes) { /* ends where it began: exactly there */
            end[0] = start[0], end[1] = start[1];
            if (!through.empty()) through.back() = {start[0], start[1]};
        }
        if (!closes && std::hypot(end[0] - cur[0], end[1] - cur[1]) < 1e-9) refuse(what + " ends where it begins");
        TopoDS_Vertex vend = closes ? v0 : vertex(P3(end));
        TopoDS_Edge e;
        if (json_get(g, "line_to_mm")) e = line_between(vcur, vend, what.c_str());
        else if (json_get(g, "arc_to_mm")) {
            double via[2];
            if (json_get(g, "via_mm")) {
                if (json_get(g, "centre_mm")) refuse(what + ": an arc has \"via_mm\" or \"centre_mm\", not both");
                if (!uv(json_get(g, "via_mm"), via)) refuse(what + ": \"via_mm\" must be [u, v] in mm");
            } else {
                double c[2];
                if (!uv(json_get(g, "centre_mm"), c)) refuse(what + ": an arc needs \"via_mm\" (a point on it) or \"centre_mm\" and \"turn\"");
                std::string turn = json_get_str(g, "turn", "");
                if (turn != "ccw" && turn != "cw") refuse(what + ": \"turn\" must be \"ccw\" or \"cw\" (seen with u to the right and v up)");
                double r0 = std::hypot(cur[0] - c[0], cur[1] - c[1]), r1 = std::hypot(end[0] - c[0], end[1] - c[1]);
                if (!(r0 > 1e-9) || std::fabs(r1 - r0) > 1e-6 * std::max(1.0, r0))
                    refuse(what + ": the arc's start and end are not at the same distance from its centre (" + std::to_string(r0) + " and " +
                           std::to_string(r1) + " mm)");
                double a0 = std::atan2(cur[1] - c[1], cur[0] - c[0]), a1 = std::atan2(end[1] - c[1], end[0] - c[0]);
                double sweep = turn == "ccw" ? std::fmod(a1 - a0 + 4 * PI, 2 * PI) : -std::fmod(a0 - a1 + 4 * PI, 2 * PI);
                double am = a0 + sweep / 2;
                via[0] = c[0] + r0 * std::cos(am), via[1] = c[1] + r0 * std::sin(am);
            }
            GC_MakeArcOfCircle arc(P3(cur), P3(via), P3(end));
            if (!arc.IsDone()) refuse(what + ": the arc's three points lie on one line");
            e = edge_on(arc.Value(), vcur, vend, what.c_str());
        } else {
            std::vector<gp_Pnt> pts{P3(cur)};
            for (auto &q : through) pts.push_back(P3(q.data()));
            double t[2];
            gp_Vec t0, t1;
            bool h0 = json_get(g, "start_tangent"), h1 = json_get(g, "end_tangent");
            if (h0) {
                if (!uv(json_get(g, "start_tangent"), t)) refuse(what + ": \"start_tangent\" must be [du, dv]");
                t0 = V3(t[0], t[1]);
            }
            if (h1) {
                if (!uv(json_get(g, "end_tangent"), t)) refuse(what + ": \"end_tangent\" must be [du, dv]");
                t1 = V3(t[0], t[1]);
            }
            e = edge_on(interpolate(pts, h0 ? &t0 : nullptr, h1 ? &t1 : nullptr, what.c_str()), vcur, vend, what.c_str());
        }
        if (const JsonValue *n = json_get(g, "name")) edge_labels.push_back({e, label_name(json_str(n), "name")});
        wire.Add(e);
        if (!wire.IsDone()) refuse(what + " does not join the outline");
        vcur = vend, cur[0] = end[0], cur[1] = end[1];
        if (closes) return wire.Wire();
    }
    TopoDS_Edge e = line_between(vcur, v0, "the closing line");
    if (const JsonValue *n = json_get(f, "close_name")) edge_labels.push_back({e, label_name(json_str(n), "close_name")});
    wire.Add(e);
    if (!wire.IsDone()) refuse("the closing line does not join the outline");
    return wire.Wire();
}

/* ---- the profile shell: a wall of revolution round an inner contour, with flanges (the shape a nozzle needs) ---- */

struct Flange {
    bool on = false;
    double radius = 0, thickness = 0;
    int bolts = 0;
    double bolt_circle = 0, bolt_radius = 0;
};

Flange flange_of(const JsonValue *f, const char *key) {
    Flange F;
    const JsonValue *g = json_get(f, key);
    if (!g) return F;
    if (g->type != JSON_OBJECT) refuse(std::string("\"") + key + "\" must be {\"outer_radius_mm\", \"thickness_mm\", \"bolts\"}");
    F.on = true;
    F.radius = positive(g, "outer_radius_mm"), F.thickness = positive(g, "thickness_mm");
    if (const JsonValue *b = json_get(g, "bolts")) {
        F.bolts = (int)num(b, "count");
        if (F.bolts < 1 || F.bolts > 64) refuse(std::string("\"") + key + "\": the bolts' \"count\" must be 1 to 64");
        F.bolt_circle = positive(b, "circle_radius_mm"), F.bolt_radius = positive(b, "hole_radius_mm");
        if (F.bolts > 1 && 2 * F.bolt_circle * std::sin(PI / F.bolts) <= 2 * F.bolt_radius)
            refuse(std::string("\"") + key + "\": the bolt holes overlap one another on their circle");
        if (F.bolt_circle + F.bolt_radius >= F.radius) refuse(std::string("\"") + key + "\": the bolt holes reach past the flange's rim");
    }
    return F;
}

TopoDS_Shape profile_shell(Part &P, const JsonValue *f, Out &o) {
    /* the profile lies in the plane y = 0 of a frame whose z is the axis: (axial x, radius r) is the point (r, 0, x) */
    auto Q = [](double x, double r) { return gp_Pnt(r, 0, x); };
    const JsonValue *c = json_get(f, "contour_mm");
    if (!c || c->type != JSON_ARRAY || json_len(c) < 2) refuse("\"contour_mm\" must list at least two [axial, radius] points of the inner surface, in mm");
    std::vector<std::array<double, 2>> pts;
    for (size_t i = 0; i < json_len(c); i++) {
        std::array<double, 2> q;
        if (!uv(json_at(c, i), q.data())) refuse("\"contour_mm\": each point is [axial, radius] in mm");
        if (!(q[1] > 0)) refuse("\"contour_mm\": every radius must be above 0 (point " + std::to_string(i + 1) + ")");
        if (i && !(q[0] > pts.back()[0])) refuse("\"contour_mm\": the axial positions must increase from point to point (point " + std::to_string(i + 1) + ")");
        pts.push_back(q);
    }
    std::string curve = json_get_str(f, "contour_curve", "spline"), measured = json_get_str(f, "wall_measured", "normal");
    if (curve != "spline" && curve != "polyline") refuse("\"contour_curve\" must be \"spline\" (smooth, through the points) or \"polyline\"");
    if (measured != "normal" && measured != "radial") refuse("\"wall_measured\" must be \"normal\" (square to the contour) or \"radial\"");
    double t = positive(f, "wall_mm");
    Flange fin = flange_of(f, "inlet_flange"), fout = flange_of(f, "exit_flange");
    double x0 = pts.front()[0], x1 = pts.back()[0];
    double xa = x0 + (fin.on ? fin.thickness : 0), xb = x1 - (fout.on ? fout.thickness : 0);
    if (!(xb - xa > 1e-6)) refuse("the flanges are as long as the contour or longer: no wall is left between them");

    /* the inner contour, and the outer one at the wall's thickness from it, between xa and xb, as edges in (x, r) */
    std::vector<TopoDS_Edge> inner, outer;
    TopoDS_Vertex vA = vertex(Q(x0, pts.front()[1])), vB = vertex(Q(x1, pts.back()[1])), vOa, vOb;
    double roa = 0, rob = 0; /* the outer radius at xa and xb */
    if (curve == "polyline") {
        std::vector<TopoDS_Vertex> vs{vA};
        for (size_t i = 1; i + 1 < pts.size(); i++) vs.push_back(vertex(Q(pts[i][0], pts[i][1])));
        vs.push_back(vB);
        for (size_t i = 0; i + 1 < vs.size(); i++) inner.push_back(line_between(vs[i], vs[i + 1], "contour_mm"));
        /* the outer polyline: each point moved out radially, or each segment moved out square to itself, its corners
         * where the moved segments meet (mitred), the ends carried on along the end segments */
        std::vector<std::array<double, 2>> op;
        if (measured == "radial")
            for (auto &q : pts) op.push_back({q[0], q[1] + t});
        else {
            size_t n = pts.size();
            auto nrm = [&](size_t i) { /* the outward unit normal of segment i */
                double dx = pts[i + 1][0] - pts[i][0], dr = pts[i + 1][1] - pts[i][1], l = std::hypot(dx, dr);
                return std::array<double, 2>{-dr / l, dx / l};
            };
            auto ext = [&](size_t i, double s) { /* segment i's moved line at its parameter s (0 its start, 1 its end) */
                auto m = nrm(i);
                return std::array<double, 2>{pts[i][0] + s * (pts[i + 1][0] - pts[i][0]) + t * m[0], pts[i][1] + s * (pts[i + 1][1] - pts[i][1]) + t * m[1]};
            };
            double reach = (3 * t + 1) / std::hypot(pts[1][0] - pts[0][0], pts[1][1] - pts[0][1]);
            op.push_back(ext(0, -reach));
            for (size_t i = 1; i + 1 < n; i++) {
                auto a = ext(i - 1, 0), b = ext(i, 0);
                double d1x = pts[i][0] - pts[i - 1][0], d1r = pts[i][1] - pts[i - 1][1], d2x = pts[i + 1][0] - pts[i][0], d2r = pts[i + 1][1] - pts[i][1];
                double det = d1x * (-d2r) - d1r * (-d2x);
                if (std::fabs(det) < 1e-12 * std::hypot(d1x, d1r) * std::hypot(d2x, d2r)) op.push_back(ext(i, 0));
                else {
                    double s = ((b[0] - a[0]) * (-d2r) - (b[1] - a[1]) * (-d2x)) / det;
                    op.push_back({a[0] + s * d1x, a[1] + s * d1r});
                }
            }
            reach = (3 * t + 1) / std::hypot(pts[n - 1][0] - pts[n - 2][0], pts[n - 1][1] - pts[n - 2][1]);
            op.push_back(ext(n - 2, 1 + reach));
        }
        for (size_t i = 1; i < op.size(); i++)
            if (!(op[i][0] > op[i - 1][0])) refuse("the wall folds: its outer surface turns back along the axis near axial " + std::to_string(op[i][0]) + " mm "
                                                   "(the contour bends more sharply than the wall is thick; a thinner wall or \"wall_measured\": \"radial\")");
        if (op.front()[0] > xa || op.back()[0] < xb) refuse("the outer surface does not reach the ends of the contour");
        auto at = [&](double x) { /* the outer polyline's radius at x */
            for (size_t i = 1; i < op.size(); i++)
                if (x <= op[i][0]) return op[i - 1][1] + (x - op[i - 1][0]) / (op[i][0] - op[i - 1][0]) * (op[i][1] - op[i - 1][1]);
            return op.back()[1];
        };
        roa = at(xa), rob = at(xb);
        vOa = vertex(Q(xa, roa)), vOb = vertex(Q(xb, rob));
        TopoDS_Vertex prev = vOa;
        for (size_t i = 0; i < op.size(); i++)
            if (op[i][0] > xa + 1e-9 && op[i][0] < xb - 1e-9) {
                TopoDS_Vertex v = vertex(Q(op[i][0], op[i][1]));
                outer.push_back(line_between(prev, v, "the outer surface"));
                prev = v;
            }
        outer.push_back(line_between(prev, vOb, "the outer surface"));
    } else {
        std::vector<gp_Pnt> p3;
        for (auto &q : pts) p3.push_back(Q(q[0], q[1]));
        double tg[2];
        gp_Vec t0, t1;
        bool h0 = json_get(f, "start_tangent"), h1 = json_get(f, "end_tangent");
        if (h0) {
            if (!uv(json_get(f, "start_tangent"), tg)) refuse("\"start_tangent\" must be [d_axial, d_radius]");
            t0 = gp_Vec(tg[1], 0, tg[0]);
        }
        if (h1) {
            if (!uv(json_get(f, "end_tangent"), tg)) refuse("\"end_tangent\" must be [d_axial, d_radius]");
            t1 = gp_Vec(tg[1], 0, tg[0]);
        }
        Handle(Geom_BSplineCurve) in = interpolate(p3, h0 ? &t0 : nullptr, h1 ? &t1 : nullptr, "contour_mm");
        inner.push_back(edge_on(in, vA, vB, "contour_mm"));
        double u0 = in->FirstParameter(), u1 = in->LastParameter();
        /* the spline, carried on straight along its end tangents, and its point moved out by the wall */
        auto inner_at = [&](double s, gp_Pnt &p, gp_Vec &d) {
            double u = std::min(std::max(s, u0), u1);
            in->D1(u, p, d);
            if (s != u) p = p.Translated(d * (s - u));
        };
        auto outer_at = [&](double s) {
            gp_Pnt p;
            gp_Vec d;
            inner_at(s, p, d);
            double l = std::hypot(d.X(), d.Z());
            return measured == "radial" ? gp_Pnt(p.X() + t, 0, p.Z()) : gp_Pnt(p.X() + t * d.Z() / l, 0, p.Z() - t * d.X() / l);
        };
        gp_Pnt p;
        gp_Vec d0, d1;
        inner_at(u0, p, d0), inner_at(u1, p, d1);
        double s_lo = u0 - (3 * t + 1) / d0.Magnitude(), s_hi = u1 + (3 * t + 1) / d1.Magnitude();
        /* the inner spline must go along the axis all the way and stay off it; the outer must not fold back */
        int ns = 200 * (int)pts.size();
        double zprev = -1e300;
        for (int k = 0; k <= ns; k++) {
            double s = s_lo + (s_hi - s_lo) * k / ns;
            gp_Pnt q;
            gp_Vec d;
            inner_at(s, q, d);
            if (s >= u0 && s <= u1) {
                if (!(d.Z() > 0)) refuse("the spline through contour_mm turns back along the axis near axial " + std::to_string(q.Z()) + " mm: more points, or \"contour_curve\": \"polyline\"");
                if (!(q.X() > 0)) refuse("the spline through contour_mm crosses the axis near axial " + std::to_string(q.Z()) + " mm");
            }
            gp_Pnt w = outer_at(s);
            if (!(w.Z() > zprev)) refuse("the wall folds: its outer surface turns back along the axis near axial " + std::to_string(w.Z()) + " mm "
                                         "(the contour bends more sharply than the wall is thick; a thinner wall or \"wall_measured\": \"radial\")");
            zprev = w.Z();
        }
        auto find = [&](double x) { /* the parameter whose outer point is at axial x */
            double a = s_lo, b = s_hi;
            if (outer_at(a).Z() > x || outer_at(b).Z() < x) refuse("the outer surface does not reach the ends of the contour");
            for (int k = 0; k < 200 && b - a > 1e-15 * (s_hi - s_lo); k++) {
                double m = 0.5 * (a + b);
                (outer_at(m).Z() < x ? a : b) = m;
            }
            return 0.5 * (a + b);
        };
        double sa = find(xa), sb = find(xb);
        int n = std::max(100, 10 * (int)pts.size());
        std::vector<gp_Pnt> w;
        for (int k = 0; k <= n; k++) w.push_back(outer_at(sa + (sb - sa) * k / n));
        w.front().SetZ(xa), w.back().SetZ(xb);
        Handle(Geom_BSplineCurve) out = interpolate(w, nullptr, nullptr, "the outer surface");
        roa = w.front().X(), rob = w.back().X();
        vOa = vertex(w.front()), vOb = vertex(w.back());
        outer.push_back(edge_on(out, vOa, vOb, "the outer surface"));
    }

    /* the flanges' faces, and the profile closed into one face */
    Labels edges;
    BRepBuilderAPI_MakeWire wire;
    auto add = [&](const TopoDS_Edge &e, const char *name) {
        wire.Add(e);
        if (!wire.IsDone()) refuse(std::string("the profile does not close at ") + name);
        edges.push_back({e, name});
    };
    for (auto &e : inner) add(e, "inner_wall");
    if (fout.on) {
        if (!(fout.radius > rob)) refuse("\"exit_flange\": \"outer_radius_mm\" must be above the outer surface's radius there, " + std::to_string(rob) + " mm");
        if (fout.bolts && !(fout.bolt_circle - fout.bolt_radius > rob)) refuse("\"exit_flange\": the bolt holes cut into the wall behind the flange");
        TopoDS_Vertex r1 = vertex(Q(x1, fout.radius)), r2 = vertex(Q(xb, fout.radius));
        add(line_between(vB, r1, "exit_face"), "exit_face");
        add(line_between(r1, r2, "flange_exit_rim"), "flange_exit_rim");
        add(line_between(r2, vOb, "flange_exit_back"), "flange_exit_back");
    } else add(line_between(vB, vOb, "exit_face"), "exit_face");
    for (auto it = outer.rbegin(); it != outer.rend(); ++it) add(TopoDS::Edge(it->Reversed()), "outer_wall");
    if (fin.on) {
        if (!(fin.radius > roa)) refuse("\"inlet_flange\": \"outer_radius_mm\" must be above the outer surface's radius there, " + std::to_string(roa) + " mm");
        if (fin.bolts && !(fin.bolt_circle - fin.bolt_radius > roa)) refuse("\"inlet_flange\": the bolt holes cut into the wall behind the flange");
        TopoDS_Vertex r2 = vertex(Q(xa, fin.radius)), r1 = vertex(Q(x0, fin.radius));
        add(line_between(vOa, r2, "flange_inlet_back"), "flange_inlet_back");
        add(line_between(r2, r1, "flange_inlet_rim"), "flange_inlet_rim");
        add(line_between(r1, vA, "inlet_face"), "inlet_face");
    } else add(line_between(vOa, vA, "inlet_face"), "inlet_face");
    BRepBuilderAPI_MakeFace face(wire.Wire(), Standard_True);
    if (!face.IsDone()) refuse("the profile does not make a flat face");
    if (!BRepCheck_Analyzer(face.Face()).IsValid()) refuse("the profile crosses itself: its inner and outer surfaces meet");
    BRepPrimAPI_MakeRevol rev(face.Face(), gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), Standard_True);
    if (!rev.IsDone()) refuse("the profile could not be revolved");
    TopoDS_Shape r = rev.Shape();
    Labels L;
    generated(edges, rev, L);

    /* bolt holes through the flanges, along the axis, the first on the frame's +x */
    for (int side = 0; side < 2; side++) {
        const Flange &F = side ? fout : fin;
        if (!F.on || !F.bolts) continue;
        double z0 = side ? xb - 1 : x0 - 1, h = F.thickness + 2;
        const char *name = side ? "flange_exit_bolts" : "flange_inlet_bolts";
        for (int k = 0; k < F.bolts; k++) {
            double a = 2 * PI * k / F.bolts;
            TopoDS_Shape hole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(F.bolt_circle * std::cos(a), F.bolt_circle * std::sin(a), z0), gp_Dir(0, 0, 1)),
                                                         F.bolt_radius, h)
                                    .Shape();
            Labels hl, next;
            for (TopExp_Explorer ex(hole, TopAbs_FACE); ex.More(); ex.Next()) hl.push_back({ex.Current(), name});
            r = boolean<BRepAlgoAPI_Cut>(r, hole, "bolt hole", L, hl, next);
            L.swap(next);
        }
    }

    /* into place: the frame's z along "axis" through "axis_point_mm" */
    gp_Pnt at = point(f, "axis_point_mm");
    gp_Dir ax = axis(json_get(f, "axis"), "axis");
    if (at.Distance(gp_Pnt(0, 0, 0)) > 0 || !ax.IsEqual(gp_Dir(0, 0, 1), 1e-15)) {
        gp_Trsf tr;
        tr.SetDisplacement(gp_Ax3(), gp_Ax3(at, ax));
        Labels next;
        r = moved(r, tr, L, next);
        L.swap(next);
    }
    o.labels = L;
    /* the wall as made: the least distance between the inner and outer surfaces */
    BRep_Builder bb;
    TopoDS_Compound wi, wo;
    bb.MakeCompound(wi), bb.MakeCompound(wo);
    for (auto &l : L) {
        if (l.second == "inner_wall") bb.Add(wi, l.first);
        if (l.second == "outer_wall") bb.Add(wo, l.first);
    }
    BRepExtrema_DistShapeShape dist(wi, wo);
    o.extra = json_object();
    if (dist.IsDone()) json_set_number(o.extra, "wall_min_mm", dist.Value());
    json_set_number(o.extra, "inner_radius_min_mm", [&] {
        double m = 1e300;
        for (auto &q : pts) m = std::min(m, q[1]);
        return m;
    }());
    return r;
}

/* ---- paths and sweeps ---- */

double length_of(const TopoDS_Wire &w) {
    BRepAdaptor_CompCurve c(w);
    return GCPnts_AbscissaPoint::Length(c);
}

TopoDS_Wire helix(Part &P, const JsonValue *f, const std::string &id) {
    double R = positive(f, "radius_mm"), p = positive(f, "pitch_mm"), turns = positive(f, "turns");
    if (turns > 1000) refuse("\"turns\" must be at most 1000");
    std::string hand = json_get_str(f, "hand", "right");
    if (hand != "right" && hand != "left") refuse("\"hand\" must be \"right\" or \"left\"");
    gp_Dir ax = axis(json_get(f, "axis"), "axis");
    gp_Ax3 frame(point(f, "at_mm"), ax);
    double a0 = num(f, "start_angle_deg", false, 0) * PI / 180;
    /* a line on the cylinder's (angle, height) plane, made a 3D curve within 1e-7 mm */
    Handle(Geom_CylindricalSurface) cyl = new Geom_CylindricalSurface(frame, R);
    double sign = hand == "right" ? 1 : -1;
    Handle(Geom2d_Line) l2 = new Geom2d_Line(gp_Lin2d(gp_Pnt2d(a0, 0), gp_Dir2d(sign * 2 * PI, p)));
    BRepBuilderAPI_MakeEdge mk(l2, cyl, 0, turns * std::hypot(2 * PI, p));
    if (!mk.IsDone()) refuse("the helix could not be made");
    TopoDS_Edge e = mk.Edge();
    if (!BRepLib::BuildCurves3d(e, 1e-7, GeomAbs_C2, 14, (int)std::ceil(turns * 16) + 16)) refuse("the helix could not be made as a 3D curve");
    P.helices[id] = {ax, R, p};
    return BRepBuilderAPI_MakeWire(e).Wire();
}

TopoDS_Wire path(const JsonValue *f) {
    const JsonValue *l = json_get(f, "points_mm");
    if (!l || l->type != JSON_ARRAY || json_len(l) < 2) refuse("\"points_mm\" must list at least two [x, y, z] points in mm");
    std::vector<gp_Pnt> pts;
    for (size_t i = 0; i < json_len(l); i++) {
        double x[3];
        if (!json_get_numbers(json_at(l, i), x, 3)) refuse("\"points_mm\": each point is [x, y, z] in mm");
        pts.push_back(gp_Pnt(x[0], x[1], x[2]));
    }
    std::string curve = json_get_str(f, "curve", "spline");
    if (curve == "polyline") {
        BRepBuilderAPI_MakePolygon poly;
        for (auto &p : pts) poly.Add(p);
        if (!poly.IsDone()) refuse("the points do not make a path (repeated or too close)");
        return poly.Wire();
    }
    if (curve != "spline") refuse("\"curve\" must be \"spline\" (smooth, through the points) or \"polyline\"");
    gp_Vec t0, t1;
    bool h0 = json_get(f, "start_tangent"), h1 = json_get(f, "end_tangent");
    double x[3];
    if (h0) {
        if (!json_get_numbers(json_get(f, "start_tangent"), x, 3)) refuse("\"start_tangent\" must be [x, y, z]");
        t0 = gp_Vec(x[0], x[1], x[2]);
    }
    if (h1) {
        if (!json_get_numbers(json_get(f, "end_tangent"), x, 3)) refuse("\"end_tangent\" must be [x, y, z]");
        t1 = gp_Vec(x[0], x[1], x[2]);
    }
    Handle(Geom_BSplineCurve) c = interpolate(pts, h0 ? &t0 : nullptr, h1 ? &t1 : nullptr, "points_mm");
    return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(c).Edge()).Wire();
}

TopoDS_Shape sweep(Part &P, const JsonValue *f, Out &o) {
    std::string pid = text(f, "path");
    auto pit = P.paths.find(pid);
    if (pit == P.paths.end()) refuse("\"path\": no helix or path \"" + pid + "\" before this one");
    const TopoDS_Wire &w = pit->second;
    BRepAdaptor_CompCurve cc(w);
    gp_Pnt p0;
    gp_Vec d1, d2;
    cc.D2(cc.FirstParameter(), p0, d1, d2);
    gp_Dir T(d1);
    /* the profile's frame at the path's start: its normal towards the centre of the bend (for a helix, the axis) */
    gp_Vec nv = d2 - gp_Vec(T) * d2.Dot(gp_Vec(T));
    gp_Dir N = nv.Magnitude() > 1e-9 * d1.SquareMagnitude() ? gp_Dir(nv) : (std::fabs(T.Z()) < 0.9 ? gp_Dir(gp_Vec(T).Crossed(gp_Vec(0, 0, 1))) : gp_Dir(gp_Vec(T).Crossed(gp_Vec(1, 0, 0))));
    gp_Dir B = T.Crossed(N);
    const JsonValue *pr = json_get(f, "profile");
    if (!pr || pr->type != JSON_OBJECT) refuse("\"profile\" must be {\"circle\": {\"radius_mm\"}}, {\"rectangle\": {\"width_mm\", \"height_mm\"}} or {\"sketch\": id}");
    TopoDS_Wire prof;
    double reach = -1;                 /* the profile's farthest point from the path */
    std::vector<gp_Vec> span;          /* vectors whose projections give the profile's extent along a direction */
    bool round = false;
    double rad = 0;
    if (const JsonValue *c = json_get(pr, "circle")) {
        rad = positive(c, "radius_mm"), reach = rad, round = true;
        prof = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(p0, T, N), rad)).Edge()).Wire();
    } else if (const JsonValue *r = json_get(pr, "rectangle")) {
        double wd = positive(r, "width_mm"), ht = positive(r, "height_mm");
        reach = 0.5 * std::hypot(wd, ht);
        gp_Vec a = gp_Vec(N) * (wd / 2), b = gp_Vec(B) * (ht / 2);
        span = {a * 2, b * 2};
        BRepBuilderAPI_MakePolygon poly(p0.Translated(-a - b), p0.Translated(a - b), p0.Translated(a + b), p0.Translated(-a + b), Standard_True);
        prof = poly.Wire();
    } else if (json_get(pr, "sketch")) {
        std::string sid = text(pr, "sketch");
        auto it = P.shapes.find(sid);
        if (it == P.shapes.end() || !P.sketch_normal.count(sid)) refuse("\"profile\": no sketch \"" + sid + "\" before this one");
        prof = BRepTools::OuterWire(TopoDS::Face(it->second));
    } else refuse("\"profile\" must be {\"circle\": {\"radius_mm\"}}, {\"rectangle\": {\"width_mm\", \"height_mm\"}} or {\"sketch\": id}");
    /* a profile wider than the path's tightest bend would fold the swept wall */
    if (reach > 0) {
        double kmax = 0;
        int n = 400;
        for (int k = 0; k <= n; k++) {
            double u = cc.FirstParameter() + (cc.LastParameter() - cc.FirstParameter()) * k / n;
            gp_Pnt q;
            gp_Vec a, b;
            cc.D2(u, q, a, b);
            double m = a.Magnitude();
            if (m > 0) kmax = std::max(kmax, a.Crossed(b).Magnitude() / (m * m * m));
        }
        if (reach * kmax >= 1) refuse("the profile reaches " + std::to_string(reach) + " mm from the path, farther than its tightest bend's radius " + std::to_string(1 / kmax) + " mm");
    }
    auto hx = P.helices.find(pid);
    if (hx != P.helices.end() && reach > 0) { /* neighbouring turns must not touch */
        gp_Vec A(hx->second.axis);
        double extent = round ? 2 * rad * std::sqrt(std::max(0.0, 1 - std::pow(gp_Vec(T).Dot(A), 2))) : std::fabs(span[0].Dot(A)) + std::fabs(span[1].Dot(A));
        if (extent >= hx->second.pitch) refuse("the profile spans " + std::to_string(extent) + " mm along the helix's axis, as much as its pitch or more: neighbouring turns would touch");
    }
    BRepOffsetAPI_MakePipeShell mk(w);
    mk.SetMode(hx != P.helices.end() ? Standard_True : Standard_False); /* Frenet on a helix, corrected Frenet elsewhere */
    mk.SetTransitionMode(BRepBuilderAPI_RightCorner);
    mk.Add(prof, Standard_False, Standard_False);
    try {
        mk.Build();
    } catch (const Standard_Failure &) {
    }
    if (!mk.IsDone()) refuse("the profile could not be swept along the path");
    if (!mk.MakeSolid()) refuse("the swept profile does not close into a solid");
    TopoDS_Shape s = mk.Shape();
    /* the solid turned outwards when the sweep left it inside out */
    for (TopExp_Explorer ex(s, TopAbs_SOLID); ex.More(); ex.Next()) {
        TopoDS_Solid so = TopoDS::Solid(ex.Current());
        BRepLib::OrientClosedSolid(so);
    }
    if (volume_of(s) < 0) s.Reverse();
    if (const JsonValue *n = json_get(f, "name")) {
        std::string name = label_name(json_str(n), "name");
        Labels pe;
        for (TopExp_Explorer ex(prof, TopAbs_EDGE); ex.More(); ex.Next()) pe.push_back({ex.Current(), name});
        generated(pe, mk, o.labels);
    }
    for (int k = 0; k < 2; k++) {
        const char *key = k ? "end_name" : "start_name";
        if (const JsonValue *n = json_get(f, key)) {
            std::string name = label_name(json_str(n), key);
            TopoDS_Shape cap = k ? mk.LastShape() : mk.FirstShape();
            for (TopExp_Explorer ex(cap, TopAbs_FACE); ex.More(); ex.Next()) o.labels.push_back({ex.Current(), name});
        }
    }
    o.extra = json_object();
    json_set_number(o.extra, "path_length_mm", length_of(w));
    return s;
}

/* ---- a STEP file as a feature: anyone's part, read at its own unit, checked; ShapeFix on every import, its named
 * repairs and any gap wider than its tolerance limit taken only with heal ---- */

/* the largest tolerance of any vertex, edge or face of a shape (the widest gap Open CASCADE bridges in it), and how
 * many of them lie above a limit */
double largest_tolerance(const TopoDS_Shape &s, double limit, int *over) {
    double most = 0;
    int n = 0;
    for (TopAbs_ShapeEnum k : {TopAbs_VERTEX, TopAbs_EDGE, TopAbs_FACE}) {
        TopTools_IndexedMapOfShape m;
        TopExp::MapShapes(s, k, m);
        for (int i = 1; i <= m.Extent(); i++) {
            double t = k == TopAbs_VERTEX ? BRep_Tool::Tolerance(TopoDS::Vertex(m(i)))
                       : k == TopAbs_EDGE ? BRep_Tool::Tolerance(TopoDS::Edge(m(i)))
                                          : BRep_Tool::Tolerance(TopoDS::Face(m(i)));
            most = std::max(most, t);
            if (t > limit) n++;
        }
    }
    if (over) *over = n;
    return most;
}

/* the distinct BRepCheck findings on a shape and its sub-shapes, with how often each occurs */
std::string check_findings(const TopoDS_Shape &s) {
    BRepCheck_Analyzer a(s);
    std::map<std::string, int> n;
    auto add = [&](const BRepCheck_ListOfStatus &l) {
        for (BRepCheck_ListOfStatus::Iterator it(l); it.More(); it.Next()) {
            if (it.Value() == BRepCheck_NoError) continue;
            std::ostringstream os;
            BRepCheck::Print(it.Value(), os);
            std::string w = os.str();
            while (!w.empty() && std::isspace((unsigned char)w.back())) w.pop_back();
            n[w]++;
        }
    };
    for (TopAbs_ShapeEnum k : {TopAbs_VERTEX, TopAbs_EDGE, TopAbs_WIRE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID}) {
        TopTools_IndexedMapOfShape m;
        TopExp::MapShapes(s, k, m);
        for (int i = 1; i <= m.Extent(); i++) {
            Handle(BRepCheck_Result) r;
            try {
                r = a.Result(m(i));
            } catch (const Standard_Failure &) {
                continue;
            }
            if (r.IsNull()) continue;
            add(r->Status());
            for (r->InitContextIterator(); r->MoreShapeInContext(); r->NextShapeInContext()) add(r->StatusOnShape());
        }
    }
    std::string out;
    for (auto &e : n) out += (out.empty() ? "" : ", ") + e.first + (e.second > 1 ? " (" + std::to_string(e.second) + " times)" : "");
    return out.empty() ? "no finding named" : out;
}

/* a length unit by its size in millimetres: mm, cm, m, um, inch, ft, km, or "other" */
const char *unit_word(double mm) {
    static const struct {
        double mm;
        const char *w;
    } known[] = {{1, "mm"}, {10, "cm"}, {1000, "m"}, {1e-3, "um"}, {25.4, "inch"}, {304.8, "ft"}, {1e6, "km"}};
    for (auto &k : known)
        if (std::fabs(mm / k.mm - 1) < 1e-9) return k.w;
    return "other";
}

/* every distinct length unit the file's representation contexts declare: its name as the file gives it and its size
 * in millimetres, as Open CASCADE's own unit context computes it (STEPConstruct_UnitContext, cascade unit 1 mm) */
std::vector<std::pair<std::string, double>> file_length_units(const Handle(StepData_StepModel) & model) {
    std::vector<std::pair<std::string, double>> out;
    if (model.IsNull()) return out;
    for (int i = 1; i <= model->NbEntities(); i++) {
        Handle(Standard_Transient) e = model->Value(i);
        Handle(StepRepr_GlobalUnitAssignedContext) ctx;
        Handle(StepGeom_GeomRepContextAndGlobUnitAssCtxAndGlobUncertaintyAssCtx) a =
            Handle(StepGeom_GeomRepContextAndGlobUnitAssCtxAndGlobUncertaintyAssCtx)::DownCast(e);
        Handle(StepGeom_GeometricRepresentationContextAndGlobalUnitAssignedContext) b =
            Handle(StepGeom_GeometricRepresentationContextAndGlobalUnitAssignedContext)::DownCast(e);
        if (!a.IsNull()) ctx = a->GlobalUnitAssignedContext();
        else if (!b.IsNull()) ctx = b->GlobalUnitAssignedContext();
        else ctx = Handle(StepRepr_GlobalUnitAssignedContext)::DownCast(e);
        if (ctx.IsNull()) continue;
        STEPConstruct_UnitContext uc;
        StepData_Factors factors;
        factors.SetCascadeUnit(1.0);
        uc.ComputeFactors(ctx, factors);
        if (!uc.LengthDone()) continue;
        double mm = uc.LengthFactor();
        std::string name;
        for (int k = 1; k <= ctx->NbUnits() && name.empty(); k++) {
            Handle(StepBasic_NamedUnit) u = ctx->UnitsValue(k);
            Handle(StepBasic_ConversionBasedUnit) cb = Handle(StepBasic_ConversionBasedUnit)::DownCast(u);
            Handle(StepBasic_SiUnitAndLengthUnit) si = Handle(StepBasic_SiUnitAndLengthUnit)::DownCast(u);
            if (!cb.IsNull() && u->IsKind(STANDARD_TYPE(StepBasic_ConversionBasedUnitAndLengthUnit)) && !cb->Name().IsNull())
                name = cb->Name()->ToCString();
            else if (!si.IsNull()) {
                static const struct {
                    StepBasic_SiPrefix p;
                    const char *w;
                } pre[] = {{StepBasic_spKilo, "kilo"},   {StepBasic_spCenti, "centi"}, {StepBasic_spMilli, "milli"},
                           {StepBasic_spMicro, "micro"}, {StepBasic_spNano, "nano"},   {StepBasic_spDeci, "deci"}};
                if (si->HasPrefix())
                    for (auto &q : pre)
                        if (si->Prefix() == q.p) name = q.w;
                name += "metre";
            }
        }
        if (name.empty()) name = unit_word(mm);
        if (std::none_of(out.begin(), out.end(), [&](const std::pair<std::string, double> &x) { return x.first == name && std::fabs(x.second / mm - 1) < 1e-12; }))
            out.push_back({name, mm});
    }
    return out;
}

TopoDS_Shape step_feature(Part &P, const JsonValue *f, Out &o) {
    static const char *known[] = {"id", "op", "path", "solid", "heal"};
    for (size_t i = 0; i < json_len(f); i++) {
        const char *k = json_key_at(f, i);
        if (std::none_of(std::begin(known), std::end(known), [&](const char *n) { return !std::strcmp(n, k); })) {
            if (!std::strncmp(k, "unit", 4))
                refuse(std::string("\"") + k + "\": a STEP file names its own length unit; the import reads it from the file, converts to mm and "
                                                "reports both, so no unit is taken here");
            refuse(std::string("\"") + k + "\" is not known for a step feature: path, solid, heal");
        }
    }
    const CadPartOptions defaults;
    const CadPartOptions &opt = P.opt ? *P.opt : defaults;
    std::string given = text(f, "path");
    char real[NV_PATH_MAX];
    if (given.empty() || !path_real(given.c_str(), real, sizeof real))
        refuse("\"path\": no file at " + given + " (a relative path starts from the program's working folder)");
    /* the read roots, checked as the engine's own path-taking operations check theirs (src/ctl/engine.c): the real
     * path, every link resolved, below one of them */
    bool inside = false;
    std::string roots;
    for (auto &r : opt.read_roots) {
        char rr[NV_PATH_MAX];
        roots += (roots.empty() ? "" : ", ") + r;
        if (path_real(r.c_str(), rr, sizeof rr) && path_within(real, rr)) inside = true;
    }
    if (!inside) refuse("\"path\": " + std::string(real) + " is outside the read roots (" + roots + "); the operator can add one with --allow-read");
    if (!path_is_file(real)) refuse("\"path\": " + std::string(real) + " is not a regular file");
    long long size = path_file_size(real);
    if (size < 0 || (unsigned long long)size > opt.max_step_bytes)
        refuse("\"path\": " + std::string(real) + " is " + std::to_string(size) + " bytes; the limit is " + std::to_string(opt.max_step_bytes) +
               " bytes (the operator sets it with --max-step-bytes)");
    bool heal = false;
    if (const JsonValue *h = json_get(f, "heal")) {
        if (h->type != JSON_BOOL) refuse("\"heal\" must be true or false");
        heal = h->u.boolean;
    }

    /* the file read at the millimetre session unit. The reader's own shape processing is switched off and its work is
     * done here instead, in the open: Open CASCADE's translation alone is not a finished solid (P1's own file comes out
     * not closed and unorientable, 17390.44 mm3 of its 20607.43; cadparttest P14, first run 2026-11-04), and its reader
     * always finishes it with ShapeFix. ShapeFix runs here on every import with a registrar of its messages, which name
     * what it repairs (faces reoriented, wires reversed, seams added, gaps closed). Without heal a file is refused when
     * ShapeFix names a repair, or when the solid's largest vertex, edge or face tolerance exceeds ShapeFix's limit: the
     * translation itself widens tolerances to bridge gaps in the file, without a message (a corner moved 0.5 mm off
     * its edges came out valid; review of 2026-11-05, cadparttest P19 (c)). With heal both are taken and listed. What
     * ShapeFix does without a message at the level of the shells (closing and orienting them, which every translation
     * needs) is taken either way, and raw_valid, raw_findings and raw_volume_mm3 show the translation before it. */
    STEPControl_Reader rd;
    Interface_Static::SetCVal("xstep.cascade.unit", "MM");
    if (rd.ReadFile(real) != IFSelect_RetDone) refuse("\"path\": " + std::string(real) + " is not a STEP file that Open CASCADE can read");
    rd.SetShapeProcessFlags(ShapeProcess::OperationsFlags());
    const XSAlgo_ShapeProcessor::ProcessingFlags &pf = rd.GetShapeProcessFlags();
    bool processing_off = pf.second && pf.first.none();
    auto units = file_length_units(rd.StepModel());
    if (units.empty())
        refuse("\"path\": the file declares no length unit for its shapes, so its numbers have no size; ask which unit it was made in and "
               "have it exported again with its unit");
    if (rd.NbRootsForTransfer() <= 0 || rd.TransferRoots() <= 0 || rd.NbShapes() <= 0) refuse("\"path\": the file holds no shape that can be read");
    TopoDS_Shape raw = rd.OneShape();
    double reader_mm = rd.SystemLengthUnit();
    std::string reader_unit = Interface_Static::CVal("xstep.cascade.unit");
    for (auto &c : reader_unit) c = (char)std::tolower((unsigned char)c);
    if (count_of(raw, TopAbs_SOLID) == 0)
        refuse("\"path\": the file holds no solid, only " + std::to_string(count_of(raw, TopAbs_FACE)) + " faces in " +
               std::to_string(count_of(raw, TopAbs_SHELL)) + " shells (a surface model): a part needs a closed solid");

    /* the translation as Open CASCADE's reader leaves it before its fixing (measured first: ShapeFix changes it in place) */
    bool raw_valid = BRepCheck_Analyzer(raw).IsValid() == Standard_True;
    std::string raw_findings = raw_valid ? "" : check_findings(raw);
    double raw_volume = volume_of(raw);
    const double precision = 1e-7, max_tolerance = 1e-2;
    double raw_tolerance = largest_tolerance(raw, max_tolerance, nullptr);
    int faces_before = count_of(raw, TopAbs_FACE), edges_before = count_of(raw, TopAbs_EDGE);
    ShapeExtend::Init();
    Handle(ShapeExtend_MsgRegistrator) msgs = new ShapeExtend_MsgRegistrator;
    Handle(ShapeFix_Shape) fix = new ShapeFix_Shape(raw);
    fix->SetMsgRegistrator(msgs);
    fix->SetPrecision(precision);
    fix->SetMinTolerance(precision);
    fix->SetMaxTolerance(max_tolerance);
    fix->Perform();
    TopoDS_Shape whole = fix->Shape();
    std::map<std::string, int> said;
    auto take = [&](const Message_ListOfMsg &l) {
        for (Message_ListIteratorOfListOfMsg it(l); it.More(); it.Next()) {
            Message_Msg m = it.Value();
            said[TCollection_AsciiString(m.Get(), '?').ToCString()]++;
        }
    };
    for (ShapeExtend_DataMapOfShapeListOfMsg::Iterator it(msgs->MapShape()); it.More(); it.Next()) take(it.Value());
    for (ShapeExtend_DataMapOfTransientListOfMsg::Iterator it(msgs->MapTransient()); it.More(); it.Next()) take(it.Value());
    std::string repairs;
    for (auto &s : said) repairs += (repairs.empty() ? "" : "; ") + s.first + (s.second > 1 ? " (" + std::to_string(s.second) + " times)" : "");

    TopTools_IndexedMapOfShape solids;
    TopExp::MapShapes(whole, TopAbs_SOLID, solids);
    int nsol = solids.Extent();
    if (nsol == 0) refuse("\"path\": no solid is left after ShapeFix (" + (repairs.empty() ? std::string("no repair named") : repairs) + ")");
    std::vector<double> vols;
    for (int i = 1; i <= nsol; i++) vols.push_back(volume_of(solids(i)));
    auto listing = [&] {
        std::string s;
        for (int i = 1; i <= nsol; i++) {
            char b[96];
            std::snprintf(b, sizeof b, "%s%d: %.9g mm3", i > 1 ? ", " : "", i, vols[(size_t)i - 1]);
            s += b;
        }
        return s;
    };
    TopoDS_Shape chosen;
    JsonValue *which = nullptr;
    const JsonValue *sv = json_get(f, "solid");
    if (!sv) {
        if (nsol > 1)
            refuse("\"solid\": the file holds " + std::to_string(nsol) + " solids (" + listing() + "); give \"solid\": 1 to " + std::to_string(nsol) +
                   ", or \"all\"");
        chosen = solids(1);
        which = json_number(1);
    } else if (sv->type == JSON_STRING && !std::strcmp(json_str(sv), "all")) {
        if (nsol == 1) chosen = solids(1);
        else {
            BRep_Builder bb;
            TopoDS_Compound c;
            bb.MakeCompound(c);
            for (int i = 1; i <= nsol; i++) bb.Add(c, solids(i));
            chosen = c;
        }
        which = json_string("all");
    } else if (sv->type == JSON_NUMBER && sv->u.number == std::floor(sv->u.number) && sv->u.number >= 1 && sv->u.number <= nsol) {
        chosen = solids((int)sv->u.number);
        which = json_number(sv->u.number);
    } else
        refuse("\"solid\" must be 1 to " + std::to_string(nsol) + " or \"all\" (the file's solids: " + listing() + ")");
    int over = 0;
    double tolerance = largest_tolerance(chosen, max_tolerance, &over);
    std::string gap;
    if (over > 0) {
        char b[320];
        std::snprintf(b, sizeof b, "gaps bridged by tolerance: a tolerance above the %g mm limit on %d of its vertices, edges and faces, up to "
                                   "%.6g mm (the file's edges and vertices meet only that far apart)", max_tolerance, over, tolerance);
        gap = b;
    }

    o.extra = json_object();
    JsonValue *rec = json_set_object(o.extra, "step");
    json_set_string(rec, "path", real);
    json_set_int(rec, "bytes", size);
    JsonValue *ul = json_set_array(rec, "file_units");
    for (auto &u : units) {
        JsonValue *e = json_object();
        json_set_string(e, "name", u.first.c_str());
        json_set_number(e, "mm", u.second);
        json_push(ul, e);
    }
    bool one_unit = std::all_of(units.begin(), units.end(), [&](const std::pair<std::string, double> &u) { return std::fabs(u.second / units[0].second - 1) < 1e-12; });
    json_set_string(rec, "file_unit", one_unit ? unit_word(units[0].second) : "mixed");
    if (one_unit) json_set_number(rec, "mm_per_file_unit", units[0].second);
    json_set_string(rec, "reader_unit", reader_unit.c_str());
    json_set_number(rec, "reader_unit_mm", reader_mm);
    if (one_unit) json_set_number(rec, "scale_applied", units[0].second / reader_mm);
    json_set_string(rec, "how", "read by Open CASCADE's STEP reader at its session unit (xstep.cascade.unit), each length converted from the "
                                "unit its representation declares: the file's own unit, never an assumed one");
    json_set_int(rec, "solids_in_file", nsol);
    json_set(rec, "solid", which);
    json_set(rec, "solid_volumes_mm3", json_numbers(vols.data(), vols.size()));
    json_set_string(rec, "shape_processing", processing_off ? "off" : "on");
    json_set_bool(rec, "raw_valid", raw_valid);
    if (!raw_valid) json_set_string(rec, "raw_findings", raw_findings.c_str());
    json_set_number(rec, "raw_volume_mm3", raw_volume);
    json_set_number(rec, "raw_tolerance_mm", raw_tolerance);
    json_set_number(rec, "tolerance_mm", tolerance);
    JsonValue *sf = json_set_object(rec, "shape_fix");
    json_set_string(sf, "what", "Open CASCADE's ShapeFix_Shape on every import, as its STEP reader always finishes a translation; its messages name "
                                "the repairs it made. Closing and orienting the shells, which every translation needs, it does without a message, in "
                                "both modes");
    json_set_number(sf, "precision_mm", precision);
    json_set_number(sf, "max_tolerance_mm", max_tolerance);
    static const struct {
        ShapeExtend_Status s;
        const char *w;
    } levels[] = {{ShapeExtend_DONE1, "free edges"},  {ShapeExtend_DONE2, "free wires"},  {ShapeExtend_DONE3, "free faces"},
                  {ShapeExtend_DONE4, "free shells"}, {ShapeExtend_DONE5, "free solids"}, {ShapeExtend_DONE6, "shapes in compounds"}};
    JsonValue *lv = json_set_array(sf, "worked_on");
    for (auto &l : levels)
        if (fix->Status(l.s)) json_push(lv, json_string(l.w));
    json_set_int(sf, "faces_before", faces_before);
    json_set_int(sf, "faces_after", count_of(whole, TopAbs_FACE));
    json_set_int(sf, "edges_before", edges_before);
    json_set_int(sf, "edges_after", count_of(whole, TopAbs_EDGE));
    JsonValue *fl = json_set_array(rec, "repairs");
    for (auto &s : said) {
        JsonValue *e = json_object();
        json_set_string(e, "message", s.first.c_str());
        json_set_int(e, "count", s.second);
        json_set_string(e, "by", "ShapeFix");
        json_push(fl, e);
    }
    if (!gap.empty()) {
        JsonValue *e = json_object();
        json_set_string(e, "message", gap.c_str());
        json_set_int(e, "count", over);
        json_set_string(e, "by", "tolerance");
        json_push(fl, e);
    }
    json_set_bool(rec, "heal", heal);
    if (!heal && (!said.empty() || !gap.empty())) {
        std::string why;
        if (!said.empty()) why = "ShapeFix names repairs it needed (" + repairs + ")";
        if (!gap.empty()) {
            char b[200];
            std::snprintf(b, sizeof b, "its edges and vertices meet only within a tolerance of %.6g mm, more than the %g mm limit", tolerance, max_tolerance);
            why += (why.empty() ? "" : "; and ") + std::string(b);
        }
        refuse("\"path\": the file is not taken as it is: " + why + "; \"heal\": true accepts this, and the record lists it under repairs");
    }
    if (BRepCheck_Analyzer(chosen).IsValid() != Standard_True)
        refuse("\"path\": the solid is not a valid solid, even after ShapeFix (BRepCheck: " + check_findings(chosen) + "; repairs: " +
               (repairs.empty() ? std::string("none named") : repairs) + ")");
    return chosen;
}

TopoDS_Shape feature(Part &P, const JsonValue *f, const std::string &op, Out &o) {
    if (op == "step") return step_feature(P, f, o);
    if (op == "box") {
        const JsonValue *size = json_get(f, "size_mm");
        double d[3];
        if (!size || !json_get_numbers(size, d, 3) || !(d[0] > 0 && d[1] > 0 && d[2] > 0))
            refuse("\"size_mm\" must be three sizes above 0, [x, y, z]");
        gp_Pnt at = point(f, "at_mm");
        if (json_get(f, "centre_mm")) {
            gp_Pnt c = point(f, "centre_mm");
            at = gp_Pnt(c.X() - d[0] / 2, c.Y() - d[1] / 2, c.Z() - d[2] / 2);
        }
        return BRepPrimAPI_MakeBox(at, d[0], d[1], d[2]).Shape();
    }
    if (op == "cylinder") {
        gp_Ax2 ax(point(f, "at_mm"), axis(json_get(f, "axis"), "axis"));
        return BRepPrimAPI_MakeCylinder(ax, positive(f, "radius_mm"), positive(f, "height_mm")).Shape();
    }
    if (op == "cone") {
        gp_Ax2 ax(point(f, "at_mm"), axis(json_get(f, "axis"), "axis"));
        double r1 = num(f, "radius1_mm"), r2 = num(f, "radius2_mm");
        if (r1 < 0 || r2 < 0 || (r1 == 0 && r2 == 0)) refuse("\"radius1_mm\" and \"radius2_mm\": 0 or more, not both 0");
        return BRepPrimAPI_MakeCone(ax, r1, r2, positive(f, "height_mm")).Shape();
    }
    if (op == "sphere") return BRepPrimAPI_MakeSphere(point(f, "centre_mm"), positive(f, "radius_mm")).Shape();
    if (op == "sketch") {
        std::string plane = text(f, "plane");
        if (plane != "xy" && plane != "xz" && plane != "yz") refuse("\"plane\" must be \"xy\", \"xz\" or \"yz\"");
        double off = num(f, "offset_mm", false, 0);
        TopoDS_Wire wire;
        int forms = !!json_get(f, "circle") + !!json_get(f, "points_mm") + !!json_get(f, "segments");
        if (forms > 1) refuse("a sketch is one of \"circle\", \"points_mm\" or \"start_mm\" with \"segments\"");
        if (const JsonValue *c = json_get(f, "circle")) {
            double uv[2];
            if (!json_get_numbers(json_get(c, "centre_mm"), uv, 2)) refuse("\"circle\": \"centre_mm\" must be [u, v]");
            gp_Ax2 ax(on_plane(plane, off, uv[0], uv[1]), plane_normal(plane));
            wire = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(ax, positive(c, "radius_mm"))).Edge()).Wire();
            if (const JsonValue *n = json_get(c, "name")) {
                for (TopExp_Explorer ex(wire, TopAbs_EDGE); ex.More(); ex.Next()) o.labels.push_back({ex.Current(), label_name(json_str(n), "name")});
            }
        } else if (json_get(f, "segments")) {
            wire = segments_wire(plane, off, f, o.labels);
        } else {
            const JsonValue *pts = json_get(f, "points_mm");
            if (!pts || pts->type != JSON_ARRAY || json_len(pts) < 3)
                refuse("\"points_mm\" must list at least three [u, v] points, or give a \"circle\", or \"start_mm\" and \"segments\"");
            BRepBuilderAPI_MakePolygon poly;
            for (size_t i = 0; i < json_len(pts); i++) {
                double uv[2];
                if (!json_get_numbers(json_at(pts, i), uv, 2)) refuse("\"points_mm\": each point is [u, v] in mm");
                poly.Add(on_plane(plane, off, uv[0], uv[1]));
            }
            poly.Close();
            if (!poly.IsDone()) refuse("the points do not make a closed outline (repeated or too close)");
            wire = poly.Wire();
            if (const JsonValue *names = json_get(f, "edge_names")) { /* the name of the edge from point i to point i + 1 */
                if (names->type != JSON_ARRAY) refuse("\"edge_names\" must list a name (or null) for each edge, from point i to point i + 1");
                size_t i = 0;
                for (BRepTools_WireExplorer ex(wire); ex.More(); ex.Next(), i++)
                    if (i < json_len(names) && json_at(names, i)->type != JSON_NULL) o.labels.push_back({ex.Current(), label_name(json_str(json_at(names, i)), "edge_names")});
            }
        }
        BRepBuilderAPI_MakeFace face(wire, Standard_True);
        if (!face.IsDone()) refuse("the outline does not make a flat face");
        if (!BRepCheck_Analyzer(face.Face()).IsValid()) refuse("the outline crosses itself");
        P.sketch_normal[text(f, "id")] = plane_normal(plane);
        return face.Face();
    }
    if (op == "extrude") {
        const TopoDS_Shape &s = shape_of(P, f, "sketch");
        auto n = P.sketch_normal.find(text(f, "sketch"));
        if (n == P.sketch_normal.end()) refuse("\"sketch\" must name a sketch");
        double d = num(f, "distance_mm");
        if (d == 0) refuse("\"distance_mm\" must not be 0 (negative extrudes the other way)");
        BRepPrimAPI_MakePrism mk(s, gp_Vec(n->second) * d, Standard_True);
        generated(labels_of(P, f, "sketch"), mk, o.labels);
        return mk.Shape();
    }
    if (op == "revolve") {
        const TopoDS_Shape &s = shape_of(P, f, "sketch");
        if (!P.sketch_normal.count(text(f, "sketch"))) refuse("\"sketch\" must name a sketch");
        gp_Ax1 ax(point(f, "axis_point_mm"), axis(json_get(f, "axis"), "axis"));
        double a = num(f, "angle_deg", false, 360);
        if (!(a > 0 && a <= 360)) refuse("\"angle_deg\" must be above 0 and at most 360");
        std::unique_ptr<BRepPrimAPI_MakeRevol> mk(a == 360 ? new BRepPrimAPI_MakeRevol(s, ax, Standard_True)
                                                           : new BRepPrimAPI_MakeRevol(s, ax, a * PI / 180, Standard_True));
        if (!mk->IsDone()) refuse("the sketch could not be revolved");
        generated(labels_of(P, f, "sketch"), *mk, o.labels);
        return mk->Shape();
    }
    if (op == "revolve_profile_shell") return profile_shell(P, f, o);
    if (op == "sweep") return sweep(P, f, o);
    if (op == "union" || op == "intersect") {
        auto ids = ids_of(f, "of", 2);
        auto l = shapes_of(P, f, "of", 2);
        TopoDS_Shape r = l[0];
        Labels lab = P.labels[ids[0]];
        for (size_t i = 1; i < l.size(); i++) {
            Labels next;
            r = op == "union" ? boolean<BRepAlgoAPI_Fuse>(r, l[i], "union", lab, P.labels[ids[i]], next)
                              : boolean<BRepAlgoAPI_Common>(r, l[i], "intersection", lab, P.labels[ids[i]], next);
            lab.swap(next);
        }
        o.labels = lab;
        return r;
    }
    if (op == "cut") {
        TopoDS_Shape r = shape_of(P, f, "from");
        Labels lab = labels_of(P, f, "from");
        auto ids = ids_of(f, "remove", 1);
        auto tools = shapes_of(P, f, "remove", 1);
        for (size_t i = 0; i < tools.size(); i++) {
            Labels next;
            r = boolean<BRepAlgoAPI_Cut>(r, tools[i], "cut", lab, P.labels[ids[i]], next);
            lab.swap(next);
        }
        o.labels = lab;
        return r;
    }
    if (op == "translate") {
        gp_Trsf t;
        gp_Pnt by = point(f, "by_mm");
        t.SetTranslation(gp_Vec(by.X(), by.Y(), by.Z()));
        return moved(shape_of(P, f, "of"), t, labels_of(P, f, "of"), o.labels);
    }
    if (op == "rotate") {
        gp_Trsf t;
        t.SetRotation(gp_Ax1(point(f, "about_mm"), axis(json_get(f, "axis"), "axis")), num(f, "angle_deg") * PI / 180);
        return moved(shape_of(P, f, "of"), t, labels_of(P, f, "of"), o.labels);
    }
    if (op == "pattern") { /* copies of a feature, joined: a row (step) or a ring (about an axis) */
        const TopoDS_Shape &s = shape_of(P, f, "of");
        const Labels &ls = labels_of(P, f, "of");
        int n = (int)num(f, "count");
        if (n < 2 || n > 1000) refuse("\"count\" must be 2 to 1000");
        TopoDS_Shape r = s;
        Labels lab = ls;
        for (int i = 1; i < n; i++) {
            gp_Trsf t;
            if (json_get(f, "step_mm")) {
                gp_Pnt d = point(f, "step_mm");
                t.SetTranslation(gp_Vec(d.X() * i, d.Y() * i, d.Z() * i));
            } else if (json_get(f, "axis")) {
                double total = num(f, "angle_deg", false, 360);
                double step = total == 360 ? 360.0 / n : total / (n - 1);
                t.SetRotation(gp_Ax1(point(f, "about_mm"), axis(json_get(f, "axis"), "axis")), step * i * PI / 180);
            } else refuse("a pattern needs \"step_mm\" (a row) or \"axis\" (a ring)");
            Labels copy, next;
            TopoDS_Shape c = moved(s, t, ls, copy);
            r = boolean<BRepAlgoAPI_Fuse>(r, c, "pattern", lab, copy, next);
            lab.swap(next);
        }
        o.labels = lab;
        return r;
    }
    if (op == "fillet" || op == "chamfer") {
        const TopoDS_Shape &s = shape_of(P, f, "of");
        auto edges = select(s, TopAbs_EDGE, json_get(f, "edges"), "edges");
        o.chosen = (int)edges.size();
        if (op == "fillet") {
            double r = positive(f, "radius_mm");
            BRepFilletAPI_MakeFillet mk(s);
            for (auto &e : edges) mk.Add(r, TopoDS::Edge(e));
            try {
                mk.Build();
            } catch (const Standard_Failure &) {
            }
            if (!mk.IsDone()) refuse("the rounding could not be made: the radius may be too large for the edges chosen");
            carry(labels_of(P, f, "of"), mk, mk.Shape(), o.labels);
            return mk.Shape();
        }
        double d = positive(f, "distance_mm");
        BRepFilletAPI_MakeChamfer mk(s);
        for (auto &e : edges) mk.Add(d, TopoDS::Edge(e));
        try {
            mk.Build();
        } catch (const Standard_Failure &) {
        }
        if (!mk.IsDone()) refuse("the chamfer could not be made: the distance may be too large for the edges chosen");
        carry(labels_of(P, f, "of"), mk, mk.Shape(), o.labels);
        return mk.Shape();
    }
    if (op == "shell") { /* hollowed to walls of a thickness, the chosen faces left open */
        const TopoDS_Shape &s = shape_of(P, f, "of");
        auto open = select(s, TopAbs_FACE, json_get(f, "open_faces"), "open_faces", &labels_of(P, f, "of"));
        o.chosen = (int)open.size();
        TopTools_ListOfShape faces;
        for (auto &x : open) faces.Append(x);
        BRepOffsetAPI_MakeThickSolid mk;
        double t = positive(f, "thickness_mm");
        try {
            mk.MakeThickSolidByJoin(s, faces, -t, 1e-6);
        } catch (const Standard_Failure &) {
        }
        if (!mk.IsDone()) refuse("the walls could not be made: the thickness may be too large for the part");
        carry(labels_of(P, f, "of"), mk, mk.Shape(), o.labels);
        return mk.Shape();
    }
    if (op == "name_faces") { /* the faces a selector chooses named, the shape unchanged */
        const TopoDS_Shape &s = shape_of(P, f, "of");
        std::string name = label_name(json_get_str(f, "name", nullptr), "name");
        auto faces = select(s, TopAbs_FACE, json_get(f, "faces"), "faces", &labels_of(P, f, "of"));
        o.chosen = (int)faces.size();
        for (auto &x : faces) o.labels.push_back({x, name});
        for (auto &l : labels_of(P, f, "of")) o.labels.push_back(l);
        return s;
    }
    refuse("\"op\" \"" + op + "\" is not known: step, box, cylinder, cone, sphere, sketch, extrude, revolve, revolve_profile_shell, helix, "
           "path, sweep, union, cut, intersect, translate, rotate, pattern, fillet, chamfer, shell, name_faces");
}

/* ---- the part as triangles: STL, closed and manifold ---- */

struct Mesh {
    std::vector<gp_Pnt> pts;
    std::vector<std::array<int, 3>> tris;
    std::vector<uint16_t> tag; /* each triangle's surface tag (docs/cad.md#named-faces-in-the-stl) */
    std::vector<int> face;     /* each triangle's face, its place in Open CASCADE's map of the part's faces */
};

Mesh tessellate(const TopoDS_Shape &s, double deflection, const std::vector<uint16_t> &face_tag = {}) {
    BRepMesh_IncrementalMesh mesher(s, deflection, Standard_False, 0.2, Standard_True);
    Mesh m;
    std::map<std::array<double, 3>, int> index;
    TopTools_IndexedMapOfShape fm;
    TopExp::MapShapes(s, TopAbs_FACE, fm);
    for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
        TopoDS_Face f = TopoDS::Face(ex.Current());
        int fi = fm.FindIndex(f);
        uint16_t tag = fi > 0 && (size_t)fi < face_tag.size() ? face_tag[(size_t)fi] : 0;
        TopLoc_Location loc;
        Handle(Poly_Triangulation) t = BRep_Tool::Triangulation(f, loc);
        if (t.IsNull()) continue;
        std::vector<int> id(t->NbNodes() + 1);
        for (int i = 1; i <= t->NbNodes(); i++) {
            gp_Pnt p = t->Node(i).Transformed(loc.Transformation());
            std::array<double, 3> key = {p.X(), p.Y(), p.Z()};
            auto it = index.find(key);
            if (it == index.end()) it = index.emplace(key, (int)m.pts.size()).first, m.pts.push_back(p);
            id[i] = it->second;
        }
        bool flip = f.Orientation() == TopAbs_REVERSED;
        for (int i = 1; i <= t->NbTriangles(); i++) {
            int a, b, c;
            t->Triangle(i).Get(a, b, c);
            if (id[a] == id[b] || id[b] == id[c] || id[a] == id[c]) continue;
            m.tris.push_back(flip ? std::array<int, 3>{id[a], id[c], id[b]} : std::array<int, 3>{id[a], id[b], id[c]});
            m.tag.push_back(tag), m.face.push_back(fi);
        }
    }
    return m;
}

JsonValue *mesh_record(const Mesh &m) {
    std::map<std::pair<int, int>, int> directed;
    double v = 0;
    for (auto &t : m.tris) {
        for (int k = 0; k < 3; k++) directed[{t[k], t[(k + 1) % 3]}]++;
        const gp_Pnt &a = m.pts[t[0]], &b = m.pts[t[1]], &c = m.pts[t[2]];
        v += (a.X() * (b.Y() * c.Z() - b.Z() * c.Y()) - a.Y() * (b.X() * c.Z() - b.Z() * c.X()) + a.Z() * (b.X() * c.Y() - b.Y() * c.X())) / 6;
    }
    bool closed = !m.tris.empty();
    for (auto &e : directed)
        if (e.second != 1 || directed.count({e.first.second, e.first.first}) != 1) closed = false;
    JsonValue *o = json_object();
    json_set_int(o, "triangles", (long long)m.tris.size());
    json_set_bool(o, "closed_manifold", closed);
    json_set_number(o, "volume_mm3", v);
    return o;
}

bool write_stl(const Mesh &m, const std::string &path) {
    FILE *f = std::fopen(path.c_str(), "wb");
    if (!f) return false;
    char head[80] = {0};
    std::snprintf(head, sizeof head, "OpenPhysicsAI openphysics-cad, millimetres");
    std::fwrite(head, 1, 80, f);
    uint32_t n = (uint32_t)m.tris.size();
    std::fwrite(&n, 4, 1, f);
    for (auto &t : m.tris) {
        const gp_Pnt &a = m.pts[t[0]], &b = m.pts[t[1]], &c = m.pts[t[2]];
        gp_Vec nv = gp_Vec(a, b).Crossed(gp_Vec(a, c));
        if (nv.Magnitude() > 0) nv.Normalize();
        float rec[12] = {(float)nv.X(), (float)nv.Y(), (float)nv.Z(), (float)a.X(), (float)a.Y(), (float)a.Z(),
                         (float)b.X(), (float)b.Y(), (float)b.Z(), (float)c.X(), (float)c.Y(), (float)c.Z()};
        uint16_t attr = m.tag.empty() ? 0 : m.tag[(size_t)(&t - &m.tris[0])]; /* little-endian, as the tag contract asks */
        std::fwrite(rec, 4, 12, f);
        std::fwrite(&attr, 2, 1, f);
    }
    return std::fclose(f) == 0;
}

/* part.step in millimetres, or in the unit the caller asked for (write.step.unit; the shape itself is in mm) */
bool write_step(const TopoDS_Shape &s, const std::string &path, const std::string &unit) {
    /* the statics after the writer: its controller sets them to their defaults when the first STEP object is made
     * (cadparttest P16 (a), first run 2026-11-04, wrote millimetres when inches were asked) */
    STEPControl_Writer w;
    Interface_Static::SetCVal("xstep.cascade.unit", "MM");
    Interface_Static::SetCVal("write.step.unit", unit.c_str());
    return w.Transfer(s, STEPControl_AsIs) == IFSelect_RetDone && w.Write(path.c_str()) == IFSelect_RetDone;
}

JsonValue *failure(const Refusal &r) {
    JsonValue *o = json_object(), *e;
    json_set_bool(o, "ok", false);
    e = json_set_object(o, "error");
    if (!r.feature.empty()) json_set_string(e, "feature", r.feature.c_str());
    if (!r.op.empty()) json_set_string(e, "op", r.op.c_str());
    json_set_string(e, "message", r.message.c_str());
    return o;
}

} // namespace

std::vector<std::string> cadpart_default_read_roots(const std::string &outdir) {
    std::vector<std::string> r;
    if (const char *home = std::getenv("HOME"); home && *home) r.push_back(home);
    for (const char *d : {"/tmp", "/private/tmp", "/Volumes"}) r.push_back(d);
    char cwd[NV_PATH_MAX];
    if (getcwd(cwd, sizeof cwd) && std::strcmp(cwd, "/")) r.push_back(cwd);
    /* the folder that holds this part's own folder: where openphysics-mcp's cad_part writes every part (results/cad), so
     * that a part made before can be read back, as the engine reads what the lab's tools write */
    char od[NV_PATH_MAX];
    if (!outdir.empty() && path_real(outdir.c_str(), od, sizeof od)) {
        std::string up = od;
        size_t k = up.find_last_of('/');
        if (k != std::string::npos && k > 0) r.push_back(up.substr(0, k));
    }
    return r;
}

JsonValue *cadpart_build(const JsonValue *model, const std::string &outdir, double deflection_mm) {
    CadPartOptions opt;
    opt.read_roots = cadpart_default_read_roots(outdir);
    return cadpart_build(model, outdir, deflection_mm, opt);
}

JsonValue *cadpart_build(const JsonValue *model, const std::string &outdir, double deflection_mm, const CadPartOptions &opt) {
    Part P;
    P.opt = &opt;
    JsonValue *rec = json_object(), *list = json_set_array(rec, "features");
    std::string last, id, op;
    try {
        const JsonValue *features = json_get(model, "features");
        if (!features || features->type != JSON_ARRAY || !json_len(features)) refuse("\"features\" must list the part's features");
        if (!(deflection_mm > 0)) refuse("the chordal deflection must be above 0 mm");
        for (size_t i = 0; i < json_len(features); i++) {
            const JsonValue *f = json_at(features, i);
            id = json_get_str(f, "id", ""), op = json_get_str(f, "op", "");
            if (id.empty()) refuse("every feature needs an \"id\"");
            if (P.shapes.count(id) || P.paths.count(id)) refuse("the id \"" + id + "\" is used twice");
            if (op == "helix" || op == "path") { /* a curve to sweep along, not a solid */
                TopoDS_Wire w;
                try {
                    w = op == "helix" ? helix(P, f, id) : path(f);
                } catch (const Standard_Failure &e) {
                    refuse(std::string("Open CASCADE: ") + (e.GetMessageString() && *e.GetMessageString() ? e.GetMessageString() : e.DynamicType()->Name()));
                }
                JsonValue *m = json_object();
                json_set_string(m, "id", id.c_str());
                json_set_string(m, "op", op.c_str());
                json_set_number(m, "length_mm", length_of(w));
                Bnd_Box b;
                BRepBndLib::Add(w, b);
                double x0, y0, z0, x1, y1, z1;
                b.Get(x0, y0, z0, x1, y1, z1);
                json_set(m, "box_mm", numbers({x0, y0, z0, x1, y1, z1}));
                json_push(list, m);
                P.paths[id] = w;
                continue;
            }
            Out o;
            TopoDS_Shape s;
            try {
                s = feature(P, f, op, o);
            } catch (const Standard_Failure &e) {
                json_free(o.extra);
                refuse(std::string("Open CASCADE: ") + (e.GetMessageString() && *e.GetMessageString() ? e.GetMessageString() : e.DynamicType()->Name()));
            } catch (...) {
                json_free(o.extra);
                throw;
            }
            if (s.IsNull()) json_free(o.extra), refuse("the feature made nothing");
            JsonValue *m = measure(s);
            json_set_string(m, "id", id.c_str());
            json_set_string(m, "op", op.c_str());
            if (o.chosen >= 0) json_set_int(m, "chosen", o.chosen);
            if (o.extra) {
                for (size_t k = 0; k < json_len(o.extra); k++) json_set(m, json_key_at(o.extra, k), json_clone(json_value_at(o.extra, k)));
                json_free(o.extra);
            }
            bool sketch = op == "sketch";
            if (!sketch && (!json_get_bool(m, "valid", false) || !json_get_int(m, "solids", 0))) {
                const char *why = json_get_int(m, "solids", 0) ? "the result is not a valid solid" : "the result holds no solid";
                json_free(m);
                refuse(why);
            }
            /* each face keeps its first name */
            Labels kept;
            for (auto &l : o.labels)
                if (std::none_of(kept.begin(), kept.end(), [&](const std::pair<TopoDS_Shape, std::string> &k) { return k.first.IsSame(l.first); }))
                    kept.push_back(l);
            if (!sketch && !kept.empty()) {
                std::vector<std::string> lab = face_labels(s, &kept);
                std::set<std::string> names(lab.begin() + 1, lab.end());
                names.erase("");
                JsonValue *nl = json_set_array(m, "labels");
                for (auto &n : names) json_push(nl, json_string(n.c_str()));
            }
            json_push(list, m);
            P.shapes[id] = s;
            P.labels[id] = kept;
            last = id;
        }
        id = op = "";
        std::string result = json_get_str(model, "result", last.c_str());
        auto it = P.shapes.find(result);
        if (it == P.shapes.end()) refuse("\"result\": no feature \"" + result + "\"" + (P.paths.count(result) ? " (a path is not a solid)" : ""));
        if (P.sketch_normal.count(result)) refuse("\"result\" is a sketch, not a solid");
        const TopoDS_Shape &part = it->second;
        const Labels &labels = P.labels[result];
        JsonValue *pm = measure(part);
        json_set_string(pm, "id", result.c_str());
        json_set(pm, "named_faces", faces_of(part, &labels));
        /* the surface tags: one for each name the feature list gave, then one for each face left unnamed (F1, F2...) */
        std::vector<std::string> lab = face_labels(part, &labels);
        std::vector<uint16_t> face_tag(lab.size(), 0);
        std::vector<std::string> tag_name{""};
        std::map<std::string, uint16_t> tag_of;
        for (int pass = 0; pass < 2; pass++)
            for (size_t i = 1; i < lab.size(); i++) {
                std::string n = lab[i].empty() ? "F" + std::to_string(i) : lab[i];
                if ((pass == 0) == lab[i].empty() || tag_name.size() > 65535) continue;
                auto t = tag_of.find(n);
                if (t == tag_of.end()) t = tag_of.emplace(n, (uint16_t)tag_name.size()).first, tag_name.push_back(n);
                face_tag[i] = t->second;
            }
        JsonValue *named = json_set_object(pm, "labels");
        for (size_t i = 1; i < lab.size(); i++) {
            if (lab[i].empty()) continue;
            JsonValue *e = json_get(named, lab[i].c_str());
            if (!e) e = json_set_object(named, lab[i].c_str()), json_set_int(e, "faces", 0), json_set_number(e, "area_mm2", 0);
            TopTools_IndexedMapOfShape fm;
            TopExp::MapShapes(part, TopAbs_FACE, fm);
            json_set_int(e, "faces", json_get_int(e, "faces", 0) + 1);
            json_set_number(e, "area_mm2", json_get_num(e, "area_mm2", 0) + area_of(fm((int)i)));
        }
        json_set(rec, "part", pm);
        Mesh mesh = tessellate(part, deflection_mm, face_tag);
        JsonValue *stl = mesh_record(mesh);
        json_set_number(stl, "deflection_mm", deflection_mm);
        json_set(rec, "stl", stl);
        if (!json_get_bool(stl, "closed_manifold", false)) refuse("the part's triangles are not closed and manifold");
        std::string step_path = outdir + "/part.step", stl_path = outdir + "/part.stl", tags_path = stl_path + ".tags.json",
                    png_path = outdir + "/part.png";
        char sha[65] = "";
        JsonValue *side = json_object();
        bool wrote = write_step(part, step_path + ".tmp", opt.step_unit) && write_stl(mesh, stl_path + ".tmp") && sha256_file((stl_path + ".tmp").c_str(), sha, nullptr);
        if (wrote) { /* the sidecar of docs/contracts/stl-tags.md (format openphysicsai-stl-tags/1) */
            json_set_string(side, "format", "openphysicsai-stl-tags/1");
            json_set_string(side, "generator", "openphysics-cad part (src/cad/cadpart.cpp)");
            json_set_string(side, "description", "one tag for each face name the feature list gave, then one for each unnamed face (F1, F2... as in the record's named_faces)");
            json_set_int(side, "triangles", (long long)mesh.tris.size());
            json_set_string(side, "stl_sha256", sha);
            JsonValue *tags = json_set_object(side, "tags");
            for (size_t i = 1; i < tag_name.size(); i++) json_set_string(tags, std::to_string(i).c_str(), tag_name[i].c_str());
            wrote = json_write_file((tags_path + ".tmp").c_str(), side, JSON_PRETTY);
        }
        json_free(side);
        if (!wrote) {
            std::remove((step_path + ".tmp").c_str()), std::remove((stl_path + ".tmp").c_str()), std::remove((tags_path + ".tmp").c_str());
            refuse("cannot write into " + outdir);
        }
        std::rename((step_path + ".tmp").c_str(), step_path.c_str());
        std::rename((stl_path + ".tmp").c_str(), stl_path.c_str());
        std::rename((tags_path + ".tmp").c_str(), tags_path.c_str());
        JsonValue *tr = json_set_object(stl, "tags");
        json_set_int(tr, "count", (long long)tag_name.size() - 1);
        json_set_int(tr, "named", (long long)(json_len(named)));
        /* the picture: named surfaces in their colours, the rest in metal */
        std::vector<double> tris;
        std::vector<cadpreview::Rgb> colour;
        std::vector<cadpreview::Key> legend;
        std::map<uint16_t, int> slot;
        for (size_t t = 0; t < mesh.tris.size(); t++) {
            for (int k = 0; k < 3; k++) {
                const gp_Pnt &q = mesh.pts[(size_t)mesh.tris[t][k]];
                tris.insert(tris.end(), {q.X(), q.Y(), q.Z()});
            }
            uint16_t g = mesh.tag[t];
            bool is_label = g && !lab[(size_t)mesh.face[t]].empty();
            if (is_label && !slot.count(g)) {
                slot[g] = (int)slot.size();
                if (legend.size() < 12) legend.push_back({tag_name[g], cadpreview::label_colour(slot[g])});
            }
            colour.push_back(is_label ? cadpreview::label_colour(slot[g]) : cadpreview::metal());
        }
        char title[200];
        std::snprintf(title, sizeof title, "%s  %.6g mm3", result.c_str(), json_get_num(pm, "volume_mm3", 0));
        std::string why;
        JsonValue *files = json_set_object(rec, "files");
        json_set_string(files, "step", step_path.c_str());
        if (opt.step_unit != "MM") json_set_string(files, "step_unit", opt.step_unit.c_str());
        json_set_string(files, "stl", stl_path.c_str());
        json_set_string(files, "tags", tags_path.c_str());
        if (cadpreview::write_png(tris, colour, legend, title, png_path, &why)) json_set_string(files, "preview_png", png_path.c_str());
        else json_set_string(rec, "preview_error", why.c_str());
        json_set_bool(rec, "ok", true);
        return rec;
    } catch (Refusal &r) {
        json_free(rec);
        r.feature = id, r.op = op;
        return failure(r);
    } catch (const Standard_Failure &e) {
        json_free(rec);
        return failure(Refusal{id, op, std::string("Open CASCADE: ") + (e.GetMessageString() ? e.GetMessageString() : "failure")});
    }
}

JsonValue *cadpart_measure_step(const std::string &path) {
    try {
        STEPControl_Reader r;
        if (r.ReadFile(path.c_str()) != IFSelect_RetDone || r.TransferRoots() <= 0) refuse("cannot read STEP file " + path);
        TopoDS_Shape s = r.OneShape();
        JsonValue *rec = json_object(), *m = measure(s);
        json_set(m, "named_faces", faces_of(s, nullptr));
        json_set_bool(rec, "ok", true);
        json_set(rec, "part", m);
        return rec;
    } catch (Refusal &r) {
        return failure(r);
    } catch (const Standard_Failure &e) {
        return failure(Refusal{"", "", std::string("Open CASCADE: ") + (e.GetMessageString() ? e.GetMessageString() : "failure")});
    }
}
