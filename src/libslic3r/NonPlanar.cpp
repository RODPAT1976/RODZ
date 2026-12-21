// RODZ: non-planar top surfaces. See NonPlanar.hpp for how it works.
#include "NonPlanar.hpp"
#include "Point.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <unordered_map>

namespace Slic3r {

// ---------------------------------------------------------------------------------------------- field

std::shared_ptr<NonPlanarField> NonPlanarField::build(const std::vector<indexed_triangle_set> &meshes,
                                                      const NonPlanarParams &p, std::string *warning)
{
    const double res   = std::max(0.1, p.resolution);
    const double tanA  = std::tan(std::clamp(p.max_angle_deg, 1., 60.) * M_PI / 180.);
    const double depth = std::max(0.1, p.max_height);
    const double blend = std::max(0.5, p.blend_depth);
    const double inf   = std::numeric_limits<double>::infinity();

    double bx0 = inf, by0 = inf, bx1 = -inf, by1 = -inf;
    for (const indexed_triangle_set &m : meshes)
        for (const stl_vertex &v : m.vertices) {
            bx0 = std::min(bx0, double(v.x())); by0 = std::min(by0, double(v.y()));
            bx1 = std::max(bx1, double(v.x())); by1 = std::max(by1, double(v.y()));
        }
    if (!(bx1 > bx0 && by1 > by0))
        return nullptr;

    auto f = std::make_shared<NonPlanarField>();
    const double margin = depth / tanA + 4.;
    f->m_res = res;
    f->m_x0  = bx0 - margin;
    f->m_y0  = by0 - margin;
    f->m_nx  = int(std::ceil((bx1 - bx0 + 2 * margin) / res));
    f->m_ny  = int(std::ceil((by1 - by0 + 2 * margin) / res));
    f->m_bx0 = bx0; f->m_by0 = by0; f->m_bx1 = bx1; f->m_by1 = by1;
    const int nx = f->m_nx, ny = f->m_ny;
    if (double(nx) * double(ny) > 2.5e7) {
        if (warning) *warning += "Non-planar: object too large for the height map, skipped. ";
        return nullptr;
    }

    // 1) top-surface height map: highest point of the model over each grid cell
    std::vector<float> Z(size_t(nx) * ny, -std::numeric_limits<float>::infinity());
    for (const indexed_triangle_set &m : meshes) {
        for (const stl_triangle_vertex_indices &t : m.indices) {
            const stl_vertex &a = m.vertices[t[0]], &b = m.vertices[t[1]], &c = m.vertices[t[2]];
            const double ax = a.x(), ay = a.y(), az = a.z(), bx = b.x(), by = b.y(), bz = b.z(), cx = c.x(), cy = c.y(), cz = c.z();
            const double den = (by - cy) * (ax - cx) + (cx - bx) * (ay - cy);
            if (std::abs(den) < 1e-12)
                continue;
            const int i0 = std::max(0, int(std::ceil((std::min({ ax, bx, cx }) - f->m_x0) / res - 0.5)));
            const int i1 = std::min(nx - 1, int(std::floor((std::max({ ax, bx, cx }) - f->m_x0) / res - 0.5)));
            const int j0 = std::max(0, int(std::ceil((std::min({ ay, by, cy }) - f->m_y0) / res - 0.5)));
            const int j1 = std::min(ny - 1, int(std::floor((std::max({ ay, by, cy }) - f->m_y0) / res - 0.5)));
            for (int j = j0; j <= j1; ++j) {
                const double y = f->m_y0 + (j + 0.5) * res;
                for (int i = i0; i <= i1; ++i) {
                    const double x  = f->m_x0 + (i + 0.5) * res;
                    const double l1 = ((by - cy) * (x - cx) + (cx - bx) * (y - cy)) / den;
                    const double l2 = ((cy - ay) * (x - cx) + (ax - cx) * (y - cy)) / den;
                    const double l3 = 1. - l1 - l2;
                    if (l1 < -1e-9 || l2 < -1e-9 || l3 < -1e-9)
                        continue;
                    const float z = float(l1 * az + l2 * bz + l3 * cz);
                    float &cell = Z[size_t(j) * nx + i];
                    if (z > cell) cell = z;
                }
            }
        }
    }
    double H = -inf;
    for (float v : Z) H = std::max(H, double(v));
    if (!std::isfinite(H))
        return nullptr;

    // 2) the layer field follows the top surface within `depth` of the top ...
    std::vector<float> &F = f->m_F;
    F.assign(Z.size(), std::numeric_limits<float>::infinity());
    for (size_t q = 0; q < Z.size(); ++q)
        if (Z[q] >= H - depth) F[q] = Z[q];
    // ... limited to the maximum slope: the largest field below the surface whose slope never exceeds it
    static const double nb[8][3] = { { -1, 0, 1 }, { 0, -1, 1 }, { -1, -1, 1.4142135623730951 }, { 1, -1, 1.4142135623730951 },
                                     { -1, -2, 2.2360679775 }, { 1, -2, 2.2360679775 }, { -2, -1, 2.2360679775 }, { 2, -1, 2.2360679775 } };
    for (int it = 0; it < 3; ++it)
        for (int dir : { 1, -1 })
            for (int jj = 0; jj < ny; ++jj) {
                const int j = dir > 0 ? jj : ny - 1 - jj;
                for (int ii = 0; ii < nx; ++ii) {
                    const int i = dir > 0 ? ii : nx - 1 - ii;
                    float v = F[size_t(j) * nx + i];
                    for (const auto &n : nb) {
                        const int a = i + int(n[0]) * dir, b = j + int(n[1]) * dir;
                        if (a < 0 || b < 0 || a >= nx || b >= ny) continue;
                        const float w = float(F[size_t(b) * nx + a] + tanA * n[2] * res);
                        if (w < v) v = w;
                    }
                    F[size_t(j) * nx + i] = v;
                }
            }
    for (float &v : F)
        if (!(v <= H)) v = float(H);

    // 3) gentle smoothing (keeps the slope limit); edges padded with H, which means "not bent"
    {
        const double sig = std::max(p.smoothing, res) / res;
        const int    r   = int(std::ceil(2.5 * sig));
        std::vector<double> ker;
        double ks = 0;
        for (int k = -r; k <= r; ++k) { ker.push_back(std::exp(-k * k / (2 * sig * sig))); ks += ker.back(); }
        std::vector<float> G(F.size());
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double s = 0;
                for (int k = -r; k <= r; ++k) { const int a = i + k; s += ker[k + r] * ((a < 0 || a >= nx) ? H : F[size_t(j) * nx + a]); }
                G[size_t(j) * nx + i] = float(s / ks);
            }
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double s = 0;
                for (int k = -r; k <= r; ++k) { const int b = j + k; s += ker[k + r] * ((b < 0 || b >= ny) ? H : G[size_t(b) * nx + i]); }
                F[size_t(j) * nx + i] = float(s / ks);
            }
    }

    double z0 = H - depth - blend;
    if (z0 < p.min_z0) {
        z0 = p.min_z0;
        if (warning) *warning += "Non-planar: object is short, so the curved layers start at the bottom and some layers get thin. ";
    }
    if (H - depth <= z0 + 0.2) {
        if (warning) *warning += "Non-planar: object is too short for the height setting, skipped. ";
        return nullptr;
    }
    double fmin = inf;
    for (float v : F) fmin = std::min(fmin, double(v));
    f->m_H     = H;
    f->m_z0    = z0;
    f->m_D     = H - z0;
    f->m_depth = depth;
    f->m_curve = H - fmin;
    if (f->m_curve < 0.05)
        return nullptr;     // flat top, nothing to bend
    return f;
}

double NonPlanarField::at(double x, double y) const
{
    const double u = (x - m_x0) / m_res - 0.5, v = (y - m_y0) / m_res - 0.5;
    if (u < 0 || v < 0 || u > m_nx - 1 || v > m_ny - 1)
        return m_H;
    const int    i  = std::min(m_nx - 2, int(u)), j = std::min(m_ny - 2, int(v));
    const double fu = u - i, fv = v - j;
    const size_t q  = size_t(j) * m_nx + i;
    return (m_F[q] * (1 - fu) + m_F[q + 1] * fu) * (1 - fv) + (m_F[q + m_nx] * (1 - fu) + m_F[q + m_nx + 1] * fu) * fv;
}

// ---------------------------------------------------------------------------------------------- mesh

indexed_triangle_set NonPlanarField::flatten(const indexed_triangle_set &its, double max_edge, double tol) const
{
    std::vector<Vec3d> pos;
    pos.reserve(its.vertices.size());
    for (const stl_vertex &v : its.vertices) pos.emplace_back(v.cast<double>());
    std::vector<std::array<int, 3>> tri;
    tri.reserve(its.indices.size());
    for (const stl_triangle_vertex_indices &t : its.indices) tri.push_back({ t[0], t[1], t[2] });

    const double zcut = m_z0 - 0.5, L2 = max_edge * max_edge;
    auto fz = [&](int i) { return this->to_flat(pos[i].x(), pos[i].y(), pos[i].z()); };
    auto bends = [&](const Vec3d &a, const Vec3d &b) {
        const Vec3d m = 0.5 * (a + b);
        return std::abs(this->to_flat(m.x(), m.y(), m.z()) - 0.5 * (this->to_flat(a.x(), a.y(), a.z()) + this->to_flat(b.x(), b.y(), b.z()))) > tol;
    };
    auto need = [&](int a, int b) {
        if (std::max(pos[a].z(), pos[b].z()) < zcut) return false;
        const double l2 = (pos[a] - pos[b]).squaredNorm();
        if (l2 < 0.04) return false;
        if (l2 > L2) return true;
        return bends(pos[a], pos[b]);
    };

    // Split edges until every piece is straight enough after bending. Edges are split at shared midpoints,
    // so neighbouring triangles always split the same way and the mesh stays watertight.
    for (int pass = 0; pass < 40; ++pass) {
        std::unordered_map<uint64_t, int> mid;
        auto midOf = [&](int a, int b) {
            const uint64_t k = a < b ? (uint64_t(a) << 32) | uint32_t(b) : (uint64_t(b) << 32) | uint32_t(a);
            auto it = mid.find(k);
            if (it != mid.end()) return it->second;
            const int m = int(pos.size());
            pos.emplace_back(0.5 * (pos[a] + pos[b]));
            mid.emplace(k, m);
            return m;
        };
        std::vector<std::array<int, 3>> out;
        out.reserve(tri.size() + tri.size() / 4);
        size_t split = 0;
        for (const auto &t0 : tri) {
            std::array<int, 3> v = t0;
            bool e[3] = { need(v[0], v[1]), need(v[1], v[2]), need(v[2], v[0]) };
            int  n    = int(e[0]) + int(e[1]) + int(e[2]);
            if (n == 0 && std::max({ pos[v[0]].z(), pos[v[1]].z(), pos[v[2]].z() }) >= zcut) {
                const Vec3d c = (pos[v[0]] + pos[v[1]] + pos[v[2]]) / 3.;
                if (std::abs(this->to_flat(c.x(), c.y(), c.z()) - (fz(v[0]) + fz(v[1]) + fz(v[2])) / 3.) > tol) {
                    double l[3];
                    for (int i = 0; i < 3; ++i) l[i] = (pos[v[i]] - pos[v[(i + 1) % 3]]).squaredNorm();
                    const int i = int(std::max_element(l, l + 3) - l);
                    if (l[i] > 0.04) { e[i] = true; n = 1; }
                }
            }
            if (n == 0) { out.push_back(v); continue; }
            ++split;
            if (n == 1) {
                const int r = e[0] ? 0 : e[1] ? 1 : 2;
                v = { v[r], v[(r + 1) % 3], v[(r + 2) % 3] };
                const int m = midOf(v[0], v[1]);
                out.push_back({ v[0], m, v[2] });
                out.push_back({ m, v[1], v[2] });
            } else if (n == 2) {
                const int u = !e[0] ? 0 : !e[1] ? 1 : 2, r = (u + 1) % 3;   // rotate so the unsplit edge is v2-v0
                v = { v[r], v[(r + 1) % 3], v[(r + 2) % 3] };
                const int m01 = midOf(v[0], v[1]), m12 = midOf(v[1], v[2]);
                out.push_back({ m01, v[1], m12 });
                out.push_back({ v[0], m01, m12 });
                out.push_back({ v[0], m12, v[2] });
            } else {
                const int m01 = midOf(v[0], v[1]), m12 = midOf(v[1], v[2]), m20 = midOf(v[2], v[0]);
                out.push_back({ v[0], m01, m20 });
                out.push_back({ m01, v[1], m12 });
                out.push_back({ m20, m12, v[2] });
                out.push_back({ m01, m12, m20 });
            }
        }
        tri.swap(out);
        if (tri.size() > 8000000)
            break;  // give up adding detail; the result is still valid, only less smooth
        if (split == 0)
            break;
    }

    indexed_triangle_set res;
    res.vertices.reserve(pos.size());
    for (const Vec3d &v : pos)
        res.vertices.emplace_back(float(v.x()), float(v.y()), float(this->to_flat(v.x(), v.y(), v.z())));
    res.indices.reserve(tri.size());
    for (const auto &t : tri) res.indices.emplace_back(t[0], t[1], t[2]);
    res.properties.resize(res.indices.size());
    return res;
}

indexed_triangle_set nonplanar_transformed(const indexed_triangle_set &its, const Transform3d &trafo)
{
    indexed_triangle_set out;
    out.vertices.reserve(its.vertices.size());
    for (const stl_vertex &v : its.vertices)
        out.vertices.emplace_back((trafo * v.cast<double>()).cast<float>());
    out.indices = its.indices;
    if (trafo.linear().determinant() < 0.)
        for (stl_triangle_vertex_indices &t : out.indices) std::swap(t[1], t[2]);
    out.properties.resize(out.indices.size());
    return out;
}

// ---------------------------------------------------------------------------------------------- G-code

NonPlanarGCodeFilter::NonPlanarGCodeFilter(std::vector<Entry> entries, double seg_len, double tol)
    : m_entries(std::move(entries)), m_seg(seg_len), m_tol(tol)
{
    m_zmin = std::numeric_limits<double>::infinity();
    for (const Entry &e : m_entries) m_zmin = std::min(m_zmin, e.field->z0() + e.oz);
}

const NonPlanarGCodeFilter::Entry *NonPlanarGCodeFilter::pick(double x, double y) const
{
    const Entry *best = nullptr;
    double       bd   = std::numeric_limits<double>::infinity();
    for (const Entry &e : m_entries) {
        const NonPlanarField &f  = *e.field;
        const double          cx = 0.5 * (f.bx0() + f.bx1()) + e.ox, cy = 0.5 * (f.by0() + f.by1()) + e.oy;
        const double dx = std::max(0., std::abs(x - cx) - 0.5 * (f.bx1() - f.bx0()));
        const double dy = std::max(0., std::abs(y - cy) - 0.5 * (f.by1() - f.by0()));
        const double d  = dx * dx + dy * dy;
        if (d < bd) { bd = d; best = &e; }
    }
    return best;
}

double NonPlanarGCodeFilter::real_z(double x, double y, double z, double *ratio) const
{
    const Entry *e = this->pick(x, y);
    if (e == nullptr) { if (ratio) *ratio = 1.; return z; }
    const double fx = x - e->ox, fy = y - e->oy, fz = z - e->oz;
    if (ratio) *ratio = e->field->ratio(fx, fy, fz);
    return e->field->to_real(fx, fy, fz) + e->oz;
}

static void append_num(std::string &out, char axis, double v, int decimals)
{
    char buf[48];
    int  n = std::snprintf(buf, sizeof(buf), "%.*f", decimals, v);
    if (decimals > 0) {                     // trim trailing zeros
        while (n > 1 && buf[n - 1] == '0') --n;
        if (n > 1 && buf[n - 1] == '.') --n;
    }
    if (n == 2 && buf[0] == '-' && buf[1] == '0') { buf[0] = '0'; n = 1; }
    out += ' ';
    out += axis;
    out.append(buf, size_t(n));
}

void NonPlanarGCodeFilter::emit(std::string &out, const char *g, double x, double y, double z, double de, double F, const std::string &comment)
{
    out += g;
    append_num(out, 'X', x, 3);
    append_num(out, 'Y', y, 3);
    append_num(out, 'Z', z, 3);
    if (de != 0.) {
        const bool rel = !(m_abs_xyz && m_abs_e);
        if (rel) append_num(out, 'E', de, 5);
        else { m_e_out += de; append_num(out, 'E', m_e_out, 5); }
    }
    if (F != m_f_out) { append_num(out, 'F', F, 0); m_f_out = F; }
    if (!comment.empty()) { out += " ;"; out += comment; }
    out += '\n';
}

void NonPlanarGCodeFilter::bend_move(const char *g, const std::vector<std::array<double, 3>> &pts, double de,
                                     const std::string &comment, std::string &out)
{
    double total = 0;
    for (size_t k = 1; k < pts.size(); ++k) total += std::hypot(pts[k][0] - pts[k - 1][0], pts[k][1] - pts[k - 1][1]);
    bool first = true;
    for (size_t k = 1; k < pts.size(); ++k) {
        const auto  &A = pts[k - 1], &B = pts[k];
        const double L = std::hypot(B[0] - A[0], B[1] - A[1]);
        auto P = [&](double t) { return std::array<double, 3>{ A[0] + (B[0] - A[0]) * t, A[1] + (B[1] - A[1]) * t, A[2] + (B[2] - A[2]) * t }; };
        // adaptive split: halve until each straight piece stays within tolerance of the bent layer
        std::vector<std::pair<double, double>> todo { { 0., 1. } }, done;
        while (!todo.empty()) {
            const auto [a, b] = todo.back();
            todo.pop_back();
            const auto pa = P(a), pb = P(b), pm = P(0.5 * (a + b));
            const double za = this->real_z(pa[0], pa[1], pa[2], nullptr), zb = this->real_z(pb[0], pb[1], pb[2], nullptr);
            const double zm = this->real_z(pm[0], pm[1], pm[2], nullptr);
            const double len = L * (b - a);
            if ((std::abs(zm - 0.5 * (za + zb)) > m_tol || len > m_seg * 8) && len > m_seg) {
                todo.emplace_back(0.5 * (a + b), b);
                todo.emplace_back(a, 0.5 * (a + b));
            } else
                done.emplace_back(a, b);
        }
        for (const auto &[a, b] : done) {
            const auto   q = P(b), m = P(0.5 * (a + b));
            double       ratio = 1.;
            const double rz    = this->real_z(q[0], q[1], q[2], nullptr);
            this->real_z(m[0], m[1], m[2], &ratio);
            const double piece = L * (b - a);
            double d = total > 0 ? de * piece / total : de * (b - a) / double(pts.size() - 1);
            if (d > 0) d *= ratio;      // thinner layer -> less plastic
            this->emit(out, g, q[0], q[1], rz, d, m_f_in, first ? comment : std::string());
            first = false;
        }
    }
    ++m_bent_moves;
}

void NonPlanarGCodeFilter::process_line(const std::string &line_in, std::string &out)
{
    std::string line = line_in;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const size_t ci      = line.find(';');
    std::string  code    = ci == std::string::npos ? line : line.substr(0, ci);
    std::string  comment = ci == std::string::npos ? std::string() : line.substr(ci + 1);
    // split words
    std::vector<std::string> w;
    {
        size_t i = 0;
        while (i < code.size()) {
            while (i < code.size() && std::isspace((unsigned char)code[i])) ++i;
            size_t j = i;
            while (j < code.size() && !std::isspace((unsigned char)code[j])) ++j;
            if (j > i) w.emplace_back(code.substr(i, j - i));
            i = j;
        }
    }
    if (w.empty()) { out += line_in; out += '\n'; return; }
    std::string g = w[0];
    for (char &c : g) c = char(std::toupper((unsigned char)c));
    if (g == "G90") m_abs_xyz = true;
    else if (g == "G91") m_abs_xyz = false;
    else if (g == "M82") m_abs_e = true;
    else if (g == "M83") m_abs_e = false;
    if (g == "G92") {
        for (size_t k = 1; k < w.size(); ++k) {
            const char   a = char(std::toupper((unsigned char)w[k][0]));
            const double v = std::atof(w[k].c_str() + 1);
            if (a == 'E') { m_e_in = v; m_e_out = v; }
            else if (a == 'X') m_x = v; else if (a == 'Y') m_y = v; else if (a == 'Z') m_z = v;
        }
        out += line_in; out += '\n';
        return;
    }
    if (g != "G0" && g != "G1" && g != "G2" && g != "G3") { out += line_in; out += '\n'; return; }

    bool   has[26] = { false };
    double val[26] = { 0 };
    for (size_t k = 1; k < w.size(); ++k) {
        const char a = char(std::toupper((unsigned char)w[k][0]));
        if (a >= 'A' && a <= 'Z') { has[a - 'A'] = true; val[a - 'A'] = std::atof(w[k].c_str() + 1); }
    }
    auto H = [&](char a) { return has[a - 'A']; };
    auto V = [&](char a) { return val[a - 'A']; };
    const bool rel_e = !(m_abs_xyz && m_abs_e);
    if (H('F')) m_f_in = V('F');
    double de = 0;
    if (H('E')) { if (rel_e) de = V('E'); else { de = V('E') - m_e_in; m_e_in = V('E'); } }
    const double tx = H('X') ? (m_abs_xyz ? V('X') : m_x + V('X')) : m_x;
    const double ty = H('Y') ? (m_abs_xyz ? V('Y') : m_y + V('Y')) : m_y;
    const double tz = H('Z') ? (m_abs_xyz ? V('Z') : m_z + V('Z')) : m_z;
    const bool   arc = g == "G2" || g == "G3";

    if (!m_abs_xyz || std::max(m_z, tz) <= m_zmin + 1e-9) {
        // below the bent region (or relative moves from custom G-code): copy, fixing E and F if needed
        std::vector<std::string> parts = w;
        bool changed = false;
        if (!rel_e && H('E')) {
            m_e_out += de;
            if (std::abs(m_e_out - m_e_in) > 1e-9) {
                for (std::string &p : parts)
                    if (std::toupper((unsigned char)p[0]) == 'E') { std::string s; append_num(s, 'E', m_e_out, 5); p = s.substr(1); }
                changed = true;
            }
        }
        if (!H('F') && m_f_out != m_f_in && m_f_out != -1) { std::string s; append_num(s, 'F', m_f_in, 0); parts.push_back(s.substr(1)); changed = true; }
        m_f_out = m_f_in;
        if (changed) {
            for (size_t k = 0; k < parts.size(); ++k) { if (k) out += ' '; out += parts[k]; }
            if (!comment.empty()) { out += " ;"; out += comment; }
            out += '\n';
        } else { out += line_in; out += '\n'; }
        m_x = tx; m_y = ty; m_z = tz;
        return;
    }

    std::vector<std::array<double, 3>> pts;
    if (arc && (H('I') || H('J'))) {
        const double cx = m_x + V('I'), cy = m_y + V('J'), r = std::hypot(m_x - cx, m_y - cy);
        const double a0 = std::atan2(m_y - cy, m_x - cx), a1 = std::atan2(ty - cy, tx - cx);
        double da = a1 - a0;
        if (g == "G2") { if (da >= -1e-9) da -= 2 * M_PI; }
        else if (da <= 1e-9) da += 2 * M_PI;
        const int n = std::max(2, int(std::ceil(std::abs(da) * r / m_seg)));
        pts.push_back({ m_x, m_y, m_z });
        for (int k = 1; k <= n; ++k) {
            const double a = a0 + da * k / n;
            if (k == n) pts.push_back({ tx, ty, tz });
            else        pts.push_back({ cx + r * std::cos(a), cy + r * std::sin(a), m_z + (tz - m_z) * k / n });
        }
    } else {
        pts.push_back({ m_x, m_y, m_z });
        pts.push_back({ tx, ty, tz });
    }
    this->bend_move(arc ? "G1" : (g == "G0" ? "G0" : "G1"), pts, de, comment, out);
    m_x = tx; m_y = ty; m_z = tz;
}

std::string NonPlanarGCodeFilter::process(const char *chunk)
{
    std::string out;
    if (chunk == nullptr) return out;
    m_pending += chunk;
    size_t start = 0;
    for (;;) {
        const size_t end = m_pending.find('\n', start);
        if (end == std::string::npos) break;
        this->process_line(m_pending.substr(start, end - start), out);
        start = end + 1;
    }
    m_pending.erase(0, start);
    return out;
}

std::string NonPlanarGCodeFilter::flush()
{
    std::string out;
    if (!m_pending.empty()) {
        std::string last;
        last.swap(m_pending);
        this->process_line(last, out);
        if (!out.empty() && out.back() == '\n') out.pop_back();
    }
    return out;
}

} // namespace Slic3r
