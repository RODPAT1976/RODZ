// RODZ: non-planar top surfaces.
//
// How it works: before slicing, each column of the object above z0 is stretched ("flattened") so the
// curved top becomes flat. The flattened model is sliced with the normal planar pipeline, and every
// G-code point is then mapped back to real space, so the top layers follow the real curved surface and
// the nozzle rides up and down with it. The printed geometry is unchanged; only the layers bend.
// The bend is limited by a maximum slope and a maximum height change to keep the print head clear.
#ifndef slic3r_NonPlanar_hpp_
#define slic3r_NonPlanar_hpp_

#include "libslic3r.h"
#include "Point.hpp"
#include <admesh/stl.h>

#include <memory>
#include <string>
#include <vector>

namespace Slic3r {

struct NonPlanarParams
{
    double max_angle_deg { 15. };   // steepest slope a bent layer may have
    double max_height    { 2. };    // most a single layer may rise and fall (nozzle clearance)
    double blend_depth   { 6. };    // how far below the bent region the bending fades out
    double resolution    { 0.5 };   // height map grid, mm
    double smoothing     { 1.0 };   // gaussian smoothing of the layer field, mm
    double min_z0        { 1.0 };   // never bend below this height
};

class NonPlanarField
{
public:
    // Meshes must already be in the coordinates the object is sliced in (mm).
    // Returns nullptr when there is nothing worth bending (flat top). Warnings are appended to *warning.
    static std::shared_ptr<NonPlanarField> build(const std::vector<indexed_triangle_set> &meshes,
                                                 const NonPlanarParams &params, std::string *warning = nullptr);

    double at(double x, double y) const;                          // height the top layer is bent to
    double to_flat(double x, double y, double z) const { return z <= m_z0 ? z : m_z0 + (z - m_z0) * m_D / (this->at(x, y) - m_z0); }
    double to_real(double x, double y, double z) const { return z <= m_z0 ? z : m_z0 + (z - m_z0) * (this->at(x, y) - m_z0) / m_D; }
    double ratio(double x, double y, double z) const   { return z <= m_z0 ? 1. : (this->at(x, y) - m_z0) / m_D; }

    // Adds detail where the layers bend, then moves every vertex into flat space.
    indexed_triangle_set flatten(const indexed_triangle_set &its, double max_edge = 8., double tol = 0.01) const;

    double z0() const { return m_z0; }
    double top() const { return m_H; }
    double curve() const { return m_curve; }          // how much the top layer rises and falls, mm
    double min_ratio() const { return (m_H - m_depth - m_z0) / m_D; }
    // footprint of the model in x/y
    double bx0() const { return m_bx0; } double by0() const { return m_by0; }
    double bx1() const { return m_bx1; } double by1() const { return m_by1; }

private:
    double m_x0 { 0 }, m_y0 { 0 }, m_res { 0.5 };
    int    m_nx { 0 }, m_ny { 0 };
    std::vector<float> m_F;
    double m_H { 0 }, m_z0 { 0 }, m_D { 1 }, m_depth { 0 }, m_curve { 0 };
    double m_bx0 { 0 }, m_by0 { 0 }, m_bx1 { 0 }, m_by1 { 0 };
};

// Copy of a mesh with a transformation applied (triangles flipped back if the transformation mirrors).
indexed_triangle_set nonplanar_transformed(const indexed_triangle_set &its, const Transform3d &trafo);

// Rewrites flat G-code into bent G-code, line by line, as it is generated.
class NonPlanarGCodeFilter
{
public:
    struct Entry {
        std::shared_ptr<const NonPlanarField> field;
        double ox { 0 }, oy { 0 }, oz { 0 };          // G-code xyz = field xyz + (ox, oy, oz)
    };
    explicit NonPlanarGCodeFilter(std::vector<Entry> entries, double seg_len = 0.4, double tol = 0.004);

    // Process a chunk of G-code. Complete lines are returned; an unfinished last line is held back.
    std::string process(const char *chunk);
    // Return whatever is still held back.
    std::string flush();

    size_t bent_moves() const { return m_bent_moves; }

private:
    void   process_line(const std::string &line, std::string &out);
    void   bend_move(const char *g, const std::vector<std::array<double, 3>> &pts, double de, const std::string &comment, std::string &out);
    const Entry *pick(double x, double y) const;
    double real_z(double x, double y, double z, double *ratio) const;
    void   emit(std::string &out, const char *g, double x, double y, double z, double de, double F, const std::string &comment);

    std::vector<Entry> m_entries;
    double m_seg, m_tol, m_zmin;
    std::string m_pending;
    bool   m_abs_xyz { true }, m_abs_e { true };
    double m_x { 0 }, m_y { 0 }, m_z { 0 }, m_e_in { 0 }, m_e_out { 0 }, m_f_in { 3000 }, m_f_out { -1 };
    size_t m_bent_moves { 0 };
};

} // namespace Slic3r

#endif
