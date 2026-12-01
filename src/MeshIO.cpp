// This file is part of fTetWild, a software for generating tetrahedral meshes.
//
// Copyright (C) 2019 Teseo Schneider <teseo.schneider@nyu.edu>
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
//

#include "MeshIO.hpp"

#include <floattetwild/MshSaver.h>
#include <floattetwild/Logger.hpp>

#include <igl/Timer.h>
#include <igl/boundary_facets.h>
#include <igl/remove_unreferenced.h>
#include <igl/write_triangle_mesh.h>

#include <geogram/mesh/mesh_io.h>
#include <geogram/mesh/mesh_reorder.h>
#include <geogram/mesh/mesh_repair.h>

#include <fstream>
#include <limits>
#include <map>
#include <numeric>

namespace floatTetWild {
namespace {

template <typename T>
bool store_face_attribute(GEO::Mesh& input, const char* name, const std::vector<T>& values)
{
    if (values.size() != input.facets.nb())
        return false;
    GEO::Attribute<T> attribute(input.facets.attributes(), name);
    for (int i = 0; i < (int)input.facets.nb(); ++i)
        attribute[i] = values[i];
    return true;
}

template <typename T>
void restore_face_attribute(GEO::Mesh& input, const char* name, std::vector<T>& values)
{
    values.clear();
    values.resize(input.facets.nb());
    GEO::Attribute<T> attribute(input.facets.attributes(), name);
    for (int i = 0; i < (int)input.facets.nb(); ++i)
        values[i] = attribute[i];
}

void extract_input_mesh(const GEO::Mesh& input,
                        std::vector<Vector3>& points,
                        std::vector<Vector3i>& faces)
{
    points.resize(input.vertices.nb());
    for (size_t i = 0; i < points.size(); i++)
        points[i] << input.vertices.point(i)[0], input.vertices.point(i)[1],
          input.vertices.point(i)[2];

    faces.resize(input.facets.nb());
    for (size_t i = 0; i < faces.size(); i++)
        faces[i] << input.facets.vertex(i, 0), input.facets.vertex(i, 1), input.facets.vertex(i, 2);
}

void prepare_input_mesh(GEO::Mesh& input,
                        std::vector<Vector3>& points,
                        std::vector<Vector3i>& faces,
                        std::vector<int>& flags,
                        std::vector<double>* epsr_flags,
                        bool triangulate)
{
    const bool has_flags = store_face_attribute(input, "bbflags", flags);
    const bool has_epsr = epsr_flags && store_face_attribute(input, "eflags", *epsr_flags);

    if (triangulate && !input.facets.are_simplices()) {
        mesh_repair(input,
                    GEO::MeshRepairMode(GEO::MESH_REPAIR_TRIANGULATE | GEO::MESH_REPAIR_QUIET));
    }

    GEO::mesh_reorder(input, GEO::MESH_ORDER_MORTON);
    if (has_flags)
        restore_face_attribute(input, "bbflags", flags);
    if (has_epsr)
        restore_face_attribute(input, "eflags", *epsr_flags);
    extract_input_mesh(input, points, faces);
}

bool load_input_file(const std::string& path,
                     std::vector<Vector3>& points,
                     std::vector<Vector3i>& faces,
                     GEO::Mesh& input,
                     std::vector<int>& flags,
                     std::vector<double>* epsr_flags)
{
    logger().debug("Loading mesh at {}...", path);
    input.clear(false, false);
    if (!GEO::mesh_load(path, input))
        return false;
    prepare_input_mesh(input, points, faces, flags, epsr_flags, true);
    return true;
}

void load_input_data(std::vector<Vector3>& points,
                     std::vector<Vector3i>& faces,
                     GEO::Mesh& input,
                     std::vector<int>& flags,
                     std::vector<double>* epsr_flags)
{
    logger().debug("Loading mesh from data...");
    input.clear(false, false);
    input.vertices.create_vertices((int)points.size());
    for (int i = 0; i < (int)input.vertices.nb(); ++i) {
        GEO::vec3& p = input.vertices.point(i);
        p[0] = points[i](0);
        p[1] = points[i](1);
        p[2] = points[i](2);
    }
    input.facets.create_triangles((int)faces.size());
    for (int c = 0; c < (int)input.facets.nb(); ++c)
        for (int lv = 0; lv < 3; ++lv)
            input.facets.set_vertex(c, lv, faces[c](lv));

    prepare_input_mesh(input, points, faces, flags, epsr_flags, false);
}

template <typename Element>
bool is_filtered(const Element& element, bool only_interior)
{
    return only_interior ? element.is_outside : element.is_removed;
}

void extract_volume_mesh(const Mesh& mesh, bool only_interior, MatrixXs& V, Eigen::MatrixXi& T)
{
    const auto& points = mesh.tet_vertices;
    const auto& tets   = mesh.tets;

    V.resize(points.size(), 3);
    T.resize(tets.size(), 4);

    size_t           index = 0;
    std::vector<int> old_2_new(points.size(), -1);
    for (size_t i = 0; i < points.size(); ++i) {
        if (is_filtered(points[i], only_interior)) {
            continue;
        }
        old_2_new[i] = index;
        V.row(index) = points[i].pos.transpose();
        ++index;
    }

    V.conservativeResize(index, 3);

    index = 0;
    for (size_t i = 0; i < tets.size(); ++i) {
        if (is_filtered(tets[i], only_interior))
            continue;
        for (int j = 0; j < 4; j++) {
            T(index, j) = old_2_new[tets[i][j]];
        }
        ++index;
    }
    T.conservativeResize(index, 4);
}

void extract_surface_mesh(const Mesh&                               mesh,
                          bool                                      only_interior,
                          Eigen::Matrix<Scalar, Eigen::Dynamic, 3>& VS,
                          Eigen::Matrix<int, Eigen::Dynamic, 3>&    FS)
{
    MatrixXs        VT;
    Eigen::MatrixXi TT;
    extract_volume_mesh(mesh, only_interior, VT, TT);

    Eigen::VectorXi I;
    igl::boundary_facets(TT, FS);
    igl::remove_unreferenced(VT, FS, VS, FS, I);
}

void write_mesh_aux(const std::string&              path,
                    const Mesh&                     mesh,
                    const std::vector<int>&         t_ids,
                    const std::vector<Scalar>&      color,
                    const bool                      binary,
                    const bool                      separate_components,
                    const bool                      only_interior)
{
    std::string output_format = path.substr(path.size() - 4, 4);

    std::map<int, int> old_2_new;
    int cnt_v = 0;
    for (int i = 0; i < mesh.tet_vertices.size(); i++) {
        if (!is_filtered(mesh.tet_vertices[i], only_interior))
            old_2_new[i] = cnt_v++;
    }
    int cnt_t = 0;
    for (const int i : t_ids) {
        if (!is_filtered(mesh.tets[i], only_interior))
            cnt_t++;
    }

    if (output_format == "mesh") {
        if (binary)
            logger().warn("Only non binary mesh supported, ignoring");

        std::ofstream f(path);
        f.precision(std::numeric_limits<Scalar>::digits10 + 1);

        f << "MeshVersionFormatted 1" << std::endl;
        f << "Dimension 3" << std::endl;

        f << "Vertices" << std::endl << cnt_v << std::endl;

        for (size_t i = 0; i < mesh.tet_vertices.size(); i++) {
            if (is_filtered(mesh.tet_vertices[i], only_interior))
                continue;
            f << mesh.tet_vertices[i][0] << " " << mesh.tet_vertices[i][1] << " "
              << mesh.tet_vertices[i][2] << " " << 0 << '\n';
        }

        f << "Triangles" << std::endl << 0 << std::endl;
        f << "Tetrahedra" << std::endl << cnt_t << std::endl;
        const std::array<int, 4> new_indices = {{0, 1, 3, 2}};

        for (const int i : t_ids) {
            if (is_filtered(mesh.tets[i], only_interior))
                continue;
            for (int j = 0; j < 4; j++) {
                f << old_2_new[mesh.tets[i][new_indices[j]]] + 1 << " ";
            }
            f << 0 << '\n';
        }

        f << "End";
        f.close();
    }
    else {
        assert(color.empty() || color.size() == mesh.tet_vertices.size() ||
               color.size() == mesh.tets.size());

        PyMesh::MshSaver mesh_saver(path, binary);

        PyMesh::VectorF V_flat(cnt_v * 3);
        PyMesh::VectorI T_flat(cnt_t * 4);
        PyMesh::VectorI C_flat;

        if(separate_components)
            C_flat.resize(cnt_t);

        size_t index = 0;
        for (size_t i = 0; i < mesh.tet_vertices.size(); ++i) {
            if (is_filtered(mesh.tet_vertices[i], only_interior))
                continue;
            for (int j = 0; j < 3; j++)
                V_flat[index * 3 + j] = mesh.tet_vertices[i][j];
            index++;
        }

        index = 0;
        for (const int i : t_ids) {
            if (is_filtered(mesh.tets[i], only_interior))
                continue;
            T_flat[index * 4 + 0] = old_2_new[mesh.tets[i][0]];
            T_flat[index * 4 + 1] = old_2_new[mesh.tets[i][1]];
            T_flat[index * 4 + 2] = old_2_new[mesh.tets[i][3]];
            T_flat[index * 4 + 3] = old_2_new[mesh.tets[i][2]];

            if (separate_components)
                C_flat[index] = mesh.tets[i].scalar;

            index++;
        }

        mesh_saver.save_mesh(V_flat, T_flat, C_flat, 3, mesh_saver.TET);

        if (color.size() == mesh.tets.size()) {
            PyMesh::VectorF color_flat(cnt_t);
            index = 0;
            for (const int i : t_ids) {
                if (is_filtered(mesh.tets[i], only_interior))
                    continue;
                color_flat[index++] = color[i];
            }
            mesh_saver.save_elem_scalar_field("color", color_flat);
        }
        else if (color.size() == mesh.tet_vertices.size()) {
            PyMesh::VectorF color_flat(cnt_v);
            index = 0;
            for (int i = 0; i < mesh.tet_vertices.size(); i++) {
                if (is_filtered(mesh.tet_vertices[i], only_interior))
                    continue;
                color_flat[index++] = color[i];
            }
            mesh_saver.save_scalar_field("color", color_flat);
        }
    }
}
}  // namespace

bool MeshIO::load_mesh(const std::string&     path,
                       std::vector<Vector3>&  points,
                       std::vector<Vector3i>& faces,
                       GEO::Mesh&             input,
                       std::vector<int>&      flags)
{
    return load_input_file(path, points, faces, input, flags, nullptr);
}

bool MeshIO::load_mesh(const std::string&     path,
                           std::vector<Vector3>&  points,
                           std::vector<Vector3i>& faces,
                           GEO::Mesh&             input,
                           std::vector<int>&      flags,
                           std::vector<double>& epsr_flags)
{
    return load_input_file(path, points, faces, input, flags, &epsr_flags);
}

void MeshIO::load_mesh(std::vector<Vector3>&  points,
                       std::vector<Vector3i>& faces,
                       GEO::Mesh&             input,
                       std::vector<int>&      flags)
{
    load_input_data(points, faces, input, flags, nullptr);
}

void MeshIO::load_mesh(std::vector<Vector3>&  points,
                       std::vector<Vector3i>& faces,
                       GEO::Mesh&             input,
                       std::vector<int>&      flags,
                       std::vector<double>& epsr_flags) {
    load_input_data(points, faces, input, flags, &epsr_flags);
}

void MeshIO::write_mesh(const std::string&      path,
                        const Mesh&             mesh,
                        const std::vector<int>& t_ids,
                        const bool              only_interior,
                        const bool              binary,
                        const bool              separate_components)
{
    logger().info("Writing mesh to {}...", path);
    igl::Timer timer;
    timer.start();

    write_mesh_aux(path, mesh, t_ids, std::vector<Scalar>(), binary, separate_components, only_interior);

    timer.stop();
    logger().info(" took {}s", timer.getElapsedTime());
}

void MeshIO::write_mesh(const std::string&         path,
                        const Mesh&                mesh,
                        const bool                 only_interior,
                        const std::vector<Scalar>& color,
                        const bool                 binary,
                        const bool                 separate_components)
{
    logger().info("Writing mesh to {}...", path);
    igl::Timer timer;
    timer.start();

    std::vector<int> t_ids(mesh.tets.size());
    std::iota(std::begin(t_ids), std::end(t_ids), 0);  // Fill with 0, 1, ..., n.

    write_mesh_aux(path, mesh, t_ids, color, binary, separate_components, only_interior);

    timer.stop();
    logger().info(" took {}s", timer.getElapsedTime());
}

void MeshIO::write_surface_mesh(const std::string& path, const Mesh& mesh, const bool only_interior)
{
    logger().debug("Extracting and writing surface to {}...", path);
    igl::Timer timer;
    timer.start();

    Eigen::Matrix<Scalar, Eigen::Dynamic, 3> V_sf;
    Eigen::Matrix<int, Eigen::Dynamic, 3>    F_sf;
    extract_surface_mesh(mesh, only_interior, V_sf, F_sf);

    igl::write_triangle_mesh(path, V_sf, F_sf);

    timer.stop();
    logger().info(" took {}s", timer.getElapsedTime());
}

void MeshIO::extract_volume_mesh(const Mesh&      mesh,
                                 MatrixXs&        V,
                                 Eigen::MatrixXi& T,
                                 bool             only_interior)
{
    floatTetWild::extract_volume_mesh(mesh, only_interior, V, T);
}
}  // namespace floatTetWild
