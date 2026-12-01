#include <floattetwild/MeshImprovement.h>
#include <floattetwild/MeshIO.hpp>
#include <floattetwild/FloatTetDelaunay.h>
#include <floattetwild/FloatTetwild.h>
#include <floattetwild/fTetWildRun.h>
#include <floattetwild/Exception.h>
#include <floattetwild/LocalOperations.h>
#include <floattetwild/MshLoader.h>
#include <floattetwild/MshSaver.h>
#include <floattetwild/Simplification.h>
#include <floattetwild/TriangleInsertion.h>
#include <floattetwild/VertexSmoothing.h>
#include <catch2/catch_all.hpp>
#include <geogram/basic/geofile.h>
#include <geogram/basic/process.h>
#include <geogram/mesh/mesh_io.h>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <thread>
#ifdef FLOAT_TETWILD_USE_TBB
#include <tbb/task_scheduler_init.h>
#endif

using namespace floatTetWild;

TEST_CASE("rational arithmetic preserves exact double inputs and truncates output", "[rational]") {
    using triwild::Rational;
    const Rational tenth = Rational(1) / Rational(10);
    const double rounded_tenth = 0.1;
    REQUIRE(Rational(rounded_tenth) > tenth);
    REQUIRE(tenth.to_double() == std::nextafter(rounded_tenth, 0.0));
    REQUIRE((-tenth).to_double() == -std::nextafter(rounded_tenth, 0.0));
    REQUIRE((Rational(1) / Rational(3) * Rational(3)) == Rational(1));
    REQUIRE((Rational(1e100) + Rational(1) - Rational(1e100)) == Rational(1));
    const double denorm = std::numeric_limits<double>::denorm_min();
    REQUIRE(Rational(denorm).to_double() == denorm);
    REQUIRE((Rational(denorm) / Rational(2)).to_double() == 0.0);
    const Rational near_overflow = Rational(std::numeric_limits<double>::max()) +
                                   Rational(std::ldexp(1.0, std::numeric_limits<double>::max_exponent -
                                                            std::numeric_limits<double>::digits - 1));
    REQUIRE(near_overflow.to_double() == std::numeric_limits<double>::max());
    REQUIRE((-near_overflow).to_double() == -std::numeric_limits<double>::max());
    REQUIRE(std::isinf((Rational(std::numeric_limits<double>::max()) * Rational(2)).to_double()));
    REQUIRE_THROWS_AS(Rational(std::numeric_limits<double>::infinity()), std::invalid_argument);
}

TEST_CASE("AMIPS handles a thin nondegenerate tetrahedron", "[rational]") {
    GEO::initialize();
    const double height = 1e-14;
    const std::array<Scalar, 12> vertices = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, height};
    REQUIRE(AMIPS_energy_aux(vertices) > 1e8);
    const double expected = std::cbrt(27.0 / 16.0) * (2 + height * height) /
                            std::pow(height, 2.0 / 3.0);
    REQUIRE(AMIPS_energy(vertices) == Catch::Approx(expected).epsilon(1e-12));
}


TEST_CASE("mesh loader reads reordered binary records and field names", "[mesh]") {
    const bool binary = GENERATE(false, true);
    const bool long_name = GENERATE(false, true);
    const int count = GENERATE(9, 10, 13, 32);
    const std::string path = std::string(TEST_OUTPUT_DIR) + "/loader-reordered.msh";
    const std::string name = long_name ? std::string(150, 'a') : "node field";
    {
        std::ofstream out(path, std::ios::binary);
        REQUIRE(out.is_open());
        auto integer = [&](int value) {
            if (binary)
                out.write(reinterpret_cast<const char*>(&value), sizeof(value));
            else
                out << value << ' ';
        };
        auto real = [&](double value) {
            if (binary)
                out.write(reinterpret_cast<const char*>(&value), sizeof(value));
            else
                out << value << ' ';
        };
        auto line = [&] { if (!binary) out << '\n'; };

        out << "$MeshFormat\n2.2 " << (binary ? 1 : 0) << " 8\n";
        if (binary) {
            int one = 1;
            out.write(reinterpret_cast<const char*>(&one), sizeof(one));
        }
        out << "$EndMeshFormat\n$Nodes\n" << count << '\n';
        for (int id = count; id >= 1; --id) {
            integer(id);
            real(id);
            real(id + 0.25);
            real(id + 0.5);
            line();
        }
        out << "\n$EndNodes\n$Elements\n" << count << '\n';
        if (binary) {
            integer(4);
            integer(count);
            integer(0);
        }
        for (int id = count; id >= 1; --id) {
            integer(id);
            if (!binary) {
                integer(4);
                integer(0);
            }
            for (int node = 1; node <= 4; ++node)
                integer(node);
            line();
        }
        out << "\n$EndElements\n$NodeData\n1\n\"" << name << "\"\n1\n0\n3\n0\n2\n" << count << '\n';
        for (int id = count; id >= 1; --id) {
            integer(id);
            real(id * 2);
            real(id * 3);
            line();
        }
        out << "\n$EndNodeData\n$ElementData\n1\n\"element field\"\n1\n0\n3\n0\n1\n" << count << '\n';
        for (int id = count; id >= 1; --id) {
            integer(id);
            real(id * 4);
            line();
        }
        out << "\n$EndElementData\n";
        REQUIRE(out.good());
    }

    ::PyMesh::MshLoader loader(path);
    REQUIRE(loader.get_nodes().size() == count * 3);
    REQUIRE(loader.get_elements().size() == count * 4);
    REQUIRE(loader.is_node_field(name));
    REQUIRE(loader.is_element_field("element field"));
    for (int i = 0; i < count; ++i) {
        REQUIRE(loader.get_nodes()[i * 3] == i + 1);
        REQUIRE(loader.get_node_field(name)[i * 2] == (i + 1) * 2);
        REQUIRE(loader.get_node_field(name)[i * 2 + 1] == (i + 1) * 3);
        REQUIRE(loader.get_element_field("element field")[i] == (i + 1) * 4);
    }
    REQUIRE(std::remove(path.c_str()) == 0);
}

TEST_CASE("mesh loader rejects malformed records", "[mesh]") {
    const std::string path = std::string(TEST_OUTPUT_DIR) + "/loader-invalid.msh";
    {
        std::ofstream out(path, std::ios::binary);
        REQUIRE(out.is_open());
        out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
        SECTION("out-of-range node") {
            out << "$Nodes\n1\n2 0 0 0\n$EndNodes\n";
        }
        SECTION("node count exceeds representable IDs") {
            out << "$Nodes\n2147483648\n";
        }
        SECTION("duplicate node") {
            out << "$Nodes\n2\n1 0 0 0\n1 1 1 1\n$EndNodes\n";
        }
        SECTION("truncated node") {
            out << "$Nodes\n1\n1 0 0";
        }
        SECTION("element references a missing node") {
            out << "$Nodes\n1\n1 0 0 0\n$EndNodes\n"
                   "$Elements\n1\n1 4 0 1 1 1 2\n$EndElements\n";
        }
        SECTION("invalid field dimensions") {
            out << "$NodeData\n1\n\"values\"\n1\n0\n3\n0\n-1\n1\n";
        }
        SECTION("duplicate field entry") {
            out << "$NodeData\n1\n\"values\"\n1\n0\n3\n0\n1\n2\n1 3\n1 4\n$EndNodeData\n";
        }
        SECTION("zero-sized binary element block") {
            out.close();
            out.open(path, std::ios::binary | std::ios::trunc);
            int one = 1, type = 4, count = 0, tags = 0;
            out << "$MeshFormat\n2.2 1 8\n";
            out.write(reinterpret_cast<const char*>(&one), sizeof(one));
            out << "$EndMeshFormat\n$Elements\n1\n";
            out.write(reinterpret_cast<const char*>(&type), sizeof(type));
            out.write(reinterpret_cast<const char*>(&count), sizeof(count));
            out.write(reinterpret_cast<const char*>(&tags), sizeof(tags));
        }
        REQUIRE(out.good());
    }
    REQUIRE_THROWS_AS(::PyMesh::MshLoader(path), ::PyMesh::IOError);
    REQUIRE(std::remove(path.c_str()) == 0);
}

TEST_CASE("mesh loader initializes empty element metadata", "[mesh]") {
    const bool binary = GENERATE(false, true);
    const std::string path = std::string(TEST_OUTPUT_DIR) + "/loader-empty.msh";
    {
        std::ofstream out(path, std::ios::binary);
        REQUIRE(out.is_open());
        out << "$MeshFormat\n2.2 " << (binary ? 1 : 0) << " 8\n";
        if (binary) {
            int one = 1;
            out.write(reinterpret_cast<const char*>(&one), sizeof(one));
        }
        out << "$EndMeshFormat\n$Nodes\n0\n$EndNodes\n$Elements\n0\n$EndElements\n";
        REQUIRE(out.good());
    }
    ::PyMesh::MshLoader loader(path);
    REQUIRE(loader.get_nodes().size() == 0);
    REQUIRE(loader.get_elements().size() == 0);
    REQUIRE(loader.get_element_type() == 2);
    REQUIRE(loader.get_nodes_per_element() == 3);
    REQUIRE(std::remove(path.c_str()) == 0);
}

#ifndef FLOAT_TETWILD_USE_FLOAT
TEST_CASE("mesh saver and loader round-trip fields", "[mesh]") {
    const bool binary = GENERATE(false, true);
    const std::string path = std::string(TEST_OUTPUT_DIR) + "/loader-roundtrip.msh";
    floatTetWild::PyMesh::VectorF nodes(12), node_values(4), element_values(1);
    floatTetWild::PyMesh::VectorI elements(4), components;
    nodes << 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1;
    elements << 0, 1, 2, 3;
    node_values << 1, 2, 3, 4;
    element_values << 5;
    {
        floatTetWild::PyMesh::MshSaver saver(path, binary);
        saver.save_mesh(nodes, elements, components, 3, floatTetWild::PyMesh::MshSaver::TET);
        saver.save_scalar_field("node values", node_values);
        saver.save_elem_scalar_field("element values", element_values);
    }

    ::PyMesh::MshLoader loader(path);
    REQUIRE(loader.get_nodes() == nodes);
    REQUIRE(loader.get_elements() == elements);
    REQUIRE(loader.get_node_field("node values") == node_values);
    REQUIRE(loader.get_element_field("element values") == element_values);
    REQUIRE(std::remove(path.c_str()) == 0);
}
#endif

TEST_CASE("mesh export rejects malformed buffers", "[mesh]") {
    const bool binary = GENERATE(false, true);
    const std::string path = std::string(TEST_OUTPUT_DIR) + "/invalid-export.msh";
    {
        floatTetWild::PyMesh::MshSaver saver(path, binary);
        floatTetWild::PyMesh::VectorF nodes(12);
        floatTetWild::PyMesh::VectorI elements(4), components;
        nodes.setZero();
        elements.setZero();

        SECTION("incomplete vertex coordinates") {
            nodes.resize(11);
        }
        SECTION("incomplete tetrahedron indices") {
            elements.resize(3);
        }
        SECTION("wrong component count") {
            components.resize(2);
            components.setZero();
        }
        REQUIRE_THROWS_AS(
            saver.save_mesh(nodes, elements, components, 3, floatTetWild::PyMesh::MshSaver::TET),
            ::PyMesh::RuntimeError);
    }
    REQUIRE(std::remove(path.c_str()) == 0);
}

TEST_CASE("volume extraction preserves both filtering modes", "[mesh]") {
    Mesh mesh;
    for (int t = 0; t < 3; ++t) {
        const int base = static_cast<int>(mesh.tet_vertices.size());
        for (int v = 0; v < 4; ++v) {
            mesh.tet_vertices.emplace_back(Vector3(t * 10 + v, 0, 0));
            mesh.tet_vertices.back().is_outside = t == 1;
            mesh.tet_vertices.back().is_removed = t == 2;
        }
        mesh.tets.emplace_back(base, base + 1, base + 2, base + 3);
        mesh.tets.back().is_outside = t == 1;
        mesh.tets.back().is_removed = t == 2;
    }

    const bool only_interior = GENERATE(false, true);
    MatrixXs vertices;
    Eigen::MatrixXi tets;
    MeshIO::extract_volume_mesh(mesh, vertices, tets, only_interior);

    REQUIRE(vertices.rows() == 8);
    REQUIRE(tets.rows() == 2);
    REQUIRE(vertices(tets(0, 0), 0) == 0);
    REQUIRE(vertices(tets(1, 0), 0) == (only_interior ? 20 : 10));
}

TEST_CASE("vertex coloring handles an empty mesh", "[mesh]") {
    Mesh mesh;
    std::vector<std::vector<int>> concurrent_sets;
    std::vector<int> serial_set;
    mesh.one_ring_vertex_sets(2, concurrent_sets, serial_set);
    REQUIRE(concurrent_sets.empty());
    REQUIRE(serial_set.empty());
}

TEST_CASE("vertex coloring separates adjacent vertices", "[mesh]") {
    Mesh mesh;
    mesh.tet_vertices.resize(7);
    mesh.tets.emplace_back(0, 1, 2, 3);
    mesh.tets.emplace_back(1, 2, 3, 4);
    mesh.tets.emplace_back(0, 2, 4, 5);
    mesh.tet_vertices[5].is_removed = true;
    for (int t = 0; t < static_cast<int>(mesh.tets.size()); ++t)
        for (int j = 0; j < 4; ++j)
            mesh.tet_vertices[mesh.tets[t][j]].conn_tets.push_back(t);

    std::vector<Scalar> colors;
    mesh.one_ring_vertex_coloring(colors);
    REQUIRE(colors == std::vector<Scalar>{0, 1, 2, 3, 4, -1, 0});

    std::vector<std::vector<int>> concurrent_sets;
    std::vector<int> serial_set;
    mesh.one_ring_vertex_sets(2, concurrent_sets, serial_set);
    REQUIRE(concurrent_sets == std::vector<std::vector<int>>{{0, 6}});
    REQUIRE(serial_set == std::vector<int>{5, 4, 3, 2, 1});
}

TEST_CASE("smoothing reports all eligible vertices", "[mesh]") {
    GEO::initialize();
#ifdef FLOAT_TETWILD_USE_TBB
    tbb::task_scheduler_init scheduler(4);
#endif
    GEO::Mesh surface;
    surface.vertices.create_vertices(3);
    surface.vertices.point(0) = GEO::vec3(0, 0, 0);
    surface.vertices.point(1) = GEO::vec3(1, 0, 0);
    surface.vertices.point(2) = GEO::vec3(0, 1, 0);
    surface.facets.create_triangles(1);
    for (int i = 0; i < 3; ++i)
        surface.facets.set_vertex(0, i, i);
    AABBWrapper tree(surface);

    Mesh mesh;
    mesh.params.num_threads = 4;
    mesh.tet_vertices.resize(20000);
    for (size_t i = 0; i < mesh.tet_vertices.size(); ++i) {
        auto& vertex = mesh.tet_vertices[i];
        vertex.pos.setZero();
        vertex.is_removed = i % 10 == 0;
        vertex.is_freezed = i % 10 == 1;
        vertex.is_on_bbox = i % 10 == 2;
    }

    const int base = static_cast<int>(mesh.tet_vertices.size());
    mesh.tet_vertices.emplace_back(Vector3(0, 0, 0));
    mesh.tet_vertices.emplace_back(Vector3(1, 0, 0));
    mesh.tet_vertices.emplace_back(Vector3(0, 1, 0));
    mesh.tet_vertices.emplace_back(Vector3(0, 0, 1));
    mesh.tet_vertices.emplace_back(Vector3(0.1, 0.1, 0.1));
    for (int i = 0; i < 4; ++i)
        mesh.tet_vertices[base + i].is_freezed = true;
    mesh.tets.emplace_back(base + 4, base + 1, base + 2, base + 3);
    mesh.tets.emplace_back(base + 4, base, base + 3, base + 2);
    mesh.tets.emplace_back(base + 4, base, base + 1, base + 3);
    mesh.tets.emplace_back(base + 4, base, base + 2, base + 1);
    for (int t = 0; t < 4; ++t) {
        if (is_inverted(mesh, t))
            std::swap(mesh.tets[t][2], mesh.tets[t][3]);
        mesh.tets[t].quality = get_quality(mesh, t);
        for (int j = 0; j < 4; ++j)
            mesh.tet_vertices[mesh.tets[t][j]].conn_tets.push_back(t);
    }

    std::ostringstream output;
    auto* previous = std::cout.rdbuf(output.rdbuf());
    vertex_smoothing(mesh, tree);
    std::cout.rdbuf(previous);
    REQUIRE(output.str() == "success = 1(14001)\n");
    REQUIRE(mesh.tet_vertices[base + 4].pos != Vector3(0.1, 0.1, 0.1));
}

TEST_CASE("scaling field uses each mesh's stop energy", "[mesh]") {
    GEO::initialize();
    Mesh first;
    first.params.min_edge_len_rel = 0.001;
    first.params.ideal_edge_length_rel = 0.05;
    first.params.ideal_edge_length = 1;
    first.params.stop_energy = 20;
    first.tet_vertices.emplace_back(Vector3(0, 0, 0));
    first.tet_vertices.emplace_back(Vector3(1, 0, 0));
    first.tet_vertices.emplace_back(Vector3(0, 1, 0));
    first.tet_vertices.emplace_back(Vector3(0, 0, 1));
    first.tets.emplace_back(0, 1, 2, 3);
    first.tets[0].quality = 24;
    for (auto& vertex : first.tet_vertices)
        vertex.conn_tets.push_back(0);
    Mesh second = first;
    second.params.stop_energy = 40;

    update_scaling_field(first, 24);
    update_scaling_field(second, 24);
    for (size_t i = 0; i < first.tet_vertices.size(); ++i) {
        REQUIRE(first.tet_vertices[i].sizing_scalar == Catch::Approx(0.5));
        REQUIRE(second.tet_vertices[i].sizing_scalar == Catch::Approx(1.0));
    }
}

TEST_CASE("edge collection skips the actual frozen endpoints", "[mesh]") {
    Mesh mesh;
    mesh.tet_vertices.resize(8);
    mesh.tets.emplace_back(4, 5, 6, 7);
    mesh.tet_vertices[1].is_freezed = true;
    mesh.tet_vertices[6].is_freezed = true;

    std::vector<std::array<int, 2>> edges;
    get_all_edges(mesh, {0}, edges, true);
    const std::vector<std::array<int, 2>> expected = {{{4, 5}}, {{4, 7}}, {{5, 7}}};
    REQUIRE(edges == expected);

    edges.clear();
    get_all_edges(mesh, {0}, edges, false);
    REQUIRE(edges.size() == 6);
}

TEST_CASE("edge collection includes existing edges and skips removed tetrahedra", "[mesh]") {
    Mesh mesh;
    mesh.tets.emplace_back(0, 1, 2, 3);
    mesh.tets.emplace_back(1, 2, 3, 4);
    mesh.tets.emplace_back(4, 5, 6, 7);
    mesh.tets.back().is_removed = true;
    std::vector<std::array<int, 2>> edges = {{{8, 9}}, {{0, 1}}};
    get_all_edges(mesh, edges);
    const std::vector<std::array<int, 2>> expected = {
        {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}},
        {{1, 4}}, {{2, 3}}, {{2, 4}}, {{3, 4}}, {{8, 9}}
    };
    REQUIRE(edges == expected);
}

TEST_CASE("opposite tetrahedron cache is symmetric", "[mesh]") {
    Mesh mesh;
    mesh.tet_vertices.resize(5);
    mesh.tets.emplace_back(0, 1, 2, 3);
    mesh.tets.emplace_back(4, 1, 2, 3);
    for (int t = 0; t < 2; ++t)
        for (int j = 0; j < 4; ++j)
            mesh.tet_vertices[mesh.tets[t][j]].conn_tets.push_back(t);

    set_opp_t_id(mesh, 0, 0);
    REQUIRE(mesh.tets[0].opp_t_ids[0] == 1);
    REQUIRE(mesh.tets[1].opp_t_ids[0] == 0);
    REQUIRE(get_opp_t_id(0, 0, mesh) == get_opp_t_id(mesh, 0, 0));
    set_opp_t_id(mesh, 0, 1);
    REQUIRE(mesh.tets[0].opp_t_ids[1] == OPP_T_ID_UNKNOWN);
    REQUIRE(get_opp_t_id(0, 1, mesh) == OPP_T_ID_BOUNDARY);
}

TEST_CASE("filtering skips removed tetrahedra", "[mesh]") {
    const int removed_id = GENERATE(0, 1, 2);
    Mesh mesh;
    int inside_id = -1;
    int outside_id = -1;

    for (int t = 0; t < 3; ++t) {
        const bool inside = t != removed_id && inside_id < 0;
        if (inside)
            inside_id = t;
        else if (t != removed_id)
            outside_id = t;

        const Vector3 origin = inside ? Vector3(0.1, 0.1, 0.1) : Vector3(2, 2, 2);
        const int base = static_cast<int>(mesh.tet_vertices.size());
        mesh.tet_vertices.emplace_back(origin);
        mesh.tet_vertices.emplace_back(origin + Vector3(0.1, 0, 0));
        mesh.tet_vertices.emplace_back(origin + Vector3(0, 0.1, 0));
        mesh.tet_vertices.emplace_back(origin + Vector3(0, 0, 0.1));
        mesh.tets.emplace_back(base, base + 1, base + 2, base + 3);
        mesh.tets.back().is_removed = t == removed_id;
        for (int v = base; v < base + 4; ++v)
            mesh.tet_vertices[v].conn_tets.push_back(t);
    }

    const std::vector<Vector3> vertices = {
        Vector3(0, 0, 0), Vector3(1, 0, 0), Vector3(0, 1, 0), Vector3(0, 0, 1)
    };
    const std::vector<Vector3i> faces = {
        Vector3i(0, 2, 1), Vector3i(0, 1, 3), Vector3i(0, 3, 2), Vector3i(1, 2, 3)
    };
    filter_outside(mesh, vertices, faces);

    REQUIRE_FALSE(mesh.tets[inside_id].is_removed);
    REQUIRE(mesh.tets[outside_id].is_removed);
    REQUIRE(mesh.tets[removed_id].is_removed);
    for (int t = 0; t < 3; ++t)
        for (int v = 0; v < 4; ++v)
            REQUIRE(mesh.tet_vertices[t * 4 + v].is_removed == (t != inside_id));
}

TEST_CASE("winding-number filtering agrees across thread limits", "[mesh]") {
    const unsigned int threads = GENERATE(1u, 4u);
    Mesh mesh;
    mesh.params.num_threads = threads;
    const std::vector<Vector3> vertices = {
        Vector3(0, 0, 0), Vector3(1, 0, 0), Vector3(0, 1, 0), Vector3(0, 0, 1)
    };
    const std::vector<Vector3i> faces = {
        Vector3i(0, 2, 1), Vector3i(0, 1, 3), Vector3i(0, 3, 2), Vector3i(1, 2, 3)
    };
    for (int group = 0; group < 2; ++group) {
        const Vector3 origin = group == 0 ? Vector3(0.1, 0.1, 0.1) : Vector3(2, 2, 2);
        mesh.tet_vertices.emplace_back(origin);
        mesh.tet_vertices.emplace_back(origin + Vector3(0.1, 0, 0));
        mesh.tet_vertices.emplace_back(origin + Vector3(0, 0.1, 0));
        mesh.tet_vertices.emplace_back(origin + Vector3(0, 0, 0.1));
    }
    for (int t = 0; t < 12000; ++t) {
        const int base = t % 2 == 0 ? 0 : 4;
        mesh.tets.emplace_back(base, base + 1, base + 2, base + 3);
        for (int v = base; v < base + 4; ++v)
            mesh.tet_vertices[v].conn_tets.push_back(t);
    }

    filter_outside(mesh, vertices, faces);
    for (int t = 0; t < 12000; ++t)
        REQUIRE(mesh.tets[t].is_removed == (t % 2 != 0));
}

TEST_CASE("winding-number filtering rejects a zero thread limit", "[mesh]") {
    Mesh mesh;
    mesh.params.num_threads = 0;
    const std::vector<Vector3> vertices;
    const std::vector<Vector3i> faces;
    REQUIRE_THROWS_AS(filter_outside(mesh, vertices, faces), std::invalid_argument);
}

TEST_CASE("independent winding-number filters can run concurrently", "[mesh]") {
    const int workers = 4;
    std::vector<int> failures(workers, 0);
    std::vector<std::thread> threads;
    for (int worker = 0; worker < workers; ++worker) {
        threads.emplace_back([&, worker] {
            const Vector3 offset(worker * 10, 0, 0);
            const std::vector<Vector3> vertices = {
                offset, offset + Vector3(1, 0, 0),
                offset + Vector3(0, 1, 0), offset + Vector3(0, 0, 1)
            };
            const std::vector<Vector3i> faces = {
                Vector3i(0, 2, 1), Vector3i(0, 1, 3), Vector3i(0, 3, 2), Vector3i(1, 2, 3)
            };
            for (int run = 0; run < 50; ++run) {
                Mesh mesh;
                mesh.params.num_threads = 1;
                for (int group = 0; group < 2; ++group) {
                    const Vector3 origin = offset + (group == 0
                        ? Vector3(0.1, 0.1, 0.1) : Vector3(2, 2, 2));
                    const int base = group * 4;
                    mesh.tet_vertices.emplace_back(origin);
                    mesh.tet_vertices.emplace_back(origin + Vector3(0.1, 0, 0));
                    mesh.tet_vertices.emplace_back(origin + Vector3(0, 0.1, 0));
                    mesh.tet_vertices.emplace_back(origin + Vector3(0, 0, 0.1));
                    mesh.tets.emplace_back(base, base + 1, base + 2, base + 3);
                    for (int v = base; v < base + 4; ++v)
                        mesh.tet_vertices[v].conn_tets.push_back(group);
                }
                filter_outside(mesh, vertices, faces);
                if (mesh.tets[0].is_removed || !mesh.tets[1].is_removed)
                    ++failures[worker];
            }
        });
    }
    for (auto& thread : threads)
        thread.join();
    REQUIRE(failures == std::vector<int>(workers, 0));
}

TEST_CASE("compressed Geogram mesh round-trips", "[mesh]") {
    GEO::initialize();
    const std::string path = std::string(TEST_OUTPUT_DIR) + "/compressed-roundtrip.geogram";
    GEO::Mesh input;
    input.vertices.create_vertices(3);
    input.vertices.point(0) = GEO::vec3(0, 0, 0);
    input.vertices.point(1) = GEO::vec3(1, 0, 0);
    input.vertices.point(2) = GEO::vec3(0, 1, 0);
    input.facets.create_triangles(1);
    for (int i = 0; i < 3; ++i)
        input.facets.set_vertex(0, i, i);
    {
        GEO::OutputGeoFile output(path, 3);
        REQUIRE(GEO::mesh_save(input, output));
    }
    {
        std::ifstream compressed(path, std::ios::binary);
        unsigned char magic[2] = {};
        REQUIRE(compressed.read(reinterpret_cast<char*>(magic), sizeof(magic)));
        REQUIRE(magic[0] == 0x1f);
        REQUIRE(magic[1] == 0x8b);
    }
    GEO::Mesh loaded;
    REQUIRE(GEO::mesh_load(path, loaded));
    REQUIRE(loaded.vertices.nb() == 3);
    REQUIRE(loaded.facets.nb() == 1);
    for (int i = 0; i < 3; ++i) {
        for (int axis = 0; axis < 3; ++axis)
            REQUIRE(loaded.vertices.point(i)[axis] == input.vertices.point(i)[axis]);
        REQUIRE(loaded.facets.vertex(0, i) == i);
    }
    REQUIRE(std::remove(path.c_str()) == 0);
}

TEST_CASE("Geogram initializes surface mesh readers", "[mesh]") {
    GEO::initialize();
    const std::vector<std::pair<std::string, std::string>> inputs = {
        {"off", "OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n"},
        {"obj", "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n"},
        {"ply", "ply\nformat ascii 1.0\nelement vertex 3\nproperty float x\n"
                "property float y\nproperty float z\nelement face 1\n"
                "property list uchar int vertex_indices\nend_header\n"
                "0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n"},
        {"stl", "solid test\nfacet normal 0 0 1\nouter loop\n"
                "vertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\n"
                "endloop\nendfacet\nendsolid test\n"}
    };
    for (const auto& input : inputs) {
        INFO(input.first);
        const std::string path = std::string(TEST_OUTPUT_DIR) + "/surface-reader." + input.first;
        {
            std::ofstream out(path);
            REQUIRE(out.is_open());
            out << input.second;
            REQUIRE(out.good());
        }
        GEO::Mesh mesh;
        REQUIRE(GEO::mesh_load(path, mesh));
        REQUIRE(mesh.vertices.nb() == 3);
        REQUIRE(mesh.facets.nb() == 1);
        REQUIRE(std::remove(path.c_str()) == 0);
    }
}

TEST_CASE("input mesh import preserves face attributes", "[mesh]") {
    GEO::initialize();
    std::vector<Vector3> vertices = {
        Vector3(0, 0, 0), Vector3(1, 0, 0), Vector3(0, 1, 0),
        Vector3(10, 0, 0), Vector3(11, 0, 0), Vector3(10, 1, 0)
    };
    std::vector<Vector3i> faces = {Vector3i(0, 1, 2), Vector3i(3, 4, 5)};
    std::vector<int> flags = {10, 20};
    GEO::Mesh input;

    MeshIO::load_mesh(vertices, faces, input, flags);

    REQUIRE(vertices.size() == 6);
    REQUIRE(faces.size() == 2);
    REQUIRE(flags.size() == 2);
    for (size_t i = 0; i < faces.size(); ++i) {
        const auto x = vertices[faces[i][0]][0];
        REQUIRE(flags[i] == (x < 5 ? 10 : 20));
    }
}

TEST_CASE("input mesh import leaves mismatched flags unchanged", "[mesh]") {
    GEO::initialize();
    std::vector<Vector3> vertices = {
        Vector3(0, 0, 0), Vector3(1, 0, 0), Vector3(0, 1, 0),
        Vector3(10, 0, 0), Vector3(11, 0, 0), Vector3(10, 1, 0)
    };
    std::vector<Vector3i> faces = {Vector3i(0, 1, 2), Vector3i(3, 4, 5)};
    std::vector<int> flags = {99};
    GEO::Mesh input;

    MeshIO::load_mesh(vertices, faces, input, flags);

    REQUIRE(vertices.size() == 6);
    REQUIRE(faces.size() == 2);
    REQUIRE(flags == std::vector<int>{99});
}

TEST_CASE("single-thread Delaunay construction is repeatable", "[mesh]") {
    GEO::initialize();
    std::vector<Vector3> vertices = {
        Vector3(0, 0, 0), Vector3(1, 0, 0), Vector3(0, 1, 0), Vector3(0, 0, 1)
    };
    std::vector<Vector3i> faces = {
        Vector3i(0, 2, 1), Vector3i(0, 1, 3), Vector3i(0, 3, 2), Vector3i(1, 2, 3)
    };
    std::vector<int> flags;
    GEO::Mesh surface;
    MeshIO::load_mesh(vertices, faces, surface, flags);
    AABBWrapper tree(surface);
    Mesh first, second;
    first.params.num_threads = 1;
    REQUIRE(first.params.init(tree.get_sf_diag()));
    second.params = first.params;
    std::vector<bool> inserted;
    FloatTetDelaunay::tetrahedralize(vertices, faces, tree, first, inserted);
    FloatTetDelaunay::tetrahedralize(vertices, faces, tree, second, inserted);

    REQUIRE(first.tet_vertices.size() == second.tet_vertices.size());
    REQUIRE(first.tets.size() == second.tets.size());
    for (size_t i = 0; i < first.tet_vertices.size(); ++i)
        REQUIRE(first.tet_vertices[i].pos == second.tet_vertices[i].pos);
    for (size_t i = 0; i < first.tets.size(); ++i) {
        REQUIRE(first.tets[i].indices == second.tets[i].indices);
        REQUIRE_FALSE(is_inverted(first, static_cast<int>(i)));
        for (int j = 0; j < 4; ++j) {
            const auto& incident = first.tet_vertices[first.tets[i][j]].conn_tets;
            REQUIRE(std::count(incident.begin(), incident.end(), static_cast<int>(i)) == 1);
        }
    }
}

TEST_CASE("single-thread face ordering is independent of prior random calls", "[mesh]") {
    const std::vector<Vector3> vertices = {
        Vector3(0, 0, 0), Vector3(1, 0, 0), Vector3(0, 1, 0)
    };
    const std::vector<Vector3i> faces(32, Vector3i(0, 1, 2));
    Mesh mesh;
    mesh.params.num_threads = 1;
    std::vector<int> first, second;
    sort_input_faces(vertices, faces, mesh, first);
    for (int i = 0; i < 100; ++i)
        std::rand();
    sort_input_faces(vertices, faces, mesh, second);
    REQUIRE(first == second);
}

#ifdef FLOAT_TETWILD_USE_TBB
TEST_CASE("single-thread simplification is repeatable within a process", "[mesh]") {
    GEO::initialize();
    tbb::task_scheduler_init scheduler(1);
    std::vector<Vector3> first_vertices;
    std::vector<Vector3i> first_faces;
    std::vector<int> first_tags;
    GEO::Mesh surface;
    REQUIRE(MeshIO::load_mesh(std::string(TEST_DATA_DIR) + "/bunny.off",
                              first_vertices, first_faces, surface, first_tags));
    first_tags.resize(first_faces.size(), 0);
    auto second_vertices = first_vertices;
    auto second_faces = first_faces;
    auto second_tags = first_tags;
    AABBWrapper tree(surface);
    Parameters params;
    params.num_threads = 1;
    REQUIRE(params.init(tree.get_sf_diag()));

    simplify(first_vertices, first_faces, first_tags, tree, params, false);
    simplify(second_vertices, second_faces, second_tags, tree, params, false);

    REQUIRE(first_vertices.size() == second_vertices.size());
    REQUIRE(first_faces.size() == second_faces.size());
    REQUIRE(first_tags == second_tags);
    for (size_t i = 0; i < first_vertices.size(); ++i)
        REQUIRE(first_vertices[i] == second_vertices[i]);
    for (size_t i = 0; i < first_faces.size(); ++i)
        REQUIRE(first_faces[i] == second_faces[i]);
}

TEST_CASE("parallel simplification keeps removal flags and connectivity consistent", "[mesh]") {
    GEO::initialize();
    tbb::task_scheduler_init scheduler(4);
    std::vector<Vector3> vertices;
    std::vector<Vector3i> faces;
    std::vector<int> tags;
    GEO::Mesh surface;
    REQUIRE(MeshIO::load_mesh(std::string(TEST_DATA_DIR) + "/bunny.off",
                              vertices, faces, surface, tags));
    AABBWrapper tree(surface);
    Parameters params;
    params.num_threads = 4;
    REQUIRE(params.init(tree.get_sf_diag()));
    std::vector<bool> removed_vertices(vertices.size(), false);
    std::vector<bool> removed_faces(faces.size(), false);
    std::vector<std::unordered_set<int>> connectivity(vertices.size());
    for (size_t f = 0; f < faces.size(); ++f)
        for (int j = 0; j < 3; ++j)
            connectivity[faces[f][j]].insert(static_cast<int>(f));

    collapsing(vertices, faces, tree, params, removed_vertices, removed_faces, connectivity);

    const auto removed_count = std::count(removed_vertices.begin(), removed_vertices.end(), true);
    REQUIRE(removed_count > 0);
    REQUIRE(std::count(removed_faces.begin(), removed_faces.end(), true) == 2 * removed_count);
    std::vector<std::unordered_set<int>> expected(vertices.size());
    for (size_t f = 0; f < faces.size(); ++f) {
        if (removed_faces[f])
            continue;
        REQUIRE(faces[f][0] != faces[f][1]);
        REQUIRE(faces[f][0] != faces[f][2]);
        REQUIRE(faces[f][1] != faces[f][2]);
        for (int j = 0; j < 3; ++j) {
            REQUIRE_FALSE(removed_vertices[faces[f][j]]);
            expected[faces[f][j]].insert(static_cast<int>(f));
        }
    }
    for (size_t v = 0; v < vertices.size(); ++v)
        if (!removed_vertices[v])
            REQUIRE(connectivity[v] == expected[v]);
}
#endif

TEST_CASE("single-thread meshing is repeatable within a process", "[mesh]") {
    GEO::initialize();
#ifdef FLOAT_TETWILD_USE_TBB
    tbb::task_scheduler_init scheduler(1);
#endif
    const std::vector<Vector3> vertices = {
        Vector3(0, 0, 0), Vector3(1, 0, 0), Vector3(0, 1, 0), Vector3(0, 0, 1)
    };
    const std::vector<Vector3i> faces = {
        Vector3i(0, 2, 1), Vector3i(0, 1, 3), Vector3i(0, 3, 2), Vector3i(1, 2, 3)
    };
    GEO::Mesh surfaces[2];
    for (auto& surface : surfaces) {
        auto points = vertices;
        auto triangles = faces;
        std::vector<int> flags;
        MeshIO::load_mesh(points, triangles, surface, flags);
    }

    Parameters params;
    params.num_threads = 1;
    params.max_its = 0;
    params.box_scale = 0.3;
    params.ideal_edge_length_rel = 0.2;
    params.use_input_for_wn = true;
    Eigen::MatrixXd first_vertices, second_vertices;
    Eigen::MatrixXi first_tets, second_tets;
    REQUIRE(tetrahedralization(surfaces[0], params, first_vertices, first_tets) == 0);
    REQUIRE(tetrahedralization(surfaces[1], params, second_vertices, second_tets) == 0);
    REQUIRE(first_vertices.rows() == second_vertices.rows());
    REQUIRE(first_tets.rows() == second_tets.rows());
    REQUIRE(std::equal(first_vertices.data(), first_vertices.data() + first_vertices.size(),
                       second_vertices.data()));
    REQUIRE(std::equal(first_tets.data(), first_tets.data() + first_tets.size(),
                       second_tets.data()));
}

TEST_CASE("fTetWildRun returns and exports the same tetrahedral mesh", "[mesh][wrapper]") {
    GEO::initialize();
    const auto previous_threads = GEO::Process::max_threads();
    const auto previous_level = logger().level();
    Eigen::MatrixXf vertices(3, 4);
    vertices << 0, 1, 0, 0,
                0, 0, 1, 0,
                0, 0, 0, 1;
    Eigen::Matrix3Xi faces(3, 4);
    faces << 0, 0, 0, 1,
             2, 1, 3, 2,
             1, 3, 2, 3;
    const std::string name = std::string(TEST_OUTPUT_DIR) + "/wrapper-test";
    const auto first = fTetWildRun(vertices, faces, 0.4, name, true, 1);
    REQUIRE(GEO::Process::max_threads() == previous_threads);
    REQUIRE(logger().level() == previous_level);
    const auto second = fTetWildRun(vertices, faces, 0.4, "", false, 1);
    REQUIRE(first.first.rows() == 3);
    REQUIRE(first.first.cols() > 0);
    REQUIRE(first.second.cols() > 0);
    REQUIRE(first.second.minCoeff() >= 0);
    REQUIRE(first.second.maxCoeff() < first.first.cols());
    REQUIRE(first.first == second.first);
    REQUIRE(first.second == second.second);

    ::PyMesh::MshLoader output(name + ".msh");
    REQUIRE(output.get_nodes_per_element() == 4);
    REQUIRE(output.get_nodes().size() == first.first.size());
    REQUIRE(output.get_elements().size() == first.second.size());
    REQUIRE(output.is_element_field("color"));
    for (Eigen::Index i = 0; i < first.first.size(); ++i)
        REQUIRE(static_cast<float>(output.get_nodes()[i]) == first.first.data()[i]);
    for (Eigen::Index i = 0; i < first.second.size(); ++i)
        REQUIRE(output.get_elements()[i] == first.second.data()[i]);
    GEO::Mesh boundary;
    REQUIRE(GEO::mesh_load(name + "_boundary.obj", boundary));
    REQUIRE(boundary.facets.nb() > 0);
    REQUIRE(std::remove((name + ".msh").c_str()) == 0);
    REQUIRE(std::remove((name + "_boundary.obj").c_str()) == 0);
}

TEST_CASE("fTetWildRun rejects malformed inputs", "[mesh][wrapper]") {
    Eigen::MatrixXf vertices = Eigen::MatrixXf::Zero(3, 4);
    Eigen::Matrix3Xi faces = Eigen::Matrix3Xi::Zero(3, 1);
    REQUIRE_THROWS_AS(fTetWildRun(vertices, faces, 0.1, "", true, 0), std::invalid_argument);
    REQUIRE_THROWS_AS(fTetWildRun(vertices, faces, 0.0), std::invalid_argument);
    faces(1, 0) = 4;
    REQUIRE_THROWS_AS(fTetWildRun(vertices, faces), std::invalid_argument);
    faces(1, 0) = 0;
    vertices.resize(2, 4);
    REQUIRE_THROWS_AS(fTetWildRun(vertices, faces), std::invalid_argument);
}
