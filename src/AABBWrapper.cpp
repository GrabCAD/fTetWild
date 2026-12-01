#include <floattetwild/AABBWrapper.h>
#include <geogram/mesh/mesh_reorder.h>
#include <floattetwild/TriangleInsertion.h>

namespace {
template <typename GetPoint>
void build_boundary_mesh(GEO::Mesh& boundary, size_t edge_count, const GetPoint& get_point) {
    boundary.vertices.clear();
    boundary.facets.clear();
    if (edge_count == 0) {
        boundary.vertices.create_vertices(1);
        boundary.vertices.point(0) = GEO::vec3(0, 0, 0);
        boundary.facets.create_triangles(1);
        for (int j = 0; j < 3; ++j)
            boundary.facets.set_vertex(0, j, 0);
        return;
    }

    boundary.vertices.create_vertices(static_cast<GEO::index_t>(edge_count * 2));
    boundary.facets.create_triangles(static_cast<GEO::index_t>(edge_count));
    for (size_t i = 0; i < edge_count; ++i) {
        const GEO::index_t facet = static_cast<GEO::index_t>(i);
        const GEO::index_t first = static_cast<GEO::index_t>(i * 2);
        for (int j = 0; j < 2; ++j) {
            const auto& position = get_point(i, j);
            GEO::vec3& point = boundary.vertices.point(first + j);
            point[0] = position[0];
            point[1] = position[1];
            point[2] = position[2];
        }
        boundary.facets.set_vertex(facet, 0, first);
        boundary.facets.set_vertex(facet, 1, first);
        boundary.facets.set_vertex(facet, 2, first + 1);
    }
}
}

void floatTetWild::AABBWrapper::init_b_mesh_and_tree(const std::vector<Vector3>& input_vertices, const std::vector<Vector3i>& input_faces, Mesh& mesh) {
    b_mesh.clear(false, false);
    std::vector<std::pair<std::array<int, 2>, std::vector<int>>> _;
    std::vector<std::array<int, 2>> b_edges;
    std::vector<bool> _1;
    find_boundary_edges(input_vertices, input_faces,
                        std::vector<bool>(input_faces.size(), true), std::vector<bool>(input_faces.size(), true),
                        _, _1, b_edges);

    build_boundary_mesh(b_mesh, b_edges.size(), [&](size_t i, int j) -> const Vector3& {
        return input_vertices[b_edges[i][j]];
    });

    mesh_reorder(b_mesh, GEO::MESH_ORDER_MORTON);
    b_tree = std::make_shared<MeshFacetsAABBWithEps>(b_mesh);

    if(b_edges.empty())
        mesh.is_closed = true;

}

void floatTetWild::AABBWrapper::init_tmp_b_mesh_and_tree(const std::vector<Vector3>& input_vertices, const std::vector<Vector3i>& input_faces,
                              const std::vector<std::array<int, 2>>& b_edges1,
                              const Mesh& mesh, const std::vector<std::array<int, 2>>& b_edges2) {
    build_boundary_mesh(tmp_b_mesh, b_edges1.size() + b_edges2.size(),
                        [&](size_t i, int j) -> const Vector3& {
        if (i < b_edges1.size())
            return input_vertices[b_edges1[i][j]];
        return mesh.tet_vertices[b_edges2[i - b_edges1.size()][j]].pos;
    });
    mesh_reorder(tmp_b_mesh, GEO::MESH_ORDER_MORTON);
    tmp_b_tree = std::make_shared<MeshFacetsAABBWithEps>(tmp_b_mesh);

}
