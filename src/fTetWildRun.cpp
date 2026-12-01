#include "fTetWildRun.h"
#include "FloatTetwildInternal.h"

#include <floattetwild/Logger.hpp>
#include <floattetwild/Mesh.hpp>
#include <floattetwild/MeshIO.hpp>
#include <floattetwild/MeshImprovement.h>
#include <geogram/basic/common.h>
#include <geogram/basic/process.h>
#include <igl/write_triangle_mesh.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <thread>

#ifdef FLOAT_TETWILD_USE_TBB
#include <tbb/task_scheduler_init.h>
#endif

std::pair<Eigen::MatrixXf, Eigen::Matrix4Xi>
fTetWildRun(const Eigen::MatrixXf& Vertices, const Eigen::Matrix3Xi& Faces,
            floatTetWild::Scalar ideal_edge_length_rel, std::string OutputName,
            bool Quiet, unsigned int max_threads)
{
    using namespace floatTetWild;
    if (Vertices.rows() != 3 || Vertices.cols() == 0 || Faces.cols() == 0 ||
        !Vertices.allFinite() || !std::isfinite(ideal_edge_length_rel) ||
        ideal_edge_length_rel <= 0 || max_threads == 0 ||
        Faces.minCoeff() < 0 || Faces.maxCoeff() >= Vertices.cols()) {
        throw std::invalid_argument("fTetWildRun requires finite 3D vertices, valid faces, a positive edge length and a nonzero thread limit");
    }

#ifdef _WIN32
    GEO::initialize();
#else
    GEO::initialize(0);
#endif
    const unsigned int num_threads =
        std::min(max_threads, std::max(1u, std::thread::hardware_concurrency()));
    const GEO::index_t previous_threads = GEO::Process::max_threads();
    struct ThreadLimitGuard {
        GEO::index_t previous;
        ~ThreadLimitGuard() { GEO::Process::set_max_threads(previous); }
    } thread_guard{previous_threads};
    GEO::Process::set_max_threads(num_threads);
#ifdef FLOAT_TETWILD_USE_TBB
    tbb::task_scheduler_init scheduler(num_threads, 64 * 1024 * 1024);
#endif

    auto& log = logger();
    const auto previous_level = log.level();
    struct LoggerGuard {
        spdlog::logger& log;
        spdlog::level::level_enum level;
        ~LoggerGuard() { log.set_level(level); }
    } logger_guard{log, previous_level};
    if (Quiet)
        log.set_level(spdlog::level::off);

    Parameters params;
    params.ideal_edge_length_rel = ideal_edge_length_rel;
    params.num_threads = num_threads;
    if (Quiet) {
        params.log_level = 6;
        params.is_quiet = true;
    }

    GEO::Mesh surface;
    surface.vertices.create_vertices(Vertices.cols());
    surface.facets.create_facets(Faces.cols(), 3);
    for (Eigen::Index i = 0; i < Vertices.cols(); ++i)
        for (int j = 0; j < 3; ++j)
            surface.vertices.point_ptr(i)[j] = Vertices(j, i);
    for (Eigen::Index i = 0; i < Faces.cols(); ++i)
        for (int j = 0; j < 3; ++j)
            surface.facets.set_vertex(i, j, Faces(j, i));

    Mesh mesh;
    if (tetrahedralization_impl(surface, params, mesh, -1, false, true) != 0)
        throw std::runtime_error("fTetWildRun failed to tetrahedralize the input surface");

    if (!OutputName.empty()) {
        std::vector<Scalar> colors(mesh.tets.size(), -1);
        for (size_t i = 0; i < mesh.tets.size(); ++i)
            if (!mesh.tets[i].is_removed)
                colors[i] = mesh.tets[i].quality;
        MeshIO::write_mesh(OutputName + ".msh", mesh, false, colors);

        Eigen::MatrixXd surface_vertices;
        Eigen::MatrixXi surface_faces;
        get_surface(mesh, surface_vertices, surface_faces);
        if (!igl::write_triangle_mesh(OutputName + "_boundary.obj", surface_vertices, surface_faces))
            throw std::runtime_error("fTetWildRun failed to write the boundary mesh");
    }

    MatrixXs vertices;
    Eigen::MatrixXi tets;
    MeshIO::extract_volume_mesh(mesh, vertices, tets, false);
    Eigen::MatrixXf output_vertices = vertices.transpose().cast<float>();
    Eigen::Matrix4Xi output_tets = tets.transpose();
    output_tets.row(2).swap(output_tets.row(3));
    return std::make_pair(std::move(output_vertices), std::move(output_tets));
}
