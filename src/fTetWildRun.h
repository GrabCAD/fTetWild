#pragma once

#include <floattetwild/Types.hpp>
#include <Eigen/Core>
#include <limits>
#include <string>
#include <utility>

// Vertices and faces are columns; returned tetrahedra use the .msh orientation.
std::pair<Eigen::MatrixXf, Eigen::Matrix4Xi>
fTetWildRun(const Eigen::MatrixXf& Vertices, const Eigen::Matrix3Xi& Faces,
            floatTetWild::Scalar ideal_edge_length_rel = 0.05f,
            std::string OutputName = "", bool Quiet = true,
            unsigned int max_threads = std::numeric_limits<unsigned int>::max());
