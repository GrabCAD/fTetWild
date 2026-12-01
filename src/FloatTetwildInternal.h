#pragma once

#include <floattetwild/FloatTetwild.h>

namespace floatTetWild {

class Mesh;

int tetrahedralization_impl(GEO::Mesh& sf_mesh, Parameters params, Mesh& mesh,
                           int boolean_op, bool skip_simplify, bool correct_orientation);

}
