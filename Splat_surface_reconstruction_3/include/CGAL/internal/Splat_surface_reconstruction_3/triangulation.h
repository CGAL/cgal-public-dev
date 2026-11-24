#ifndef CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_3_TRIANGULATION_H
#define CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_3_TRIANGULATION_H

#include <CGAL/assertions.h>
#include <CGAL/number_utils.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Kernel/global_functions_3.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace CGAL {
namespace internal {
namespace Splat_surface_reconstruction_3 {

template <typename Kernel_>
class Triangulation {
public:
    using Kernel = Kernel_;
    using Point_3 = typename Kernel::Point_3;

    Triangulation() {}
    ~Triangulation() {}
};

} // namespace Splat_surface_reconstruction_3
} // namespace internal
} // namespace CGAL

#endif // CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_3_TRIANGULATION_H
