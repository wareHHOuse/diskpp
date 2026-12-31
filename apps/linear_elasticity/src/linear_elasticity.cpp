/*
 *       /\        Matteo Cicuttin (C) 2016, 2017
 *      /__\       matteo.cicuttin@enpc.fr
 *     /_\/_\      École Nationale des Ponts et Chaussées - CERMICS
 *    /\    /\
 *   /__\  /__\    DISK++, a template library for DIscontinuous SKeletal
 *  /_\/_\/_\/_\   methods.
 *
 * This file is copyright of the following authors:
 * Matteo Cicuttin (C) 2016, 2017, 2018         matteo.cicuttin@enpc.fr
 * Nicolas Pignet  (C) 2018                     nicolas.pignet@enpc.fr
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 *
 * If you use this code or parts of it for scientific publications, you
 * are required to cite it as following:
 *
 * Implementation of Discontinuous Skeletal methods on arbitrary-dimensional,
 * polytopal meshes using generic programming.
 * M. Cicuttin, D. A. Di Pietro, A. Ern.
 * Journal of Computational and Applied Mathematics.
 * DOI: 10.1016/j.cam.2017.09.017
 */

#include <iomanip>
#include <iostream>
#include <regex>
#include <sstream>
#include <unistd.h>

#include "diskpp/boundary_conditions/boundary_conditions.hpp"
#include "diskpp/geometry/geometry.hpp"
#include "diskpp/loaders/loader.hpp"

#include "diskpp/common/timecounter.hpp"

#define _USE_MATH_DEFINES
#include <cmath>

#include "linear_elasticity_solver.hpp"

struct run_params
{
    size_t degree;
    int    l;
    bool   verbose;
    bool   use_fhhos4; // -s fhhos4, or -s lu
};

template<template<typename, size_t, typename> class Mesh, typename T, typename Storage>
void
run_linear_elasticity_solver(const Mesh<T, 2, Storage>& msh,
                             const run_params&          rp,
                             const ElasticityParameters material_data)
{
    typedef Mesh<T, 2, Storage>                            mesh_type;
    typedef disk::static_vector<T, 2>                      result_type;
    typedef disk::vector_boundary_conditions<mesh_type>    Bnd_type;

    timecounter tc;
    tc.tic();

    auto load = [material_data](const disk::point<T, 2>& p) -> result_type {
        const T lambda = material_data.lambda;
        const T mu     = material_data.mu;

        T fx =
          lambda * cos(M_PI * (p.x() + p.y())) -
          2.0 * mu *
            ((4 * lambda + 4) * sin(2 * M_PI * p.y()) * cos(2 * M_PI * p.x()) + sin(M_PI * p.x()) * sin(M_PI * p.y())) +
          2.0 * mu *
            (2.0 * lambda * sin(2 * M_PI * p.y()) + 2.0 * sin(2 * M_PI * p.y()) + 0.5 * cos(M_PI * (p.x() + p.y())));
        T fy =
          lambda * cos(M_PI * (p.x() + p.y())) +
          2.0 * mu *
            ((4 * lambda + 4) * sin(2 * M_PI * p.x()) * cos(2 * M_PI * p.y()) - sin(M_PI * p.x()) * sin(M_PI * p.y())) -
          2.0 * mu *
            (2.0 * lambda * sin(2 * M_PI * p.x()) + 2.0 * sin(2 * M_PI * p.x()) - 0.5 * cos(M_PI * (p.x() + p.y())));

        return -M_PI * M_PI / (lambda + 1) * result_type{fx, fy};
    };

    auto solution = [material_data](const disk::point<T, 2>& p) -> result_type {
        T fx = sin(2 * M_PI * p.y()) * (cos(2 * M_PI * p.x()) - 1) +
               1.0 / (1 + material_data.lambda) * sin(M_PI * p.x()) * sin(M_PI * p.y());
        T fy = -sin(2 * M_PI * p.x()) * (cos(2 * M_PI * p.y()) - 1) +
               1.0 / (1 + material_data.lambda) * sin(M_PI * p.x()) * sin(M_PI * p.y());

        return result_type{fx, fy};
    };

    Bnd_type bnd(msh);
    bnd.addDirichletEverywhere(solution);

    linear_elasticity_solver<mesh_type> le(msh, bnd, material_data, rp.degree, rp.l);
    le.verbose(rp.verbose);
    le.use_fhhos4(rp.use_fhhos4);

    le.changeElasticityParameters(material_data);

    assembly_info assembling_info = le.assemble(load);

    solver_info solve_info = le.solve();

    postprocess_info post_info = le.postprocess(load);

    tc.toc();

    if (le.verbose())
    {
        std::cout << std::endl;
        std::cout << "************************************************************" << std::endl;
        std::cout << "** Time to solve the problem " << tc.elapsed() << " sec" << std::endl;
        std::cout << "**** Assembly time: " << assembling_info.time_assembly << " sec" << std::endl;
        std::cout << "****** Gradient reconstruction: " << assembling_info.time_gradrec << " sec" << std::endl;
        std::cout << "****** Divergence reconstruction: " << assembling_info.time_divrec << " sec" << std::endl;
        std::cout << "****** Stabilisation: " << assembling_info.time_stab << " sec" << std::endl;
        std::cout << "****** Static condensation: " << assembling_info.time_statcond << " sec" << std::endl;
        std::cout << "**** Solver time: " << solve_info.time_solver << " sec" << std::endl;
        std::cout << "**** Postprocess time: " << post_info.time_postprocess << " sec" << std::endl;
        std::cout << "***********************************************************" << std::endl;
    }

    std::cout << "Discetisation h: " << disk::average_diameter(msh) << std::endl;
    std::cout << "L2 error: " << le.compute_l2_displacement_error(solution) << std::endl;

    le.compute_continuous_displacement("depl2d.msh");
    //  le.compute_discontinuous_stress("stress2d.msh");
}

template<template<typename, size_t, typename> class Mesh, typename T, typename Storage>
void
run_linear_elasticity_solver(const Mesh<T, 3, Storage>& msh, run_params& rp, ElasticityParameters material_data)
{
    typedef Mesh<T, 3, Storage>                            mesh_type;
    typedef disk::static_vector<T, 3>                      result_type;
    typedef disk::vector_boundary_conditions<mesh_type>    Bnd_type;

    timecounter tc;
    tc.tic();

    auto load = [material_data](const disk::point<T, 3>& p) -> result_type {
        const T lambda = material_data.lambda;
        const T mu     = material_data.mu;

        T fx =
          lambda * cos(M_PI * (p.x() + p.y())) -
          2.0 * mu *
            ((4 * lambda + 4) * sin(2 * M_PI * p.y()) * cos(2 * M_PI * p.x()) + sin(M_PI * p.x()) * sin(M_PI * p.y())) +
          2.0 * mu *
            (2.0 * lambda * sin(2 * M_PI * p.y()) + 2.0 * sin(2 * M_PI * p.y()) + 0.5 * cos(M_PI * (p.x() + p.y())));
        T fy =
          lambda * cos(M_PI * (p.x() + p.y())) +
          2.0 * mu *
            ((4 * lambda + 4) * sin(2 * M_PI * p.x()) * cos(2 * M_PI * p.y()) - sin(M_PI * p.x()) * sin(M_PI * p.y())) -
          2.0 * mu *
            (2.0 * lambda * sin(2 * M_PI * p.x()) + 2.0 * sin(2 * M_PI * p.x()) - 0.5 * cos(M_PI * (p.x() + p.y())));

        return -M_PI * M_PI / (lambda + 1) * result_type{fx, fy, 0};
    };

    auto solution = [material_data](const disk::point<T, 3>& p) -> result_type {
        T fx = sin(2 * M_PI * p.y()) * (cos(2 * M_PI * p.x()) - 1) +
               1.0 / (1 + material_data.lambda) * sin(M_PI * p.x()) * sin(M_PI * p.y());
        T fy = -sin(2 * M_PI * p.x()) * (cos(2 * M_PI * p.y()) - 1) +
               1.0 / (1 + material_data.lambda) * sin(M_PI * p.x()) * sin(M_PI * p.y());

        return result_type{fx, fy, 0};
    };

    Bnd_type bnd(msh);
    bnd.addDirichletEverywhere(solution);

    linear_elasticity_solver<mesh_type> le(msh, bnd, material_data, rp.degree, rp.l);
    le.verbose(rp.verbose);
    le.use_fhhos4(rp.use_fhhos4);

    le.changeElasticityParameters(material_data);

    assembly_info assembling_info = le.assemble(load);

    solver_info solve_info = le.solve();

    postprocess_info post_info = le.postprocess(load);

    tc.toc();

    if (le.verbose())
    {
        std::cout << std::endl;
        std::cout << "***********************************************************" << std::endl;
        std::cout << "** Time to solve the problem " << tc.elapsed() << " sec" << std::endl;
        std::cout << "**** Assembly time: " << assembling_info.time_assembly << " sec" << std::endl;
        std::cout << "****** Gradient reconstruction: " << assembling_info.time_gradrec << " sec" << std::endl;
        std::cout << "****** Divergence reconstruction: " << assembling_info.time_divrec << " sec" << std::endl;
        std::cout << "****** Stabilisation: " << assembling_info.time_stab << " sec" << std::endl;
        std::cout << "****** Static condensation: " << assembling_info.time_statcond << " sec" << std::endl;
        std::cout << "**** Solver time: " << solve_info.time_solver << " sec" << std::endl;
        std::cout << "**** Postprocess time: " << post_info.time_postprocess << " sec" << std::endl;
        std::cout << "***********************************************************" << std::endl;
    }

    std::cout << "Discetisation h: " << disk::average_diameter(msh) << std::endl;
    std::cout << "L2 error: " << le.compute_l2_displacement_error(solution) << std::endl;

    le.compute_continuous_displacement("depl3d.msh");
    //  le.compute_discontinuous_stress("stress3d.msh");
}

int
main(int argc, char** argv)
{
    using RealType = double;

    char* mesh_filename = nullptr;
    int   degree        = 1;
    int   l             = 0;

    run_params rp;
    rp.degree  = 1;
    rp.l       = 0;
    rp.verbose = true;
    rp.use_fhhos4 = false;

    // Elasticity Parameters
    ElasticityParameters material_data;

    material_data.mu     = 1;
    material_data.lambda = 1;

    int ch;

    while ((ch = getopt(argc, argv, "k:l:v:s:")) != -1)
    {
        switch (ch)
        {
            case 'k':
                degree = atoi(optarg);
                if (degree < 0)
                {
                    std::cout << "Degree must be positive. Falling back to 1." << std::endl;
                    degree = 1;
                }
                rp.degree = degree;
                break;

            case 'l':
                rp.l = atoi(optarg);
                if (rp.l < -1 or rp.l > 1)
                {
                    std::cout << "l can be -1, 0 or 1. Falling back to 0." << std::endl;
                    rp.l = 0;
                }
                break;

            case 'v': rp.verbose = true; break;

            case 's':
                if (std::string(optarg) != "lu" and std::string(optarg) != "fhhos4")
                {
                    std::cout << "-s: lu or fhhos4" << std::endl;
                    exit(1);
                }
                rp.use_fhhos4 = std::string(optarg) == "fhhos4";
                break;

            case '?':
            default: std::cout << "wrong arguments" << std::endl; exit(1);
        }
    }

    argc -= optind;
    argv += optind;

    mesh_filename = argv[0];

    /* FVCA5 2D */
    if (std::regex_match(mesh_filename, std::regex(".*\\.typ1$")))
    {
        std::cout << "Guessed mesh format: FVCA5 2D" << std::endl;
        disk::generic_mesh<RealType,2> msh;
        disk::load_mesh_fvca5_2d<RealType>(mesh_filename, msh);
        run_linear_elasticity_solver(msh, rp, material_data);
        return 0;
    }

    /* Medit 2d*/
    if (std::regex_match(mesh_filename, std::regex(".*\\.medit2d$")))
    {
        std::cout << "Guessed mesh format: Medit format" << std::endl;
        disk::generic_mesh<RealType, 2> msh;
        disk::load_mesh_medit<RealType>(mesh_filename, msh);
        run_linear_elasticity_solver(msh, rp, material_data);
        return 0;
    }

    /* Netgen 2D */
    if (std::regex_match(mesh_filename, std::regex(".*\\.mesh2d$")))
    {
        std::cout << "Guessed mesh format: Netgen 2D" << std::endl;
        disk::simplicial_mesh<RealType, 2> msh;
        disk::load_mesh_netgen<RealType>(mesh_filename, msh);
        run_linear_elasticity_solver(msh, rp, material_data);
        return 0;
    }

    /* DiSk++ cartesian 2D */
    if (std::regex_match(mesh_filename, std::regex(".*\\.quad$")))
    {
        std::cout << "Guessed mesh format: DiSk++ Cartesian 2D" << std::endl;
        disk::cartesian_mesh<RealType, 2> msh;
        disk::load_mesh_diskpp_cartesian<RealType>(mesh_filename, msh);
        run_linear_elasticity_solver(msh, rp, material_data);
        return 0;
    }

    /* Netgen 3D */
    if (std::regex_match(mesh_filename, std::regex(".*\\.mesh$")))
    {
        std::cout << "Guessed mesh format: Netgen 3D" << std::endl;
        disk::simplicial_mesh<RealType, 3> msh;
        disk::load_mesh_netgen<RealType>(mesh_filename, msh);
        run_linear_elasticity_solver(msh, rp, material_data);
        return 0;
    }

    /* FVCA6 3D */
    if (std::regex_match(mesh_filename, std::regex(".*\\.msh$")))
    {
        std::cout << "Guessed mesh format: FVCA6 3D" << std::endl;
        disk::generic_mesh<RealType,3> msh;
        disk::load_mesh_fvca6_3d<RealType>(mesh_filename, msh);
        run_linear_elasticity_solver(msh, rp, material_data);
        return 0;
    }

    /* DiSk++ cartesian 3D */
    if (std::regex_match(mesh_filename, std::regex(".*\\.hex$")))
    {
        std::cout << "Guessed mesh format: DiSk++ Cartesian 3D" << std::endl;
        disk::cartesian_mesh<RealType, 3> msh;
        disk::load_mesh_diskpp_cartesian<RealType>(mesh_filename, msh);
        run_linear_elasticity_solver(msh, rp, material_data);
        return 0;
    }

    std::cout << "Unkwnon mesh format" << std::endl;
    return 0;
}
