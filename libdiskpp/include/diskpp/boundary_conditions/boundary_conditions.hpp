/*
 *       /\        Matteo Cicuttin (C) 2016, 2017, 2018
 *      /__\       matteo.cicuttin@enpc.fr
 *     /_\/_\      École Nationale des Ponts et Chaussées - CERMICS
 *    /\    /\
 *   /__\  /__\    DISK++, a template library for DIscontinuous SKeletal
 *  /_\/_\/_\/_\   methods.
 *
 * This file is copyright of the following authors:
 * Nicolas Pignet (C) 2018, 2019                 nicolas.pignet@enpc.fr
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

#pragma once

#include "diskpp/bases/bases.hpp"
#include "diskpp/common/eigen.hpp"
#include "diskpp/mesh/point.hpp"

#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace disk
{

enum DirichletType : size_t
{
    DIRICHLET = 0,
    CLAMPED   = 1,
    DX        = 2,
    DY        = 3,
    DZ        = 4,
    DXDY      = 5,
    DXDZ      = 6,
    DYDZ      = 7,
    NOTHING   = 8
};

enum NeumannType : size_t
{
    NEUMANN = 9,
    FREE    = 10,
};
enum RobinType : size_t
{
    ROBIN    = 11,
    WHATEVER = 12,
};

enum ContactType : size_t
{
    SIGNORINI      = 13,
    SIGNORINI_FACE = 14,
    SIGNORINI_CELL = 15,
    NO_CONTACT     = 16,
};

namespace priv
{

template<typename scalar_type, size_t DIM, bool FunctionScalarType>
struct FunctionType
{
    typedef scalar_type function_type;
};

template<typename scalar_type, size_t DIM>
struct FunctionType<scalar_type, DIM, false>
{
    typedef static_vector<scalar_type, DIM> function_type;
};

template<bool ScalarBoundary>
struct num_face_dofs
{
    static size_t
    size(const size_t& face_degree, const size_t dimension)
    {
        return scalar_basis_size(face_degree, dimension - 1);
    }
};

template<>
struct num_face_dofs<false>
{
    static size_t
    size(const size_t& face_degree, const size_t dimension)
    {
        return vector_basis_size(face_degree, dimension - 1, dimension);
    }
};

template<bool ScalarBoundary>
struct imposed_dofs
{
    static size_t
    dirichlet_imposed_dofs(const size_t& btype, const size_t& num_face_dofs, const size_t dimension)
    {
        switch (btype)
        {
            case DIRICHLET: return num_face_dofs; break;
            case NOTHING: return 0; break;
            default: throw std::logic_error("Unknown Boundary condition"); break;
        }
    }
};

template<>
struct imposed_dofs<false>
{
    static size_t
    dirichlet_imposed_dofs(const size_t& btype, const size_t& num_face_dofs, const size_t dimension)
    {
        const size_t num_dim_dofs = num_face_dofs / dimension;
        switch (btype)
        {
            case DIRICHLET: return num_face_dofs; break;
            case CLAMPED: return num_face_dofs; break;
            case DX: return num_dim_dofs; break;
            case DY: return num_dim_dofs; break;
            case DZ:
                if (dimension != 3)
                    throw std::invalid_argument("You are not in 3D");
                return num_dim_dofs;
                break;
            case DXDY: return 2 * num_dim_dofs; break;
            case DXDZ:
                if (dimension != 3)
                    throw std::invalid_argument("You are not in 3D");
                return 2 * num_dim_dofs;
                break;
            case DYDZ:
                if (dimension != 3)
                    throw std::invalid_argument("You are not in 3D");
                return 2 * num_dim_dofs;
                break;
            case NOTHING: return 0; break;
            default: throw std::logic_error("Unknown Boundary condition"); break;
        }
    }
};
}

// class to create and impose boudary conditions
// ScalarBoundary = true for scalar problem like diffusion
// ScalarBoundary = false for vectorial problem like linear_elasticity

template < typename MeshType, bool ScalarBoundary >
class BoundaryConditions {
  public:
    typedef MeshType mesh_type;
    typedef typename mesh_type::cell_type cell_type;
    typedef typename mesh_type::face_type face_type;
    typedef typename mesh_type::coordinate_type scalar_type;
    typedef point< scalar_type, mesh_type::dimension > point_type;
    typedef typename priv::FunctionType< scalar_type, mesh_type::dimension,
                                         ScalarBoundary >::function_type fct_result_type;

    using function_type = std::function< fct_result_type( const point_type &, scalar_type ) >;

    using contact_gap_type = std::function< scalar_type(
        point_type, static_vector< scalar_type, mesh_type::dimension >, scalar_type ) >;

  private:
    const mesh_type &m_msh;

    std::vector< function_type > m_dirichlet_func;
    std::vector< function_type > m_neumann_func;
    std::vector< function_type > m_robin_func;
    std::vector< std::function< scalar_type( point_type ) > > m_contact_func;
    std::vector< contact_gap_type > m_contact_gap;

    template < typename >
    inline static constexpr bool always_false_v = false;

    template < typename Function >
    static function_type _conv_fct( Function &&fct ) {
        using function_t = std::decay_t< Function >;
        if constexpr ( std::is_invocable_r_v< fct_result_type, function_t &, const point_type &,
                                              scalar_type > ) {
            return function_type( std::forward< Function >( fct ) );
        } else if constexpr ( std::is_invocable_r_v< fct_result_type, function_t &,
                                                     const point_type & > ) {
            return [fct = std::forward< Function >( fct )](
                       const point_type &p, scalar_type ) mutable -> fct_result_type {
                return std::invoke( fct, p );
            };
        } else {
            static_assert( always_false_v< function_t >, "Boundary function must be callable as "
                                                         "f(point) or f(point, time)" );
        }
    }

    template < typename Function >
    static contact_gap_type
    _conv_gap( Function &&fct ) {
        using function_t = std::decay_t< Function >;
        if constexpr ( std::is_invocable_r_v< scalar_type,
                                              function_t &,
                                              point_type,
                                              static_vector< scalar_type, mesh_type::dimension >,
                                              scalar_type > ) {
            return contact_gap_type( std::forward< Function >( fct ) );
        } else if constexpr ( std::is_invocable_r_v<
                                  scalar_type,
                                  function_t &,
                                  point_type,
                                  static_vector< scalar_type, mesh_type::dimension > > ) {
            return [fct = std::forward< Function >( fct )](
                       point_type pt,
                       static_vector< scalar_type, mesh_type::dimension > n,
                       scalar_type ) -> scalar_type { return std::invoke( fct, pt, n ); };
        } else {
            static_assert( always_false_v< function_t >,
                           "Gap function must be callable as "
                           "gap(pt,n) or gap(pt,n,time)" );
        }
    }

    // 1) bool to know if a boundary condition is associated to the face
    // 2) type of boundary conditions
    // 3) boundary id of the face
    // 4) boundary function id of the face
    typedef std::vector< std::tuple< bool, size_t, size_t, size_t > > bnd_storage_type;
    bnd_storage_type m_faces_is_dirichlet;
    bnd_storage_type m_faces_is_neumann;
    bnd_storage_type m_faces_is_robin;
    std::vector< std::tuple< bool, size_t, size_t, int > > m_faces_is_contact;

    size_t m_dirichlet_faces, m_neumann_faces, m_robin_faces, m_contact_faces;

    scalar_type m_time;

    // search faces that have the boundary id "b_id"
    std::vector< size_t > search_faces( const size_t b_id ) const {
        std::vector< size_t > list_faces;

        for ( auto itor = m_msh.boundary_faces_begin(); itor != m_msh.boundary_faces_end();
              itor++ ) {
            const auto bfc = *itor;

            const auto face_id = m_msh.lookup( bfc );

            if ( m_msh.boundary_id( face_id ) == b_id ) {
                list_faces.push_back( face_id );
            }
        }

        list_faces.shrink_to_fit();

        if ( list_faces.empty() ) {
            throw std::runtime_error( "No faces finded for boundary " + std::to_string( b_id ) );
        }

        return list_faces;
    }

  public:
    BoundaryConditions() = delete;

    BoundaryConditions(const mesh_type &msh) : m_msh(msh), m_dirichlet_faces(0), m_neumann_faces(0), m_robin_faces(0), m_contact_faces(0),
                                               m_time(1.)
    {
        m_faces_is_dirichlet.assign(m_msh.faces_size(), std::make_tuple(false, NOTHING, 0, 0));
        m_faces_is_neumann.assign(m_msh.faces_size(), std::make_tuple(false, FREE, 0, 0));
        m_faces_is_robin.assign(m_msh.faces_size(), std::make_tuple(false, WHATEVER, 0, 0));
        m_faces_is_contact.assign(m_msh.faces_size(), std::make_tuple(false, NO_CONTACT, 0, -1));
    }

    inline static constexpr scalar_type default_time_marker =
        static_cast< scalar_type >( -123456789 );

    template < typename Function, typename FunctionGap >
    void
    addContactBC( size_t btype, size_t b_id, Function &&bcf, FunctionGap &&gap ) {

        const size_t bcf_id = m_contact_func.size();
        m_contact_func.emplace_back( std::forward< Function >( bcf ) );
        m_contact_gap.emplace_back( _conv_gap( std::forward< FunctionGap >( gap ) ) );

        const auto list_faces = search_faces(b_id);

        if ( list_faces.empty() ) {
            throw std::runtime_error( "List of faces is empty for ContactBC for b_id=" +
                                      std::to_string( b_id ) );
        }

        for (size_t face_id : list_faces)
        {
            m_faces_is_contact.at(face_id) = std::make_tuple(true, btype, b_id, bcf_id);
            m_contact_faces++;
        }
    }

    template < typename Function >
    void addDirichletEverywhere( Function &&bcf ) {
        const size_t bcf_id = m_dirichlet_func.size();

        m_dirichlet_func.emplace_back( _conv_fct( std::forward< Function >( bcf ) ) );

        for ( auto itor = m_msh.boundary_faces_begin(); itor != m_msh.boundary_faces_end();
              ++itor ) {
            const auto bfc = *itor;
            const size_t face_id = m_msh.lookup( bfc );

            m_faces_is_dirichlet.at( face_id ) =
                std::make_tuple( true, DIRICHLET, size_t { 0 }, bcf_id );

            ++m_dirichlet_faces;
        }
    }

    template < typename Function >
    void addRobinBC( size_t btype, size_t b_id, Function &&bcf ) {
        const size_t bcf_id = m_robin_func.size();

        m_robin_func.emplace_back( _conv_fct( std::forward< Function >( bcf ) ) );

        const auto list_faces = search_faces( b_id );

        if ( list_faces.empty() ) {
            throw std::runtime_error( "List of faces is empty for RobinBC for b_id=" +
                                      std::to_string( b_id ) );
        }

        for ( const size_t face_id : list_faces ) {
            m_faces_is_robin.at( face_id ) = std::make_tuple( true, btype, b_id, bcf_id );

            ++m_robin_faces;
        }
    }

    template < typename Function >
    void addDirichletBC( size_t btype, size_t b_id, Function &&bcf ) {
        const size_t bcf_id = m_dirichlet_func.size();

        m_dirichlet_func.emplace_back( _conv_fct( std::forward< Function >( bcf ) ) );

        const auto list_faces = search_faces( b_id );

        if ( list_faces.empty() ) {
            throw std::runtime_error( "List of faces is empty for DirichletBC for b_id=" +
                                      std::to_string( b_id ) );
        }

        for ( const size_t face_id : list_faces ) {
            m_faces_is_dirichlet.at( face_id ) = std::make_tuple( true, btype, b_id, bcf_id );

            ++m_dirichlet_faces;
        }
    }

    template < typename Function >
    void addNeumannBC( size_t btype, size_t b_id, Function &&bcf ) {
        const size_t bcf_id = m_neumann_func.size();

        m_neumann_func.emplace_back( _conv_fct( std::forward< Function >( bcf ) ) );

        const auto list_faces = search_faces( b_id );

        if ( list_faces.empty() ) {
            throw std::runtime_error( "List of faces is empty for NeumannBC for b_id=" +
                                      std::to_string( b_id ) );
        }

        for ( const size_t face_id : list_faces ) {
            m_faces_is_neumann.at( face_id ) = std::make_tuple( true, btype, b_id, bcf_id );

            ++m_neumann_faces;
        }
    }

    size_t
    nb_faces_boundary() const
    {
        return m_dirichlet_faces + m_neumann_faces + m_robin_faces + m_contact_faces;
    }

    size_t
    nb_faces_dirichlet() const
    {
        return m_dirichlet_faces;
    }

    size_t
    nb_faces_neumann() const
    {
        return m_neumann_faces;
    }

    size_t
    nb_faces_robin() const
    {
        return m_robin_faces;
    }
    size_t
    nb_faces_contact() const
    {
        return m_contact_faces;
    }

    bool
    is_dirichlet_face(const size_t face_i) const
    {
        return std::get<0>(m_faces_is_dirichlet.at(face_i));
    }

    bool
    is_dirichlet_face(const face_type& fc) const
    {
        return is_dirichlet_face(m_msh.lookup(fc));
    }

    bool
    is_neumann_face(const size_t face_i) const
    {
        return std::get<0>(m_faces_is_neumann.at(face_i));
    }

    bool
    is_neumann_face(const face_type& fc) const
    {
        return is_neumann_face(m_msh.lookup(fc));
    }

    bool
    is_robin_face(const size_t face_i) const
    {
        return std::get<0>(m_faces_is_robin.at(face_i));
    }

    bool
    is_robin_face(const face_type& fc) const
    {
        return is_robin_face(m_msh.lookup(fc));
    }

    bool
    is_contact_face(const size_t face_i) const
    {
        return std::get<0>(m_faces_is_contact.at(face_i));
    }

    bool
    is_contact_face(const face_type& fc) const
    {
        return is_contact_face(m_msh.lookup(fc));
    }

    size_t
    dirichlet_boundary_type(const size_t face_i) const
    {
        return std::get<1>(m_faces_is_dirichlet.at(face_i));
    }

    size_t
    dirichlet_boundary_type(const face_type& fc) const
    {
        return dirichlet_boundary_type(m_msh.lookup(fc));
    }

    size_t
    neumann_boundary_type(const size_t face_i) const
    {
        return std::get<1>(m_faces_is_neumann.at(face_i));
    }

    size_t
    neumann_boundary_type(const face_type& fc) const
    {
        return neumann_boundary_type(m_msh.lookup(fc));
    }

    size_t
    robin_boundary_type(const size_t face_i) const
    {
        return std::get<1>(m_faces_is_robin.at(face_i));
    }

    size_t
    robin_boundary_type(const face_type& fc) const
    {
        return robin_boundary_type(m_msh.lookup(fc));
    }

    size_t
    contact_boundary_type(const size_t face_i) const
    {
        return std::get<1>(m_faces_is_contact.at(face_i));
    }

    size_t
    contact_boundary_type(const face_type& fc) const
    {
        return contact_boundary_type(m_msh.lookup(fc));
    }

    size_t
    dirichlet_boundary_id(const size_t face_i) const
    {
        return std::get<2>(m_faces_is_dirichlet.at(face_i));
    }

    size_t
    dirichlet_boundary_id(const face_type& fc) const
    {
        return dirichlet_boundary_id(m_msh.lookup(fc));
    }

    size_t
    neumann_boundary_id(const size_t face_i) const
    {
        return std::get<2>(m_faces_is_neumann.at(face_i));
    }

    size_t
    neumann_boundary_id(const face_type& fc) const
    {
        return neumann_boundary_id(m_msh.lookup(fc));
    }

    size_t
    robin_boundary_id(const size_t face_i) const
    {
        return std::get<2>(m_faces_is_robin.at(face_i));
    }

    size_t
    robin_boundary_id(const face_type& fc) const
    {
        return robin_boundary_id(m_msh.lookup(fc));
    }

    size_t
    contact_boundary_id(const size_t face_i) const
    {
        return std::get<2>(m_faces_is_contact.at(face_i));
    }

    size_t
    contact_boundary_id(const face_type& fc) const
    {
        return contact_boundary_id( m_msh.lookup( fc ) );
    }

    bool
    cell_has_dirichlet_faces(const cell_type& cl) const
    {
        const auto fcs_id = faces_id(m_msh, cl);

        for (auto& fc_id : fcs_id)
        {
            if (is_dirichlet_face(fc_id))
            {
                return true;
            }
        }

        return false;
    }

    bool
    cell_has_robin_faces(const cell_type& cl) const
    {
        const auto fcs_id = faces_id(m_msh, cl);

        for (auto& fc_id : fcs_id)
        {
            if (is_robin_face(fc_id))
            {
                return true;
            }
        }

        return false;
    }

    bool
    cell_has_contact_faces(const cell_type& cl) const
    {
        const auto fcs_id = faces_id(m_msh, cl);

        for (auto& fc_id : fcs_id)
        {
            if (is_contact_face(fc_id))
            {
                return true;
            }
        }

        return false;
    }

    bool
    cell_has_neumann_faces(const cell_type& cl) const
    {
        const auto fcs_id = faces_id(m_msh, cl);

        for (auto& fc_id : fcs_id)
        {
            if (is_neumann_face(fc_id))
            {
                return true;
            }
        }

        return false;
    }

    size_t
    howmany_contact_faces(const cell_type& cl) const
    {
        const auto fcs_id = faces_id(m_msh, cl);
        size_t     nb  = 0;

        for (auto& fc_id : fcs_id)
        {
            if (is_contact_face(fc_id))
            {
                nb++;
            }
        }

        return nb;
    }

    size_t
    howmany_without_contact_faces(const cell_type& cl) const
    {
        return howmany_faces(m_msh, cl) - howmany_contact_faces(cl);
    }

    // In fact it returns the faces which have not a tag SIGNORINI
    std::vector<face_type>
    faces_without_contact(const cell_type& cl) const
    {
        const auto             fcs = faces(m_msh, cl);
        std::vector<face_type> ret;

        for (auto& fc : fcs)
        {
            if (contact_boundary_type(fc) == NO_CONTACT)
            {
                ret.push_back(fc);
            }
        }
        return ret;
    }

    // In fact it returns the faces which have not a tag SIGNORINI_CELL
    std::vector<face_type>
    faces_with_unknowns(const cell_type& cl) const
    {
        const auto             fcs = faces(m_msh, cl);
        std::vector<face_type> ret;

        for (auto& fc : fcs)
        {
            if (contact_boundary_type(fc) != SIGNORINI_CELL)
            {
                ret.push_back(fc);
            }
        }

        return ret;
    }

    // In fact it returns the faces which have a tag SIGNORINI
    std::vector<face_type>
    faces_with_contact(const cell_type& cl) const
    {
        const auto             fcs = faces(m_msh, cl);
        std::vector<face_type> ret;

        for (auto& fc : fcs)
        {
            if (contact_boundary_type(fc) != NO_CONTACT)
            {
                ret.push_back(fc);
            }
        }

        return ret;
    }

    auto
    dirichlet_boundary_func(const size_t face_i) const
    {
        return dirichlet_boundary_func(face_i, m_time);
    }

    auto
    dirichlet_boundary_func(const face_type &fc) const
    {
        return dirichlet_boundary_func(m_msh.lookup(fc));
    }

    auto dirichlet_boundary_func( const size_t face_i, scalar_type time ) const {
        if (!is_dirichlet_face(face_i))
        {
            throw std::logic_error("You want the Dirichlet function of face which is not a Dirichlet face");
        }

        const auto func = m_dirichlet_func.at(std::get<3>(m_faces_is_dirichlet.at(face_i)));

        auto rfunc = [func, time]( const point_type &p,
                                   scalar_type t = -default_time_marker ) -> auto {
            if ( std::abs( t + default_time_marker ) > 1e-6 ) {
                return func(p, t);
            }

            return func(p, time);
        };

        return rfunc;
    }

    auto dirichlet_boundary_func( const face_type &fc, scalar_type time ) const {
        return dirichlet_boundary_func(m_msh.lookup(fc), time);
    }

    auto neumann_boundary_func( const size_t face_i, scalar_type time ) const {
        if (!is_neumann_face(face_i))
        {
            throw std::logic_error("You want the Neumann function of face which is not a Neumann face");
        }

        const auto func = m_neumann_func.at(std::get<3>(m_faces_is_neumann.at(face_i)));

        auto rfunc = [func, time]( const point_type &p,
                                   scalar_type t = -default_time_marker ) -> auto {
            if ( std::abs( t + default_time_marker ) > 1e-6 ) {
                return func(p, t);
            }

            return func(p, time);
        };

        return rfunc;
    }

    auto
    neumann_boundary_func(const size_t face_i) const
    {
        return neumann_boundary_func(face_i, m_time);
    }

    auto neumann_boundary_func( const face_type &fc, scalar_type time ) const {
        return neumann_boundary_func(m_msh.lookup(fc), time);
    }

    auto
    neumann_boundary_func(const face_type &fc) const
    {
        return neumann_boundary_func(m_msh.lookup(fc));
    }

    auto
    robin_boundary_func(const size_t face_i) const
    {
        if (!is_robin_face(face_i))
        {
            throw std::logic_error("You want the Robin function of face which is not a Robin face");
        }

        const auto        func   = m_robin_func.at(std::get<3>(m_faces_is_robin.at(face_i)));
        const scalar_type time = m_time;

        auto rfunc = [func, time]( const point_type &p,
                                   scalar_type t = -default_time_marker ) -> auto {
            if ( std::abs( t + default_time_marker ) > 1e-6 ) {
                return func(p, t);
            }

            return func(p, time);
        };

        return rfunc;
    }

    auto
    robin_boundary_func(const face_type& fc) const
    {
        return robin_boundary_func(m_msh.lookup(fc));
    }

    auto
    contact_boundary_func(const size_t face_i) const
    {
        if (!is_contact_face(face_i))
        {
            throw std::logic_error("You want the contact function of a face which is not a conatact face");
        }

        const auto fid = std::get<3>(m_faces_is_contact.at(face_i));

        if (fid < 0)
        {
            throw std::logic_error("You want the contact function of a face which has not function");
        }

        return m_contact_func.at(fid);
    }

    auto
    contact_boundary_func(const face_type& fc) const
    {
        return contact_boundary_func(m_msh.lookup(fc));
    }

    auto contact_boundary_gap( const size_t face_i ) const {
        if ( !is_contact_face( face_i ) ) {
            throw std::logic_error(
                "You want the gap function of a face which is not a conatact face" );
        }

        const auto fid = std::get< 3 >( m_faces_is_contact.at( face_i ) );

        if ( fid < 0 ) {
            throw std::logic_error( "You want the gap function of a face which has not function" );
        }

        const auto func = m_contact_gap.at( fid );
        const auto time = m_time;

        return [func, time]( const point_type &p,
                             const static_vector< scalar_type, mesh_type::dimension > &n,
                             scalar_type t = -default_time_marker ) -> scalar_type {
            if ( std::abs( t + default_time_marker ) > 1e-6 )
                return func( p, n, t );

            return func( p, n, time );
        };
    }

    auto contact_boundary_gap( const face_type &fc ) const {
        return contact_boundary_gap( m_msh.lookup( fc ) );
    }

    void
    boundary_info() const
    {
        std::cout << "Number of boundary faces: " << nb_faces_boundary() << std::endl;
        std::cout << "including: " << std::endl;
        std::cout << " - Number of Dirichlet faces: " << nb_faces_dirichlet() << std::endl;
        std::cout << " - Number of Neumann faces: " << nb_faces_neumann() << std::endl;
        std::cout << " - Number of Robin faces: " << nb_faces_robin() << std::endl;
        std::cout << " - Number of Contact faces: " << nb_faces_contact() << std::endl;
    }

    size_t
    dirichlet_imposed_dofs(const size_t& face_id, const size_t face_degree) const
    {
        const size_t dimension     = mesh_type::dimension;
        const size_t num_face_dofs = priv::num_face_dofs<ScalarBoundary>::size(face_degree, dimension);

        if (is_dirichlet_face(face_id))
        {
            const size_t btype = dirichlet_boundary_type(face_id);

            return priv::imposed_dofs<ScalarBoundary>::dirichlet_imposed_dofs(btype, num_face_dofs, dimension);
        }

        return 0;
    }

    void setTime( scalar_type time ) { m_time = time; }

    void setTimeAsConst( scalar_type time ) const {
        const_cast<BoundaryConditions<MeshType, ScalarBoundary> *>(this)->m_time = time;
    }

    scalar_type getTime(void) const {
        return m_time;
    }
};

template<typename MeshType>
using scalar_boundary_conditions = BoundaryConditions<MeshType, true>;

template<typename MeshType>
using vector_boundary_conditions = BoundaryConditions<MeshType, false>;
} // end disk
