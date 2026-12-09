/*
 * spatial_operator.hpp : the u-independent, boundary-independent bulk.
 *
 * Owns the discretization (MeshDegreeInfo, LS: cell at k+1, faces at k) and
 * caches, per cell:
 *
 *     K[ci] = 2 mu gr.second + lam dr.second + 2 mu stab      (elasticity)
 *     G[ci] = gr.first                                        (gradrec)
 *     M[ci] = cell-block mass matrix                          (optional)
 *
 * Nitsche variants (hho_contact::trace_variant):
 *
 *   face : every face carries its own unknown u_F, and the contact
 *          conditions read that face trace.  
 *
 *   cell : Chouly-Ern-Pignet cell version.  The contact faces carry NO
 *          unknowns at all: they are flagged hasUnknowns(false) in the MeshDegreeInfo di
 *
 * contact_plus1 (face variant, hdg): the contact faces carry unknowns of
 * degree k+1 instead of k, as in the mechanics NonLinearSolver.
 */

#pragma once

#include <vector>
#include <functional>
#include <iostream>
#include <stdexcept>

#include "diskpp/methods/hho"
#include "diskpp/bases/bases.hpp"
#include "diskpp/adaptivity/adaptivity.hpp"

#include "hho_params.hpp"

namespace hho_contact {

template<typename Mesh>
class spatial_operator
{
public:
    using T           = typename Mesh::coordinate_type;
    using matrix_type = disk::dynamic_matrix<T>;
    using vector_type = disk::dynamic_vector<T>;
    using cell_type   = typename Mesh::cell_type;

    const Mesh&               msh;
    disk::MeshDegreeInfo<Mesh> di;

    size_t k;            // face degree
    size_t cell_deg;     // k+1 (hdg) or k (hho)
    size_t cbs;          // cell basis size
    T      mu, lam;

    trace_variant variant;   // face (default) or cell Nitsche version
    stabilization stab;
    bool          contact_plus1;   // contact faces at degree k+1

    std::vector<matrix_type> K;   // per-cell elasticity, full local dofs
    std::vector<matrix_type> G;   // per-cell gradient reconstruction
    std::vector<matrix_type> M;   // per-cell cell-block mass (empty if not requested)

    spatial_operator(const Mesh& m, size_t k_, T mu_, T lam_,
                     bool with_mass = false,
                     trace_variant variant_ = trace_variant::face,
                     std::function<bool(const typename Mesh::face_type&)>
                         is_contact_face = {},
                     stabilization stab_ = stabilization::hdg,
                     bool contact_plus1_ = false)
        : msh(m), di(make_degree_info(m, k_, stab_)), k(k_),
          cell_deg(equal_order(stab_) ? k_ : k_ + 1),
          mu(mu_), lam(lam_), variant(variant_), stab(stab_), contact_plus1(contact_plus1_)
    {
        if (stab != stabilization::hdg && variant == trace_variant::cell)
            throw std::invalid_argument("spatial_operator: stabilization = hho, none and none_eq are implemented for the face variant only");
        if (no_stab(stab) && contact_plus1)
            throw std::invalid_argument("spatial_operator: stabilization = none / none_eq is not combined with contact_face_degree = k+1");
        if (contact_plus1 && (variant != trace_variant::face || stab != stabilization::hdg || !is_contact_face))
            throw std::invalid_argument("spatial_operator: contact_face_degree = k+1 needs the face variant, "
                                        "stabilization = hdg and an is_contact_face predicate");

        constexpr size_t DIM = Mesh::dimension;
        cbs = disk::vector_basis_size(cell_deg, DIM, DIM); // cell basis size

        // is_contact_face is provided by the experiment.
        if (variant == trace_variant::cell && !is_contact_face)
            throw std::invalid_argument(
                "spatial_operator: cell variant needs an is_contact_face "
                "predicate to know which faces lose their unknowns");

        /* ---- cell variant: how many faces will not have DoF ---- */
        if (variant == trace_variant::cell)
        {
            size_t stripped = 0;
            for (auto& cl : msh)
                for (auto& fc : faces(msh, cl))
                    if (is_contact_face(fc) && di.hasUnknowns(msh, fc))
                    {
                        di.hasUnknowns(msh, fc, false);
                        stripped++;
                    }

            std::cout << "  cell variant: " << stripped
                      << " contact faces carry no unknowns"
                         " (displacement there is u_T|_F)\n";
        }

        if (contact_plus1)
        {
            size_t raised = 0;
            for (auto itor = msh.boundary_faces_begin(); itor != msh.boundary_faces_end(); itor++)
                if (is_contact_face(*itor))
                {
                    di.degree(msh, *itor, k + 1);
                    raised++;
                }
            std::cout << "  " << raised << " contact faces carry unknowns of degree k+1 = " << k + 1 << "\n";
        }

        const size_t nc = msh.cells_size();
        K.resize(nc);
        G.resize(nc);
        if (with_mass) M.resize(nc);

        size_t ci = 0;
        for (auto& cl : msh)
        {
            if (no_stab(stab))
            {
                rt_cell(cl, K[ci], G[ci]);
                if (with_mass)
                    M[ci] = disk::make_mass_matrix(msh, cl, disk::make_vector_monomial_basis(msh, cl, cell_deg));
                ci++;
                continue;
            }
            auto gr   = disk::make_matrix_hho_symmetric_gradrec(msh, cl, di);
            const matrix_type S = (stab == stabilization::hho)
                ? disk::make_vector_hho_stabilization(msh, cl,
                      disk::make_vector_hho_symmetric_laplacian(msh, cl, di).first, di)
                : disk::make_vector_hdg_stabilization(msh, cl, di);   // Lehrenfeld-Schoberl
            const matrix_type div = (variant == trace_variant::cell)
                                  ? cell_variant_divergence(cl)
                                  : disk::make_hho_divergence_reconstruction(msh, cl, di).second;

            K[ci] = 2.0*mu*gr.second + lam*div + 2.0*mu*S;
            G[ci] = gr.first;

            if (with_mass)
            {
                auto cb = disk::make_vector_monomial_basis(msh, cl, cell_deg);
                M[ci]  = disk::make_mass_matrix(msh, cl, cb);
            }
            ci++;
        }
    }

    static bool no_stab(stabilization s)     { return s == stabilization::none || s == stabilization::none_eq; }
    static bool equal_order(stabilization s) { return s == stabilization::hho || s == stabilization::none_eq; }

    /* none / none_eq: the symmetric gradient is reconstructed in RT^{k+2}, which lies in P^{k+2}, so the contact
     * terms read it in the P^{k+2} basis (grad degree k+2); the others keep grad degree k.                        */
    static disk::MeshDegreeInfo<Mesh> make_degree_info(const Mesh& m, size_t k_, stabilization s)
    {
        const size_t cd = equal_order(s) ? k_ : k_ + 1;
        return no_stab(s) ? disk::MeshDegreeInfo<Mesh>(m, cd, k_, k_ + 2) : disk::MeshDegreeInfo<Mesh>(m, cd, k_);
    }

    /* Stabilisation-free cell (triangles): G_RT in RT^{k+2}, copied exactly into the P^{k+2} symmetric-matrix basis,
     * and K = (2 mu eps + lam tr(eps) I, eps) with eps = G u, the same stress the Nitsche terms use.            */
    void rt_cell(const cell_type& cl, matrix_type& Kc, matrix_type& Gc) const
    {
        const size_t gd = k + 2;
        const auto   grt = disk::make_matrix_hho_symmetric_gradrec_RT(msh, cl, disk::hho_degree_info(cell_deg, k, gd));
        const auto   gbp = disk::make_sym_matrix_monomial_basis(msh, cl, gd);
        const auto   gbr = disk::make_sym_matrix_monomial_basis_RT(msh, cl, gd);
        const size_t np = gbp.size(), nr = gbr.size();

        matrix_type Mpp = matrix_type::Zero(np, np), Mpr = matrix_type::Zero(np, nr), Mtr = matrix_type::Zero(np, np);
        for (auto& qp : disk::integrate(msh, cl, 2 * gd))
        {
            const auto pp = gbp.eval_functions(qp.point());
            const auto rr = gbr.eval_functions(qp.point());
            for (size_t i = 0; i < np; i++)
            {
                for (size_t j = 0; j < np; j++)
                {
                    Mpp(i, j) += qp.weight() * pp[i].cwiseProduct(pp[j]).sum();
                    Mtr(i, j) += qp.weight() * pp[i].trace() * pp[j].trace();
                }
                for (size_t j = 0; j < nr; j++)
                    Mpr(i, j) += qp.weight() * pp[i].cwiseProduct(rr[j]).sum();
            }
        }
        Gc = Mpp.ldlt().solve(Mpr * grt.first);
        Kc = Gc.transpose() * (2.0 * mu * Mpp + lam * Mtr) * Gc;
    }

    /* libdiskpp's divergence reconstruction drops a face without unknowns, i.e. takes v_F = 0
     * there; the cell variant needs v_F = v_T|_F, as the gradient reconstruction does.     */
    matrix_type cell_variant_divergence(const cell_type& cl) const
    {
        const auto  ci = di.cellDegreeInfo(msh, cl);
        const auto  sb = disk::make_scalar_monomial_basis(msh, cl, ci.grad_degree());
        const auto  cb = disk::make_vector_monomial_basis(msh, cl, cell_deg);
        matrix_type rhs = disk::make_hho_divergence_reconstruction_rhs(msh, cl, ci);

        for (auto& fc : faces(msh, cl))
        {
            if (di.hasUnknowns(msh, fc))
                continue;
            const auto n = normal(msh, cl, fc);
            for (auto& qp : integrate(msh, fc, cell_deg + ci.grad_degree()))
                rhs.leftCols(cbs) += qp.weight() * sb.eval_functions(qp.point())
                                   * (cb.eval_functions(qp.point()) * n).transpose();
        }

        const matrix_type mass = disk::make_mass_matrix(msh, cl, sb);
        return rhs.transpose() * mass.ldlt().solve(rhs);
    }

    size_t num_cells() const { return msh.cells_size(); }

    size_t faces_dofs(const cell_type& cl) const
    {
        return disk::vector_faces_dofs(msh, cl, di);
    }

    size_t total_dofs(const cell_type& cl) const
    {
        return cbs + faces_dofs(cl);
    }
};

} // end namespace hho_contact
