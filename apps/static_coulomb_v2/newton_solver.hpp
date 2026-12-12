#pragma once

#include <vector>
#include <utility>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
#include <string>
#include <limits>
#include <algorithm>

#include "diskpp/methods/hho"
#include "diskpp/solvers/direct_solvers.hpp"

#include "spatial_operator.hpp"
#include "contact_composer.hpp"
#include "hho_params.hpp"

namespace hho_contact {

template<typename T>
struct hho_state
{
    std::vector<disk::dynamic_vector<T>> cells;
    disk::dynamic_vector<T>              faces;
};

/* Per-solve iteration record, filled by solve()    */
struct solve_stats
{
    bool                converged   = false;
    size_t              picard_iters = 0;   // outer fixed-point passes
    size_t              newton_total = 0;   // sum over all passes
    std::vector<size_t> newton_per_picard;  // one entry per Picard pass
    size_t              newton_max    = 0;
    size_t              newton_failed = 0;  // passes whose inner Newton did not converge
    double              picard_abs_err = 0.0, picard_rel_err = 0.0;   // last pass
    double              solve_seconds  = 0.0;
    size_t              pardiso_failures = 0;   // solves redone with SparseLU
    size_t              damped_steps     = 0;   // Newton steps shortened by the line search
    std::string         linear_solver;
    std::string         failure_reason;     // empty when converged
};

template<typename Mesh>
class NewtonSolver
{
public:
    using T           = typename Mesh::coordinate_type;
    using matrix_type = disk::dynamic_matrix<T>;
    using vector_type = disk::dynamic_vector<T>;
    using cell_type   = typename Mesh::cell_type;
    using bc_type     = disk::vector_boundary_conditions<Mesh>;

    using assembler_type =
        decltype(disk::make_vector_primal_hho_assembler(
                     std::declval<const Mesh&>(),
                     std::declval<const disk::MeshDegreeInfo<Mesh>&>(),
                     std::declval<const bc_type&>()));

private:
    const spatial_operator<Mesh>& op;
    const ContactTerms<Mesh>&     ct;
    const bc_type&                bnd;        // state gather (loads, faces)
    const bc_type&                bnd_incr;   // increment assembly / scatter

    assembler_type assembler;

    std::vector<matrix_type> A;    // K - consistency + linear penalties   (cached)
    std::vector<vector_type> L;    // body + Neumann loads                 (cached)
    std::vector<matrix_type> AL;   // per-iteration condensation storage
    std::vector<vector_type> bL;

    enum class abort_kind { none, solver_breakdown, non_finite, wall_time };
    abort_kind abort_ = abort_kind::none;
    size_t     pardiso_failures_ = 0;
    size_t     damped_steps_     = 0;
    std::chrono::steady_clock::time_point t_start_;

public:
    template<typename BodyF>
    NewtonSolver(const spatial_operator<Mesh>& op_,
                 const ContactTerms<Mesh>&     ct_,
                 const bc_type& bnd_state, const bc_type& bnd_increment,
                 BodyF&& body)
        : op(op_), ct(ct_), bnd(bnd_state), bnd_incr(bnd_increment),
          assembler(disk::make_vector_primal_hho_assembler(op_.msh, op_.di,
                                                           bnd_state))
    {
        const size_t nc = op.num_cells();
        A.resize(nc); L.resize(nc); AL.resize(nc); bL.resize(nc);

        size_t ci = 0;
        for (auto& cl : op.msh)
        {
            // ---- constant system matrix: every linear term leaves the loop
            A[ci] = op.K[ci]
                    - ct.consistency(cl, ci)
                    + ct.linear_jacobian(cl, ci);

            // ---- loads
            auto cb = disk::make_vector_monomial_basis(op.msh, cl, op.cell_deg);
            L[ci]   = vector_type::Zero(op.total_dofs(cl));
            L[ci].head(op.cbs) = disk::make_rhs(op.msh, cl, cb, body);

            size_t ofs = op.cbs;
            for (auto& fc : disk::faces(op.msh, cl))
            {
                const auto   fdi = op.di.degreeInfo(op.msh, fc);
                const size_t nfd = disk::vector_face_dofs(op.msh, fdi);
                if (bnd.is_neumann_face(fc))
                {
                    auto fb = disk::make_vector_monomial_basis(op.msh, fc,
                                                               fdi.degree());
                    L[ci].segment(ofs, nfd) += disk::make_rhs(op.msh, fc, fb,
                        bnd.neumann_boundary_func(op.msh.lookup(fc)));
                }
                ofs += nfd;
            }
            ci++;
        }
    }

    size_t condensed_dofs() const { return assembler.LHS.rows(); }

    // ---- state ----------------------------------------------------------
    hho_state<T> make_state() const
    {
        hho_state<T> st;
        st.cells.assign(op.num_cells(), vector_type::Zero(op.cbs));
        st.faces = vector_type::Zero(assembler.LHS.rows());
        return st;
    }

    // ---- assemble the local DOF solution (uT,uF) ------------------------
    vector_type gather(const cell_type& cl, size_t ci,
                       const hho_state<T>& st) const
    {
        vector_type u = vector_type::Zero(A[ci].rows());
        u.head(op.cbs) = st.cells[ci];
        vector_type uF = assembler.take_local_solution(op.msh, cl, bnd, st.faces);
        u.tail(uF.size()) = uF;
        return u;
    }

    /* L2 projection of a vector field onto the cell and face unknowns (the face mass
     * matrices go through the assembler for its numbering); Dirichlet faces keep their data. */
    template<typename Field>
    hho_state<T> interpolate(const Field& field)
    {
        hho_state<T> st = make_state();
        assembler.initialize();
        size_t ci = 0;
        for (auto& cl : op.msh)
        {
            auto cb = disk::make_vector_monomial_basis(op.msh, cl, op.cell_deg);
            const matrix_type MT = disk::make_mass_matrix(op.msh, cl, cb);
            st.cells[ci] = MT.ldlt().solve(disk::make_rhs(op.msh, cl, cb, field));

            const size_t nF = op.total_dofs(cl) - op.cbs;
            matrix_type MF = matrix_type::Zero(nF, nF);
            vector_type bF = vector_type::Zero(nF);
            size_t ofs = 0;
            for (auto& fc : disk::faces(op.msh, cl))
            {
                const auto   fdi = op.di.degreeInfo(op.msh, fc);
                const size_t nfd = disk::vector_face_dofs(op.msh, fdi);
                if (nfd > 0)
                {
                    auto fb = disk::make_vector_monomial_basis(op.msh, fc, fdi.degree());
                    MF.block(ofs, ofs, nfd, nfd) = disk::make_mass_matrix(op.msh, fc, fb);
                    bF.segment(ofs, nfd)         = disk::make_rhs(op.msh, fc, fb, field);
                }
                ofs += nfd;
            }
            assembler.assemble(op.msh, cl, bnd_incr, MF, bF);
            ci++;
        }
        assembler.finalize();
        if (disk::solvers::sparse_lu(assembler.LHS, assembler.RHS, st.faces, disk::solvers::direct_solver::sparselu)
            != disk::solvers::direct_solver_status::ok)
            throw std::runtime_error("interpolate: face projection failed");
        return st;
    }

    // ---- driver entry point ---------------------------------------------
    bool solve(hho_state<T>& st, const solver_opts& o)
    {
        solve_stats stats;
        return solve(st, o, stats);
    }

    bool solve(hho_state<T>& st, const solver_opts& o, solve_stats& stats)
    {
        stats = solve_stats{};
        const auto t_start = std::chrono::steady_clock::now();
        t_start_ = t_start;
        abort_ = abort_kind::none;
        pardiso_failures_ = 0;
        damped_steps_     = 0;

        if (!ct.needs_picard())
        {
            size_t nit = 0;
            const bool ok = newton_loop(st, nullptr, o, nit);
            stats.converged    = ok;
            stats.picard_iters = 1;
            stats.newton_total = nit;
            stats.newton_per_picard = { nit };
            stats.newton_max    = nit;
            stats.newton_failed = ok ? 0 : 1;
            finish_stats(stats, o, t_start);
            if (!ok) std::cout << "ERROR: " << stats.failure_reason << ", stopping\n";

            report_summary(stats, ok, T(0), o, t_start, /* picard = */ false);
            return ok;
        }

        // ---- Picard on the frozen Coulomb threshold ----------------------
        hho_state<T> frozen = st;
        size_t total_newton = 0;
        size_t newton_failed = 0;
        size_t fail_streak  = 0;
        bool   picard_ok    = false;
        T      last_pdiff   = T(0);

        for (size_t pit = 0; pit < o.max_picard; pit++)
        {
            std::cout << "\n*** Picard pass " << pit << " ***\n";
            if (o.newton_cold_start) st = make_state();
            size_t nit = 0;
            const bool newton_ok = newton_loop(st, &frozen, o, nit);
            total_newton += nit;
            stats.newton_per_picard.push_back(nit);

            T diff2 = (st.faces - frozen.faces).squaredNorm();
            T norm2 = st.faces.squaredNorm();
            for (size_t ci = 0; ci < st.cells.size(); ci++)
            {
                diff2 += (st.cells[ci] - frozen.cells[ci]).squaredNorm();
                norm2 += st.cells[ci].squaredNorm();
            }
            const T abs_err = std::sqrt(diff2);
            const T rel_err = abs_err / (std::sqrt(norm2) + 1e-14);

            if (!newton_ok) newton_failed++;
            fail_streak = (!newton_ok && nit >= o.max_newton) ? fail_streak + 1 : 0;
            last_pdiff = abs_err;
            stats.picard_abs_err = abs_err;
            stats.picard_rel_err = rel_err;

            {
                std::ios::fmtflags pf(std::cout.flags());
                const auto pprec = std::cout.precision();
                std::cout << "Picard " << pit
                          << ": |u - u_picard| = " << std::scientific
                          << std::setprecision(5) << abs_err
                          << "   relative = " << rel_err
                          << "   (inner Newton: " << nit << " iters, "
                          << (newton_ok ? "converged" : "NOT converged") << ")\n";
                std::cout.flags(pf);
                std::cout.precision(pprec);
            }

            frozen = st;

            if (abort_ != abort_kind::none) break;
            if (!std::isfinite(abs_err)) { abort_ = abort_kind::non_finite; break; }
            // checked before the Picard test, so a failed inner Newton is never accepted
            if (o.max_newton_fail_streak > 0 && fail_streak >= o.max_newton_fail_streak)
            {
                stats.failure_reason = (o.max_newton_fail_streak == 1)
                    ? "inner Newton reached max_newton = " + std::to_string(o.max_newton)
                      + " in Picard pass " + std::to_string(pit)
                    : "inner Newton hit max_newton = " + std::to_string(o.max_newton) + " in "
                      + std::to_string(fail_streak)
                      + " consecutive Picard passes (stopped by max_newton_fail_streak)";
                std::cout << "ERROR: " << stats.failure_reason << ", stopping\n";
                break;
            }

            const bool picard_small = abs_err < o.tol_picard || rel_err < o.tol_picard_rel;
            if (picard_small && (newton_ok || !o.picard_newton_check)) { picard_ok = true; break; }
        }

        stats.converged    = picard_ok;
        stats.picard_iters = stats.newton_per_picard.size();
        stats.newton_total = total_newton;
        stats.newton_failed = newton_failed;
        for (auto n : stats.newton_per_picard)
            stats.newton_max = std::max(stats.newton_max, n);
        if (!picard_ok && stats.failure_reason.empty()
            && abort_ == abort_kind::none)
            stats.failure_reason = "Picard cap reached (max_picard = "
                + std::to_string(o.max_picard) + "); inner Newton not converged in "
                + std::to_string(newton_failed) + " of "
                + std::to_string(stats.picard_iters) + " passes";
        finish_stats(stats, o, t_start);

        report_summary(stats, picard_ok, last_pdiff, o, t_start,
                       /* picard = */ true, newton_failed);
        return picard_ok;
    }

private:
    void finish_stats(solve_stats& stats, const solver_opts& o,
                      std::chrono::steady_clock::time_point t_start) const
    {
        switch (abort_)
        {
        case abort_kind::solver_breakdown:
            stats.failure_reason = "linear solver breakdown (PARDISO and SparseLU both failed)";
            break;
        case abort_kind::non_finite:
            stats.failure_reason = "non-finite increment (NaN/Inf)";
            break;
        case abort_kind::wall_time:
            stats.failure_reason = "wall-time limit max_wall_seconds = "
                + std::to_string(o.max_wall_seconds) + " s reached";
            break;
        default: break;
        }
        if (stats.converged) stats.failure_reason.clear();
        else if (stats.failure_reason.empty())
            stats.failure_reason = "inner Newton not converged (max_newton = "
                + std::to_string(o.max_newton) + ")";

        stats.pardiso_failures = pardiso_failures_;
        stats.damped_steps     = damped_steps_;
#ifdef HAVE_PARDISO
        stats.linear_solver = "PARDISO";
        if (pardiso_failures_ > 0)
            stats.linear_solver += " (SparseLU fallback on "
                + std::to_string(pardiso_failures_) + " solves)";
#else
        stats.linear_solver = "SparseLU";
#endif
        stats.solve_seconds = std::chrono::duration<double>(
                                  std::chrono::steady_clock::now() - t_start).count();
    }
    /* Closing block, in the style of
     * libdiskpp mechanics/NewtonSolver :: SolverInfo::printInfo().       */
    void report_summary(const solve_stats& stats, bool ok, T last_pdiff,
                        const solver_opts& o,
                        std::chrono::steady_clock::time_point t_start,
                        bool picard, size_t newton_failed = 0) const
    {
        const double secs = std::chrono::duration<double>(
                                std::chrono::steady_clock::now() - t_start).count();

        std::ios::fmtflags f(std::cout.flags());
        const auto prec = std::cout.precision();

        std::cout << "\n";
        std::cout << "------------------------------------------------------- \n";
        std::cout << "Summaring: \n";

        if (picard)
        {
            std::cout << "Total Newton's iterations: " << stats.newton_total
                      << " in " << stats.picard_iters << " Picard passes\n";
            std::cout << "Picard: " << (ok ? "converged" : "NOT converged")
                      << "   |u - u_picard| = " << std::scientific
                      << std::setprecision(5) << last_pdiff
                      << "   (tol " << o.tol_picard << ")\n";
            std::cout << "Newton: "
                      << (stats.picard_iters - newton_failed) << " of "
                      << stats.picard_iters << " passes converged";
            if (newton_failed > 0)
                std::cout << "   <-- " << newton_failed
                          << " pass(es) hit max_newton = " << o.max_newton;
            std::cout << "\n";
        }
        else
        {
            std::cout << "Total Newton's iterations: " << stats.newton_total
                      << "\n";
            std::cout << "Newton: " << (ok ? "converged" : "NOT converged")
                      << "   (tol " << std::scientific << std::setprecision(5)
                      << o.tol_newton << ", max_newton = " << o.max_newton
                      << ")\n";
        }

        std::cout << "Total time to solve the problem: " << std::fixed
                  << std::setprecision(3) << secs << " sec\n";
        std::cout << "------------------------------------------------------- \n";
        std::cout << " \n";

        std::cout.flags(f);
        std::cout.precision(prec);
    }

public:

private:
    /* What one Newton step reports back: the increment it applied, the
     * state norm it applied it to, and the residual norm it was formed
     * from (i.e. the residual AT the incoming iterate).                  */
    struct step_info { T du; T u; T residual; T alpha; };

    /* l2 norm of the full residual: cell rows, plus face rows summed over
     * the cells sharing the face; Dirichlet faces are left out.          */
    T residual_norm(const hho_state<T>& st, const hho_state<T>* frozen) const
    {
        std::vector<vector_type> rf(op.msh.faces_size());
        T r2 = 0;
        size_t ci = 0;
        for (auto& cl : op.msh)
        {
            const vector_type u_loc = gather(cl, ci, st);
            matrix_type J = matrix_type::Zero(u_loc.size(), u_loc.size());
            vector_type R = A[ci]*u_loc - L[ci];
            if (ct.has_nonlinear())
                ct.accumulate_nonlinear(cl, ci, u_loc,
                                        frozen ? gather(cl, ci, *frozen) : u_loc, J, R);
            r2 += R.head(op.cbs).squaredNorm();

            size_t ofs = op.cbs;
            for (auto& fc : disk::faces(op.msh, cl))
            {
                const size_t nfd = disk::vector_face_dofs(op.msh, op.di.degreeInfo(op.msh, fc));
                const size_t fid = op.msh.lookup(fc);
                if (!bnd_incr.is_dirichlet_face(fid))
                {
                    if (rf[fid].size() == 0) rf[fid] = R.segment(ofs, nfd);
                    else                     rf[fid] += R.segment(ofs, nfd);
                }
                ofs += nfd;
            }
            ci++;
        }
        for (const auto& r : rf) r2 += r.squaredNorm();
        return std::sqrt(r2);
    }

    /* Backtracking: halve the step until |R(u + a du)| <= (1 - 1e-4 a) |R(u)|;
     * after 10 halvings keep the trial with the smallest residual.        */
    T line_search(const hho_state<T>& st, const hho_state<T>* frozen,
                  const std::vector<vector_type>& du_cells, const vector_type& du_faces) const
    {
        const T r0 = residual_norm(st, frozen);
        T a = 1, best_a = 1, best_r = std::numeric_limits<T>::infinity();
        hho_state<T> trial = st;
        for (size_t ls = 0; ls <= 10; ls++, a *= 0.5)
        {
            for (size_t i = 0; i < du_cells.size(); i++)
                trial.cells[i] = st.cells[i] + a * du_cells[i];
            trial.faces = st.faces + a * du_faces;
            const T r = residual_norm(trial, frozen);
            if (r < best_r) { best_r = r; best_a = a; }
            if (r <= (1 - 1e-4 * a) * r0) return a;
        }
        return best_a;
    }

    /* One condensed Newton step. */
    step_info step(hho_state<T>& st, const hho_state<T>* frozen, bool use_line_search)
    {
        const bool nonlin = ct.has_nonlinear();

        assembler.initialize();

        size_t ci = 0;
        for (auto& cl : op.msh)
        {
            vector_type u_loc = gather(cl, ci, st);

            matrix_type J = A[ci];
            vector_type R = A[ci]*u_loc - L[ci];

            if (nonlin)
            {
                // Coulomb reads p; everyone else ignores it, so avoid a
                // second gather unless an outer iteration is running.
                if (frozen)
                {
                    vector_type p_loc = gather(cl, ci, *frozen);
                    ct.accumulate_nonlinear(cl, ci, u_loc, p_loc, J, R);
                }
                else
                    ct.accumulate_nonlinear(cl, ci, u_loc, u_loc, J, R);
            }

            vector_type negR = -R;
            if (op.variant == trace_variant::cell)
            {
                // the cell trace makes J_TT non-symmetric; the library condensation uses LDLT
                const size_t nT = op.cbs, nF = J.rows() - nT;
                const auto   lu = J.topLeftCorner(nT, nT).partialPivLu();
                AL[ci] = lu.solve(J.topRightCorner(nT, nF));
                bL[ci] = lu.solve(negR.head(nT));
                const matrix_type AC = J.bottomRightCorner(nF, nF) - J.bottomLeftCorner(nF, nT) * AL[ci];
                const vector_type bC = negR.tail(nF) - J.bottomLeftCorner(nF, nT) * bL[ci];
                assembler.assemble(op.msh, cl, bnd_incr, AC, bC);
            }
            else
            {
                auto scT = disk::make_vector_static_condensation_withMatrix(
                               op.msh, cl, op.di, J, negR);
                auto sc  = std::get<0>(scT);
                AL[ci]   = std::get<1>(scT);
                bL[ci]   = std::get<2>(scT);
                assembler.assemble(op.msh, cl, bnd_incr, sc.first, sc.second);
            }
            ci++;
        }
        assembler.finalize();

        /* Residual of the system actually being solved: the assembled rhs
         * is the CONDENSED -R, with the Dirichlet rows already eliminated.
         * The raw per-cell R is not usable here -- it still carries the
         * Dirichlet reactions, which are large and never vanish.         */
        const T res_norm = assembler.RHS.norm();

        using disk::solvers::direct_solver_status;
        vector_type du_faces = vector_type::Zero(assembler.LHS.rows());
#ifdef HAVE_PARDISO
        auto lin_status = disk::solvers::sparse_lu(assembler.LHS, assembler.RHS, du_faces,
                                 disk::solvers::direct_solver::pardiso);
        if (lin_status != direct_solver_status::ok)
        {
            pardiso_failures_++;
            std::cout << "  PARDISO failed, retrying with SparseLU\n";
            du_faces.setZero();
            lin_status = disk::solvers::sparse_lu(assembler.LHS, assembler.RHS, du_faces,
                                 disk::solvers::direct_solver::sparselu);
        }
#else
        auto lin_status = disk::solvers::sparse_lu(assembler.LHS, assembler.RHS, du_faces,
                                 disk::solvers::direct_solver::sparselu);
#endif
        if (lin_status != direct_solver_status::ok)
        {
            abort_ = abort_kind::solver_breakdown;
            return { std::numeric_limits<T>::quiet_NaN(), st.faces.norm(), res_norm, T(1) };
        }

        std::vector<vector_type> du_cells(op.num_cells());
        ci = 0;
        for (auto& cl : op.msh)
        {
            vector_type duF = assembler.take_local_solution(op.msh, cl,
                                                             bnd_incr, du_faces);
            du_cells[ci] = bL[ci] - AL[ci]*duF;
            ci++;
        }

        const T alpha = use_line_search ? line_search(st, frozen, du_cells, du_faces) : T(1);
        for (size_t i = 0; i < du_cells.size(); i++)
            st.cells[i] += alpha * du_cells[i];
        st.faces += alpha * du_faces;

        return { du_faces.norm(), st.faces.norm(), res_norm, alpha };
    }

    // ---- reporting, after libdiskpp mechanics/NewtonSolver -------------
    static void table_rule()
    {
        std::cout << "------------------------------------------------------"
                     "---------------------\n";
    }

    static void table_header()
    {
        table_rule();
        std::cout << "| Iteration | Norme l2 incr | Relative incr |  "
                     "Residual l2  | Relative res  |\n";
        table_rule();
    }

    static void table_row(size_t iter, T incr, T rel_incr, T res, T rel_res)
    {
        std::ios::fmtflags f(std::cout.flags());
        const auto prec = std::cout.precision();
        std::cout.precision(5);
        std::cout.setf(std::iostream::scientific, std::iostream::floatfield);

        std::string s_iter = "   " + std::to_string(iter) + "            ";
        s_iter.resize(9);

        std::cout << "| " << s_iter << " |   " << incr
                  << " |   " << rel_incr
                  << " |   " << res
                  << " |   " << rel_res << " |\n";
        std::cout.flags(f);
        std::cout.precision(prec);
    }

    bool newton_loop(hho_state<T>& st, const hho_state<T>* frozen,
                     const solver_opts& o, size_t& nit)
    {
        T res0 = 0;
        table_header();

        for (nit = 0; nit < o.max_newton; nit++)
        {
            const auto si = step(st, frozen, o.newton_line_search);

            const T abs_err = si.du;
            const T rel_err = si.du / (si.u + 1e-14);

            if (nit == 0) res0 = si.residual;
            const T rel_res = (res0 > 1e-30) ? si.residual / res0 : T(1);

            table_row(nit, abs_err, rel_err, si.residual, rel_res);
            if (si.alpha < T(1))
            {
                damped_steps_++;
                std::cout << "  line search: step scaled by " << si.alpha << "\n";
            }

            if (abort_ == abort_kind::none && !std::isfinite(abs_err))
                abort_ = abort_kind::non_finite;
            if (abort_ == abort_kind::none && o.max_wall_seconds > 0.0
                && std::chrono::duration<double>(std::chrono::steady_clock::now()
                                                 - t_start_).count() > o.max_wall_seconds)
                abort_ = abort_kind::wall_time;

            // absolute OR relative: whichever is looser at the current scale
            if (abort_ == abort_kind::none
                && (abs_err < o.tol_newton || rel_err < o.tol_newton_rel))
            { nit++; table_rule(); return true; }

            if (abort_ != abort_kind::none) { nit++; table_rule(); return false; }
        }
        table_rule();
        return false;
    }
};

} // end namespace hho_contact
