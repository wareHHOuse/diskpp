/*
 * experiment.hpp : where a benchmark is set up.
 *
 * Experiment owns Params and the mesh, and wires the pipeline in run():
 *
 *     build_mesh -> setup_bc -> spatial_operator -> ContactTerms
 *       -> NewtonSolver -> solve -> ContactReport
 */

#pragma once

#include <string>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <filesystem>
#include <map>
#include <iostream>
#include <fstream>
#include <vector>
#include <utility>
#include <chrono>
#include <ctime>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <fcntl.h>
#include <unistd.h>
#include <sys/file.h>
#include <sys/stat.h>

#include "hho_params.hpp"
#include "spatial_operator.hpp"
#include "contact_composer.hpp"
#include "newton_solver.hpp"
#include "contact_report.hpp"

namespace hho_contact {

template<typename Mesh>
class Experiment
{
public:
    using T       = typename Mesh::coordinate_type;
    using bc_type = disk::vector_boundary_conditions<Mesh>;

    Params prm;
    Mesh   msh;

    virtual ~Experiment() = default;

    size_t signorini_tag() const
    {
        return prm.variant == trace_variant::cell ? disk::SIGNORINI_CELL
                                                  : disk::SIGNORINI_FACE;
    }

    // ---- the four hooks a benchmark implements --------------------------
    virtual std::string name() const = 0;

    virtual void build_mesh() = 0;

    struct bc_wiring
    {
        const bc_type* state;     // assembler + state gather (real loads)
        const bc_type* incr;      // increment assembly       (zero loads)
        const bc_type* contact;   // which faces the report treats as contact
    };
    virtual bc_wiring setup_bc() = 0;

    virtual void setup_terms(ContactTerms<Mesh>& ct) = 0;

    virtual std::string mesh_source() const
    {
        return prm.mesh_path.empty()
             ? "built-in mesher, level " + std::to_string(prm.mesh_level)
             : prm.mesh_path;
    }

    /* Filename stem encoding the case:
     *     <name>_L<level>_k<k>_g<gamma0>_th<theta>_F<F>_<variant>
     * gamma0 is formatted compactly (e.g. 1e+03 -> g1e3).                 */
    std::string case_tag() const
    {
        std::ostringstream g;
        g << std::scientific << std::setprecision(0) << prm.gamma_0; // e.g. 1e+03
        std::string gs = g.str();
        gs.erase(std::remove(gs.begin(), gs.end(), '+'), gs.end());   // 1e03
        // strip leading zero in exponent: 1e03 -> 1e3
        auto epos = gs.find('e');
        if (epos != std::string::npos)
            while (epos + 1 < gs.size() && gs[epos+1] == '0' && epos + 2 < gs.size())
                gs.erase(epos + 1, 1);
        auto compact = [](double v) { std::ostringstream o; o << v; return o.str(); };
        return name() + "_L" + std::to_string(prm.mesh_level)
                      + "_k" + std::to_string(prm.k)
                      + "_g" + gs
                      + "_th" + compact(prm.theta)
                      + "_F" + compact(prm.friction)
                      + (prm.variant == trace_variant::cell ? "_cell" : "_face")
                      + (prm.gamma_absolute ? "_gabs" : "")
                      + (prm.tresca ? "_tresca" : "")
                      + (prm.stab == stabilization::hho ? "_hho" : "")
                      + (prm.stab == stabilization::none ? "_nostab" : "")
                      + (prm.stab == stabilization::none_eq ? "_nostabeq" : "")
                      + (prm.contact_face_plus1 ? "_cfk1" : "")
                      + (prm.opts.newton_line_search ? "_ls" : "")
                      + (prm.opts.newton_cold_start ? "_cs" : "")
                      + (prm.init_scale != 0.0 ? "_init" + compact(prm.init_scale) : "");
    }

    /* <output_root>/<experiment>, created together with its paraview/
     * subdirectory; experiment defaults to name().                        */
    std::filesystem::path experiment_dir() const
    {
        namespace fs = std::filesystem;
        const fs::path dir = fs::path(prm.output_root)
                           / (prm.experiment.empty() ? name() : prm.experiment);
        std::error_code ec;
        fs::create_directories(dir / "paraview", ec);   // no-op if it already exists
        if (ec)
            std::cout << "  warning: could not create " << dir / "paraview"
                      << " (" << ec.message() << ")\n";
        return dir;
    }

    /* Output path stems.  CSV and JSON go to <experiment>/<case_tag>,
     * VTU and PVD to <experiment>/paraview/<case_tag>.                    */
    std::string output_stem() const
    {
        return (experiment_dir() / case_tag()).string();
    }

    std::string paraview_stem() const
    {
        return (experiment_dir() / "paraview" / case_tag()).string();
    }

    /* Model-specific output; default dispatches on the term list.        */
    virtual void report(const ContactReport<Mesh>& rep,
                        const hho_state<T>& st,
                        bool coulomb_mode)
    {
        const std::string stem = output_stem();
        const std::string pv   = paraview_stem();
        rep.write_bulk(pv, st);
        if (coulomb_mode)
        {
            rep.write_coulomb(pv, st, prm.friction);
            rep.write_csv(stem + "_contact.csv", st, prm.friction, /*coulomb=*/true);
        }
        else
        {
            rep.write_tresca(pv, st, prm.friction);
            rep.write_csv(stem + "_contact.csv", st, prm.friction, /*coulomb=*/false);
        }
        disk::write_pvd(pv + ".pvd", {case_tag() + ".vtu", case_tag() + "_contact.vtu"});
    }

    // ---- run metadata: <experiment>/<case_tag>.json and runs.csv --------
    using field_list = std::vector<std::pair<std::string, std::string>>;   // key, JSON literal

    static std::string json_str(const std::string& s)
    {
        std::string o = "\"";
        for (char c : s)
        {
            if (c == '"' || c == '\\') o += '\\';
            o += c;
        }
        return o + "\"";
    }

    static std::string json_num(double v)
    {
        if (!std::isfinite(v)) return "null";
        std::ostringstream o;
        o << std::setprecision(12) << v;
        return o.str();
    }

    static std::string shell_out(const std::string& cmd)
    {
        std::string out;
        if (FILE* p = popen(cmd.c_str(), "r"))
        {
            char buf[256];
            while (fgets(buf, sizeof buf, p)) out += buf;
            pclose(p);
        }
        while (!out.empty() && std::isspace(static_cast<unsigned char>(out.back())))
            out.pop_back();
        return out;
    }

    static void write_json(const std::string& path, const field_list& f)
    {
        std::ofstream ofs(path);
        ofs << "{\n";
        for (size_t i = 0; i < f.size(); i++)
            ofs << "  " << json_str(f[i].first) << ": " << f[i].second
                << (i + 1 < f.size() ? ",\n" : "\n");
        ofs << "}\n";
    }

    /* One row per run; the header is written by whichever run creates the
     * file, and flock keeps concurrent runs from interleaving rows.       */
    static void append_runs_csv(const std::string& path, const field_list& f)
    {
        std::string header, row;
        for (size_t i = 0; i < f.size(); i++)
        {
            std::string v = f[i].second;
            if (v.size() >= 2 && v.front() == '"') v = v.substr(1, v.size() - 2);
            if (v == "null") v.clear();
            if (v.find_first_of(",\"") != std::string::npos)
            {
                std::string q = "\"";
                for (char c : v) { if (c == '"') q += '"'; q += c; }
                v = q + "\"";
            }
            header += (i ? "," : "") + f[i].first;
            row    += (i ? "," : "") + v;
        }
        header += "\n";
        row    += "\n";

        const int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
        if (fd < 0) { std::cout << "  warning: cannot open " << path << "\n"; return; }
        ::flock(fd, LOCK_EX);
        struct stat sb;
        if (::fstat(fd, &sb) == 0 && sb.st_size == 0)
            if (::write(fd, header.data(), header.size()) < 0) {}
        if (::write(fd, row.data(), row.size()) < 0)
            std::cout << "  warning: could not append to " << path << "\n";
        ::flock(fd, LOCK_UN);
        ::close(fd);
    }

    virtual Eigen::Matrix<T, Mesh::dimension, 1>
    body_force(const typename Mesh::point_type&) const
    {
        Eigen::Matrix<T, Mesh::dimension, 1> f; f.setZero(); return f;
    }

    // initial state = init_scale * initial_field (when init_scale != 0)
    virtual Eigen::Matrix<T, Mesh::dimension, 1>
    initial_field(const typename Mesh::point_type&) const
    {
        Eigen::Matrix<T, Mesh::dimension, 1> u; u.setZero(); return u;
    }

    // ---- common pipeline ------------------------------------------------
    int run()
    {
        const auto t_run = std::chrono::steady_clock::now();

        build_mesh();

        prm.derive_lame();
        const auto wiring = setup_bc();

        std::cout << name()
                  << "  (" << msh.cells_size() << " cells, k=" << prm.k
                  << ", "
                  << (prm.variant == trace_variant::cell ? "cell" : "face")
                  << ")\n";

        /* The contact view already knows which faces are Signorini; in cell
         * mode the operator uses it to strip their unknowns.               */
        auto is_contact = [bc = wiring.contact]
                          (const typename Mesh::face_type& fc)
                          { return bc->is_contact_face(fc); };

        spatial_operator<Mesh> op(msh, prm.k, prm.mu, prm.lam,
                                  /* with_mass = */ false,
                                  prm.variant, is_contact, prm.stab, prm.contact_face_plus1);

        ContactTerms<Mesh> ct(op);
        setup_terms(ct);
        if (prm.tresca && ct.needs_picard())
            throw std::invalid_argument(name() + ": tresca = 1 is not supported by this driver");

        auto body = [this](const auto& pt) { return this->body_force(pt); };
        NewtonSolver<Mesh> solver(op, ct, *wiring.state, *wiring.incr, body);

        // ---- mesh and discretisation facts for the metadata
        T h_max = 0, h_sum = 0;
        for (auto& cl : msh)
        {
            const T d = disk::diameter(msh, cl);
            h_max = std::max(h_max, d);
            h_sum += d;
        }
        size_t n_contact = 0;
        T hF_min = std::numeric_limits<T>::max(), hF_max = 0;
        T gn_min = std::numeric_limits<T>::max(), gn_max = 0;
        T gt_min = std::numeric_limits<T>::max(), gt_max = 0;
        for (auto itor = msh.boundary_faces_begin(); itor != msh.boundary_faces_end(); itor++)
        {
            const auto& fc = *itor;
            if (!wiring.contact->is_contact_face(fc)) continue;
            n_contact++;
            const T hF = disk::diameter(msh, fc);
            const T gn = disk::nitsche_gamma(msh, fc, T(prm.gn0()), T(prm.mu));
            const T gt = disk::nitsche_gamma(msh, fc, T(prm.gt0()), T(prm.mu));
            hF_min = std::min(hF_min, hF); hF_max = std::max(hF_max, hF);
            gn_min = std::min(gn_min, gn); gn_max = std::max(gn_max, gn);
            gt_min = std::min(gt_min, gt); gt_max = std::max(gt_max, gt);
        }
        size_t face_dofs = 0;
        for (auto itor = msh.faces_begin(); itor != msh.faces_end(); itor++)
            if (op.di.hasUnknowns(msh, *itor))
                face_dofs += disk::vector_face_dofs(msh, op.di.degreeInfo(msh, *itor));
        const size_t total_dofs = msh.cells_size() * op.cbs + face_dofs;

        std::string driver;
        {
            std::error_code ec;
            driver = std::filesystem::read_symlink("/proc/self/exe", ec).filename().string();
        }
        const std::string src = std::filesystem::path(__FILE__).parent_path().string();
        const std::string code_version =
            shell_out("git -C '" + src + "' rev-parse HEAD 2>/dev/null");
        const bool dirty = shell_out("git --no-optional-locks -C '" + src
                                     + "' status --porcelain 2>/dev/null | head -n 1 | wc -l") == "1";
        const char* mkl_threads = std::getenv("MKL_NUM_THREADS");

        const bool cell_var = (prm.variant == trace_variant::cell);
        const auto& o = prm.opts;

        // open faces that carry contact pressure: max(lambda * gap) / (max lambda * max |u|)
        // over Gamma_C, lambda = -[tau_n]_-; set after the solve
        T gap_max = std::numeric_limits<T>::quiet_NaN(), gap_rel = gap_max;
        bool gap_ok = true;

        auto metadata = [&](const solve_stats* s, double wall) {
            auto nul = [&](double v) { return s ? json_num(v) : std::string("null"); };
            char ts[32];
            const std::time_t now = std::time(nullptr);
            std::strftime(ts, sizeof ts, "%Y-%m-%dT%H:%M:%S", std::localtime(&now));
            std::string npp;
            if (s)
                for (size_t i = 0; i < s->newton_per_picard.size(); i++)
                    npp += (i ? "," : "") + std::to_string(s->newton_per_picard[i]);

            field_list f = {
                {"experiment",      json_str(prm.experiment.empty() ? name() : prm.experiment)},
                {"case_tag",        json_str(case_tag())},
                {"status",          json_str(s ? "finished" : "running")},
                {"timestamp",       json_str(ts)},
                {"build",           json_str(__DATE__ " " __TIME__)},
                {"code_version",    json_str(code_version)},
                {"dirty",           dirty ? "true" : "false"},
                {"driver",          json_str(driver)},
                {"driver_name",     json_str(name())},
                {"mesh_file",       json_str(mesh_source())},
                {"mesh_level",      std::to_string(prm.mesh_level)},
                {"n_cells",         std::to_string(msh.cells_size())},
                {"h",               json_num(h_max)},
                {"h_mean",          json_num(h_sum / msh.cells_size())},
                {"n_contact_faces", std::to_string(n_contact)},
                {"hF_contact_min",  json_num(hF_min)},
                {"hF_contact_max",  json_num(hF_max)},
                {"total_dofs",      std::to_string(total_dofs)},
                {"condensed_dofs",  std::to_string(solver.condensed_dofs())},
                {"k",               std::to_string(prm.k)},
                {"cell_degree",     std::to_string(op.cell_deg)},
                {"face_degree",     std::to_string(op.k)},
                {"stabilization",   json_str(prm.stab == stabilization::hho     ? "hho (equal order, symmetric-Laplacian stabilisation)"
                                           : prm.stab == stabilization::none    ? "none (RT^{k+2} symmetric gradient, cell degree k+1)"
                                           : prm.stab == stabilization::none_eq ? "none_eq (RT^{k+2} symmetric gradient, cell degree k)"
                                           : "hdg (Lehrenfeld-Schoberl)")},
                {"contact_face_degree", cell_var ? json_str("none") : std::to_string(op.k + (op.contact_plus1 ? 1 : 0))},
                {"variant",         json_str(cell_var ? "cell" : "face")},
                {"theta",           json_num(prm.theta)},
                {"gamma_0",         json_num(prm.gamma_0)},
                {"gamma_n_0",       json_num(prm.gn0() / prm.gscale())},
                {"gamma_t_0",       json_num(prm.gt0() / prm.gscale())},
                {"gamma_s_0",       json_num(prm.gs0() / prm.gscale())},
                {"gamma_scaling",   json_str(prm.gamma_absolute
                                     ? "absolute: gamma_n = gamma_n_0/h_F, gamma_t = gamma_t_0/h_F"
                                     : "gamma_n = gamma_n_0*2*mu/h_F, gamma_t = gamma_t_0*2*mu/h_F")},
                {"gamma_n_min",     json_num(gn_min)},
                {"gamma_n_max",     json_num(gn_max)},
                {"gamma_t_min",     json_num(gt_min)},
                {"gamma_t_max",     json_num(gt_max)},
                {"F",               json_num(prm.friction)},
                {"friction_law",    json_str(prm.tresca ? "tresca (F holds the threshold s)" : "coulomb")},
                {"E",               json_num(prm.E)},
                {"nu",              json_num(prm.nu)},
                {"lambda",          json_num(prm.lam)},
                {"mu",              json_num(prm.mu)},
                {"picard_tol",      json_num(o.tol_picard)},
                {"picard_tol_rel",  json_num(o.tol_picard_rel)},
                {"picard_newton_check", o.picard_newton_check ? "true" : "false"},
                {"picard_tol_type", json_str(std::string("abs ||u - u_picard||_2 < picard_tol OR rel ||u - u_picard||_2/||u||_2 < picard_tol_rel")
                                     + " (all cell+face coefficients; 0 = off)"
                                     + (o.picard_newton_check ? ", and inner Newton converged" : ", inner Newton status ignored"))},
                {"newton_tol_abs",  json_num(o.tol_newton)},
                {"newton_tol_rel",  json_num(o.tol_newton_rel)},
                {"newton_tol_type", json_str("abs OR rel on ||du_F||_2 (condensed face increment); rel denominator ||u_F||_2 after the update; 0 = off")},
                {"max_picard",      std::to_string(o.max_picard)},
                {"max_newton",      std::to_string(o.max_newton)},
                {"max_newton_fail_streak", std::to_string(o.max_newton_fail_streak)},
                {"max_wall_seconds", json_num(o.max_wall_seconds)},
                {"newton_line_search", o.newton_line_search ? "true" : "false"},
                {"newton_cold_start", o.newton_cold_start ? "true" : "false"},
                {"picard_iters",    s ? std::to_string(s->picard_iters) : "null"},
                {"newton_total",    s ? std::to_string(s->newton_total) : "null"},
                {"newton_mean",     nul(s && s->picard_iters ? double(s->newton_total) / s->picard_iters : 0.0)},
                {"newton_max",      s ? std::to_string(s->newton_max) : "null"},
                {"newton_failed_passes", s ? std::to_string(s->newton_failed) : "null"},
                {"newton_damped_steps", s ? std::to_string(s->damped_steps) : "null"},
                {"newton_per_picard", json_str(npp)},
                {"picard_last_abs", nul(s ? s->picard_abs_err : 0.0)},
                {"picard_last_rel", nul(s ? s->picard_rel_err : 0.0)},
                {"converged",       s ? (s->converged ? "true" : "false") : "null"},
                {"failure_reason",  json_str(s ? s->failure_reason : "run did not finish")},
                {"contact_gap_max", nul(gap_max)},
                {"contact_gap_rel", nul(gap_rel)},
                {"contact_check",   json_str(!s ? "" : (gap_ok ? "ok"
                                     : "open faces carry contact pressure (contact_gap_rel > 1e-2)"))},
                {"linear_solver",   json_str(s ? s->linear_solver : "")},
                {"mkl_num_threads", json_str(mkl_threads ? mkl_threads : "")},
                {"solve_seconds",   nul(s ? s->solve_seconds : 0.0)},
                {"wall_seconds",    json_num(wall)},
            };
            return f;
        };

        const std::string json_path = output_stem() + ".json";
        write_json(json_path, metadata(nullptr,
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_run).count()));

        auto st = solver.make_state();
        if (prm.init_scale != 0.0)
            st = solver.interpolate([this, c = T(prm.init_scale)](const auto& pt) {
                     return Eigen::Matrix<T, Mesh::dimension, 1>(c * initial_field(pt)); });
        solve_stats stats;
        const bool ok = solver.solve(st, prm.opts, stats);


        std::ios::fmtflags sf(std::cout.flags());
        const auto sprec = std::cout.precision();
        std::cout << std::scientific << std::setprecision(3);

        std::cout << "SUMMARY"
                  << " name=" << name()
                  << " level=" << prm.mesh_level
                  << " k=" << prm.k
                  << " theta=" << prm.theta
                  << " gamma_0=" << prm.gamma_0
                  << " gamma_n_0=" << prm.gn0() / prm.gscale()
                  << " gamma_t_0=" << prm.gt0() / prm.gscale()
                  << " friction=" << prm.friction
                  << " converged=" << (stats.converged ? 1 : 0)
                  << " picard=" << stats.picard_iters
                  << " newton_total=" << stats.newton_total
                  << " newton_per_picard=";
        for (size_t i = 0; i < stats.newton_per_picard.size(); i++)
            std::cout << stats.newton_per_picard[i]
                      << (i + 1 < stats.newton_per_picard.size() ? "," : "");
        std::cout << "\n";

        std::cout.flags(sf);
        std::cout.precision(sprec);

        ContactReport<Mesh> rep(solver, op, *wiring.contact,
                                prm.gn0(), prm.gt0());
        report(rep, st, ct.needs_picard());

        // cell unknowns (degree k+1, vector monomial basis of each cell), in mesh order:
        // uint64 n_cells, uint64 basis size, uint64 cell degree, then the coefficients as doubles
        if (prm.write_cell_dofs)
        {
            std::ofstream ofs(output_stem() + "_cells.bin", std::ios::binary);
            const uint64_t hdr[3] = { st.cells.size(), op.cbs, op.cell_deg };
            ofs.write(reinterpret_cast<const char*>(hdr), sizeof hdr);
            for (const auto& c : st.cells)
                for (Eigen::Index i = 0; i < c.size(); i++)
                {
                    const double v = c(i);
                    ofs.write(reinterpret_cast<const char*>(&v), sizeof v);
                }
        }

        // reconstructed strain E(u_T) (symmetric matrix monomial basis of degree k), same layout as _cells.bin
        if (prm.write_strain_dofs)
        {
            if (op.no_stab(op.stab))
                throw std::invalid_argument(name() + ": write_strain_dofs needs a polynomial strain reconstruction");
            std::ofstream ofs(output_stem() + "_strain.bin", std::ios::binary);
            const auto     cl0 = *msh.cells_begin();
            const uint64_t hdr[3] = { msh.cells_size(), uint64_t(op.G[0].rows()),
                                      op.di.cellDegreeInfo(msh, cl0).grad_degree() };
            ofs.write(reinterpret_cast<const char*>(hdr), sizeof hdr);
            size_t ci = 0;
            for (auto& cl : msh)
            {
                const auto e = (op.G[ci] * solver.gather(cl, ci, st)).eval();
                for (Eigen::Index i = 0; i < e.size(); i++)
                {
                    const double v = e(i);
                    ofs.write(reinterpret_cast<const char*>(&v), sizeof v);
                }
                ci++;
            }
        }

        {
            T u_max = 0, lam_max = 0, lam_gap = 0;
            gap_max = 0;
            for (const auto& f : rep.evaluate(st))
            {
                const T lam = std::max(-f.P_n, T(0));
                const T gap = std::max(-f.u_n, T(0));
                u_max   = std::max(u_max, std::hypot(f.u_n, f.u_t_norm));
                lam_max = std::max(lam_max, lam);
                lam_gap = std::max(lam_gap, lam * gap);
                if (lam > 0) gap_max = std::max(gap_max, gap);
            }
            gap_rel = (lam_max > 0 && u_max > 0) ? lam_gap / (lam_max * u_max) : T(0);
            gap_ok  = !(gap_rel > 1e-2);
            if (!gap_ok)
                std::cout << "WARNING: open faces carry contact pressure (contact_gap_rel = "
                          << gap_rel << ", max gap " << gap_max << "); the contact"
                             " constraint is weakly enforced, check gamma_0\n";
        }

        const auto meta = metadata(&stats,
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_run).count());
        write_json(json_path, meta);
        append_runs_csv(prm.output_root + "/runs.csv", meta);
        std::cout << "  wrote " << json_path << "\n";

        return ok ? 0 : 1;
    }
};

} // namespace hho_contact