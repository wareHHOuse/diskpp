/*
 * Hild, C. R. Acad. Sci. Paris I 337 (2003) 685-688: a static Coulomb problem with two solutions.
 *
 * Triangle A(0,0), B(1,0), C(3/4,1/4) on the rigid foundation y <= 0; Gamma_C = [A,B], Gamma_D = [B,C],
 * Gamma_N = [A,C]; E = 1, nu = 1/5 (plane strain), f = 0,
 *   U = alpha (6(x-1), 3(x-1)/4) on Gamma_D,   g = (-35 sqrt(10)/48 alpha, 0) on Gamma_N.
 * For F >= 3 both linear fields solve it:
 *   separation  u    = alpha (7x + y - 7, -x - 7y/4 + 1)   (sigma = 0 on Gamma_C, u_n = alpha (x-1))
 *   stick       ubar = alpha (-6y, -3y/4)                   (u = 0 on Gamma_C, sigma_n = -5/6 alpha, sigma_t = 5/2 alpha)
 * initial_field is ubar: init_scale = c starts the Picard iteration from c ubar instead of 0.
 * Mesh: a .poly2d with the groups CONTACT 0 = [A,B], DIRICHLET 1 = [B,C], NEUMANN 2 = [A,C].
 */

#include <cmath>
#include <memory>
#include <stdexcept>

#include "diskpp/loaders/loader.hpp"

#include "hho_params.hpp"
#include "experiment.hpp"

using namespace hho_contact;

using mesh_type = disk::generic_mesh<double, 2>;

constexpr double alpha = 0.02;   // Hild's load parameter, 0 < alpha < 4/3

struct HildTriangle : Experiment<mesh_type>
{
    enum : size_t { CONTACT = 0, DIRICHLET = 1, NEUMANN = 2 };

    std::unique_ptr<bc_type> bnd, bnd_incr, bnd_C;

    std::string name() const override { return "hild_triangle"; }

    void build_mesh() override
    {
        if (prm.mesh_path.empty())
            throw std::invalid_argument("hild_triangle: set 'mesh = <file>.poly2d'");
        disk::load_mesh_poly<double>(prm.mesh_path.c_str(), msh);
    }

    Eigen::Matrix<double,2,1> initial_field(const mesh_type::point_type& pt) const override
    {
        Eigen::Matrix<double,2,1> u;
        u << -6.0 * alpha * pt.y(), -0.75 * alpha * pt.y();
        return u;
    }

    bc_wiring setup_bc() override
    {
        auto zero = [](const auto&) {
            Eigen::Matrix<double,2,1> z; z.setZero(); return z; };
        auto U = [](const auto& pt) {
            Eigen::Matrix<double,2,1> u;
            u << 6.0 * alpha * (pt.x() - 1.0), 0.75 * alpha * (pt.x() - 1.0);
            return u; };
        auto g = [](const auto&) {
            Eigen::Matrix<double,2,1> t;
            t << -35.0 * std::sqrt(10.0) / 48.0 * alpha, 0.0;
            return t; };
        auto fric = [F = prm.friction](const auto&) { return F; };
        auto gap  = [](const auto&, const auto&) { return 0.0; };

        bnd      = std::make_unique<bc_type>(msh);
        bnd_incr = std::make_unique<bc_type>(msh);
        bnd_C    = std::make_unique<bc_type>(msh);

        bnd->addDirichletBC(disk::DIRICHLET, DIRICHLET, U);
        bnd->addNeumannBC  (disk::NEUMANN,   NEUMANN,   g);
        bnd->addContactBC  (signorini_tag(), CONTACT,   fric, gap);

        bnd_incr->addDirichletBC(disk::DIRICHLET, DIRICHLET, zero);
        bnd_incr->addNeumannBC  (disk::NEUMANN,   NEUMANN,   zero);
        bnd_incr->addContactBC  (signorini_tag(), CONTACT,   fric, gap);

        bnd_C->addDirichletBC(disk::DIRICHLET, DIRICHLET, zero);
        bnd_C->addNeumannBC  (disk::NEUMANN,   NEUMANN,   zero);
        bnd_C->addContactBC  (signorini_tag(), CONTACT,   fric, gap);

        return { bnd.get(), bnd_incr.get(), bnd_C.get() };
    }

    void setup_terms(ContactTerms<mesh_type>& ct) override
    {
        const double gn0 = prm.gn0(), gt0 = prm.gt0(), th = prm.theta;
        ct.add_contact(*bnd_C, gn0, gt0, th);
        ct.add_coulomb(*bnd_C, gn0, gt0, th, prm.friction);
    }
};

int main(int argc, char** argv)
{
    HildTriangle exp;
    exp.prm = (argc > 1) ? Params::load(argv[1]) : Params{};

    if (exp.prm.E == 0.0 && exp.prm.mu == 0.0) { exp.prm.E = 1.0; exp.prm.nu = 0.2; }
    if (exp.prm.friction == 0.0) exp.prm.friction = 4.0;

    return exp.run();
}
