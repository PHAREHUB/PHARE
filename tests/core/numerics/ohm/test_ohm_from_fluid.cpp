// The hybrid Ohm's law evaluated from a fluid (MHD) state (ohm_from_fluid.hpp), 2D, on one patch
// of an analytic state: each of its terms (ideal, Hall, electron pressure, resistive,
// hyper-resistive) equals the discrete formula written out below to round-off, the whole
// converges to the continuous E at second order, and the E of a coarse patch refined onto a fine
// one agrees with the hybrid Ohm of the fine patch on the same state, its resistive and
// hyper-resistive part at second order.

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/ohm/ohm_from_fluid.hpp"
#include "core/numerics/pressure_term/pressure_term.hpp"
#include "amr/data/field/refine/composite_field_refiner.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures_mhd.hpp"

#include "gtest/gtest.h"

#include <SAMRAI/tbox/SAMRAIManager.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr PHARE::SimOpts opts{2,
                              1,
                              4,
                              PHARE::MHDOpts::ReconstructionType::WENOZ,
                              PHARE::MHDOpts::SlopeLimiterType::None,
                              PHARE::MHDOpts::RiemannSolverType::Rusanov,
                              true};
using HybridLayout = PHARE_Types<opts>::Hybrid::GridLayout_t;
using FluidLayout  = PHARE_Types<opts>::MHD::GridLayout_t;
using HybridGrid   = Grid<NdArrayVector<2>, HybridQuantity::Scalar>;
using FluidGrid    = Grid<NdArrayVector<2>, MHDQuantity::Scalar>;

constexpr double chargePerMass = 0.8;
constexpr double Te            = 0.15;
constexpr double eta           = 0.1;
constexpr double nu            = 0.1;

OhmInfo const ideal{0., 0., HyperMode::constant};
OhmInfo const resistive{eta, 0., HyperMode::constant};
OhmInfo const hyperResistive{0., nu, HyperMode::constant};
OhmInfo const spatialHyperResistive{0., nu, HyperMode::spatial};
OhmInfo const bothResistive{eta, nu, HyperMode::constant};

// the state, at (x, y)
double rho(double x, double y)
{
    return 1. + 0.3 * std::sin(x) * std::cos(0.7 * y);
}
std::array<double, 3> V(double x, double y)
{
    return {0.3 * std::cos(0.7 * y), 0.2 * std::sin(x), 0.1 * std::sin(x + 0.7 * y)};
}
std::array<double, 3> B(double x, double y)
{
    return {1. + 0.2 * std::cos(0.7 * y), 0.3 * std::sin(x),
            0.25 * std::cos(x) * std::sin(0.7 * y)};
}
// J = curl B
std::array<double, 3> J(double x, double y)
{
    return {0.25 * 0.7 * std::cos(x) * std::cos(0.7 * y), 0.25 * std::sin(x) * std::sin(0.7 * y),
            0.3 * std::cos(x) + 0.2 * 0.7 * std::sin(0.7 * y)};
}
// the laplacian of J
std::array<double, 3> lapJ(double x, double y)
{
    auto const j = J(x, y);
    return {-1.49 * j[0], -1.49 * j[1], -0.3 * std::cos(x) - 0.49 * 0.2 * 0.7 * std::sin(0.7 * y)};
}

std::array<double, 3> cross(std::array<double, 3> const& a, std::array<double, 3> const& b)
{
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// the continuous E: -(V - J/ne) x B - Te grad(ln ne) + eta J - nu laplacian(J)
std::array<double, 3> exactE(double x, double y, bool hall, bool pressure, OhmInfo const& info)
{
    double const ne = chargePerMass * rho(x, y);
    auto v          = V(x, y);
    if (hall)
        for (int c = 0; c < 3; ++c)
            v[c] -= J(x, y)[c] / ne;
    auto E = cross(v, B(x, y));
    for (auto& e : E)
        e = -e;
    if (pressure)
    {
        double const r = rho(x, y);
        E[0] -= Te * 0.3 * std::cos(x) * std::cos(0.7 * y) / r;
        E[1] -= Te * -0.3 * 0.7 * std::sin(x) * std::sin(0.7 * y) / r;
    }
    for (int c = 0; c < 3; ++c)
        E[c] += info.eta * J(x, y)[c] - info.nu * lapJ(x, y)[c];
    return E;
}


struct Patch
{
    explicit Patch(double const dx)
        : nCells{static_cast<std::uint32_t>(std::lround(4. / dx)),
                 static_cast<std::uint32_t>(std::lround(3. / dx))}
        , hybrid{{dx, dx}, nCells, {0., 0.}}
        , fluid{{dx, dx}, nCells, {0., 0.}}
        , rho{"rho", MHDQuantity::Scalar::rho, fluid.allocSize(MHDQuantity::Scalar::rho)}
        , rhoV{"rhoV", fluid, MHDQuantity::Vector::rhoV}
        , Bf{"Bf", fluid, MHDQuantity::Vector::B}
        , Bh{"Bh", hybrid, HybridQuantity::Vector::B}
        , Jh{"Jh", hybrid, HybridQuantity::Vector::J}
        , ne{"ne", HybridQuantity::Scalar::rho, hybrid.allocSize(HybridQuantity::Scalar::rho)}
        , Ve{"Ve", hybrid, HybridQuantity::Vector::V}
        , pressureTerm{"pressureTerm", hybrid, HybridQuantity::Vector::E}
        , E{"E", hybrid, HybridQuantity::Vector::E}
    {
        set(fluid, rho, [](double x, double y) { return ::rho(x, y); });
        for (int c = 0; c < 3; ++c)
        {
            set(fluid, rhoV[c], [c](double x, double y) { return ::rho(x, y) * V(x, y)[c]; });
            set(fluid, Bf[c], [c](double x, double y) { return ::B(x, y)[c]; });
        }
    }

    // field := fn at the position of each index of its ghost box
    static void set(auto const& layout, auto& field, auto&& fn)
    {
        auto const centering = layout.centering(field.physicalQuantity());
        double const h       = layout.meshSize()[0];
        layout.ghost_amr_lcl_idx(field, [&](auto const& amr, auto const& lcl) {
            double const x = (amr[0] + (centering[0] == QtyCentering::dual ? .5 : 0.)) * h;
            double const y = (amr[1] + (centering[1] == QtyCentering::dual ? .5 : 0.)) * h;
            field(lcl)     = fn(x, y);
        });
    }

    auto pressureFn(bool const pressure) const
    {
        return [pressure](auto const& layout, auto const& n, auto& term) {
            if (pressure)
                IsothermalPressureTerm<HybridLayout>{Te}(layout, n, term);
            else
                for (auto& component : term)
                    std::fill(component.data(), component.data() + component.size(), 0.);
        };
    }

    void evaluate(bool const hall, bool const pressure, OhmInfo const& info)
    {
        OhmFromFluid<HybridLayout, FluidLayout>{hybrid, fluid, chargePerMass, hall, info}(
            rho, rhoV.super(), Bf.super(), Bh.super(), Jh.super(), ne, Ve.super(),
            pressureTerm.super(), pressureFn(pressure), E.super());
    }

    /**
     * The Ohm's law of a hybrid level on the same state, as its solver evaluates it
     * (SolverPPC, the hybrid Ampere and Ohm): B on its faces, J = curl B on the domain grown by
     * one, ne and Ve = V - J / ne on the nodes, the moments here exact at the nodes.
     */
    void evaluateHybrid(OhmInfo const& info)
    {
        for (int c = 0; c < 3; ++c)
            set(hybrid, Bh[c], [c](double x, double y) { return ::B(x, y)[c]; });
        Ampere<HybridLayout, AmpereBox{AmpereMode::GrownPhysical, 1}>{hybrid}(Bh.super(),
                                                                              Jh.super());
        hybrid.domain_amr_lcl_idx(ne, [&](auto const& amr, auto const& local) {
            double const x = amr[0] * h(), y = amr[1] * h();
            ne(local) = chargePerMass * ::rho(x, y);
            MeshIndex<2> const index{local[0], local[1]};
            std::array const j{
                HybridLayout::project<HybridQuantity::Scalar::Jx, HybridQuantity::Scalar::Vx>(
                    Jh[0], index),
                HybridLayout::project<HybridQuantity::Scalar::Jy, HybridQuantity::Scalar::Vy>(
                    Jh[1], index),
                HybridLayout::project<HybridQuantity::Scalar::Jz, HybridQuantity::Scalar::Vz>(
                    Jh[2], index)};
            for (int c = 0; c < 3; ++c)
                Ve[c](local) = V(x, y)[c] - j[c] / ne(local);
        });
        pressureFn(true)(hybrid, ne, pressureTerm.super());
        Ohm<HybridLayout>{info, hybrid}(ne, Ve.super(), pressureTerm.super(), Bh.super(),
                                        Jh.super(), E.super());
    }

    // fluid values by AMR index
    double r(int i, int j) const { return rho(fluid.AMRToLocal(Point{i, j})); }
    double mom(int c, int i, int j) const { return rhoV[c](fluid.AMRToLocal(Point{i, j})); }
    double b(int c, int i, int j) const { return Bf[c](fluid.AMRToLocal(Point{i, j})); }
    double e(int c, int i, int j) const { return E[c](hybrid.AMRToLocal(Point{i, j})); }

    // the discrete formula, at node (i, j): ne, V and J
    double neAt(int i, int j) const
    {
        return chargePerMass * 0.25 * (r(i - 1, j - 1) + r(i, j - 1) + r(i - 1, j) + r(i, j));
    }
    std::array<double, 3> VAt(int i, int j) const
    {
        double const rn = r(i - 1, j - 1) + r(i, j - 1) + r(i - 1, j) + r(i, j);
        std::array<double, 3> v;
        for (int c = 0; c < 3; ++c)
            v[c] = (mom(c, i - 1, j - 1) + mom(c, i, j - 1) + mom(c, i - 1, j) + mom(c, i, j)) / rn;
        return v;
    }
    // J on its edges, from the faces: Jx(i,j) at (cell i, node j), Jy at (node i, cell j), Jz at
    // node (i, j), each on the edge of the E component it enters
    double jx(int i, int j) const { return (b(2, i, j) - b(2, i, j - 1)) / h(); }
    double jy(int i, int j) const { return -(b(2, i, j) - b(2, i - 1, j)) / h(); }
    double jz(int i, int j) const
    {
        return (b(1, i, j) - b(1, i - 1, j)) / h() - (b(0, i, j) - b(0, i, j - 1)) / h();
    }
    double jc(int c, int i, int j) const
    {
        return c == 0 ? jx(i, j) : c == 1 ? jy(i, j) : jz(i, j);
    }
    // the 5-point laplacian of the component c of J on its edges
    double lapJc(int c, int i, int j) const
    {
        return (jc(c, i + 1, j) + jc(c, i - 1, j) + jc(c, i, j + 1) + jc(c, i, j - 1)
                - 4 * jc(c, i, j))
               / (h() * h());
    }
    std::array<double, 3> JAt(int i, int j) const
    {
        return {0.5 * (jx(i - 1, j) + jx(i, j)), 0.5 * (jy(i, j - 1) + jy(i, j)), jz(i, j)};
    }
    std::array<double, 3> velocityAt(int i, int j, bool hall) const
    {
        auto v = VAt(i, j);
        if (hall)
            for (int c = 0; c < 3; ++c)
                v[c] -= JAt(i, j)[c] / neAt(i, j);
        return v;
    }
    double h() const { return hybrid.meshSize()[0]; }

    // |B| and ne on the edge of component c with AMR index (i, j), for the spatial mode
    std::array<double, 2> BnormAndNeOnEdge(int c, int i, int j) const
    {
        std::array<double, 3> bb;
        double n = 0;
        if (c == 0) // (cell i, node j)
        {
            bb = {0.25 * (b(0, i, j - 1) + b(0, i + 1, j - 1) + b(0, i, j) + b(0, i + 1, j)),
                  b(1, i, j), 0.5 * (b(2, i, j - 1) + b(2, i, j))};
            n  = 0.5 * (neAt(i, j) + neAt(i + 1, j));
        }
        else if (c == 1) // (node i, cell j)
        {
            bb = {b(0, i, j),
                  0.25 * (b(1, i - 1, j) + b(1, i, j) + b(1, i - 1, j + 1) + b(1, i, j + 1)),
                  0.5 * (b(2, i - 1, j) + b(2, i, j))};
            n  = 0.5 * (neAt(i, j) + neAt(i, j + 1));
        }
        else // node (i, j)
        {
            bb = {0.5 * (b(0, i, j - 1) + b(0, i, j)), 0.5 * (b(1, i - 1, j) + b(1, i, j)),
                  0.25 * (b(2, i - 1, j - 1) + b(2, i, j - 1) + b(2, i - 1, j) + b(2, i, j))};
            n  = neAt(i, j);
        }
        return {std::sqrt(bb[0] * bb[0] + bb[1] * bb[1] + bb[2] * bb[2]), n};
    }

    // E at the edge of component c with AMR index (i, j)
    double formula(int c, int i, int j, bool hall, bool pressure, OhmInfo const& info) const
    {
        auto const mean = [](auto const& a, auto const& b) {
            return std::array{0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])};
        };
        double ideal = 0, pe = 0;
        if (c == 0) // (cell i, node j)
        {
            auto const v    = mean(velocityAt(i, j, hall), velocityAt(i + 1, j, hall));
            double const by = b(1, i, j), bz = 0.5 * (b(2, i, j - 1) + b(2, i, j));
            ideal = -v[1] * bz + v[2] * by;
            pe    = -Te * (std::log(neAt(i + 1, j)) - std::log(neAt(i, j))) / h();
        }
        else if (c == 1) // (node i, cell j)
        {
            auto const v    = mean(velocityAt(i, j, hall), velocityAt(i, j + 1, hall));
            double const bx = b(0, i, j), bz = 0.5 * (b(2, i - 1, j) + b(2, i, j));
            ideal = -v[2] * bx + v[0] * bz;
            pe    = -Te * (std::log(neAt(i, j + 1)) - std::log(neAt(i, j))) / h();
        }
        else // node (i, j)
        {
            auto const v    = velocityAt(i, j, hall);
            double const bx = 0.5 * (b(0, i, j - 1) + b(0, i, j));
            double const by = 0.5 * (b(1, i - 1, j) + b(1, i, j));
            ideal           = -v[0] * by + v[1] * bx;
        }

        // eta J - nu' laplacian(J), nu' = nu, or nu (|B| / (ne + 0.1) + 1) / 4^level in the
        // spatial mode (the patch is on level 0)
        double nuHere = info.nu;
        if (info.hyper_mode == HyperMode::spatial)
        {
            auto const [bnorm, n] = BnormAndNeOnEdge(c, i, j);
            nuHere *= bnorm / (n + 0.1) + 1;
        }
        double const resistiveTerms = info.eta * jc(c, i, j) - nuHere * lapJc(c, i, j);

        return ideal + (pressure ? pe : 0.) + resistiveTerms;
    }

    // max over the domain edges of |E - expected(c, i, j, x, y)|, and of |E|
    template<typename Expected>
    std::array<double, 2> maxDiff(Expected&& expected) const
    {
        double diff = 0, norm = 0;
        for (int c = 0; c < 3; ++c)
        {
            auto const centering = hybrid.centering(E[c].physicalQuantity());
            hybrid.domain_amr_lcl_idx(E[c], [&](auto const& amr, auto const& lcl) {
                double const x = (amr[0] + (centering[0] == QtyCentering::dual ? .5 : 0.)) * h();
                double const y = (amr[1] + (centering[1] == QtyCentering::dual ? .5 : 0.)) * h();
                double const value = E[c](lcl);
                diff = std::max(diff, std::abs(value - expected(c, amr[0], amr[1], x, y)));
                norm = std::max(norm, std::abs(value));
            });
        }
        return {diff, norm};
    }

    // the E components on the whole allocation, ghosts included
    std::array<std::vector<double>, 3> saveE() const
    {
        std::array<std::vector<double>, 3> saved;
        for (int c = 0; c < 3; ++c)
            saved[c].assign(E[c].data(), E[c].data() + E[c].size());
        return saved;
    }

    std::array<std::uint32_t, 2> nCells;
    HybridLayout hybrid;
    FluidLayout fluid;
    FluidGrid rho;
    UsableVecFieldMHD<2> rhoV, Bf;
    UsableVecField<2> Bh, Jh;
    HybridGrid ne;
    UsableVecField<2> Ve, pressureTerm, E;
};

} // namespace


// each term against the discrete formula: ideal, Hall, electron pressure, resistive and
// hyper-resistive (constant and spatial)
TEST(OhmFromFluid, EachTermIsTheDiscreteFormula)
{
    struct Case
    {
        bool hall, pressure;
        OhmInfo info;
        char const* name;
    };
    std::vector<Case> const cases{
        {false, false, ideal, "ideal"},
        {true, false, ideal, "Hall"},
        {false, true, ideal, "pressure"},
        {true, true, ideal, "Hall + pressure"},
        {false, false, resistive, "resistive"},
        {false, false, hyperResistive, "hyper-resistive"},
        {false, false, spatialHyperResistive, "spatial hyper-resistive"},
        {true, true, bothResistive, "all terms"},
    };

    Patch patch{0.1};
    for (auto const& [hall, pressure, info, name] : cases)
    {
        patch.evaluate(hall, pressure, info);
        auto const [diff, norm] = patch.maxDiff([&](int c, int i, int j, double, double) {
            return patch.formula(c, i, j, hall, pressure, info);
        });
        EXPECT_GT(norm, 0.1) << name;
        EXPECT_LT(diff, 1e-13) << name;
    }

    // no term is small next to the ideal one
    patch.evaluate(false, false, ideal);
    auto const idealE = patch.saveE();
    for (auto const& [hall, pressure, info, name] : cases)
    {
        if (!hall and !pressure and info.eta == 0 and info.nu == 0)
            continue;
        patch.evaluate(hall, pressure, info);
        double change = 0;
        for (int c = 0; c < 3; ++c)
            patch.hybrid.domain_amr_lcl_idx(patch.E[c], [&](auto const&, auto const& lcl) {
                auto const flat = &patch.E[c](lcl) - patch.E[c].data();
                change          = std::max(change, std::abs(patch.E[c](lcl) - idealE[c][flat]));
            });
        EXPECT_GT(change, 0.01) << name;
    }
}


// all terms against the continuous E, at dx and dx / 2
TEST(OhmFromFluid, ConvergesToTheContinuousFieldAtSecondOrder)
{
    for (auto const& info : {ideal, bothResistive})
    {
        std::array<double, 2> errors;
        std::size_t k = 0;
        for (double const dx : {0.1, 0.05})
        {
            Patch patch{dx};
            patch.evaluate(true, true, info);
            errors[k++] = patch.maxDiff([&](int c, int, int, double x, double y) {
                return exactE(x, y, true, true, info)[c];
            })[0];
        }
        double const order = std::log2(errors[0] / errors[1]);
        EXPECT_GT(order, 1.8) << "eta " << info.eta << " nu " << info.nu << ": " << errors[0] << " "
                              << errors[1];
        EXPECT_LT(order, 2.2) << "eta " << info.eta << " nu " << info.nu << ": " << errors[0] << " "
                              << errors[1];
    }
}


namespace
{
SAMRAI::hier::Box samraiBox(Box<int, 2> const& box)
{
    SAMRAI::tbox::Dimension const dim{2};
    SAMRAI::hier::Index lower{dim, 0}, upper{dim, 0};
    for (int d = 0; d < 2; ++d)
    {
        lower(d) = box.lower[d];
        upper(d) = box.upper[d];
    }
    return SAMRAI::hier::Box{lower, upper, SAMRAI::hier::BlockId{0}};
}

// the AMR box of the whole allocation of a field: its domain box grown by the ghost width
Box<int, 2> allocationBox(HybridLayout const& layout, auto const& field)
{
    auto box = layout.AMRBoxFor(field);
    for (int d = 0; d < 2; ++d)
    {
        box.lower[d] -= static_cast<int>(HybridLayout::options.field_ghost_width);
        box.upper[d] += static_cast<int>(HybridLayout::options.field_ghost_width);
    }
    return box;
}

/*
 * The E of the coarse patch refined, by the operator of the level ghosts of E
 * (CompositeFieldRefiner), onto the domain edges of the fine patch more than 4 fine cells inside
 * its border (the coarse edges the refinement reads are then domain edges of the coarse patch),
 * minus the E of the fine patch there: max |difference| and max |fine E|.
 */
std::array<double, 2> refinedMinusFine(std::array<std::vector<double>, 3> const& coarseE,
                                       Patch& coarse,
                                       std::array<std::vector<double>, 3> const& fineE, Patch& fine)
{
    PHARE::amr::CompositeFieldRefiner<HybridLayout, HybridGrid, 2> const refiner;
    SAMRAI::hier::IntVector const ratio{SAMRAI::tbox::Dimension{2}, 2};
    double diff = 0, norm = 0;
    for (int c = 0; c < 3; ++c)
    {
        HybridGrid source{"coarse", coarse.E[c].physicalQuantity(),
                          coarse.hybrid.allocSize(coarse.E[c].physicalQuantity())};
        std::copy(coarseE[c].begin(), coarseE[c].end(), source.data());
        HybridGrid refined{"refined", fine.E[c].physicalQuantity(),
                           fine.hybrid.allocSize(fine.E[c].physicalQuantity()),
                           std::numeric_limits<double>::quiet_NaN()};

        auto region = fine.hybrid.AMRBoxFor(fine.E[c]);
        for (int d = 0; d < 2; ++d)
        {
            region.lower[d] += 4;
            region.upper[d] -= 4;
        }
        refiner.refineBox(source, refined, samraiBox(region),
                          fine.hybrid.centering(fine.E[c].physicalQuantity()),
                          samraiBox(allocationBox(fine.hybrid, fine.E[c])),
                          samraiBox(allocationBox(coarse.hybrid, coarse.E[c])), ratio);

        fine.hybrid.amr_lcl_idx(region, [&](auto const&, auto const& lcl) {
            auto const flat = &fine.E[c](lcl) - fine.E[c].data();
            diff            = std::max(diff, std::abs(refined(lcl) - fineE[c][flat]));
            norm            = std::max(norm, std::abs(fineE[c][flat]));
        });
    }
    return {diff, norm};
}
} // namespace


/*
 * Below an MHD level, the level ghosts of E of a hybrid level are refined from the hybrid Ohm's
 * law evaluated on the MHD state (the mirror); inside, the hybrid level evaluates its own. On the
 * same smooth state, the coarse E refined and the fine E agree to the truncation of the two
 * evaluations and of the refinement, second order; their resistive and hyper-resistive parts
 * (E with eta and nu minus E without) too, so the two sides of the level border carry the same
 * resistive terms, not only the same ideal ones.
 */
TEST(OhmFromFluid, RefinedOntoAFinerHybridLevelAgreesWithItsOhmAtSecondOrder)
{
    std::array<double, 2> wholeDiff, resistiveDiff;
    std::size_t k = 0;
    for (double const dx : {0.1, 0.05})
    {
        Patch coarse{dx}, fine{dx / 2};

        coarse.evaluate(true, true, bothResistive);
        auto const coarseE = coarse.saveE();
        coarse.evaluate(true, true, ideal);
        auto const coarseIdealE = coarse.saveE();

        fine.evaluateHybrid(bothResistive);
        auto const fineE = fine.saveE();
        fine.evaluateHybrid(ideal);
        auto const fineIdealE = fine.saveE();

        auto minus = [](auto const& a, auto const& b) {
            auto r = a;
            for (int c = 0; c < 3; ++c)
                for (std::size_t i = 0; i < r[c].size(); ++i)
                    r[c][i] -= b[c][i];
            return r;
        };

        auto const [whole, wholeNorm] = refinedMinusFine(coarseE, coarse, fineE, fine);
        auto const [part, partNorm]   = refinedMinusFine(minus(coarseE, coarseIdealE), coarse,
                                                         minus(fineE, fineIdealE), fine);
        std::cout << "dx " << dx << ": max |refined - fine| " << whole << " (max |E| " << wholeNorm
                  << "), resistive + hyper-resistive part " << part << " (max " << partNorm
                  << ")\n";
        EXPECT_GT(partNorm, 0.01); // the part is not negligible
        wholeDiff[k]       = whole;
        resistiveDiff[k++] = part;
    }
    for (auto const& [name, errors] :
         {std::pair{"whole E", wholeDiff}, std::pair{"resistive + hyper-resistive", resistiveDiff}})
    {
        double const order = std::log2(errors[0] / errors[1]);
        EXPECT_GT(order, 1.8) << name << ": " << errors[0] << " " << errors[1];
        EXPECT_LT(order, 2.2) << name << ": " << errors[0] << " " << errors[1];
    }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    SAMRAI::tbox::SAMRAI_MPI::init(&argc, &argv);
    SAMRAI::tbox::SAMRAIManager::initialize();
    SAMRAI::tbox::SAMRAIManager::startup();

    int const result = RUN_ALL_TESTS();

    SAMRAI::tbox::SAMRAIManager::shutdown();
    SAMRAI::tbox::SAMRAIManager::finalize();
    SAMRAI::tbox::SAMRAI_MPI::finalize();

    return result;
}
