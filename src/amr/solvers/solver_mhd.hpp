#ifndef PHARE_SOLVER_MHD_HPP
#define PHARE_SOLVER_MHD_HPP


#include "amr/messengers/messenger.hpp"
#include "amr/messengers/mhd_messenger_info.hpp"
#include "amr/physical_models/physical_model.hpp"
#include "amr/solvers/solver.hpp"
#include "amr/solvers/time_integrator/euler_using_computed_flux.hpp"

#include "core/errors.hpp"
#include "core/logger.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"
#include "core/utilities/index/index.hpp"

#include "initializer/data_provider.hpp"

#include <cmath>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace PHARE::solver
{
template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
class SolverMHD : public ISolver<AMR_Types>
{
private:
    static constexpr auto dimension = MHDModel::dimension;

    using patch_t     = AMR_Types::patch_t;
    using level_t     = AMR_Types::level_t;
    using hierarchy_t = AMR_Types::hierarchy_t;

    using FieldT      = MHDModel::field_type;
    using VecFieldT   = MHDModel::vecfield_type;
    using MHDStateT   = MHDModel::state_type;
    using GridLayout  = MHDModel::gridlayout_type;
    using Scalar      = GridLayout::Scalar;
    using MHDQuantity = core::MHDQuantity;
    using Messenger   = TimeIntegratorStrategy::Messenger;

    using IPhysicalModel_t = IPhysicalModel<AMR_Types>;
    using IMessenger       = amr::IMessenger<IPhysicalModel_t>;

    core::AllFluxes<FieldT, VecFieldT> fluxes_;

    TimeIntegratorStrategy evolve_;

    // Refluxing
    MHDStateT stateOld_{this->name() + "_stateOld"};

    core::AllFluxes<FieldT, VecFieldT> fluxSum_;
    VecFieldT fluxSumE_{this->name() + "_fluxSumE", MHDQuantity::Vector::E};
    EulerUsingComputedFlux<MHDModel> reflux_euler_;

    std::unordered_map<std::size_t, double> oldTime_;

    double const gamma_; // adiabatic index
    double const eta_;   // resistivity
    bool const isHall_;

public:
    SolverMHD(PHARE::initializer::PHAREDict const& dict)
        : ISolver<AMR_Types>{"MHDSolver"}
        , fluxes_{{"rho_fx", MHDQuantity::Scalar::ScalarFlux_x},
                  {"rhoV_fx", MHDQuantity::Vector::VecFlux_x},
                  {"Etot_fx", MHDQuantity::Scalar::ScalarFlux_x},

                  {"rho_fy", MHDQuantity::Scalar::ScalarFlux_y},
                  {"rhoV_fy", MHDQuantity::Vector::VecFlux_y},
                  {"Etot_fy", MHDQuantity::Scalar::ScalarFlux_y},

                  {"rho_fz", MHDQuantity::Scalar::ScalarFlux_z},
                  {"rhoV_fz", MHDQuantity::Vector::VecFlux_z},
                  {"Etot_fz", MHDQuantity::Scalar::ScalarFlux_z}}
        , evolve_{dict}
        , fluxSum_{{"sumRho_fx", MHDQuantity::Scalar::ScalarFlux_x},
                   {"sumRhoV_fx", MHDQuantity::Vector::VecFlux_x},
                   {"sumEtot_fx", MHDQuantity::Scalar::ScalarFlux_x},

                   {"sumRho_fy", MHDQuantity::Scalar::ScalarFlux_y},
                   {"sumRhoV_fy", MHDQuantity::Vector::VecFlux_y},
                   {"sumEtot_fy", MHDQuantity::Scalar::ScalarFlux_y},

                   {"sumRho_fz", MHDQuantity::Scalar::ScalarFlux_z},
                   {"sumRhoV_fz", MHDQuantity::Vector::VecFlux_z},
                   {"sumEtot_fz", MHDQuantity::Scalar::ScalarFlux_z}}
        , gamma_{dict["to_primitive"]["heat_capacity_ratio"].template to<double>()}
        , eta_{dict["constrained_transport"]["resistivity"].template to<double>()}
        , isHall_{cppdict::get_value(dict, "fv_method/hall", false)}
    {
    }

    virtual ~SolverMHD() = default;

    std::string modelName() const override { return MHDModel::model_name; }

    void fillMessengerInfo(std::unique_ptr<amr::IMessengerInfo> const& info) const override;

    void registerResources(IPhysicalModel<AMR_Types>& model) override;

    // TODO make this a resourcesUser
    void allocate(IPhysicalModel<AMR_Types>& model, patch_t& patch,
                  double const allocateTime) const override;

    void prepareStep(IPhysicalModel_t& model, level_t& level, double const currentTime) override;

    void accumulateFluxSum(IPhysicalModel_t& model, level_t& level, double const coef) override;

    void resetFluxSum(IPhysicalModel_t& model, level_t& level) override;

    void reflux(IPhysicalModel_t& model, level_t& level, IMessenger& messenger,
                double const time) override;

    void advanceLevel(hierarchy_t const& hierarchy, int const levelNumber, IPhysicalModel_t& model,
                      IMessenger& fromCoarserMessenger, double const currentTime,
                      double const newTime) override;

    double computeStableDt(IPhysicalModel_t& model, level_t& level,
                           CFLNumbers const& cflNumbers) override;

    void onRegrid() override {}


    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(fluxes_, fluxSum_, fluxSumE_, stateOld_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(fluxes_, fluxSum_, fluxSumE_, stateOld_);
    }

private:
    void mhdNaNCheck_(MHDModel& state, level_t const& level, double time);

    // where the first non-finite wave speed of computeStableDt sits, and its cell's state
    void logNonFiniteWaveSpeed_(GridLayout const& layout, level_t const& level, auto const& state,
                                core::MeshIndex<dimension> const& index) const
    {
        auto const r  = state.rho(index);
        auto const vx = state.rhoV(core::Component::X)(index) / r;
        auto const vy = state.rhoV(core::Component::Y)(index) / r;
        auto const vz = state.rhoV(core::Component::Z)(index) / r;
        auto const bx = GridLayout::template project<Scalar::Bx, Scalar::rho>(
            state.B(core::Component::X), index);
        auto const by = GridLayout::template project<Scalar::By, Scalar::rho>(
            state.B(core::Component::Y), index);
        auto const bz = GridLayout::template project<Scalar::Bz, Scalar::rho>(
            state.B(core::Component::Z), index);
        auto const P = core::eosEtotToP(gamma_, r, vx, vy, vz, bx, by, bz, state.Etot(index));

        core::Point<std::uint32_t, dimension> local;
        for (std::size_t d = 0; d < dimension; ++d)
            local[d] = static_cast<std::uint32_t>(index[d]);
        auto const position = layout.fieldNodeCoordinates(state.rho, layout.localToAMR(local));
        std::stringstream ss;
        ss << "non-finite wave speed on level " << level.getLevelNumber() << ": cell at (";
        for (std::size_t d = 0; d < dimension; ++d)
            ss << (d ? ", " : "") << position[d];
        ss << "): rho = " << r << ", P = " << P
           << ", |B| = " << std::sqrt(bx * bx + by * by + bz * bz);
        PHARE_LOG_ERROR(ss.str());
    }
};

// -----------------------------------------------------------------------------

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::registerResources(
    IPhysicalModel_t& model)
{
    auto& mhdmodel = dynamic_cast<MHDModel&>(model);

    mhdmodel.resourcesManager->registerResources(fluxes_.rho_fx);
    mhdmodel.resourcesManager->registerResources(fluxes_.rhoV_fx);
    mhdmodel.resourcesManager->registerResources(fluxes_.Etot_fx);

    if constexpr (dimension >= 2)
    {
        mhdmodel.resourcesManager->registerResources(fluxes_.rho_fy);
        mhdmodel.resourcesManager->registerResources(fluxes_.rhoV_fy);
        mhdmodel.resourcesManager->registerResources(fluxes_.Etot_fy);

        if constexpr (dimension == 3)
        {
            mhdmodel.resourcesManager->registerResources(fluxes_.rho_fz);
            mhdmodel.resourcesManager->registerResources(fluxes_.rhoV_fz);
            mhdmodel.resourcesManager->registerResources(fluxes_.Etot_fz);
        }
    }

    mhdmodel.resourcesManager->registerResources(fluxSum_.rho_fx);
    mhdmodel.resourcesManager->registerResources(fluxSum_.rhoV_fx);
    mhdmodel.resourcesManager->registerResources(fluxSum_.Etot_fx);

    if constexpr (dimension >= 2)
    {
        mhdmodel.resourcesManager->registerResources(fluxSum_.rho_fy);
        mhdmodel.resourcesManager->registerResources(fluxSum_.rhoV_fy);
        mhdmodel.resourcesManager->registerResources(fluxSum_.Etot_fy);

        if constexpr (dimension == 3)
        {
            mhdmodel.resourcesManager->registerResources(fluxSum_.rho_fz);
            mhdmodel.resourcesManager->registerResources(fluxSum_.rhoV_fz);
            mhdmodel.resourcesManager->registerResources(fluxSum_.Etot_fz);
        }
    }
    mhdmodel.resourcesManager->registerResources(fluxSumE_);

    mhdmodel.resourcesManager->registerResources(stateOld_);

    evolve_.registerResources(mhdmodel);
}

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::allocate(
    IPhysicalModel_t& model, patch_t& patch, double const allocateTime) const

{
    auto& mhdmodel = dynamic_cast<MHDModel&>(model);

    mhdmodel.resourcesManager->allocate(fluxes_.rho_fx, patch, allocateTime);
    mhdmodel.resourcesManager->allocate(fluxes_.rhoV_fx, patch, allocateTime);
    mhdmodel.resourcesManager->allocate(fluxes_.Etot_fx, patch, allocateTime);

    if constexpr (dimension >= 2)
    {
        mhdmodel.resourcesManager->allocate(fluxes_.rho_fy, patch, allocateTime);
        mhdmodel.resourcesManager->allocate(fluxes_.rhoV_fy, patch, allocateTime);
        mhdmodel.resourcesManager->allocate(fluxes_.Etot_fy, patch, allocateTime);

        if constexpr (dimension == 3)
        {
            mhdmodel.resourcesManager->allocate(fluxes_.rho_fz, patch, allocateTime);
            mhdmodel.resourcesManager->allocate(fluxes_.rhoV_fz, patch, allocateTime);
            mhdmodel.resourcesManager->allocate(fluxes_.Etot_fz, patch, allocateTime);
        }
    }

    mhdmodel.resourcesManager->allocate(fluxSum_.rho_fx, patch, allocateTime);
    mhdmodel.resourcesManager->allocate(fluxSum_.rhoV_fx, patch, allocateTime);
    mhdmodel.resourcesManager->allocate(fluxSum_.Etot_fx, patch, allocateTime);

    if constexpr (dimension >= 2)
    {
        mhdmodel.resourcesManager->allocate(fluxSum_.rho_fy, patch, allocateTime);
        mhdmodel.resourcesManager->allocate(fluxSum_.rhoV_fy, patch, allocateTime);
        mhdmodel.resourcesManager->allocate(fluxSum_.Etot_fy, patch, allocateTime);

        if constexpr (dimension == 3)
        {
            mhdmodel.resourcesManager->allocate(fluxSum_.rho_fz, patch, allocateTime);
            mhdmodel.resourcesManager->allocate(fluxSum_.rhoV_fz, patch, allocateTime);
            mhdmodel.resourcesManager->allocate(fluxSum_.Etot_fz, patch, allocateTime);
        }
    }
    mhdmodel.resourcesManager->allocate(fluxSumE_, patch, allocateTime);

    mhdmodel.resourcesManager->allocate(stateOld_, patch, allocateTime);

    evolve_.allocate(mhdmodel, patch, allocateTime);
}

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::fillMessengerInfo(
    std::unique_ptr<amr::IMessengerInfo> const& info) const

{
    auto& mhdInfo = dynamic_cast<amr::MHDMessengerInfo&>(*info);

    evolve_.fillMessengerInfo(mhdInfo);

    auto&& [timeFluxes, timeElectric] = evolve_.exposeFluxes();

    mhdInfo.reflux          = core::AllFluxesNames{timeFluxes};
    mhdInfo.refluxElectric  = timeElectric.name();
    mhdInfo.fluxSum         = core::AllFluxesNames{fluxSum_};
    mhdInfo.fluxSumElectric = fluxSumE_.name();
}

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::prepareStep(IPhysicalModel_t& model,
                                                                         level_t& level,
                                                                         double const currentTime)
{
    PHARE_LOG_SCOPE(1, "SolverMHD::prepareStep");

    oldTime_[level.getLevelNumber()] = currentTime;

    auto& mhdModel = dynamic_cast<MHDModel&>(model);

    auto& rho  = mhdModel.state.rho;
    auto& rhoV = mhdModel.state.rhoV;
    auto& B    = mhdModel.state.B;
    auto& Etot = mhdModel.state.Etot;

    for (auto& patch : level)
    {
        auto dataOnPatch
            = mhdModel.resourcesManager->setOnPatch(*patch, rho, rhoV, B, Etot, stateOld_);

        mhdModel.resourcesManager->setTime(stateOld_.rho, *patch, currentTime);
        mhdModel.resourcesManager->setTime(stateOld_.rhoV, *patch, currentTime);
        mhdModel.resourcesManager->setTime(stateOld_.B, *patch, currentTime);
        mhdModel.resourcesManager->setTime(stateOld_.Etot, *patch, currentTime);

        stateOld_.rho.copyData(rho);
        stateOld_.rhoV.copyData(rhoV);
        stateOld_.B.copyData(B);
        stateOld_.Etot.copyData(Etot);
    }
}


template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::accumulateFluxSum(
    IPhysicalModel_t& model, level_t& level, double const coef)
{
    PHARE_LOG_SCOPE(1, "SolverMHD::accumulateFluxSum");

    auto& mhdModel = dynamic_cast<MHDModel&>(model);
    auto& rm       = *mhdModel.resourcesManager;

    // MacOS clang still unhappy with structured bindings captures in lambdas
    auto&& tf          = evolve_.exposeFluxes();
    auto& timeFluxes   = std::get<0>(tf);
    auto& timeElectric = std::get<1>(tf);

    for (auto& _ : rm.enumerate(level, fluxSum_, fluxSumE_, timeFluxes, timeElectric))
    {
        core::operate<core::PlusEqualsProduct>(fluxSum_, timeFluxes, coef);
        core::operate<core::PlusEqualsProduct>(fluxSumE_, timeElectric, coef);
    }
}

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::resetFluxSum(IPhysicalModel_t& model,
                                                                          level_t& level)
{
    auto& mhdModel = dynamic_cast<MHDModel&>(model);
    auto& rm       = *mhdModel.resourcesManager;

    for (auto& _ : rm.enumerate(level, fluxSum_, fluxSumE_))
    {
        fluxSum_.zero();
        fluxSumE_.zero();
    }
}


template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::reflux(IPhysicalModel_t& model,
                                                                    level_t& level,
                                                                    IMessenger& messenger,
                                                                    double const time)
{
    auto& bc                          = dynamic_cast<Messenger&>(messenger);
    auto& mhdModel                    = dynamic_cast<MHDModel&>(model);
    auto&& [timeFluxes, timeElectric] = evolve_.exposeFluxes();

    reflux_euler_(mhdModel, stateOld_, mhdModel.state, timeElectric, timeFluxes, bc, level, time,
                  time - oldTime_[level.getLevelNumber()]);
}

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::advanceLevel(
    hierarchy_t const& hierarchy, int const levelNumber, IPhysicalModel_t& model,
    IMessenger& fromCoarserMessenger, double const currentTime, double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverMHD::advanceLevel");

    auto& mhdModel    = dynamic_cast<MHDModel&>(model);
    auto& fromCoarser = dynamic_cast<Messenger&>(fromCoarserMessenger);
    auto level        = hierarchy.getPatchLevel(levelNumber);

    try
    {
        // the step's fluxes feed the flux sum of a level with a coarser one and the reflux of a
        // level with a finer one
        evolve_.keepFluxes(levelNumber != 0 || hierarchy.finerLevelExists(levelNumber));
        evolve_(mhdModel, mhdModel.state, fluxes_, fromCoarser, *level, currentTime, newTime);

        PHARE_DEBUG_DO({ mhdNaNCheck_(mhdModel, *level, currentTime); })
    }
    catch (core::DictionaryException& ex)
    {
        PHARE_LOG_ERROR(ex());
    }

    mhdModel.updateExternalField(*level, newTime);

    if (mpi::any_errors())
        throw core::DictionaryException{}("ID", "SolverMHD::advanceLevel");
}

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
double SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::computeStableDt(
    IPhysicalModel_t& model, level_t& level, CFLNumbers const& cflNumbers)
{
    PHARE_LOG_SCOPE(1, "SolverMHD::computeStableDt");

    auto const [wave, diffusive] = cflNumbers;

    auto& mhdModel = dynamic_cast<MHDModel&>(model);
    auto& rho      = mhdModel.state.rho;
    auto& rhoV     = mhdModel.state.rhoV;
    auto& B        = mhdModel.state.B;
    auto& Etot     = mhdModel.state.Etot;

    double dt                = std::numeric_limits<double>::max();
    bool nonFiniteCellLogged = false;

    for (auto& patch : level)
    {
        auto const& layout = amr::layoutFromPatch<GridLayout>(*patch);
        auto _             = mhdModel.resourcesManager->setOnPatch(*patch, rho, rhoV, B, Etot);

        auto const meshSize = layout.meshSize();

        // diffusive cfl constraint
        if (eta_ > 0)
        {
            double invdx2 = 0;
            for (std::size_t d = 0; d < dimension; ++d)
                invdx2 += 1.0 / (meshSize[d] * meshSize[d]);
            dt = std::min(dt, diffusive / (2.0 * eta_ * invdx2));
        }

        auto const& rhoVx = rhoV(core::Component::X);
        auto const& rhoVy = rhoV(core::Component::Y);
        auto const& rhoVz = rhoV(core::Component::Z);
        auto const& Bx    = B(core::Component::X);
        auto const& By    = B(core::Component::Y);
        auto const& Bz    = B(core::Component::Z);

        // wave cfl constraint: invDtWave and wave / invDtWave for the cells of a line, then
        // the minimum over its finite ones
        static thread_local std::vector<double> lineDt;
        layout.evalOnLines(rho, [&](core::MeshIndex<dimension> const& first,
                                    std::uint32_t const n) {
            if (lineDt.size() < 2 * n)
                lineDt.resize(2 * n);
            double* const dtl = lineDt.data();
            double* const inv = dtl + n;

            auto const at = [&](auto const& F) -> double const* { return &F(first); };
            // GridLayout::project's weights to the cell centre, and its points as pointers along
            // the line
            auto const projection = [&]<auto src>(auto const& F) {
                constexpr auto wps = core::recenteringStencil<GridLayout::centering(src),
                                                              GridLayout::centering(Scalar::rho)>();
                std::array<double, wps.size()> coefs;
                std::array<double const*, wps.size()> points;
                for (std::size_t w = 0; w < wps.size(); ++w)
                {
                    coefs[w]  = wps[w].coef;
                    points[w] = &F(first + wps[w].indexes);
                }
                return std::make_pair(coefs, points);
            };
            auto const [cx, px] = projection.template operator()<Scalar::Bx>(Bx);
            auto const [cy, py] = projection.template operator()<Scalar::By>(By);
            auto const [cz, pz] = projection.template operator()<Scalar::Bz>(Bz);
            double const *pr = at(rho), *pvx = at(rhoVx), *pvy = at(rhoVy), *pvz = at(rhoVz),
                         *pE = at(Etot);

            PHARE_VECTORIZE_IVDEP
            for (std::uint32_t k = 0; k < n; ++k)
            {
                auto const r  = pr[k];
                auto const vx = pvx[k] / r;
                auto const vy = pvy[k] / r;
                auto const vz = pvz[k] / r;

                // pack expansions, so that the loop over k is the innermost one
                auto const projected
                    = [&]<std::size_t... w>(auto const& coefs, auto const& points,
                                            std::index_sequence<w...>) PHARE_LAMBDA_ALWAYS_INLINE {
                          double value = 0.;
                          ((value += coefs[w] * points[w][k]), ...);
                          return value;
                      };
                auto const bx = projected(
                    cx, px, std::make_index_sequence<std::tuple_size_v<decltype(cx)>>{});
                auto const by = projected(
                    cy, py, std::make_index_sequence<std::tuple_size_v<decltype(cy)>>{});
                auto const bz = projected(
                    cz, pz, std::make_index_sequence<std::tuple_size_v<decltype(cz)>>{});

                auto const P     = core::eosEtotToP(gamma_, r, vx, vy, vz, bx, by, bz, pE[k]);
                auto const BdotB = bx * bx + by * by + bz * bz;

                std::array<double, 3> const v{vx, vy, vz};
                std::array<double, 3> const b{bx, by, bz};

                // sum_d (|v_d| + c_fast_d + v_w_d - v_A) / dx_d over simulated directions
                auto const waveRate = [&](std::size_t d) PHARE_LAMBDA_ALWAYS_INLINE {
                    auto const cfast = core::compute_fast_magnetosonic_(gamma_, r, b[d], BdotB, P);
                    // Hall whistler
                    auto const cw = isHall_ ? core::compute_whistler_(1.0 / meshSize[d], r, BdotB)
                                                  - std::sqrt(BdotB / r)
                                            : 0.0;
                    return (std::abs(v[d]) + cfast + cw) / meshSize[d];
                };
                double invDtWave = 0;
                [&]<std::size_t... d>(std::index_sequence<d...>) PHARE_LAMBDA_ALWAYS_INLINE {
                    ((invDtWave += waveRate(d)), ...);
                }(std::make_index_sequence<dimension>{});
                inv[k] = invDtWave;
                dtl[k] = wave / invDtWave;
            }
            for (std::uint32_t k = 0; k < n; ++k)
            {
                if (std::isfinite(inv[k]))
                    dt = std::min(dt, dtl[k]);
                else if (!nonFiniteCellLogged)
                {
                    auto index = first;
                    index[dimension - 1] += k;
                    logNonFiniteWaveSpeed_(layout, level, mhdModel.state, index);
                    nonFiniteCellLogged = true; // print only the first one
                }
            }
        });
    }

    return nonFiniteCellLogged ? -1.0 : dt;
}

template<typename MHDModel, typename AMR_Types, typename TimeIntegratorStrategy>
void SolverMHD<MHDModel, AMR_Types, TimeIntegratorStrategy>::mhdNaNCheck_(MHDModel& model,
                                                                          level_t const& level,
                                                                          double time)
{
    auto& rm  = model.resourcesManager;
    auto& rho = model.state.rho;

    auto check_nans = [&](auto const& field, auto const& origin,
                          core::MeshIndex<MHDModel::dimension> const& index) {
        if (std::isnan(field(index)))
        {
            std::stringstream ss;
            ss << "NaN detected in MHD field at index " << index << " on patch of origin " << origin
               << " on level " << level.getLevelNumber() << " at time " << time;
            core::DictionaryException ex{"cause", ss.str()};
            throw ex;
        }
    };

    for (auto const& patch : rm->enumerate(level, rho))
    {
        auto layout = amr::layoutFromPatch<GridLayout>(*patch);
        layout.evalOnGhostBox(
            rho, [&](auto const&... args) { check_nans(rho, layout.origin(), {args...}); });
    }
}

} // namespace PHARE::solver

#endif
