#ifndef PHARE_ELECTRONS_HPP
#define PHARE_ELECTRONS_HPP

#include "core/def.hpp"
#include "core/errors.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/utilities/array.hpp"
#include "core/utilities/logic.hpp"
#include "core/utilities/point/point.hpp"
#include "core/numerics/noise_filter/noise_filter.hpp"
#include "core/numerics/pressure_term/pressure_term.hpp"

#include "initializer/data_provider.hpp"

#include <string>
#include <sstream>


namespace PHARE::core
{


template<typename Ions>
class StandardHybridElectronFluxComputer
{
public:
    using VecField   = Ions::vecfield_type;
    using Field      = Ions::field_type;
    using GridLayout = Ions::gridlayout_type;
    using Scalar     = GridLayout::Scalar;

    static constexpr auto dimension = GridLayout::dimension;

    StandardHybridElectronFluxComputer(PHARE::initializer::PHAREDict const& dict, Ions& ions,
                                       VecField& J)
        : ions_{ions}
        , J_{J}
        , electronFlux_{"StandardHybridElectronFluxComputer_flux", HybridQuantity::Vector::J}
        , filteredDensity_{"StandardHybridElectronFluxComputer_filteredDensity",
                           HybridQuantity::Scalar::rho}
        , filtersNoise_{cppdict::get_value(dict, "noise_filter", false)}
    {
    }

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------


    NO_DISCARD bool isUsable() const
    {
        return core::isUsable(ions_, J_, electronFlux_, filteredDensity_);
    }

    NO_DISCARD bool isSettable() const
    {
        return core::isSettable(electronFlux_, filteredDensity_, ions_, J_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(electronFlux_, ions_, J_, filteredDensity_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(electronFlux_, ions_, J_, filteredDensity_);
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------




    // whether Ohm reads the ion moments n and Ji through NoiseFilter. The solver must then filter
    // the fields it pushes the ions with, too: the ion energy is conserved with both or none
    NO_DISCARD bool filtersNoise() const { return filtersNoise_; }

    // the density Ohm's law and the pressure closure read: the ion charge density n, or F n with
    // the noise filter, then valid once computeDensity has run
    NO_DISCARD Field const& density() const
    {
        return filtersNoise_ ? filteredDensity_ : ions_.chargeDensity();
    }
    NO_DISCARD Field& density() { return filtersNoise_ ? filteredDensity_ : ions_.chargeDensity(); }


    // electron flux G = n Ve on the E nodes (where J and E live), what Ohm's ideal term reads
    NO_DISCARD VecField const& flux() const { return electronFlux_; }
    NO_DISCARD VecField& flux() { return electronFlux_; }


    void computeDensity(GridLayout const& layout)
    {
        if (!filtersNoise_)
            return;

        // the ghost layers beyond keep n, so that Pe, computed on the whole array, is defined there
        filteredDensity_.copyData(ions_.chargeDensity());
        filterWhereOhmReads_(layout, ions_.chargeDensity(), filteredDensity_);
        throwIfFilteredDensityNotPositive_(layout);
    }

    // G = n Ve = Ji - J, with Ji the ion charge flux averaged to the E nodes
    // (Ions::chargeFluxE), F Ji with the noise filter, and J the total current: J = Ji + Je and
    // Je = -n Ve. J comes from B, it is smooth and not filtered. The flux is charge
    // weighted, not mass weighted (#1466). Computed one node beyond the domain because Ohm reads
    // it there (#1577); Ji and J are valid there (Ampere fills J on the ghost box shrunk by 1).
    void computeFlux(GridLayout const& layout)
    {
        auto const& Ji = ionCurrentOhmReads_(layout);
        for (auto const component : {Component::X, Component::Y, Component::Z})
        {
            auto& electronFluxComp       = electronFlux_(component);
            auto const& ionCurrentComp   = Ji(component);
            auto const& totalCurrentComp = J_(component);
            layout.evalOnBiggerBox(
                electronFluxComp, ghostLayersOhmReads_(), [&](auto const&... node) {
                    electronFluxComp(node...) = ionCurrentComp(node...) - totalCurrentComp(node...);
                });
        }
    }

    // Ve = G / n on the moment nodes, G averaged from the E nodes, for code that needs the
    // electron velocity (e.g. a non-isothermal closure). Nothing in the time loop does, so it is
    // not stored: the caller owns Ve (HybridQuantity::Vector::V) and calls this after
    // computeFlux. Domain nodes only.
    void computeVelocity(GridLayout const& layout, VecField& Ve) const
    {
        auto const& [Gx, Gy, Gz]    = electronFlux_();
        auto const& [Vex, Vey, Vez] = Ve(); // a tuple of references: Vex is writable
        velocityComponent_<Scalar::Jx, Scalar::Vx>(layout, Gx, Vex);
        velocityComponent_<Scalar::Jy, Scalar::Vy>(layout, Gy, Vey);
        velocityComponent_<Scalar::Jz, Scalar::Vz>(layout, Gz, Vez);
    }


private:
    static constexpr std::uint32_t nbrGhostLayersOhmReads = 1; // (#1577)

    static auto ghostLayersOhmReads_()
    {
        return Point<std::uint32_t, dimension>{
            ConstArray<std::uint32_t, dimension>(nbrGhostLayersOhmReads)};
    }

    static void filterWhereOhmReads_(GridLayout const& layout, auto const& a, auto& filtered)
    {
        NoiseFilter<GridLayout>{layout}(a, filtered, nbrGhostLayersOhmReads);
    }

    // Ji, or F Ji with the noise filter. F Ji is formed in electronFlux_ itself, from which
    // computeFlux then subtracts J in place: no extra field
    VecField const& ionCurrentOhmReads_(GridLayout const& layout)
    {
        if (!filtersNoise_)
            return ions_.chargeFluxE();

        filterWhereOhmReads_(layout, ions_.chargeFluxE(), electronFlux_);
        return electronFlux_;
    }

    // F has negative weights: where n drops by more than 33 from one node to the next (17 if it
    // rises again 3 to 5 nodes further), F n is negative although n is positive, and Ohm divides by
    // it. No floor: it would hide a density the filter cannot represent
    void throwIfFilteredDensityNotPositive_(GridLayout const& layout) const
    {
        layout.evalOnBiggerBox(filteredDensity_, ghostLayersOhmReads_(), [&](auto const&... node) {
            bool const isPositive = filteredDensity_(node...) > 0; // false for a NaN too
            if (!isPositive)
                throw DictionaryException{"cause", notPositiveMessage_(layout, Point{node...})};
        });
    }

    // where, both densities, and what the user can do
    std::string notPositiveMessage_(GridLayout const& layout,
                                    Point<std::uint32_t, dimension> const& node) const
    {
        auto const position
            = layout.fieldNodeCoordinates(filteredDensity_, layout.localToAMR(node.as_signed()));

        std::stringstream message;
        message << "the filtered ion density is not positive: " << filteredDensity_(node) << " at "
                << position.str() << ", where the ion density is " << ions_.chargeDensity()(node)
                << ". The density varies too much from one cell to the next for the noise filter:"
                   " refine there, or run with noise_filter=False";
        return message.str();
    }

    template<auto fluxQty, auto velocityQty>
    void velocityComponent_(GridLayout const& layout, Field const& fluxComp,
                            Field& velocityComp) const
    {
        auto const& Ne = density();
        layout.evalOnBox(Ne, [&](auto const&... args) {
            auto const node = std::array{args...};
            velocityComp(node)
                = GridLayout::template project<fluxQty, velocityQty>(fluxComp, node) / Ne(node);
        });
    }

    Ions ions_;
    VecField J_;
    VecField electronFlux_;
    Field filteredDensity_;
    bool filtersNoise_;
};



template<typename Ions>
class IsothermalElectronPressureClosure
{
    using GridLayout = Ions::gridlayout_type;
    using VecField   = Ions::vecfield_type;
    using Field      = Ions::field_type;

public:
    using field_type = Field;

    explicit IsothermalElectronPressureClosure(PHARE::initializer::PHAREDict const& dict)
        : Te_{dict["Te"].template to<double>()}
        , Pe_{"Pe", HybridQuantity::Scalar::P}
        , pressureTerm_{"pressureTerm", HybridQuantity::Vector::E}
        , isothermalPressureTerm_{Te_}
    {
    }


    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------


    NO_DISCARD bool isUsable() const { return core::isUsable(Pe_, pressureTerm_); }

    NO_DISCARD bool isSettable() const { return core::isSettable(Pe_, pressureTerm_); }

    struct PressureProperty
    {
        std::string name;
        HybridQuantity::Scalar qty;
    };

    using PressureProperties = std::vector<PressureProperty>;

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(Pe_, pressureTerm_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(Pe_, pressureTerm_);
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------



    // Ohm does not read Pe: its pressure term comes from computePressureTerm, which only needs n
    // and Te here. Pe is kept for now for further internal use by non-isothermal pressure laws, and
    // for the upcoming electron pressure diagnostics (#1548).
    NO_DISCARD Field& pressure() { return Pe_; }
    NO_DISCARD Field const& pressure() const { return Pe_; }

    // n: the density Ohm reads
    void computePressure(GridLayout const& /*layout*/, Field const& n)
    {
        static_assert(Field::is_contiguous, "Error - assumes Field date is contiguous");

        if (!Pe_.isUsable())
            throw std::runtime_error("Error - isothermal closure pressure not usable");

        std::transform(std::begin(n), std::end(n), std::begin(Pe_),
                       [this](auto const nodeDensity) { return nodeDensity * Te_; });
    }

    // Ohm's electron pressure term on the E edges of this patch (see pressure_term.hpp).
    // Electrons::update calls it after computePressure; code that runs the electron steps one by
    // one must call it too.
    void computePressureTerm(GridLayout const& layout, Field const& n)
    {
        isothermalPressureTerm_(layout, n, pressureTerm_);
    }

    NO_DISCARD VecField const& pressureTerm() const { return pressureTerm_; }

private:
    double const Te_ = 0;
    Field Pe_;
    VecField pressureTerm_;
    IsothermalPressureTerm<GridLayout> isothermalPressureTerm_;
};




template<typename Ions>
class ElectronMomentModel
{
    using VecField     = Ions::vecfield_type;
    using Field        = Ions::field_type;
    using GridLayout   = Ions::gridlayout_type;
    using FluxComputer = StandardHybridElectronFluxComputer<Ions>;

public:
    ElectronMomentModel(PHARE::initializer::PHAREDict const& dict, Ions& ions, VecField& J)
        : fluxComput_{dict, ions, J}
        , pressureClosure_{dict["pressure_closure"]}
    {
    }

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD bool isUsable() const
    {
        return fluxComput_.isUsable() and pressureClosure_.isUsable();
    }

    NO_DISCARD bool isSettable() const { return fluxComput_.isSettable(); }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(fluxComput_, pressureClosure_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(fluxComput_, pressureClosure_);
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------


    NO_DISCARD Field const& density() const { return fluxComput_.density(); }

    NO_DISCARD Field& density() { return fluxComput_.density(); }


    NO_DISCARD VecField const& flux() const { return fluxComput_.flux(); }

    NO_DISCARD VecField& flux() { return fluxComput_.flux(); }

    void computeVelocity(GridLayout const& layout, VecField& Ve) const
    {
        fluxComput_.computeVelocity(layout, Ve);
    }


    NO_DISCARD Field const& pressure() const { return pressureClosure_.pressure(); }
    NO_DISCARD Field& pressure() { return pressureClosure_.pressure(); }



    NO_DISCARD bool filtersNoise() const { return fluxComput_.filtersNoise(); }

    void computeDensity(GridLayout const& layout) { fluxComput_.computeDensity(layout); }
    void computeFlux(GridLayout const& layout) { fluxComput_.computeFlux(layout); }
    void computePressure(GridLayout const& layout)
    {
        pressureClosure_.computePressure(layout, density());
    }

    void computePressureTerm(GridLayout const& layout)
    {
        pressureClosure_.computePressureTerm(layout, density());
    }

    NO_DISCARD VecField const& pressureTerm() const { return pressureClosure_.pressureTerm(); }

private:
    FluxComputer fluxComput_;
    IsothermalElectronPressureClosure<Ions> pressureClosure_;
};



template<typename Ions>
class Electrons
{
    using VecField   = Ions::vecfield_type;
    using Field      = Ions::field_type;
    using GridLayout = Ions::gridlayout_type;

public:
    Electrons(PHARE::initializer::PHAREDict const& dict, Ions& ions, VecField& J)
        : momentModel_{dict, ions, J}
    {
    }


    void update(GridLayout const& layout)
    {
        if (!isUsable())
            throw std::runtime_error("Error - Electron is not usable");

        momentModel_.computeDensity(layout);
        momentModel_.computeFlux(layout);
        momentModel_.computePressure(layout);
        momentModel_.computePressureTerm(layout);
    }


    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD bool isUsable() const { return momentModel_.isUsable(); }

    NO_DISCARD bool isSettable() const { return momentModel_.isSettable(); }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(momentModel_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(momentModel_);
    }



    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------




    NO_DISCARD bool filtersNoise() const { return momentModel_.filtersNoise(); }

    NO_DISCARD Field const& density() const { return momentModel_.density(); }
    NO_DISCARD VecField const& flux() const { return momentModel_.flux(); }
    NO_DISCARD Field const& pressure() const { return momentModel_.pressure(); }


    NO_DISCARD Field& density() { return momentModel_.density(); }
    NO_DISCARD VecField& flux() { return momentModel_.flux(); }
    NO_DISCARD Field& pressure() { return momentModel_.pressure(); }

    // electron velocity on the moment nodes into a caller-owned Ve, on demand (not stored)
    void computeVelocity(GridLayout const& layout, VecField& Ve) const
    {
        momentModel_.computeVelocity(layout, Ve);
    }

    void computePressureTerm(GridLayout const& layout) { momentModel_.computePressureTerm(layout); }
    NO_DISCARD VecField const& pressureTerm() const { return momentModel_.pressureTerm(); }

private:
    ElectronMomentModel<Ions> momentModel_;
};

} // namespace PHARE::core


#endif
