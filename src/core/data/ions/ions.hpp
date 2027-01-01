#ifndef PHARE_IONS_HPP
#define PHARE_IONS_HPP

#include <algorithm>
#include <functional>
#include <iterator>
#include <sstream>
#include <string>
#include <cmath>
#include <vector>
#include <array>
#include <stdexcept>


#include "core/def.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "initializer/data_provider.hpp"
#include "particle_initializers/particle_initializer_factory.hpp"
#include "core/utilities/algorithm.hpp"
#include "core/utilities/logic.hpp"
#include "core/utilities/array.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/range/range.hpp"

namespace PHARE
{
namespace core
{
    template<typename IonPopulation, typename GridLayout>
    class Ions
    {
    public:
        using value_type                = IonPopulation;
        using field_type                = IonPopulation::field_type;
        using vecfield_type             = IonPopulation::vecfield_type;
        using Float                     = field_type::type;
        using tensorfield_type          = IonPopulation::tensorfield_type;
        using particle_array_type       = IonPopulation::particle_array_type;
        using gridlayout_type           = GridLayout;
        static constexpr auto dimension = GridLayout::dimension;


        Ions(Ions const&) = default;
        Ions(Ions&&)      = default;


        explicit Ions(PHARE::initializer::PHAREDict const& dict)
            : massDensity_{massDensityName(), HybridQuantity::Scalar::rho}
            , chargeDensity_{chargeDensityName(), HybridQuantity::Scalar::rho}
            , bulkVelocity_{"bulkVel", HybridQuantity::Vector::V}
            , populations_{generate_from(
                  [&dict](auto ipop) { //
                      return IonPopulation{dict["pop" + std::to_string(ipop)]};
                  },
                  dict["nbrPopulations"].template to<std::size_t>())}
            , momentumTensor_{"momentumTensor", HybridQuantity::Tensor::M}
            , chargeFlux_{"chargeFlux", HybridQuantity::Vector::V}
            , chargeFluxE_{"chargeFluxE", HybridQuantity::Vector::J}
        {
        }


        NO_DISCARD auto nbrPopulations() const { return populations_.size(); }
        NO_DISCARD auto size() const { return nbrPopulations(); }

        NO_DISCARD field_type const& massDensity() const { return massDensity_; }
        NO_DISCARD field_type& massDensity() { return massDensity_; }

        NO_DISCARD field_type const& chargeDensity() const { return chargeDensity_; }
        NO_DISCARD field_type& chargeDensity() { return chargeDensity_; }

        NO_DISCARD vecfield_type const& velocity() const { return bulkVelocity_; }
        NO_DISCARD vecfield_type& velocity() { return bulkVelocity_; }

        NO_DISCARD vecfield_type const& chargeFlux() const { return chargeFlux_; }
        NO_DISCARD vecfield_type& chargeFlux() { return chargeFlux_; }

        // the charge flux averaged to the E nodes: the ion current Ohm's law reads (#1577)
        NO_DISCARD vecfield_type const& chargeFluxE() const { return chargeFluxE_; }
        NO_DISCARD vecfield_type& chargeFluxE() { return chargeFluxE_; }

        NO_DISCARD std::string static chargeDensityName() { return "chargeDensity"; }
        NO_DISCARD std::string static massDensityName() { return "massDensity"; }

        tensorfield_type const& momentumTensor() const { return momentumTensor_; }
        tensorfield_type& momentumTensor() { return momentumTensor_; }

        // the charge density of a population is its charge times its particle density,
        // which is complete (border sums, level ghost particles) when this is called
        void computePopulationChargeDensities()
        {
            for (auto& pop : populations_)
            {
                auto const& particleDensity = pop.particleDensity();
                std::transform(std::begin(particleDensity), std::end(particleDensity),
                               std::begin(pop.chargeDensity()),
                               [q = pop.charge()](Float const& n) { return q * n; });
            }
        }

        void computeChargeDensity()
        {
            computePopulationChargeDensities();

            chargeDensity_.zero();

            for (auto const& pop : populations_)
            {
                // we sum over all nodes contiguously, including ghosts
                // nodes. This is more efficient and easier to code as we don't
                // have to account for the field dimensionality.

                auto const& popDensity = pop.chargeDensity();
                std::transform(std::begin(chargeDensity_), std::end(chargeDensity_),
                               std::begin(popDensity), std::begin(chargeDensity_),
                               std::plus<Float>{});
            }
        }

        void computeMassDensity()
        {
            massDensity_.zero();

            for (auto const& pop : populations_)
            {
                // we sum over all nodes contiguously, including ghosts
                // nodes. This is more efficient and easier to code as we don't
                // have to account for the field dimensionality.

                auto& popDensity = pop.particleDensity();
                std::transform(
                    std::begin(massDensity_), std::end(massDensity_), std::begin(popDensity),
                    std::begin(massDensity_),
                    [&pop](auto const& n, auto const& pop_n) { return n + pop_n * pop.mass(); });
            }
        }


        void computeBulkVelocity()
        {
            computeMassDensity();

            bulkVelocity_.zero();
            auto& vx = bulkVelocity_.getComponent(Component::X);
            auto& vy = bulkVelocity_.getComponent(Component::Y);
            auto& vz = bulkVelocity_.getComponent(Component::Z);

            for (auto& pop : populations_)
            {
                // account for mass only if populations have different masses
                std::function<Float(Float, Float)> plusMass
                    = [&pop](Float const& v, Float const& f) { return v + f * pop.mass(); };

                auto const& flux    = pop.flux();
                auto&& [fx, fy, fz] = flux();

                std::transform(std::begin(vx), std::end(vx), std::begin(fx), std::begin(vx),
                               plusMass);
                std::transform(std::begin(vy), std::end(vy), std::begin(fy), std::begin(vy),
                               plusMass);
                std::transform(std::begin(vz), std::end(vz), std::begin(fz), std::begin(vz),
                               plusMass);
            }


            std::transform(std::begin(vx), std::end(vx), std::begin(massDensity_), std::begin(vx),
                           std::divides<Float>{});
            std::transform(std::begin(vy), std::end(vy), std::begin(massDensity_), std::begin(vy),
                           std::divides<Float>{});
            std::transform(std::begin(vz), std::end(vz), std::begin(massDensity_), std::begin(vz),
                           std::divides<Float>{});
        }


        // the totals the time loop keeps up to date: the charge density and the charge flux, which
        // Ohm needs, and the moments outputs write. The flux is averaged to the E nodes once its
        // ghosts are filled (computeChargeFluxOnENodes). Only the momentum tensors wait for an
        // output (HybridLazyMoments)
        void computeDensitiesAndFluxes()
        {
            computeChargeDensity();
            computeBulkVelocity();
            computeChargeFlux();
        }

        // for ions that changed since the time loop's deposit (HybridLazyMoments). Not the total
        // charge density and charge fluxes: under a finer level they are coarsened from it
        void computeMomentsNotCoarsened()
        {
            computePopulationChargeDensities();
            computeBulkVelocity();
        }

        // sum_s q_s F_s, the charge flux on the moment nodes
        void computeChargeFlux()
        {
            chargeFlux_.zero();

            for (auto const& pop : populations_)
            {
                auto const plusCharge
                    = [q = pop.charge()](Float const& c, Float const& f) { return c + q * f; };

                for (std::size_t i = 0; i < chargeFlux_.size(); ++i)
                {
                    auto& c       = chargeFlux_[i];
                    auto const& f = pop.flux()[i];
                    std::transform(std::begin(c), std::end(c), std::begin(f), std::begin(c),
                                   plusCharge);
                }
            }
        }

        // the charge flux averaged from the moment nodes to the E nodes: the ion current Ohm's
        // law reads. The particles gather E with the transpose of this average (Interpolator), so
        // the work of E on the ions is exactly the grid sum of chargeFluxE.E (#1577). Computed one
        // node beyond the domain, where Ohm reads it: the ghosts of the charge flux must be filled
        // (HybridMessenger::fillIonMomentGhosts, which calls this)
        void computeChargeFluxOnENodes(GridLayout const& layout)
        {
            using enum HybridQuantity::Scalar;
            averageChargeFluxToENodes_<Vx, Jx>(layout, Component::X);
            averageChargeFluxToENodes_<Vy, Jy>(layout, Component::Y);
            averageChargeFluxToENodes_<Vz, Jz>(layout, Component::Z);
        }

        void computeFullMomentumTensor()
        {
            momentumTensor_.zero();
            auto& mom = momentumTensor_;

            for (auto& pop : populations_)
            {
                auto& p_mom = pop.momentumTensor();
                for (auto p_mij = p_mom.begin(), mij = mom.begin(); p_mij != p_mom.end();
                     ++p_mij, ++mij)
                {
                    std::transform(std::begin(*mij), std::end(*mij), std::begin(*p_mij),
                                   std::begin(*mij), std::plus<typename field_type::type>{});
                }
            }
        }


        // drops the domain particles of all populations located in `boxes`
        template<typename Boxes>
        void eraseDomainParticlesIn(Boxes const& boxes)
        {
            if (boxes.empty())
                return;

            for (auto& pop : populations_)
            {
                auto& particles = pop.domainParticles();
                auto range      = makeIndexRange(particles);
                auto const kept = particles.partition(
                    range, [&](auto const& cell) { return !isIn(Point{cell}, boxes); });
                particles.erase(makeRange(particles, kept.iend(), particles.size()));
            }
        }


        NO_DISCARD auto begin() { return std::begin(populations_); }
        NO_DISCARD auto end() { return std::end(populations_); }
        NO_DISCARD auto begin() const { return std::begin(populations_); }
        NO_DISCARD auto end() const { return std::end(populations_); }

        NO_DISCARD auto& population(std::size_t const i)
        {
            if (i >= populations_.size())
                throw std::out_of_range("Ions population index out of range");
            return populations_[i];
        }

        NO_DISCARD auto const& population(std::size_t const i) const
        {
            if (i >= populations_.size())
                throw std::out_of_range("Ions population index out of range");
            return populations_[i];
        }

        NO_DISCARD bool isUsable() const
        {
            return core::isUsable(chargeDensity_, bulkVelocity_, momentumTensor_, massDensity_,
                                  chargeFlux_, chargeFluxE_)
                   and core::all(populations_, [](auto const& pop) { return pop.isUsable(); });
        }



        NO_DISCARD bool isSettable() const
        {
            return core::isSettable(chargeDensity_, bulkVelocity_, momentumTensor_, massDensity_,
                                    chargeFlux_, chargeFluxE_)
                   and core::all(populations_, [](auto const& pop) { return pop.isSettable(); });
        }



        //-------------------------------------------------------------------------
        //                  start the ResourcesUser interface
        //-------------------------------------------------------------------------



        NO_DISCARD std::vector<IonPopulation>& getRunTimeResourcesViewList()
        {
            return populations_;
        }

        NO_DISCARD auto getCompileTimeResourcesViewList()
        {
            return std::forward_as_tuple(bulkVelocity_, momentumTensor_, chargeDensity_,
                                         massDensity_, chargeFlux_, chargeFluxE_);
        }



        //-------------------------------------------------------------------------
        //                  ends the ResourcesUser interface
        //-------------------------------------------------------------------------


        NO_DISCARD std::string to_str()
        {
            std::stringstream ss;
            ss << "Ions\n";
            ss << "------------------------------------\n";
            ss << "number of populations  : " << nbrPopulations() << "\n";
            for (auto& pop : populations_)
                ss << core::to_str(pop);
            return ss.str();
        }


        auto& operator[](std::size_t const i) const { return population(i); }
        auto& operator[](std::size_t const i) { return population(i); }

    private:
        template<auto fluxQty, auto ionCurrentQty>
        void averageChargeFluxToENodes_(GridLayout const& layout, Component const component)
        {
            auto const& chargeFluxComp = chargeFlux_(component);
            auto& ionCurrentComp       = chargeFluxE_(component);
            auto const oneNodeBeyond
                = Point<std::uint32_t, dimension>{ConstArray<std::uint32_t, dimension>(1)};
            layout.evalOnBiggerBox(ionCurrentComp, oneNodeBeyond, [&](auto const&... node) {
                ionCurrentComp(node...) = GridLayout::template project<fluxQty, ionCurrentQty>(
                    chargeFluxComp, std::array{node...});
            });
        }

        field_type massDensity_;
        field_type chargeDensity_;
        vecfield_type bulkVelocity_;
        std::vector<IonPopulation> populations_;
        tensorfield_type momentumTensor_;
        vecfield_type chargeFlux_;
        vecfield_type chargeFluxE_;
    };

} // namespace core
} // namespace PHARE



#endif
