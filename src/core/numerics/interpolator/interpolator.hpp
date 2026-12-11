#ifndef PHARE_CORE_NUMERICS_INTERPOLATOR_INTERPOLATOR_HPP
#define PHARE_CORE_NUMERICS_INTERPOLATOR_INTERPOLATOR_HPP


#include "core/def.hpp"
#include "core/logger.hpp"
#include "core/utilities/meta/type_meta.hpp"
#include "core/utilities/point/point.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"

#include <array>
#include <cassert>
#include <cstddef>


namespace PHARE::core
{


//! return the size of the index and weights arrays for
//! interpolation at a given order
// Number of points where the interpolator of order interpOrder
// will deposit mass/momentum. This is hence the size of the
// index and weight arrays for interpolation at a given order
constexpr int nbrPointsSupport(int interpOrder)
{
    return interpOrder + 1;
}



/** \brief the class Weight aims at computing the weight coefficient for
 *  interpolation at a specific order
 *
 *  This class assumes the interpolation order is known at compile-time
 *  thus there are three specialization for orders 1, 2 and 3.
 *
 *  the class has only one method called computeWeight that takes two arguments:
 *
 *  \param[in] relativePos is the particle position relative to the first node of the stencil,
 *  normalized by the grid spacing
 *  \param[out] weights contains the nbrPointsSupport weights calculated
 *
 *  these parameters are given for a specific direction (x, y or z)
 */
template<std::size_t interpOrder>
class Weighter
{
};



/** \brief Specialization of Weight for first order interpolation
 */
template<>
class Weighter<1>
{
public:
    PHARE_ALWAYS_INLINE void computeWeight(double const relativePos,
                                           std::array<double, nbrPointsSupport(1)>& weights)
    {
        weights[1] = relativePos;
        weights[0] = 1. - weights[1];
    }

    static constexpr int interp_order = 1;
};


/** \brief specialization of Weighter for second order interpolation
 */
template<>
class Weighter<2>
{
public:
    PHARE_ALWAYS_INLINE void computeWeight(double const relativePos,
                                           std::array<double, nbrPointsSupport(2)>& weights)
    {
        auto const delta = 1. - relativePos;
        double coef1, coef2, coef3;
        coef1 = 0.5 + delta;
        coef2 = delta;
        coef3 = 0.5 - delta;

        weights[0] = 0.5 * coef1 * coef1;
        weights[1] = 0.75 - coef2 * coef2;
        weights[2] = 0.5 * coef3 * coef3;
    }

    static constexpr int interp_order = 2;
};



/** \brief specialization of Weighter for third order interpolation
 */
template<>
class Weighter<3>
{
public:
    PHARE_ALWAYS_INLINE void computeWeight(double const relativePos,
                                           std::array<double, nbrPointsSupport(3)>& weights)
    {
        constexpr double _4_over_3 = 4. / 3.;
        constexpr double _2_over_3 = 2. / 3.;

        auto const index = -relativePos;
        double coef1     = 1. + 0.5 * index;
        double coef2     = index + 1;
        double coef3     = index + 2;
        double coef4     = 1. - 0.5 * (index + 3);

        double coef2_sq  = coef2 * coef2;
        double coef2_cub = coef2_sq * coef2;
        double coef3_sq  = coef3 * coef3;
        double coef3_cub = coef3_sq * coef3;

        weights[0] = _4_over_3 * coef1 * coef1 * coef1;
        weights[1] = _2_over_3 - coef2_sq - 0.5 * coef2_cub;
        weights[2] = _2_over_3 - coef3_sq + 0.5 * coef3_cub;
        weights[3] = _4_over_3 * coef4 * coef4 * coef4;
    }

    static constexpr int interp_order = 3;
};




//! Interpol performs the interpolation of a field using precomputed weights at
//! indices starting at startIndex. The class is templated by the Dimensionality
template<std::size_t dim>
class MeshToParticle
{
};


template<std::size_t dimdex, typename GridLayout, auto quantity, typename IndexWeights>
NO_DISCARD auto static start_index_and_weights_for_qty(IndexWeights const& indexWeights)
{
    auto constexpr centerings                              = GridLayout::centering(quantity);
    auto const& [d_starts, d_weights, p_starts, p_weights] = indexWeights;

    if constexpr (centerings[dimdex] == QtyCentering::primal)
        return std::forward_as_tuple(p_starts[dimdex], p_weights[dimdex]);
    else
        return std::forward_as_tuple(d_starts[dimdex], d_weights[dimdex]);
}

/** \brief specialization of Interpol for 1D interpolation
 */
template<>
class MeshToParticle<1>
{
public:
    /** Performs the 1D interpolation
     * \param[in] field is the field from which values are interpolated
     * \param[in] fieldCentering is the centering (dual or primal) of the field
     * \param[in] startIndex is the first of the nbrPointsSupport indices where to interpolate
     * the field \param[in] weights are the nbrPointsSupport weights used for the interpolation
     */
    template<typename GridLayout, auto quantity, typename Field, typename IndexWeights>
    NO_DISCARD PHARE_ALWAYS_INLINE auto operator()(Field const& field,
                                                   IndexWeights const& indexWeights)
    {
        auto const& [xStartIndex, xWeights]
            = start_index_and_weights_for_qty<0, GridLayout, quantity>(indexWeights);

        auto const& order_size = xWeights.size();
        auto fieldAtParticle   = 0.;

        for (auto ik = 0u; ik < order_size; ++ik)
        {
            fieldAtParticle += field(xStartIndex + ik) * xWeights[ik];
        }
        return fieldAtParticle;
    }
};


/**\brief Specialization of Interpol for 2D interpolation
 */
template<>
class MeshToParticle<2>
{
public:
    /** Performs the 2D interpolation
     * \param[in] field is the field from which values are interpolated
     * \param[in] fieldCentering is the centering (dual or primal) of the field in each
     * direction \param[in] startIndex is the first of the nbrPointsSupport indices where to
     * interpolate the field in both directions \param[in] weights are the nbrPointsSupport
     * weights used for the interpolation in both directions
     */
    template<typename GridLayout, auto quantity, typename Field, typename IndexWeights>
    NO_DISCARD PHARE_ALWAYS_INLINE auto operator()(Field const& field,
                                                   IndexWeights const& indexWeights)
    {
        auto const& [xStartIndex, xWeights]
            = start_index_and_weights_for_qty<0, GridLayout, quantity>(indexWeights);
        auto const& [yStartIndex, yWeights]
            = start_index_and_weights_for_qty<1, GridLayout, quantity>(indexWeights);

        // one field index for the stencil's lower corner, the rest via the C ordered stride
        std::size_t const xStride = field.shape()[1];
        auto const* corner        = &field(xStartIndex, yStartIndex);

        double fieldAtParticle = 0.;

        for (auto ix = 0u; ix < xWeights.size(); ++ix)
        {
            auto const* yLine = corner + ix * xStride;
            double Yinterp    = 0.;
            for (auto iy = 0u; iy < yWeights.size(); ++iy)
            {
                Yinterp += yLine[iy] * yWeights[iy];
            }
            fieldAtParticle += Yinterp * xWeights[ix];
        }

        return fieldAtParticle;
    }
};



/** \brief Specialization of Interpol for 3D interpolation
 */
template<>
class MeshToParticle<3>
{
public:
    /** Performs the 3D interpolation
     * \param[in] field is the field from which values are interpolated
     * \param[in] fieldCentering is the centering (dual or primal) of the field in each
     * direction \param[in] startIndex is the first of the nbrPointsSupport indices where to
     * interpolate the field in the 3 directions \param[in] weights are the nbrPointsSupport
     * weights used for the interpolation in the 3 directions
     */
    template<typename GridLayout, auto quantity, typename Field, typename IndexWeights>
    NO_DISCARD PHARE_ALWAYS_INLINE auto operator()(Field const& field,
                                                   IndexWeights const& indexWeights)
    {
        auto const& [xStartIndex, xWeights]
            = start_index_and_weights_for_qty<0, GridLayout, quantity>(indexWeights);
        auto const& [yStartIndex, yWeights]
            = start_index_and_weights_for_qty<1, GridLayout, quantity>(indexWeights);
        auto const& [zStartIndex, zWeights]
            = start_index_and_weights_for_qty<2, GridLayout, quantity>(indexWeights);

        // one field index for the stencil's lower corner, the rest via the C ordered strides
        auto const& shape         = field.shape();
        std::size_t const yStride = shape[2];
        std::size_t const xStride = shape[1] * yStride;
        auto const* corner        = &field(xStartIndex, yStartIndex, zStartIndex);

        double fieldAtParticle = 0.;
        for (auto ix = 0u; ix < xWeights.size(); ++ix)
        {
            double Yinterp = 0.;
            for (auto iy = 0u; iy < yWeights.size(); ++iy)
            {
                auto const* zLine = corner + ix * xStride + iy * yStride;
                double Zinterp    = 0.;
                for (auto iz = 0u; iz < zWeights.size(); ++iz)
                {
                    Zinterp += zLine[iz] * zWeights[iz];
                }
                Yinterp += Zinterp * yWeights[iy];
            }
            fieldAtParticle += Yinterp * xWeights[ix];
        }
        return fieldAtParticle;
    }
};




//! ParticleToMesh projects a particle density and flux to given grids
//! the per field operator() deposits func(particle) on one field, the fused one deposits
//! density and flux together: they are all primal, so share the stencil offset and weights
//! the fused deposit takes __restrict pointers, without which the compiler must assume a
//! field store may change the weights/particle, and reload them after every one
template<std::size_t dim>
class ParticleToMesh
{
};



/** \brief specialization of ParticleToMesh for 1D interpolation */
template<>
class ParticleToMesh<1>
{
public:
    template<typename Field, typename Particle, typename Func, typename Indexes, typename Weights>
    PHARE_ALWAYS_INLINE void operator()(Field& field, Particle const& particle, Func&& func,
                                        Indexes const& startIndex, Weights const& weights,
                                        double coef = 1.)
    {
        auto const& [xStartIndex] = startIndex;
        auto const& [xWeights]    = weights;
        auto const& order_size    = xWeights.size();

        auto const deposit = func(particle) * particle.weight * coef;

        for (auto ik = 0u; ik < order_size; ++ik)
        {
            field(xStartIndex + ik) += deposit * xWeights[ik];
        }
    }

    template<typename Density, typename Flux, typename Particle, typename Indexes, typename Weights>
    PHARE_ALWAYS_INLINE void operator()(Density& density, Flux& xFlux, Flux& yFlux, Flux& zFlux,
                                        Particle const& particle, Indexes const& startIndex,
                                        Weights const& weights, double coef = 1.)
    {
        auto const& [xStartIndex] = startIndex;

        assert(density.shape() == xFlux.shape() and density.shape() == yFlux.shape()
               and density.shape() == zFlux.shape());

        auto const offset = xStartIndex;
        deposit_(density.data() + offset, xFlux.data() + offset, yFlux.data() + offset,
                 zFlux.data() + offset, weights, particle.weight * coef, particle.v);
    }

private:
    template<typename T, typename Weights, typename V>
    PHARE_ALWAYS_INLINE static void deposit_(T* __restrict rho, T* __restrict fx, T* __restrict fy,
                                             T* __restrict fz, Weights const& weights,
                                             double const deposit, V const& v)
    {
        auto const& [xWeights]   = weights;
        auto const& order_size   = xWeights.size();
        auto const& [vx, vy, vz] = v;

        for (auto ik = 0u; ik < order_size; ++ik)
        {
            auto const w = deposit * xWeights[ik];
            rho[ik] += w;
            fx[ik] += w * vx;
            fy[ik] += w * vy;
            fz[ik] += w * vz;
        }
    }
};




/** \brief specialization of ParticleToMesh for 2D interpolation */
template<>
class ParticleToMesh<2>
{
public:
    template<typename Field, typename Particle, typename Func, typename Indexes, typename Weights>
    PHARE_ALWAYS_INLINE void operator()(Field& field, Particle const& particle, Func&& func,
                                        Indexes const& startIndex, Weights const& weights,
                                        double coef = 1.)
    {
        auto const& [xStartIndex, yStartIndex] = startIndex;
        auto const& [xWeights, yWeights]       = weights;
        auto const& order_size                 = xWeights.size();

        auto const deposit = func(particle) * particle.weight * coef;

        for (auto ix = 0u; ix < order_size; ++ix)
        {
            for (auto iy = 0u; iy < order_size; ++iy)
            {
                auto x = xStartIndex + ix;
                auto y = yStartIndex + iy;

                field(x, y) += deposit * xWeights[ix] * yWeights[iy];
            }
        }
    }

    template<typename Density, typename Flux, typename Particle, typename Indexes, typename Weights>
    PHARE_ALWAYS_INLINE void operator()(Density& density, Flux& xFlux, Flux& yFlux, Flux& zFlux,
                                        Particle const& particle, Indexes const& startIndex,
                                        Weights const& weights, double coef = 1.)
    {
        auto const& [xStartIndex, yStartIndex] = startIndex;

        assert(density.shape() == xFlux.shape() and density.shape() == yFlux.shape()
               and density.shape() == zFlux.shape());

        auto* const rho   = &density(xStartIndex, yStartIndex);
        auto const offset = rho - density.data();
        deposit_(rho, xFlux.data() + offset, yFlux.data() + offset, zFlux.data() + offset,
                 density.shape()[1], weights, particle.weight * coef, particle.v);
    }

private:
    template<typename T, typename Weights, typename V>
    PHARE_ALWAYS_INLINE static void
    deposit_(T* __restrict rho, T* __restrict fx, T* __restrict fy, T* __restrict fz,
             std::size_t const xStride, Weights const& weights, double const deposit, V const& v)
    {
        auto const& [xWeights, yWeights] = weights;
        auto const& order_size           = xWeights.size();
        auto const& [vx, vy, vz]         = v;

        for (auto ix = 0u; ix < order_size; ++ix)
        {
            auto const yLine = ix * xStride;
            auto const xw    = deposit * xWeights[ix];
            for (auto iy = 0u; iy < order_size; ++iy)
            {
                auto const w = xw * yWeights[iy];
                rho[yLine + iy] += w;
                fx[yLine + iy] += w * vx;
                fy[yLine + iy] += w * vy;
                fz[yLine + iy] += w * vz;
            }
        }
    }
};




/** \brief specialization of ParticleToMesh for 3D interpolation */
template<>
class ParticleToMesh<3>
{
public:
    template<typename Field, typename Particle, typename Func, typename Indexes, typename Weights>
    PHARE_ALWAYS_INLINE void operator()(Field& field, Particle const& particle, Func&& func,
                                        Indexes const& startIndex, Weights const& weights,
                                        double coef = 1.)
    {
        auto const& [xStartIndex, yStartIndex, zStartIndex] = startIndex;
        auto const& [xWeights, yWeights, zWeights]          = weights;
        auto const& order_size                              = xWeights.size();

        auto const deposit = func(particle) * particle.weight * coef;

        for (auto ix = 0u; ix < order_size; ++ix)
        {
            for (auto iy = 0u; iy < order_size; ++iy)
            {
                for (auto iz = 0u; iz < order_size; ++iz)
                {
                    auto x = xStartIndex + ix;
                    auto y = yStartIndex + iy;
                    auto z = zStartIndex + iz;

                    field(x, y, z) += deposit * xWeights[ix] * yWeights[iy] * zWeights[iz];
                }
            }
        }
    }

    template<typename Density, typename Flux, typename Particle, typename Indexes, typename Weights>
    PHARE_ALWAYS_INLINE void operator()(Density& density, Flux& xFlux, Flux& yFlux, Flux& zFlux,
                                        Particle const& particle, Indexes const& startIndex,
                                        Weights const& weights, double coef = 1.)
    {
        auto const& [xStartIndex, yStartIndex, zStartIndex] = startIndex;
        auto const& shape                                   = density.shape();
        std::size_t const yStride                           = shape[2];

        assert(density.shape() == xFlux.shape() and density.shape() == yFlux.shape()
               and density.shape() == zFlux.shape());

        auto* const rho   = &density(xStartIndex, yStartIndex, zStartIndex);
        auto const offset = rho - density.data();
        deposit_(rho, xFlux.data() + offset, yFlux.data() + offset, zFlux.data() + offset,
                 shape[1] * yStride, yStride, weights, particle.weight * coef, particle.v);
    }

private:
    template<typename T, typename Weights, typename V>
    PHARE_ALWAYS_INLINE static void deposit_(T* __restrict rho, T* __restrict fx, T* __restrict fy,
                                             T* __restrict fz, std::size_t const xStride,
                                             std::size_t const yStride, Weights const& weights,
                                             double const deposit, V const& v)
    {
        auto const& [xWeights, yWeights, zWeights] = weights;
        auto const& order_size                     = xWeights.size();
        auto const& [vx, vy, vz]                   = v;

        for (auto ix = 0u; ix < order_size; ++ix)
        {
            auto const xw = deposit * xWeights[ix];
            for (auto iy = 0u; iy < order_size; ++iy)
            {
                auto const zLine = ix * xStride + iy * yStride;
                auto const xyw   = xw * yWeights[iy];
                for (auto iz = 0u; iz < order_size; ++iz)
                {
                    auto const w = xyw * zWeights[iz];
                    rho[zLine + iz] += w;
                    fx[zLine + iz] += w * vx;
                    fy[zLine + iz] += w * vy;
                    fz[zLine + iz] += w * vz;
                }
            }
        }
    }
};




namespace detail
{
    // the position relative to the first node of the stencil, from delta alone: (iCell + delta) -
    // startIndex would round at the magnitude of the local index, so the weights of a particle
    // would depend on where its patch starts
    template<auto centering>
    NO_DISCARD auto interpolator_relative_position(double const delta, int const shift)
    {
        if constexpr (centering == QtyCentering::dual)
        {
            auto constexpr offset = .5;      // dual nodes sit half a cell right of primal ones
            return delta + (shift - offset); // shift - offset is exact
        }
        else if constexpr (centering == QtyCentering::primal)
            return delta + shift;
        else
            static_assert(dependent_false_v<decltype(centering)>);
    }
} // namespace detail



/** \brief Interpolator is used to perform particle-mesh interpolations using
 * 1st, 2nd or 3rd order interpolation in 1D, 2D or 3D, on a given layout.
 */
template<std::size_t dim, std::size_t interpOrder>
class Interpolator : private Weighter<interpOrder>
{
protected:
    // this calculates the startIndex and the nbrPointsSupport() weights for the given centering
    // and puts them in the corresponding 'startIndex' and 'weights' members
    template<typename CenteringT, CenteringT centering, typename GridLayout, typename ICell,
             typename Delta>
    PHARE_ALWAYS_INLINE auto indexAndWeights_(GridLayout const& layout, ICell const& iCell_,
                                              Delta const& delta)
    {
        auto const& [startIndex_, weights_] = [&]() {
            if constexpr (centering == QtyCentering::dual)
                return std::forward_as_tuple(dual_startIndex_, dual_weights_);
            else
                return std::forward_as_tuple(primal_startIndex_, primal_weights_);
        }();

        auto iCell = layout.AMRToLocal(Point{iCell_});
        for (auto iDim = 0u; iDim < dimension; ++iDim)
        {
            auto const shift  = computeStartLeftShift<CenteringT, centering>(delta[iDim]);
            startIndex_[iDim] = iCell[iDim] - shift;
            weightComputer_.computeWeight(
                detail::interpolator_relative_position<centering>(delta[iDim], shift),
                weights_[iDim]);
        }
    }

public:
    auto static constexpr interp_order = interpOrder;
    auto static constexpr dimension    = dim;

    /**\brief interpolate electromagnetic fields on a particle and return particles EB
     *
     * For each particle :
     *  - The function first calculates the startIndex and weights for interpolation at
     * order InterpOrder and in dimension dim for dual and primal nodes
     *  - then it uses Interpol<> to calculate the interpolation of E and B components
     * onto the particle.
     */
    template<typename Particle_t, typename Electromag, typename GridLayout>
    PHARE_ALWAYS_INLINE auto operator()(Particle_t& currPart, Electromag const& Em,
                                        GridLayout const& layout)
    {
        using E_B_tuple = std::tuple<std::array<double, 3>, std::array<double, 3>>;
        using Scalar    = HybridQuantity::Scalar;

        // for each particle, first calculate the startIndex and weights for dual and
        // primal quantities, and those of E's dual directions (the primal ones averaged to the
        // dual nodes, see computeGatherWeightsOfE_). then, knowing the centering (primal or
        // dual) of each electromagnetic component, we use Interpol to actually perform the
        // interpolation, without recomputing weights for each E,B component.

        auto& iCell = currPart.iCell;
        auto& delta = currPart.delta;
        indexAndWeights_<QtyCentering, QtyCentering::dual>(layout, iCell, delta);
        computeGatherWeightsOfE_(layout, iCell, delta);

        auto const eIndexWeights = gatherIndexWeightsOfE_();
        auto const bIndexWeights = std::forward_as_tuple(dual_startIndex_, dual_weights_,
                                                         primal_startIndex_, primal_weights_);

        E_B_tuple particle_EB;
        auto& [pE, pB]        = particle_EB;
        auto& [pEx, pEy, pEz] = pE;
        auto& [pBx, pBy, pBz] = pB;

        auto const& [Ex, Ey, Ez] = Em.E();
        auto const& [Bx, By, Bz] = Em.B();

        pEx = meshToParticle<Scalar::Ex>(Ex, layout, eIndexWeights);
        pEy = meshToParticle<Scalar::Ey>(Ey, layout, eIndexWeights);
        pEz = meshToParticle<Scalar::Ez>(Ez, layout, eIndexWeights);
        pBx = meshToParticle<Scalar::Bx>(Bx, layout, bIndexWeights);
        pBy = meshToParticle<Scalar::By>(By, layout, bIndexWeights);
        pBz = meshToParticle<Scalar::Bz>(Bz, layout, bIndexWeights);

        return particle_EB;
    }



    /**\brief interpolate electromagnetic fields on all particles in the range
     *
     * For each particle :
     *  - The function first calculates the startIndex and weights for interpolation at
     * order InterpOrder and in dimension dim for dual and primal nodes
     *  - then it uses Interpol<> to calculate the interpolation of E and B components
     * onto the particle.
     */
    template<typename ParticleRange, typename VecField, typename GridLayout, typename Field>
    inline void operator()(ParticleRange& particleRange, Field& particleDensity, VecField& flux,
                           GridLayout const& layout, double coef = 1.)
    {
        auto begin                        = particleRange.begin();
        auto end                          = particleRange.end();
        auto& startIndex_                 = primal_startIndex_;
        auto& weights_                    = primal_weights_;
        auto const& [xFlux, yFlux, zFlux] = flux();


        PHARE_LOG_START(3, "ParticleToMesh::operator()");

        for (auto currPart = begin; currPart != end; ++currPart)
        {
            indexAndWeights_<QtyCentering, QtyCentering::primal>(layout, currPart->iCell,
                                                                 currPart->delta);

            particleToMesh_(particleDensity, xFlux, yFlux, zFlux, *currPart, startIndex_, weights_,
                            coef);
        }
        PHARE_LOG_STOP(3, "ParticleToMesh::operator()");
    }
    template<typename ParticleRange, typename VecField, typename GridLayout, typename Field>
    inline void operator()(ParticleRange&& range, Field& particleDensity, VecField& flux,
                           GridLayout const& layout, double coef = 1.)
    {
        (*this)(range, particleDensity, flux, layout, coef);
    }




    /**
     * @brief Given a delta and an interpolation order, deduce which lower index to start
     * traversing from
     */
    template<typename CenteringT, CenteringT Centering>
    NO_DISCARD static int computeStartLeftShift([[maybe_unused]] double delta)
    {
        static_assert(interpOrder > 0 and interpOrder < 4);

        // If this is no longer true, it should be handled here via if constexpr/etc

        if constexpr (interpOrder == 1)
        {
            if constexpr (Centering == QtyCentering::primal)
                return 0;
            else
                return (delta < .5 ? 1 : 0);
        }

        else if constexpr (interpOrder == 2)
        {
            if constexpr (Centering == QtyCentering::primal)
                return (delta < .5 ? 1 : 0);
            else
                return 1;
        }

        else if constexpr (interpOrder == 3)
        {
            if constexpr (Centering == QtyCentering::primal)
                return 1;
            else
                return (delta < .5 ? 2 : 1);
        }
    }


protected:
    static_assert(dimension <= 3 && dimension > 0 && interpOrder >= 1 && interpOrder <= 3, "error");

    using Starts  = std::array<std::uint32_t, dimension>;
    using Weights = std::array<std::array<double, nbrPointsSupport(interpOrder)>, dimension>;
    // one more node than the primal stencil: its weights averaged to the dual nodes around it
    using AveragedWeights
        = std::array<std::array<double, nbrPointsSupport(interpOrder) + 1>, dimension>;

    Weighter<interpOrder> weightComputer_;
    MeshToParticle<dimension> meshToParticle_;
    ParticleToMesh<dimension> particleToMesh_;

    Starts dual_startIndex_;
    Weights dual_weights_;

    Starts primal_startIndex_;
    Weights primal_weights_;

    Starts averagedToDual_startIndex_;
    AveragedWeights averagedToDual_weights_;

private:
    template<auto quantity, typename GridLayout>
    NO_DISCARD auto meshToParticle(auto const& field, GridLayout const&, auto const& indexWeights)
    {
        return meshToParticle_.template operator()<GridLayout, quantity>(field, indexWeights);
    }

    // E is gathered as if first averaged to the moment (primal) nodes along its dual directions:
    // the dual node between primal nodes j and j+1 weighs the mean of their weights. These are
    // the transpose of averaging the moment-node flux to the E nodes, so the work of E on the
    // particles is exactly the grid product of E and the ion current Ohm's law reads
    // (Ions::computeChargeFluxOnENodes), and that current has the density's shape. Gathering E
    // with the dual weights would need a current deposited with them, narrower than the density
    // Ohm's law divides it by: the density behind a strong shock then empties (#1577).
    template<typename GridLayout, typename ICell, typename Delta>
    PHARE_ALWAYS_INLINE void computeGatherWeightsOfE_(GridLayout const& layout, ICell const& iCell,
                                                      Delta const& delta)
    {
        indexAndWeights_<QtyCentering, QtyCentering::primal>(layout, iCell, delta);
        for (auto iDim = 0u; iDim < dimension; ++iDim)
            averagePrimalWeightsToDual_(iDim);
    }

    // primal and dual have the same ghost width, so dual node j sits between primal nodes j and
    // j+1: the averaged stencil starts one dual node left of the primal one
    PHARE_ALWAYS_INLINE void averagePrimalWeightsToDual_(std::size_t const iDim)
    {
        auto const& primalWeights = primal_weights_[iDim];
        auto& averaged            = averagedToDual_weights_[iDim];

        // the averaged stencil starts one dual node left of the primal one: for a particle at the
        // particle ghost width outside the patch, that node is E's last ghost node, at every order
        assert(primal_startIndex_[iDim] > 0 && "the averaged E stencil starts left of the field");
        averagedToDual_startIndex_[iDim] = primal_startIndex_[iDim] - 1;
        averaged.front()                 = .5 * primalWeights.front();
        for (auto node = 1u; node < primalWeights.size(); ++node)
            averaged[node] = .5 * (primalWeights[node - 1] + primalWeights[node]);
        averaged.back() = .5 * primalWeights.back();
    }

    NO_DISCARD auto gatherIndexWeightsOfE_() const
    {
        return std::forward_as_tuple(averagedToDual_startIndex_, averagedToDual_weights_,
                                     primal_startIndex_, primal_weights_);
    }
};

template<std::size_t dim, std::size_t interpOrder>
class MomentumTensorInterpolator : public Interpolator<dim, interpOrder>
{
public:
    template<typename ParticleRange, typename TensorField, typename GridLayout>
    inline void operator()(ParticleRange&& particleRange, TensorField& momentumTensor,
                           GridLayout const& layout, double mass = 1.)
    {
        auto begin                           = particleRange.begin();
        auto end                             = particleRange.end();
        auto& startIndex_                    = this->primal_startIndex_;
        auto& weights_                       = this->primal_weights_;
        auto const& [xx, xy, xz, yy, yz, zz] = momentumTensor();

        PHARE_LOG_START(3, "ParticleToMesh::operator()");

        for (auto currPart = begin; currPart != end; ++currPart)
        {
            this->template indexAndWeights_<QtyCentering, QtyCentering::primal>(
                layout, currPart->iCell, currPart->delta);

            this->particleToMesh_(
                xx, *currPart, [](auto const& part) { return part.v[0] * part.v[0]; }, startIndex_,
                weights_, mass);
            this->particleToMesh_(
                xy, *currPart, [](auto const& part) { return part.v[0] * part.v[1]; }, startIndex_,
                weights_, mass);
            this->particleToMesh_(
                xz, *currPart, [](auto const& part) { return part.v[0] * part.v[2]; }, startIndex_,
                weights_, mass);
            this->particleToMesh_(
                yy, *currPart, [](auto const& part) { return part.v[1] * part.v[1]; }, startIndex_,
                weights_, mass);
            this->particleToMesh_(
                yz, *currPart, [](auto const& part) { return part.v[1] * part.v[2]; }, startIndex_,
                weights_, mass);
            this->particleToMesh_(
                zz, *currPart, [](auto const& part) { return part.v[2] * part.v[2]; }, startIndex_,
                weights_, mass);
        }
        PHARE_LOG_STOP(3, "ParticleToMesh::operator()");
    }
};

} // namespace PHARE::core

#endif
