#ifndef PHARE_CORE_NUMERICS_TROUBLED_CELL_DETECTOR_HPP
#define PHARE_CORE_NUMERICS_TROUBLED_CELL_DETECTOR_HPP

#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/point/point.hpp"
#include "core/utilities/meta/for_N.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace PHARE::core
{
enum class TroubledCellDetectorType { None, DerivativeRatio };

/**
 * @brief Limiter of the fourth-order conversion between cell averages and point values.
 *
 * In a troubled cell the point values of rho, rhoV and Etot are the cell averages, and those of B
 * the face averages on every face of the cell: the Laplacian correction of the conversion
 * overshoots across a discontinuity and can make the point-value pressure negative.
 */
struct ConversionLimiterInfo
{
    TroubledCellDetectorType detector = TroubledCellDetectorType::None;
    double threshold                  = 0.;

    bool enabled() const { return detector != TroubledCellDetectorType::None; }

    // no threshold is published for the derivative ratio: 0.7 keeps both a 400² MHD rotor (lost at
    // 0.3, where more cells are flagged) and low-beta blasts (lost from 1 up)
    static constexpr double defaultThreshold = 0.7;

    static TroubledCellDetectorType detectorFromName(std::string const& name)
    {
        if (name == "none")
            return TroubledCellDetectorType::None;
        if (name == "derivative_ratio")
            return TroubledCellDetectorType::DerivativeRatio;
        throw std::runtime_error("ConversionLimiterInfo: unknown troubled-cell detector " + name);
    }

    // dict is the solver's algo dict; without a "conversion_limiter" entry nothing is limited
    static ConversionLimiterInfo FROM(initializer::PHAREDict const& dict)
    {
        if (!dict.contains("conversion_limiter"))
            return {};

        auto const& limiter = dict["conversion_limiter"];
        auto const detector
            = detectorFromName(cppdict::get_value(limiter, "detector", std::string{"none"}));
        return {detector, cppdict::get_value(limiter, "threshold", defaultThreshold)};
    }
};


/**
 * @brief Derivative ratio on the five cells u[0..4] centred on u[2]: the third (resp. fourth)
 * undivided difference against the first (resp. second) and a reference magnitude, whichever
 * ratio is larger. Eqs 36-37 of Berta, V., Mignone, A., Bugli, M., Mattia, G. (2024), "A
 * 4th-order accurate finite volume method for ideal classical and special relativistic MHD based
 * on pointwise reconstructions", J. Comput. Phys. 499, 112701.
 */
inline double derivativeRatioSensor(std::array<double, 5> const& u, double const reference)
{
    constexpr double eps = 1.e-12;

    auto const d1  = 0.5 * (u[3] - u[1]);
    auto const d2  = u[3] - 2. * u[2] + u[1];
    auto const d3  = 0.5 * (u[4] - 2. * u[3] + 2. * u[1] - u[0]);
    auto const d4  = u[4] - 4. * u[3] + 6. * u[2] - 4. * u[1] + u[0];
    auto const ref = std::abs(reference);

    auto const odd  = std::abs(d3) / (ref + std::abs(d1) + std::abs(d3) + eps);
    auto const even = std::abs(d4) / (ref + std::abs(d2) + std::abs(d4) + eps);
    return std::max(odd, even);
}


/**
 * @brief Flags the troubled cells of a patch from the primitives of its cell averages.
 *
 * A cell is troubled when its sensor exceeds the threshold, or when one of its face neighbours
 * is. Only the cells of the patch are flagged: their sensors read the averages up to
 * sensorReach + 1 ghost cells away, and the flags of the ghost cells come from the patches that
 * own them (MHDMessenger::fillTroubledCellGhosts).
 *
 * The sensor is the derivative ratio of rho, P and V, norm of the ratios over the directions; V is
 * compared to the isothermal sound speed. B is left out: where it vanishes in a smooth flow, its
 * relative differences are not small.
 */
template<typename GridLayout>
class TroubledCellDetector
{
    constexpr static auto dimension = GridLayout::dimension;

public:
    TroubledCellDetector(GridLayout const& layout, ConversionLimiterInfo const& info)
        : layout_{layout}
        , info_{info}
    {
    }

    // cells a sensor reads on each side of the cell it tests
    static constexpr std::uint32_t sensorReach = 2;

    /**
     * @param rho, V, P primitives of the cell averages
     * @param sensed scratch: 1 where the sensor exceeds the threshold, on the patch cells and one
     * ghost layer
     * @param troubled 1 in the troubled cells of the patch, 0 in the others; ghosts untouched
     */
    template<typename Field, typename VecField>
    void operator()(Field const& rho, VecField const& V, Field const& P, Field& sensed,
                    Field& troubled) const
    {
        if (!info_.enabled())
            throw std::logic_error("TroubledCellDetector: no detector selected");
        sense_(sensed, [&](auto const& index) { return derivativeRatio_(rho, V, P, index); });

        layout_.evalOnBox(troubled, [&](auto&... args) mutable {
            MeshIndex<dimension> const index{args...};
            auto flag = sensed(index);
            for_N<dimension>([&](auto d) {
                constexpr auto dir = decltype(d)::value;
                flag               = std::max({flag, detail::shifted<dir>(sensed, index, -1),
                                               detail::shifted<dir>(sensed, index, +1)});
            });
            troubled(index) = flag;
        });
    }

private:
    void sense_(auto& sensed, auto const& sensor) const
    {
        Point<std::uint32_t, dimension> oneLayer;
        for (std::size_t i = 0; i < dimension; ++i)
            oneLayer[i] = 1;

        layout_.evalOnBiggerBox(sensed, oneLayer, [&](auto&... args) mutable {
            MeshIndex<dimension> const index{args...};
            sensed(index) = sensor(index) > info_.threshold ? 1. : 0.;
        });
    }

    static double derivativeRatio_(auto const& rho, auto const& V, auto const& P,
                                   MeshIndex<dimension> const& index)
    {
        auto const norm = [&](auto const& u, double const reference) {
            double sum = 0.;
            for_N<dimension>([&](auto d) {
                constexpr auto dir = decltype(d)::value;
                auto const ratio   = derivativeRatioSensor(
                    {detail::shifted<dir>(u, index, -2), detail::shifted<dir>(u, index, -1),
                       u(index), detail::shifted<dir>(u, index, +1),
                       detail::shifted<dir>(u, index, +2)},
                    reference);
                sum += ratio * ratio;
            });
            return std::sqrt(sum);
        };

        auto const soundSpeed = std::sqrt(std::abs(P(index) / rho(index)));
        return std::max({norm(rho, rho(index)), norm(P, P(index)),
                         norm(V(Component::X), soundSpeed), norm(V(Component::Y), soundSpeed),
                         norm(V(Component::Z), soundSpeed)});
    }

    GridLayout layout_;
    ConversionLimiterInfo info_;
};


} // namespace PHARE::core

#endif
