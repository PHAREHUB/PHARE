#ifndef PHARE_CORE_NUMERICS_ION_UPDATER_BOUNDARY_CROSSINGS_HPP
#define PHARE_CORE_NUMERICS_ION_UPDATER_BOUNDARY_CROSSINGS_HPP

#include "core/utilities/box/box.hpp"
#include "core/utilities/point/point.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace PHARE::core
{
/**
 * @brief The velocity a particle crossing the level border carries across it.
 *
 * The Boris push advances the position by dt/2 with v^n, then by dt/2 with v^{n+1}.
 * - held: v^{n+1} for a particle entering the level, v^n for one leaving it, the velocities
 *   the particle has in the level at the two times its particles are counted: the momentum and
 *   kinetic energy carried across are those the level gains or loses, the force on the crossing
 *   particle during the step going to the side it ends on.
 * - centred: (v^n + v^{n+1}) / 2 for both, the velocity of the displacement.
 */
enum class CrossingVelocity { held, centred };


//! one particle crossing a face of the border of its level
template<std::size_t dim>
struct BoundaryCrossing
{
    std::size_t direction;   //!< normal of the face
    Point<int, dim> face;    //!< AMR index of the face, that of the cell above it along direction
    double mass;             //!< m_s w, positive when the particle moves along +direction
    std::array<double, 3> v; //!< the velocity it carries across (CrossingVelocity)
};


/**
 * @brief The particles of one patch that crossed the border of its level during the real pushes
 * (UpdaterMode::all) of the ion updater: level ghost particles entering the patch domain, domain
 * particles leaving the level. Particles moving between patches of the level are not crossings.
 * Each crossing is counted by one patch only, the one whose domain the particle enters or
 * leaves, on a border face of one of its domain cells (BorderFaceChooser).
 */
template<std::size_t dim>
struct BoundaryCrossings
{
    CrossingVelocity velocity = CrossingVelocity::held;
    std::vector<BoundaryCrossing<dim>> crossings;
    //! the m_s w of the crossings no border face of the patch near them took, 0 unless the level
    //! border has a concave corner shared by several patches
    double unattributed = 0;

    void clear()
    {
        crossings.clear();
        unattributed = 0;
    }
};


/**
 * @brief The border face of the level a crossing is counted on: among the faces between a
 * domain cell of the patch (isOwned) near the inside position and a cell outside the level
 * (!inLevel), the one nearest to the outside position (positions in cell units, distances
 * scaled by the mesh size); between equally near faces, the one the outside position is
 * furthest beyond. A particle crossing one face of the border, the usual case, is counted on
 * that face; one crossing at a corner of the border on the face it went furthest through. The
 * cells near the inside position are those within one cell of it, then within two.
 */
template<std::size_t dim>
struct BorderFaceChooser
{
    std::array<double, dim> meshSize;

    struct Choice
    {
        bool found = false;
        std::size_t direction{};
        Point<int, dim> face{};
        int inward = 0; //!< +1 when crossing the face along +direction enters the level
    };

    template<typename IsOwned, typename InLevel>
    Choice operator()(std::array<double, dim> const& inside, std::array<double, dim> const& outside,
                      IsOwned const& isOwned, InLevel const& inLevel) const
    {
        Point<int, dim> center;
        for (std::size_t d = 0; d < dim; ++d)
            center[d] = static_cast<int>(std::floor(inside[d]));

        for (int reach = 1; reach <= 2; ++reach)
        {
            Choice best;
            double bestDistance = std::numeric_limits<double>::max();
            double bestBeyond   = -std::numeric_limits<double>::max();
            int const width     = 2 * reach + 1;
            int nCells          = 1;
            for (std::size_t d = 0; d < dim; ++d)
                nCells *= width;
            for (int k = 0; k < nCells; ++k)
            {
                Point<int, dim> cell;
                for (int rest = k, d = 0; d < static_cast<int>(dim); ++d, rest /= width)
                    cell[d] = center[d] - reach + rest % width;

                if (!isOwned(cell))
                    continue;
                for (std::size_t d = 0; d < dim; ++d)
                    for (int const side : {0, 1})
                    {
                        auto neighbour = cell;
                        neighbour[d] += side == 0 ? -1 : 1;
                        if (inLevel(neighbour))
                            continue;
                        // squared distance from `outside` to the face, and how far beyond its
                        // plane `outside` is, along the outward normal of the cell
                        double const plane = cell[d] + side;
                        double const beyond
                            = (side == 0 ? plane - outside[d] : outside[d] - plane) * meshSize[d];
                        double distance = beyond * beyond;
                        for (std::size_t t = 0; t < dim; ++t)
                            if (t != d)
                            {
                                double const lo = cell[t], hi = cell[t] + 1.;
                                double const e = outside[t] < lo   ? lo - outside[t]
                                                 : outside[t] > hi ? outside[t] - hi
                                                                   : 0.;
                                distance += e * e * meshSize[t] * meshSize[t];
                            }
                        constexpr double tie = 1e-24;
                        if (distance < bestDistance - tie
                            or (distance <= bestDistance + tie and beyond > bestBeyond))
                        {
                            bestDistance   = distance;
                            bestBeyond     = beyond;
                            best.found     = true;
                            best.direction = d;
                            best.face      = cell;
                            best.face[d] += side;
                            best.inward = side == 0 ? 1 : -1;
                        }
                    }
            }
            if (best.found)
                return best;
        }
        return {};
    }
};


/**
 * @brief The velocity v^n before a Boris push (boris.hpp) from the velocity v^{n+1} after it
 * and the fields E, B at the position of the half step: v^{n+1} = R (v^n + c E) + c E with c =
 * q dt / (2 m) and R the rotation of BorisPusher::accelerate_, whose inverse is R with -B.
 */
inline std::array<double, 3> borisVelocityBefore(std::array<double, 3> const& vAfter,
                                                 std::array<double, 3> const& E,
                                                 std::array<double, 3> const& B, double const c)
{
    double const v1x = vAfter[0] - c * E[0];
    double const v1y = vAfter[1] - c * E[1];
    double const v1z = vAfter[2] - c * E[2];

    double const rx = -c * B[0], ry = -c * B[1], rz = -c * B[2];
    double const rx2 = rx * rx, ry2 = ry * ry, rz2 = rz * rz;
    double const rxry = rx * ry, rxrz = rx * rz, ryrz = ry * rz;
    double const invDet = 1. / (1. + rx2 + ry2 + rz2);

    double const mxx = 1. + rx2 - ry2 - rz2;
    double const mxy = 2. * (rxry + rz);
    double const mxz = 2. * (rxrz - ry);
    double const myx = 2. * (rxry - rz);
    double const myy = 1. + ry2 - rx2 - rz2;
    double const myz = 2. * (ryrz + rx);
    double const mzx = 2. * (rxrz + ry);
    double const mzy = 2. * (ryrz - rx);
    double const mzz = 1. + rz2 - rx2 - ry2;

    double const v2x = (mxx * v1x + mxy * v1y + mxz * v1z) * invDet;
    double const v2y = (myx * v1x + myy * v1y + myz * v1z) * invDet;
    double const v2z = (mzx * v1x + mzy * v1y + mzz * v1z) * invDet;

    return {v2x - c * E[0], v2y - c * E[1], v2z - c * E[2]};
}

} // namespace PHARE::core

#endif
