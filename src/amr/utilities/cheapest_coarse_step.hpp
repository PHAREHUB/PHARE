#ifndef PHARE_AMR_UTILITIES_CHEAPEST_COARSE_STEP_HPP
#define PHARE_AMR_UTILITIES_CHEAPEST_COARSE_STEP_HPP

#include <algorithm>
#include <cmath>
#include <ranges>
#include <vector>


namespace PHARE::amr
{
struct SteppedLevel
{
    double stableDt;
    double nbrCells;
    // SAMRAI rounds up the number of steps of a level that it may regrid between them
    int stepsMultipleOf = 1;
};


/// Cell updates of all levels per unit of time when level 0 takes coarseStep: each level covers a
/// step of the coarser one with the fewest equal steps that do not exceed its stable dt, rounded up
/// to a multiple of stepsMultipleOf.
inline double cellUpdatesPerTime(double const coarseStep, std::vector<SteppedLevel> const& levels)
{
    // a step that is a multiple of stableDt up to round-off must not cost one more substep
    double constexpr roundOff = 1e-12;

    double updates            = 0;
    double levelStep          = coarseStep;
    double stepsPerCoarseStep = 1;
    for (auto const& level : levels)
    {
        auto const leastSubsteps = levelStep / level.stableDt * (1 - roundOff);
        auto const substeps
            = level.stepsMultipleOf * std::ceil(leastSubsteps / level.stepsMultipleOf);
        levelStep /= substeps;
        stepsPerCoarseStep *= substeps;
        updates += stepsPerCoarseStep * level.nbrCells;
    }
    return updates / coarseStep;
}


/** The step of level 0, at most its stable dt, that costs the fewest cell updates per unit of time.
 *
 * It is not always the stable dt: a level whose stable dt is just below half the coarser step takes
 * 3 steps, not 2 (4 if it can be refined), and the finer levels repeat theirs in each.
 *
 * With N_L the number of steps of level L in a step dt of level 0, the number of steps of level L
 * can only change where dt / N_(L-1) = n stableDt_L, so where dt is a multiple of stableDt_L.
 * Between two such values no N_L changes and the cost sum(N_L cells_L) / dt decreases with dt: the
 * cheapest dt is one of these multiples, or the stable dt of level 0.
 */
inline double cheapestCoarseStep(std::vector<SteppedLevel> const& levels)
{
    double const longest = levels.front().stableDt;

    std::vector<double> candidates{longest};
    for (auto const& level : levels | std::views::drop(1))
        for (double n = 1; n * level.stableDt <= longest; ++n)
            candidates.push_back(n * level.stableDt);

    return std::ranges::min(candidates, {}, [&](double const step) { //
        return cellUpdatesPerTime(step, levels);
    });
}

} // namespace PHARE::amr

#endif
