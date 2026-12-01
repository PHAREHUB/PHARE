#ifndef PHARE_PYTHON_DATA_WRANGLER_HPP
#define PHARE_PYTHON_DATA_WRANGLER_HPP

#include "mpi/mpi_utils.hpp"
#include "core/utilities/point/point.hpp"

#include "amr/wrappers/hierarchy.hpp"

#include "python3/patch_data.hpp"
#include "python3/patch_level.hpp"

#include "simulator/simulator.hpp"


#include <array>
#include <memory>
#include <vector>
#include <unordered_map>
#include <cstddef>
#include <iterator>
#include <stdexcept>
#include <algorithm>

namespace PHARE::pydata
{


template<auto opts>
class __attribute__((visibility("hidden"))) DataWrangler
{
public:
    static constexpr std::size_t dimension = opts.dimension;

    using Simulator   = PHARE::Simulator<opts>;
    using HybridModel = solver::PHARE_Types<opts>::Hybrid::Model_t;


    DataWrangler(std::shared_ptr<Simulator> const& simulator,
                 std::shared_ptr<amr::Hierarchy> const& hierarchy)
        : simulator_{*simulator}
        , hierarchy_{hierarchy}
    {
    }


    auto getNumberOfLevels() const { return hierarchy_->getNumberOfLevels(); }

    auto getPatchLevel(size_t lvl)
    {
        return PatchLevel<opts>{*hierarchy_, *simulator_.getHybridModel(), lvl};
    }

    /**
     * @brief The MHD conserved state (rho, rhoV, Etot, B components, ghosts included) of the
     * patches of level lvl, for tests of runs with both models: on the MHD levels, and on the
     * first hybrid level, which holds the state refined from the MHD level below it.
     */
    auto getMHDState(size_t lvl)
    {
        using Datas = std::vector<PatchData<std::vector<double>, dimension>>;
        std::unordered_map<std::string, Datas> state;
        if constexpr (has_mhd_v<opts>)
        {
            auto& model  = *simulator_.getMHDModel();
            using Layout = std::decay_t<decltype(model)>::gridlayout_type;
            auto& s      = model.state;
            auto add     = [&](auto const& field, Layout& layout, std::string const& patchID) {
                setPatchDataFromField(state[field.name()].emplace_back(), field, layout, patchID);
            };
            auto visit = [&](Layout& layout, std::string patchID, std::size_t /*iLevel*/) {
                add(s.rho, layout, patchID);
                add(s.Etot, layout, patchID);
                for (auto const& field : s.rhoV)
                    add(field, layout, patchID);
                for (auto const& field : s.B)
                    add(field, layout, patchID);
            };
            amr::visitLevel<Layout>(*hierarchy_->getPatchLevel(lvl), *model.resourcesManager, visit,
                                    s.rho, s.Etot, s.rhoV, s.B);
        }
        return state;
    }

    /**
     * @brief The E of a run with both models that the last MHD level holds in the hybrid form
     * (the mirror the first hybrid level's E is refined from), components with ghosts, per
     * patch of level lvl, for tests: "start" at the start of its last step, "end" at its end.
     */
    auto getCouplingMirrorE(size_t lvl)
    {
        using Datas = std::vector<PatchData<std::vector<double>, dimension>>;
        std::unordered_map<std::string, Datas> mirror;
        if constexpr (has_mhd_v<opts> and has_hybrid_v<opts>)
        {
            using Strategy = amr::MHDHybridMessengerStrategy<
                typename solver::PHARE_Types<opts>::MHD::Model_t, HybridModel>;
            using Layout   = HybridModel::gridlayout_type;
            using VecField = HybridModel::vecfield_type;
            auto& model    = *simulator_.getHybridModel();
            auto const qty = core::HybridQuantity::Vector::E;
            VecField end{Strategy::mirrorEName(), qty}, start{Strategy::mirrorEoldName(), qty};
            auto visit = [&](Layout& layout, std::string patchID, std::size_t /*iLevel*/) {
                for (auto const& [key, vf] : {std::pair{"end", &end}, std::pair{"start", &start}})
                    for (auto const& field : *vf)
                        setPatchDataFromField(
                            mirror[std::string{key} + "_" + field.name()].emplace_back(), field,
                            layout, patchID);
            };
            amr::visitLevel<Layout>(*hierarchy_->getPatchLevel(lvl), *model.resourcesManager, visit,
                                    end, start);
        }
        return mirror;
    }

    auto sort_merge_1d(std::vector<PatchData<std::vector<double>, dimension>> const&& input,
                       bool shared_patch_border = false)
    {
        std::vector<std::pair<double, PatchData<std::vector<double>, dimension> const*>> sorted;
        for (auto const& data : input)
            sorted.emplace_back(core::Point<double, 1>::fromString(data.origin)[0], &data);
        std::sort(sorted.begin(), sorted.end(), [](auto& a, auto& b) { return a.first < b.first; });
        std::vector<double> ret;
        for (size_t i = 0; i < sorted.size(); i++)
        { // skip empty patches in case of unequal patches across MPI domains
            if (!sorted[i].second->data.size())
                continue;
            auto& data   = sorted[i].second->data;
            auto& ghosts = sorted[i].second->nGhosts;
            auto end     = ghosts;
            // primal nodes share a cell wall when patches touch so drop duplicate value if so
            if (shared_patch_border)
                end = i == sorted.size() - 1 ? end : end + 1;
            ret.insert(std::end(ret), std::begin(data) + ghosts, std::end(data) - end);
        }
        return ret;
    }

    auto sync(std::vector<PatchData<std::vector<double>, dimension>> const& input)
    {
        auto const mpi_size = mpi::size();
        std::vector<PatchData<std::vector<double>, dimension>> collected;

        auto const reinterpret_array = [&](auto& py_array) {
            return reinterpret_cast<std::array<std::size_t, dimension>&>(
                *static_cast<std::size_t*>(py_array.request().ptr));
        };

        auto const collect = [&](PatchData<std::vector<double>, dimension> const& patch_data) {
            auto patchIDs = mpi::collect(patch_data.patchID, mpi_size);
            auto origins  = mpi::collect(patch_data.origin, mpi_size);
            auto lower    = mpi::collect_raw(makeSpan(patch_data.lower), mpi_size);
            auto upper    = mpi::collect_raw(makeSpan(patch_data.upper), mpi_size);
            auto ghosts   = mpi::collect(patch_data.nGhosts, mpi_size);
            auto datas    = mpi::collect(patch_data.data, mpi_size);

            for (int i = 0; i < mpi_size; i++)
            {
                auto& data = collected.emplace_back();
                setPatchData(data, patchIDs[i], origins[i], lower[i], upper[i]);
                data.nGhosts = ghosts[i];
                data.data    = std::move(datas[i]);
            }
        };

        auto const max = mpi::max(input.size());

        PatchData<std::vector<double>, dimension> empty;

        for (size_t i = 0; i < max; i++)
        {
            if (i < input.size())
                collect(input[i]);
            else
                collect(empty);
        }
        return collected;
    }

    auto sync_merge(std::vector<PatchData<std::vector<double>, dimension>> const& input,
                    [[maybe_unused]] bool primal)
    {
        if constexpr (dimension == 1)
            return sort_merge_1d(sync(input), primal);

        throw std::runtime_error("Not handled for >1 dim");
    }

private:
    Simulator& simulator_;
    std::shared_ptr<amr::Hierarchy> hierarchy_;
};

} // namespace PHARE::pydata

#endif /*PHARE_PYTHON_DATA_WRANGLER_H*/
