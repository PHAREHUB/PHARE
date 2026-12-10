#ifndef PHARE_MEAN_FIELD_COARSENER
#define PHARE_MEAN_FIELD_COARSENER

#include "core/utilities/constants.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/point/point.hpp"
#include "amr/resources_manager/amr_utils.hpp"

#include <SAMRAI/hier/Box.h>

#include <array>
#include <cassert>
#include <cstddef>

namespace PHARE::amr
{
template<std::size_t dimension>
class MeanFieldCoarsener
{
public:
    MeanFieldCoarsener(std::array<core::QtyCentering, dimension> const centering,
                       SAMRAI::hier::Box const& sourceBox, SAMRAI::hier::Box const& destinationBox,
                       SAMRAI::hier::IntVector const& ratio)
        : centering_{centering}
        , sourceBox_{sourceBox}
        , destinationBox_{destinationBox}
    {
        for (auto i = std::size_t{0}; i < dimension; ++i)
        {
            assert(ratio[i] == ratio_);
        }
    }

    template<typename FieldT>
    void operator()(FieldT const& fineField, FieldT& coarseField,
                    core::Point<int, dimension> coarseIndex)
    {
        TBOX_ASSERT(fineField.physicalQuantity() == coarseField.physicalQuantity());

        core::Point<int, dimension> fineStartIndex;
        for (auto i = std::size_t{0}; i < dimension; ++i)
        {
            fineStartIndex[i] = coarseIndex[i] * ratio_;
        }

        fineStartIndex = AMRToLocal(fineStartIndex, sourceBox_);
        coarseIndex    = AMRToLocal(coarseIndex, destinationBox_);

        std::size_t nbDual = 0;
        for (auto const c : centering_)
        {
            nbDual += c == core::QtyCentering::dual;
        }

        double sum = 0.;
        for (std::size_t mask = 0; mask < (std::size_t{1} << dimension); ++mask)
        {
            core::Point<int, dimension> fineIndex = fineStartIndex;
            bool used                             = true;
            for (std::size_t d = 0; d < dimension; ++d)
            {
                auto const bit = static_cast<int>((mask >> d) & 1);
                if (centering_[d] == core::QtyCentering::primal && bit == 1)
                {
                    used = false;
                    break;
                }
                fineIndex[d] += bit;
            }
            if (used)
            {
                sum += fineAt_(fineField, fineIndex);
            }
        }

        coarseAt_(coarseField, coarseIndex) = sum / static_cast<double>(std::size_t{1} << nbDual);
    }

private:
    template<typename FieldT>
    static auto& coarseAt_(FieldT& field, core::Point<int, dimension> const& index)
    {
        if constexpr (dimension == 1)
            return field(index[0]);
        else if constexpr (dimension == 2)
            return field(index[0], index[1]);
        else
            return field(index[0], index[1], index[2]);
    }

    template<typename FieldT>
    static auto fineAt_(FieldT const& field, core::Point<int, dimension> const& index)
    {
        if constexpr (dimension == 1)
            return field(index[0]);
        else if constexpr (dimension == 2)
            return field(index[0], index[1]);
        else
            return field(index[0], index[1], index[2]);
    }

    std::array<core::QtyCentering, dimension> const centering_;
    SAMRAI::hier::Box const sourceBox_;
    SAMRAI::hier::Box const destinationBox_;
    static int constexpr ratio_ = 2;
};
} // namespace PHARE::amr
#endif
