#ifndef PHARE_AMR_SCOPED_CELL_VARIABLE_HPP
#define PHARE_AMR_SCOPED_CELL_VARIABLE_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"

#include <SAMRAI/hier/Patch.h>
#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/pdat/CellVariable.h>

#include <memory>
#include <string>

namespace PHARE::amr
{
template<typename T>
NO_DISCARD auto cellData(SAMRAI::hier::Patch const& patch, int const index)
{
    return std::dynamic_pointer_cast<SAMRAI::pdat::CellData<T>>(patch.getPatchData(index));
}

// A SAMRAI cell variable registered for the lifetime of this object, for data that is not a
// PHARE quantity (the ResourcesManager's job). A name can only be registered once at a time:
// it is free again afterwards, for the next simulation of the process.
template<typename T>
class ScopedCellVariable
{
public:
    ScopedCellVariable(std::string const& name, SAMRAI::tbox::Dimension const& dim,
                       int const ghosts)
        : name_{name}
    {
        auto var    = std::make_shared<SAMRAI::pdat::CellVariable<T>>(dim, name, 1);
        auto* vardb = SAMRAI::hier::VariableDatabase::getDatabase();
        index_      = vardb->registerVariableAndContext(var, vardb->getContext(name),
                                                        SAMRAI::hier::IntVector(dim, ghosts));
    }

    ~ScopedCellVariable() { SAMRAI::hier::VariableDatabase::getDatabase()->removeVariable(name_); }

    ScopedCellVariable(ScopedCellVariable const&)            = delete;
    ScopedCellVariable& operator=(ScopedCellVariable const&) = delete;

    NO_DISCARD int index() const { return index_; }

    NO_DISCARD auto data(SAMRAI::hier::Patch const& patch) const
    {
        return cellData<T>(patch, index_);
    }

private:
    std::string name_;
    int index_ = -1;
};

} // namespace PHARE::amr

#endif
