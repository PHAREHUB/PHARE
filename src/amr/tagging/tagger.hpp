
#ifndef PHARE_TAGGER_HPP
#define PHARE_TAGGER_HPP

#include "core/def.hpp"
#include "amr/physical_models/physical_model.hpp"

#include <memory>

namespace PHARE::amr
{
template<typename AMR_Types>
class Tagger
{
protected:
    using patch_t = AMR_Types::patch_t;
    using amr_t   = AMR_Types;
    std::string name_;
    int minTaggedAround_; //!< a tag is kept if >= this many cells of its 3^dim block are tagged
                          //!< (the user's tagging "denoise"), 0 = off

public:
    Tagger(std::string name, int minTaggedAround = 0)
        : name_{name}
        , minTaggedAround_{minTaggedAround}
    {
    }
    std::string name() { return name_; }
    NO_DISCARD int minTaggedAround() const { return minTaggedAround_; }
    virtual void tag(PHARE::solver::IPhysicalModel<amr_t>& model, patch_t& patch, int tag_index)
        = 0;
    virtual ~Tagger() {};
};


} // namespace PHARE::amr

#endif
