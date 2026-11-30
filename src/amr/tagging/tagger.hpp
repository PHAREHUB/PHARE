
#ifndef PHARE_TAGGER_HPP
#define PHARE_TAGGER_HPP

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
    int denoise_; //!< a tag is kept if >= denoise_ cells of its 3^dim block are tagged, 0 = off

public:
    Tagger(std::string name, int denoise = 0)
        : name_{name}
        , denoise_{denoise}
    {
    }
    std::string name() { return name_; }
    int denoise() const { return denoise_; }
    virtual void tag(PHARE::solver::IPhysicalModel<amr_t>& model, patch_t& patch, int tag_index)
        = 0;
    virtual ~Tagger() {};
};


} // namespace PHARE::amr

#endif
