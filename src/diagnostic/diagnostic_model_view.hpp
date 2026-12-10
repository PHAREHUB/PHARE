#ifndef DIAGNOSTIC_MODEL_VIEW_HPP
#define DIAGNOSTIC_MODEL_VIEW_HPP

#include "core/def.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "mpi/mpi_utils.hpp"

#include "amr/amr_constants.hpp"
#include "amr/physical_models/mhd_model.hpp"
#include "amr/physical_models/hybrid_model.hpp"
#include "amr/messengers/field_operate_transaction.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"

#include "diagnostic/computers/diagnostic_computers.hpp"

#include "dict.hpp"

#include <SAMRAI/xfer/RefineAlgorithm.h>

#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <variant>

namespace PHARE::diagnostic
{
// Generic Template declaration, to override per Concrete model type
class IModelView
{
public:
    inline virtual ~IModelView();
};
IModelView::~IModelView() {}


/** \brief {diagnostic.quantity path -> field} registry of a model ("/ions/charge_density",
 * "/ions/pop/<name>/momentum_tensor", "/mhd/rho", ...). Each ModelView builds one from the real
 * population names, so callers do a single map lookup, and every writer (h5, vtk) dispatches on
 * it.
 *
 * To add a diagnostic of a quantity the model stores, add one entry to `fields` in the
 * ModelView's makeAccessors_(): every writer picks it up. If it has to be computed before it can
 * be written, also add an entry to the ModelView's makeComputers_().
 */
template<typename ModelView_t, typename Field, typename... OtherFields>
struct QuantityAccessors
{
    using Field_t      = Field;
    using FieldVariant = std::variant<Field*, OtherFields*...>;
    using FieldFn      = std::function<FieldVariant(ModelView_t&)>;

    struct Entry
    {
        std::string name; // bare quantity name, e.g. "density", "momentum_tensor"
        FieldFn get;
    };

    // writers must not skip a declared diagnostic silently
    void check(std::string const& qty) const
    {
        if (!fields.count(qty))
            throw std::runtime_error("unsupported " + kind + " diagnostic quantity " + qty);
    }

    // action(field, name), throws if qty has no registered accessor
    template<typename Action>
    void dispatch(std::string const& qty, ModelView_t& modelView, Action&& action) const
    {
        check(qty);
        auto const& entry = fields.at(qty);
        std::visit([&](auto* field) { action(*field, entry.name); }, entry.get(modelView));
    }

    std::string kind; // "fluid" or "mhd", for errors
    std::unordered_map<std::string, Entry> fields{};
};


/** \brief {diagnostic.quantity path -> computer} registry for the quantities that need a
 * computation pass before they can be read through the accessors (the momentum tensors, MHD V
 * and P). Computers take the levels and time of the writer, any model parameter (e.g. gamma) is
 * captured when the registry is built, so all models share one signature.
 */
template<typename ModelView_t>
struct QuantityComputers
{
    using Computer = std::function<void(ModelView_t&, std::size_t, std::size_t, double)>;

    NO_DISCARD bool contains(std::string const& qty) const { return computers.count(qty) > 0; }

    // returns false if qty has no registered computer
    bool compute(std::string const& qty, ModelView_t& modelView, std::size_t minLvl,
                 std::size_t maxLvl, double timestamp) const
    {
        auto const it = computers.find(qty);
        if (it == computers.end())
            return false;
        it->second(modelView, minLvl, maxLvl, timestamp);
        return true;
    }

    std::unordered_map<std::string, Computer> computers;
};


// the field types of a model's diagnostics, hybrid also has the ions' tensor fields
template<typename ModelView_t, typename Model>
struct ModelAccessors
{
    using type
        = QuantityAccessors<ModelView_t, typename Model::field_type, typename Model::vecfield_type>;
};

template<typename ModelView_t, typename Model>
    requires solver::is_hybrid_model_v<Model>
struct ModelAccessors<ModelView_t, Model>
{
    using type
        = QuantityAccessors<ModelView_t, typename Model::field_type, typename Model::vecfield_type,
                            typename Model::ions_type::tensorfield_type>;
};



template<typename Derived, typename Hierarchy, typename Model>
class BaseModelView : public IModelView
{
public:
    using GridLayout        = Model::gridlayout_type;
    using VecField          = Model::vecfield_type;
    using ResMan            = Model::resources_manager_type;
    using Field             = Model::field_type;
    using TensorFieldData_t = ResMan::template UserTensorField_t</*rank=*/2>::patch_data_type;
    static constexpr auto dimension = Model::dimension;

    using PatchProperties
        = cppdict::Dict<float, double, std::size_t, std::vector<int>, std::vector<std::uint32_t>,
                        std::vector<double>, std::vector<std::size_t>, std::string,
                        std::vector<std::string>>;

    using Accessors = ModelAccessors<Derived, Model>::type;
    using Computers = QuantityComputers<Derived>;

    BaseModelView(Hierarchy& hierarchy, Model& model)
        : model_{model}
        , hierarchy_{hierarchy}
    {
    }

    // the diagnostic quantities of the model, built on first use by the ModelView's
    //  makeAccessors_() / makeComputers_()
    NO_DISCARD Accessors& accessors()
    {
        if (!accessors_)
            accessors_ = std::make_unique<Accessors>(derived().makeAccessors_());
        return *accessors_;
    }

    NO_DISCARD Computers& computers()
    {
        if (!computers_)
            computers_ = std::make_unique<Computers>(derived().makeComputers_());
        return *computers_;
    }

    // whether qty has to be computed before it is written
    NO_DISCARD bool computes(std::string const& qty) { return computers().contains(qty); }

    template<typename Action>
    void onLevels(Action&& action, std::size_t const minlvl = 0,
                  std::size_t const maxlvl = amr::MAX_LEVEL_IDX)
    {
        amr::onLevels(hierarchy_, std::forward<Action>(action), minlvl, maxlvl);
    }


    template<typename OnLevel, typename OrMissing>
    void onLevels(OnLevel&& onLevel, OrMissing&& orMissing, std::size_t const minlvl,
                  std::size_t const maxlvl)
    {
        amr::onLevels(hierarchy_, std::forward<OnLevel>(onLevel),
                      std::forward<OrMissing>(orMissing), minlvl, maxlvl);
    }


    template<typename Action>
    void visitHierarchy(Action&& action, int minLevel = 0, int maxLevel = 0)
    {
        amr::visitHierarchy<GridLayout>(hierarchy_, *model_.resourcesManager,
                                        std::forward<Action>(action), minLevel, maxLevel, *this,
                                        model_);
    }

    NO_DISCARD auto periodicities() const
    {
        auto const& periodicities = hierarchy_.periodicities();
        return std::vector<int>(periodicities.begin(), periodicities.end());
    }
    NO_DISCARD auto domainBox() const { return hierarchy_.domainBox(); }
    NO_DISCARD auto origin() const { return std::vector<double>(dimension, 0); }
    NO_DISCARD auto cellWidth() const { return hierarchy_.cellWidth(); }
    NO_DISCARD auto maxLevel() const { return hierarchy_.maxLevel(); }

    NO_DISCARD std::string getLayoutTypeString() const
    {
        return std::string{GridLayout::implT::type};
    }

    NO_DISCARD auto getPatchProperties(std::string patchID, GridLayout const& grid) const
    {
        PatchProperties dict;
        dict["origin"]   = grid.origin().toVector();
        dict["nbrCells"] = core::Point<std::uint32_t, Model::dimension>{grid.nbrCells()}.toVector();
        dict["lower"]    = grid.AMRBox().lower.toVector();
        dict["upper"]    = grid.AMRBox().upper.toVector();
        dict["mpi_rank"] = static_cast<std::size_t>(mpi::rank());
        return dict;
    }

    NO_DISCARD static auto getEmptyPatchProperties(PatchProperties dict = {})
    {
        dict["origin"]   = std::vector<double>{};
        dict["nbrCells"] = std::vector<std::uint32_t>{};
        dict["lower"]    = std::vector<int>{};
        dict["upper"]    = std::vector<int>{};
        dict["mpi_rank"] = std::size_t{0};
        return dict;
    }

    NO_DISCARD bool hasTagsVectorFor(int ilevel, std::string patch_id) const
    {
        auto key = std::to_string(ilevel) + "_" + patch_id;
        return model_.tags.count(key);
    }

    NO_DISCARD auto& getTagsVectorFor(int ilevel, std::string patch_id) const
    {
        auto key = std::to_string(ilevel) + "_" + patch_id;
        return model_.tags.at(key);
    }


    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return derived().getCompileTimeResourcesViewList();
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return derived().getCompileTimeResourcesViewList();
    }

protected:
    Model& model_;
    Hierarchy& hierarchy_;

private:
    Derived& derived() { return static_cast<Derived&>(*this); }
    Derived const& derived() const { return static_cast<Derived const&>(*this); }

    std::unique_ptr<Accessors> accessors_;
    std::unique_ptr<Computers> computers_;
};


template<typename Hierarchy, typename Model>
class ModelView;


template<typename Hierarchy, typename Model>
    requires solver::is_hybrid_model_v<Model>
class ModelView<Hierarchy, Model>
    : public BaseModelView<ModelView<Hierarchy, Model>, Hierarchy, Model>
{
    using Super        = BaseModelView<ModelView<Hierarchy, Model>, Hierarchy, Model>;
    using Field        = Model::field_type;
    using VecField     = Model::vecfield_type;
    using TensorFieldT = Model::ions_type::tensorfield_type;

public:
    using Model_t                = Model;
    using physical_quantity_type = Model::physical_quantity_type;

    using Accessors = Super::Accessors;
    using Computers = Super::Computers;

    ModelView(Hierarchy& hierarchy, Model& model)
        : Super{hierarchy, model}
    {
        declareMomentumTensorAlgos();
    }

    NO_DISCARD VecField& getB() const { return this->model_.state.electromag.B; }

    NO_DISCARD VecField& getE() const { return this->model_.state.electromag.E; }

    NO_DISCARD VecField& getB0() const { return this->model_.externalFieldManager.state().B0(); }

    NO_DISCARD auto& getIons() const { return this->model_.state.ions; }

    auto& tmpField() { return tmpField_; }

    auto& tmpVecField() { return tmpVec_; }

    template<std::size_t rank = 2>
    auto& tmpTensorField()
    {
        static_assert(rank > 0 and rank < 3);
        if constexpr (rank == 1)
            return tmpVec_;
        else
            return tmpTensor_;
    }

    void fillPopMomTensor(auto& lvl, auto const time, auto const popidx)
    {
        using value_type = TensorFieldT::value_type;
        auto constexpr N = core::detail::tensor_field_dim_from_rank<2>();

        auto& rm   = *this->model_.resourcesManager;
        auto& ions = this->model_.state.ions;

        for (auto patch : rm.enumerate(lvl, ions, tmpTensor_))
            for (std::uint8_t c = 0; c < N; ++c)
                std::memcpy(tmpTensor_[c].data(), ions[popidx].momentumTensor()[c].data(),
                            ions[popidx].momentumTensor()[c].size() * sizeof(value_type));

        MTAlgos[popidx].getOrCreateSchedule(this->hierarchy_, lvl.getLevelNumber()).fillData(time);

        for (auto patch : rm.enumerate(lvl, ions, tmpTensor_))
            for (std::uint8_t c = 0; c < N; ++c)
                std::memcpy(ions[popidx].momentumTensor()[c].data(), tmpTensor_[c].data(),
                            ions[popidx].momentumTensor()[c].size() * sizeof(value_type));
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(tmpField_, tmpVec_, tmpTensor_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(tmpField_, tmpVec_, tmpTensor_);
    }

protected:
    void declareMomentumTensorAlgos()
    {
        auto& rm = *this->model_.resourcesManager;

        auto const dst_name = tmpTensor_.name();

        for (auto& pop : this->model_.state.ions)
        {
            auto& MTAlgo        = MTAlgos.emplace_back();
            auto const src_name = pop.momentumTensor().name();

            auto&& [idDst, idSrc] = rm.getIDsList(dst_name, src_name);
            MTAlgo.MTalgo->registerRefine(
                idDst, idSrc, idDst, nullptr,
                std::make_shared<
                    amr::TensorFieldGhostInterpOverlapFillPattern<typename Super::GridLayout,
                                                                  /*rank_=*/2>>());
        }

        // can't create schedules here as the hierarchy has no levels yet
    }

    struct MTAlgo
    {
        auto& getOrCreateSchedule(auto& hierarchy, int const ilvl)
        {
            using PlusEqualsOp = core::PlusEquals<typename VecField::value_type>;

            auto const level   = hierarchy.getPatchLevel(ilvl);
            auto schedule_iter = MTschedules.find(ilvl);
            auto const create_schedule
                = schedule_iter == MTschedules.end() or schedule_iter->second.level.lock() != level;

            if (create_schedule)
                schedule_iter
                    = MTschedules
                          .insert_or_assign(
                              ilvl,
                              Entry{level,
                                    MTalgo->createSchedule(
                                        level, 0,
                                        std::make_shared<amr::FieldBorderOpTransactionFactory<
                                            typename Super::TensorFieldData_t, PlusEqualsOp>>())})
                          .first;

            return *schedule_iter->second.schedule;
        }

        struct Entry
        {
            std::weak_ptr<SAMRAI::hier::PatchLevel> level; // invalidadted if the Level is destroyed
            std::shared_ptr<SAMRAI::xfer::RefineSchedule> schedule;
        };

        std::unique_ptr<SAMRAI::xfer::RefineAlgorithm> MTalgo
            = std::make_unique<SAMRAI::xfer::RefineAlgorithm>();
        std::map<int, Entry> MTschedules;
    };

    std::vector<MTAlgo> MTAlgos;
    Field tmpField_{"PHARE_sumField", core::HybridQuantity::Scalar::rho};
    VecField tmpVec_{"PHARE_sumVec", core::HybridQuantity::Vector::V};
    TensorFieldT tmpTensor_{"PHARE_sumTensor", core::HybridQuantity::Tensor::M};

private:
    friend Super; // builds the registries with makeAccessors_() / makeComputers_()

    Accessors makeAccessors_()
    {
        Accessors acc{.kind = "fluid"};
        auto& fields = acc.fields;
        auto& ions   = getIons();

        fields["/ions/charge_density"]
            = {"charge_density", [](ModelView& mv) -> Accessors::FieldVariant {
                   return &mv.getIons().chargeDensity();
               }};
        fields["/ions/mass_density"]
            = {"mass_density", [](ModelView& mv) -> Accessors::FieldVariant {
                   return &mv.getIons().massDensity();
               }};
        fields["/ions/bulkVelocity"]
            = {"bulkVelocity",
               [](ModelView& mv) -> Accessors::FieldVariant { return &mv.getIons().velocity(); }};
        fields["/ions/charge_flux"] = {"charge_flux", [](ModelView& mv) -> Accessors::FieldVariant {
                                           return &mv.getIons().chargeFlux();
                                       }};
        fields["/ions/momentum_tensor"]
            = {"momentum_tensor", [](ModelView& mv) -> Accessors::FieldVariant {
                   return &mv.getIons().momentumTensor();
               }};

        for (std::size_t idx = 0; idx < ions.size(); ++idx)
        {
            std::string const tree{"/ions/pop/" + ions[idx].name() + "/"};
            fields[tree + "density"] = {"density", [idx](ModelView& mv) -> Accessors::FieldVariant {
                                            return &mv.getIons()[idx].particleDensity();
                                        }};
            fields[tree + "charge_density"]
                = {"charge_density", [idx](ModelView& mv) -> Accessors::FieldVariant {
                       return &mv.getIons()[idx].chargeDensity();
                   }};
            fields[tree + "flux"] = {"flux", [idx](ModelView& mv) -> Accessors::FieldVariant {
                                         return &mv.getIons()[idx].flux();
                                     }};
            fields[tree + "momentum_tensor"]
                = {"momentum_tensor", [idx](ModelView& mv) -> Accessors::FieldVariant {
                       return &mv.getIons()[idx].momentumTensor();
                   }};
        }
        return acc;
    }

    Computers makeComputers_()
    {
        Computers comp;
        auto& computers = comp.computers;

        computers["/ions/momentum_tensor"]
            = [](ModelView& mv, std::size_t minLvl, std::size_t maxLvl, double timestamp) {
                  compute_momentum_tensor(mv, minLvl, maxLvl, timestamp);
              };

        auto& ions = getIons();
        for (std::size_t idx = 0; idx < ions.size(); ++idx)
            computers["/ions/pop/" + ions[idx].name() + "/momentum_tensor"]
                = [idx](ModelView& mv, std::size_t minLvl, std::size_t maxLvl, double timestamp) {
                      compute_pop_momentum_tensor(mv, idx, minLvl, maxLvl, timestamp);
                  };
        return comp;
    }
};


template<typename Hierarchy, typename Model>
    requires solver::is_mhd_model_v<Model>
class ModelView<Hierarchy, Model>
    : public BaseModelView<ModelView<Hierarchy, Model>, Hierarchy, Model>
{
    using Super    = BaseModelView<ModelView<Hierarchy, Model>, Hierarchy, Model>;
    using Field    = Model::field_type;
    using VecField = Model::vecfield_type;

public:
    using Model_t                = Model;
    using physical_quantity_type = Model::physical_quantity_type;
    using Super::Super;

    using Accessors = Super::Accessors;
    using Computers = Super::Computers;

    NO_DISCARD const Field& getRho() const { return this->model_.state.rho; }

    NO_DISCARD const VecField& getRhoV() const { return this->model_.state.rhoV; }

    NO_DISCARD const VecField& getB() const { return this->model_.state.B; }

    NO_DISCARD const VecField& getB0() const
    {
        return this->model_.externalFieldManager.state().B0();
    }

    NO_DISCARD const Field& getEtot() const { return this->model_.state.Etot; }

    NO_DISCARD const VecField& getE() const
    {
        throw std::runtime_error("E not currently available in MHD diagnostics");
    }

    // for setBuffer function in visitHierarchy
    NO_DISCARD Field& getRho() { return this->model_.state.rho; }

    NO_DISCARD VecField& getRhoV() { return this->model_.state.rhoV; }

    NO_DISCARD VecField& getB() { return this->model_.state.B; }

    NO_DISCARD VecField& getB0() { return this->model_.externalFieldManager.state().B0(); }

    NO_DISCARD Field& getEtot() { return this->model_.state.Etot; }

    NO_DISCARD VecField& getE()
    {
        throw std::runtime_error("E not currently available in MHD diagnostics");
    }

    // diag only
    NO_DISCARD VecField& getV() { return V_diag_; }

    NO_DISCARD const VecField& getV() const { return V_diag_; }

    NO_DISCARD Field& getP() { return P_diag_; }

    NO_DISCARD const Field& getP() const { return P_diag_; }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(V_diag_, P_diag_, tmpField_, tmpVec_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(V_diag_, P_diag_, tmpField_, tmpVec_);
    }

    auto& tmpField() { return tmpField_; }

    auto& tmpVecField() { return tmpVec_; }

    template<std::size_t rank = 2>
    auto& tmpTensorField()
    {
        static_assert(rank == 1);
        return tmpVec_;
    }

protected:
    // these quantities are not always up to date in the calculations but we can compute them from
    // the conservative variables when needed their registration and allocation are handled in the
    // model
    VecField V_diag_{"diagnostics_V_", core::MHDQuantity::Vector::V};
    Field P_diag_{"diagnostics_P_", core::MHDQuantity::Scalar::P};

    Field tmpField_{"PHARE_sumField_MHD", core::MHDQuantity::Scalar::ScalarAllPrimal};
    VecField tmpVec_{"PHARE_sumVec_MHD", core::MHDQuantity::Vector::VecAllPrimal};

private:
    friend Super; // builds the registries with makeAccessors_() / makeComputers_()

    Accessors makeAccessors_()
    {
        Accessors acc{.kind = "mhd"};
        auto& fields = acc.fields;

        fields["/mhd/rho"]
            = {"rho", [](ModelView& mv) -> Accessors::FieldVariant { return &mv.getRho(); }};
        fields["/mhd/V"]
            = {"V", [](ModelView& mv) -> Accessors::FieldVariant { return &mv.getV(); }};
        fields["/mhd/P"]
            = {"P", [](ModelView& mv) -> Accessors::FieldVariant { return &mv.getP(); }};
        fields["/mhd/rhoV"]
            = {"rhoV", [](ModelView& mv) -> Accessors::FieldVariant { return &mv.getRhoV(); }};
        fields["/mhd/Etot"]
            = {"Etot", [](ModelView& mv) -> Accessors::FieldVariant { return &mv.getEtot(); }};
        return acc;
    }

    // the solver's V/P lag the conservative variables after a step and V_diag_/P_diag_ are never
    // updated by it: both are recomputed from the conservative variables before a dump
    Computers makeComputers_()
    {
        Computers comp;
        auto const gamma = this->model_.gamma_;

        comp.computers["/mhd/V"]
            = [](ModelView& mv, std::size_t minLvl, std::size_t maxLvl, double timestamp) {
                  compute_mhd_velocity(mv, minLvl, maxLvl, timestamp);
              };
        comp.computers["/mhd/P"]
            = [gamma](ModelView& mv, std::size_t minLvl, std::size_t maxLvl, double timestamp) {
                  compute_mhd_pressure(mv, gamma, minLvl, maxLvl, timestamp);
              };
        return comp;
    }
};



} // namespace PHARE::diagnostic



#endif // DIAGNOSTIC_MODEL_VIEW_HPP
