#ifndef PHARE_TAGGING_QUANTITIES_HPP
#define PHARE_TAGGING_QUANTITIES_HPP

#include "core/utilities/meta/type_meta.hpp"
#include "core/utilities/index/index.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/primite_conservative_converter/mhd_conversion.hpp"

#include "amr/physical_models/mhd_model.hpp"
#include "amr/physical_models/hybrid_model.hpp"

#include "initializer/data_provider.hpp"

#include <map>
#include <array>
#include <deque>
#include <initializer_list>
#include <string>
#include <vector>
#include <utility>
#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <type_traits>

namespace PHARE::amr::tagging
{
/**
 * @brief The threshold of a tagged quantity, along with its config dict, from which the criterion
 * reads its per-quantity parameters.
 */
struct QuantitySpec
{
    double threshold;                  ///< the criterion's threshold for this quantity
    initializer::PHAREDict parameters; ///< the quantity's config dict, empty for the fallback on B
};

/**
 * @brief Read the names, thresholds and config dicts of the tagged quantities from the config dict.
 *
 * The quantities are the entries "Q0" to "Q<nbr_quantities - 1>", each with a "name", a
 * "threshold" and the per-quantity parameters of the criterion, as written by pharein. Without
 * "nbr_quantities", B is tagged with the threshold "threshold" (default 0.1) and no parameter.
 *
 * @param dict Config dict at path "simulation/AMR/refinement/tagging"
 * @return The threshold and config dict of each quantity, keyed by quantity name
 * @throws std::runtime_error if a quantity name is given more than once
 */
inline std::map<std::string, QuantitySpec> parseQuantities(initializer::PHAREDict const& dict)
{
    if (!dict.contains("nbr_quantities"))
        return {{"B", QuantitySpec{cppdict::get_value(dict, "threshold", 0.1), {}}}};

    std::map<std::string, QuantitySpec> quantities;
    auto const nbrQuantities = dict["nbr_quantities"].template to<int>();
    for (int i = 0; i < nbrQuantities; ++i)
    {
        auto const& quantity = dict["Q" + std::to_string(i)];
        auto const name      = quantity["name"].template to<std::string>();
        QuantitySpec spec{quantity["threshold"].template to<double>(), quantity};
        if (!quantities.emplace(name, std::move(spec)).second)
            throw std::runtime_error("tagging quantity '" + name + "' is given more than once");
    }
    return quantities;
}


/**
 * @brief The magnetic field evolved by the model: B for the hybrid model, B1 for the MHD model.
 *
 * @tparam Model The physical model
 * @param model The physical model
 * @return a reference to the model's evolved magnetic field
 */
template<typename Model>
auto& magneticField(Model& model)
{
    if constexpr (solver::is_hybrid_model_v<Model>)
        return model.state.electromag.B;
    else if constexpr (solver::is_mhd_model_v<Model>)
        return model.state.B1;
    else
        static_assert(core::dependent_false_v<Model>);
}


/**
 * @brief The field type of the tagged components, the one of a magnetic field component.
 *
 * @tparam Model The physical model
 */
template<typename Model>
using tagged_field_t = std::decay_t<
    decltype(magneticField(std::declval<Model&>()).getComponent(core::Component::X))>;

/**
 * @brief A tagged component: a copy of the component's field view (data pointer and shape), only
 * valid on the patch the model was set on when it was taken.
 *
 * @tparam Model The physical model
 */
template<typename Model>
using tagged_component_t = tagged_field_t<Model>;


/**
 * @brief The data of the components computed for tagging rather than viewed in the model, kept
 * alive while the components are used.
 */
using ComponentBuffers = std::deque<std::vector<double>>;


/**
 * @brief A function returning the components of a quantity, taken from a model set on a patch, or
 * computed from it into buffers.
 *
 * @tparam Model The physical model
 */
template<typename Model>
using quantity_accessor_t
    = std::vector<tagged_component_t<Model>> (*)(Model&, typename Model::gridlayout_type const&,
                                                 ComponentBuffers&);


/**
 * @brief The total magnetic field B0 + B1 of the MHD model, viewing B1 when there is no B0.
 *
 * @tparam Model The MHD model
 * @param model The MHD model, set on a patch
 * @param layout The layout of the patch
 * @param buffers Where the total components are computed when there is a B0
 * @param wanted The components to return
 * @return the wanted components of the total field, in the order given
 */
template<typename Model>
auto totalMagneticField(Model& model, typename Model::gridlayout_type const& layout,
                        ComponentBuffers& buffers, std::initializer_list<core::Component> wanted)
{
    using Tagged   = tagged_component_t<Model>;
    auto const& B1 = model.state.B1;

    std::vector<Tagged> components;
    for (auto const c : wanted)
    {
        auto const& B1c = B1.getComponent(c);
        if (!model.externalFieldManager.state().isEnabled())
        {
            components.emplace_back(B1c);
            continue;
        }
        auto const& B0c = model.externalFieldManager.state().B0().getComponent(c);
        auto& buffer    = buffers.emplace_back(B1c.size());
        auto& Bc        = components.emplace_back(B1c.name(), B1c.physicalQuantity(), buffer.data(),
                                                  B1c.shape());
        layout.evalOnGhostBox(
            Bc, [&](auto const&... args) { Bc(args...) = B1c(args...) + B0c(args...); });
    }
    return components;
}


/**
 * @brief The total energy density of the MHD model, Etot1 plus the energy of B0 and of its
 * coupling with B1, viewing Etot1 when there is no B0.
 *
 * @tparam Model The MHD model
 * @param model The MHD model, set on a patch
 * @param layout The layout of the patch
 * @param buffers Where the total energy density is computed when there is a B0
 * @return the total energy density, as a single component
 */
template<typename Model>
auto totalEnergyDensity(Model& model, typename Model::gridlayout_type const& layout,
                        ComponentBuffers& buffers)
{
    using Tagged     = tagged_component_t<Model>;
    using GridLayout = Model::gridlayout_type;
    using Scalar     = core::MHDQuantity::Scalar;
    using core::Component;

    auto const& Etot1 = model.state.Etot1;
    if (!model.externalFieldManager.state().isEnabled())
        return std::vector<Tagged>{Tagged{Etot1}};

    auto const& B1 = model.state.B1;
    auto const& B0 = model.externalFieldManager.state().B0();

    auto onCellCenter = [](auto const& B, core::MeshIndex<GridLayout::dimension> const& idx) {
        return std::make_tuple(
            GridLayout::template project<Scalar::Bx, Scalar::rho>(B(Component::X), idx),
            GridLayout::template project<Scalar::By, Scalar::rho>(B(Component::Y), idx),
            GridLayout::template project<Scalar::Bz, Scalar::rho>(B(Component::Z), idx));
    };

    auto& buffer = buffers.emplace_back(Etot1.size());
    std::vector<Tagged> components;
    auto& Etot = components.emplace_back(Etot1.name(), Etot1.physicalQuantity(), buffer.data(),
                                         Etot1.shape());
    layout.evalOnGhostBox(Etot, [&](auto const&... args) {
        core::MeshIndex<GridLayout::dimension> const idx{args...};
        auto const [b1x, b1y, b1z] = onCellCenter(B1, idx);
        auto const [b0x, b0y, b0z] = onCellCenter(B0, idx);
        Etot(idx)                  = core::etot1ToEtot(Etot1(idx), b1x, b1y, b1z, b0x, b0y, b0z);
    });
    return components;
}


/**
 * @brief The quantities available for tagging in the model, each name mapped to the accessor of its
 * components.
 *
 * B, Bx, By and Bz for both models, plus rho (or density), rhoV (or momentum), rhoVx, rhoVy, rhoVz,
 * Etot, B1, B1x, B1y, B1z and Etot1 for the MHD model. For the MHD model, B and its components are
 * the total field B0 + B1 and Etot the total energy density, B1 and Etot1 the evolved ones.
 *
 * @tparam Model The physical model
 * @return the list of (name, accessor) pairs
 */
template<typename Model>
auto taggableQuantities()
{
    using Tagged     = tagged_component_t<Model>;
    using Components = std::vector<Tagged>;
    using Accessor   = quantity_accessor_t<Model>;
    using Layout     = Model::gridlayout_type;
    using Buffers    = ComponentBuffers;
    using core::Component;

    static constexpr auto scalar = [](auto const& field) { return Components{Tagged{field}}; };
    static constexpr auto one    = [](auto const& vecfield, Component c) {
        return Components{Tagged{vecfield.getComponent(c)}};
    };
    static constexpr auto all = [](auto const& vecfield) {
        return Components{Tagged{vecfield.getComponent(Component::X)},
                          Tagged{vecfield.getComponent(Component::Y)},
                          Tagged{vecfield.getComponent(Component::Z)}};
    };

    if constexpr (solver::is_hybrid_model_v<Model>)
    {
        return std::vector<std::pair<std::string, Accessor>>{
            {"B", [](Model& model, Layout const&, Buffers&) { return all(magneticField(model)); }},
            {"Bx", [](Model& model, Layout const&,
                      Buffers&) { return one(magneticField(model), Component::X); }},
            {"By", [](Model& model, Layout const&,
                      Buffers&) { return one(magneticField(model), Component::Y); }},
            {"Bz", [](Model& model, Layout const&, Buffers&) {
                 return one(magneticField(model), Component::Z);
             }}};
    }
    else
    {
        std::vector<std::pair<std::string, Accessor>> quantities{
            {"B",
             [](Model& model, Layout const& layout, Buffers& buffers) {
                 return totalMagneticField(model, layout, buffers,
                                           {Component::X, Component::Y, Component::Z});
             }},
            {"Bx",
             [](Model& model, Layout const& layout, Buffers& buffers) {
                 return totalMagneticField(model, layout, buffers, {Component::X});
             }},
            {"By",
             [](Model& model, Layout const& layout, Buffers& buffers) {
                 return totalMagneticField(model, layout, buffers, {Component::Y});
             }},
            {"Bz", [](Model& model, Layout const& layout, Buffers& buffers) {
                 return totalMagneticField(model, layout, buffers, {Component::Z});
             }}};

        quantities.insert(
            quantities.end(),
            {{"rho", [](Model& model, Layout const&, Buffers&) { return scalar(model.state.rho); }},
             {"density",
              [](Model& model, Layout const&, Buffers&) { return scalar(model.state.rho); }},
             {"rhoV", [](Model& model, Layout const&, Buffers&) { return all(model.state.rhoV); }},
             {"momentum",
              [](Model& model, Layout const&, Buffers&) { return all(model.state.rhoV); }},
             {"rhoVx", [](Model& model, Layout const&,
                          Buffers&) { return one(model.state.rhoV, Component::X); }},
             {"rhoVy", [](Model& model, Layout const&,
                          Buffers&) { return one(model.state.rhoV, Component::Y); }},
             {"rhoVz", [](Model& model, Layout const&,
                          Buffers&) { return one(model.state.rhoV, Component::Z); }},
             {"Etot", [](Model& model, Layout const& layout,
                         Buffers& buffers) { return totalEnergyDensity(model, layout, buffers); }},
             {"B1", [](Model& model, Layout const&, Buffers&) { return all(model.state.B1); }},
             {"B1x", [](Model& model, Layout const&,
                        Buffers&) { return one(model.state.B1, Component::X); }},
             {"B1y", [](Model& model, Layout const&,
                        Buffers&) { return one(model.state.B1, Component::Y); }},
             {"B1z", [](Model& model, Layout const&,
                        Buffers&) { return one(model.state.B1, Component::Z); }},
             {"Etot1",
              [](Model& model, Layout const&, Buffers&) { return scalar(model.state.Etot1); }}});

        return quantities;
    }
}


/**
 * @brief The names of quantities of the model that are not available for tagging yet, so that they
 * get a clearer error than unknown names.
 *
 * @tparam Model The physical model
 * @return the list of names
 */
template<typename Model>
constexpr auto notAvailableQuantities()
{
    if constexpr (solver::is_hybrid_model_v<Model>)
        return std::array<std::string_view, 15>{"J",
                                                "Jx",
                                                "Jy",
                                                "Jz",
                                                "E",
                                                "Ex",
                                                "Ey",
                                                "Ez",
                                                "density",
                                                "massDensity",
                                                "chargeDensity",
                                                "velocity",
                                                "bulkVel",
                                                "momentum",
                                                "pressure"};
    else
        return std::array<std::string_view, 15>{"J",  "Jx", "Jy",       "Jz", "E",
                                                "Ex", "Ey", "Ez",       "V",  "Vx",
                                                "Vy", "Vz", "velocity", "P",  "pressure"};
}


/**
 * @brief The accessor to the components of the quantity of the given name.
 *
 * @tparam Model The physical model
 * @param name The name of the quantity
 * @return the accessor to the quantity's components
 * @throws std::runtime_error if the quantity is not available for tagging yet, or unknown for this
 * model (the message then lists the allowed names)
 */
template<typename Model>
quantity_accessor_t<Model> resolveQuantity(std::string const& name)
{
    auto const quantities = taggableQuantities<Model>();

    auto const found = std::find_if(std::begin(quantities), std::end(quantities),
                                    [&](auto const& quantity) { return quantity.first == name; });
    if (found != std::end(quantities))
        return found->second;

    auto constexpr notAvailable = notAvailableQuantities<Model>();
    if (std::find(std::begin(notAvailable), std::end(notAvailable), name) != std::end(notAvailable))
        throw std::runtime_error("tagging quantity '" + name
                                 + "' is not available for tagging yet");

    std::string allowed;
    for (auto const& [allowedName, _] : quantities)
        allowed += (allowed.empty() ? "" : ", ") + allowedName;
    throw std::runtime_error("tagging quantity '" + name
                             + "' is unknown for this model, allowed: " + allowed);
}


} // namespace PHARE::amr::tagging

#endif
