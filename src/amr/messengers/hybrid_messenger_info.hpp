#ifndef PHARE_HYBRID_MESSENGER_INFO_HPP
#define PHARE_HYBRID_MESSENGER_INFO_HPP

#include "messenger_info.hpp"

#include <string>
#include <vector>




namespace PHARE
{
namespace amr
{
    /**
     * @brief The HybridMessengerInfo class derives from IMessengerInfo.
     * It is filled by HybridModel and a Hybrid ISolver to register the quantities they need to be
     * communicated by the HybridMessenger.
     *
     * One can distinguish two groups of variables:
     *
     * - init variables, are the names of the variables that need to be initialized. Those are the
     * quantities that will be communicated during IMessenger::regrid() and IMessenger::initLevel()
     *
     * - ghost variables are the names of the variables that need to be filled in ghost zones.
     *
     * these variables can belong to the model, the solver.
     *
     */




    class HybridMessengerInfo : public IMessengerInfo
    {
    public:
        // store names of field and vector fields known to be part of the model
        // i.e. that constitute the state of the model between two time steps.
        std::string modelMagnetic;
        std::string modelElectric;
        std::string modelIonChargeFlux;
        std::string modelIonChargeFluxE; // ion current on the E nodes, read by Ohm (#1577)
        std::string modelIonDensity;

        // store names of vector fields that need to be initialized by refinement
        // moments are initialized by particles so only EM fields need to be init.
        std::vector<std::string> initMagnetic;
        std::vector<std::string> initElectric;

        // the ion moments, moved as they are when level 0 is rebalanced: it has no new cell to
        // deposit particles on, and its total moments are the ones synchronized from level 1
        std::vector<std::string> rebalancedMomentFields;
        std::vector<std::string> rebalancedMomentVecFields;

        // below are the names of the populations that need to be communicated
        // this is for initialization
        std::vector<std::string> interiorParticles;

        // and the following are for ghost cells
        std::vector<std::string> levelGhostParticlesNew;
        std::vector<std::string> levelGhostParticlesOld;
        std::vector<std::string> patchGhostParticles;

        // below are the descriptions of the vector fields that for which
        // ghosts need to be filled at some point.
        std::vector<std::string> ghostFlux;
        std::vector<std::string> sumBorderFields;
        std::vector<std::string> ghostMagnetic;
        std::vector<std::string> ghostElectric;

        // with the noise filter, Ohm reads the ion moments on every ghost layer and the ions are
        // pushed with filteredElectromag, whose patch ghosts are copied from the neighbours (empty
        // without it)
        bool filtersNoise = false;
        std::vector<std::string> filteredElectromag;

        // below are the descriptions of the electric field that we use in the refluxing
        std::string refluxElectric;
        std::string fluxSumElectric;

        virtual ~HybridMessengerInfo() = default;
    };


} // namespace amr
} // namespace PHARE
#endif
