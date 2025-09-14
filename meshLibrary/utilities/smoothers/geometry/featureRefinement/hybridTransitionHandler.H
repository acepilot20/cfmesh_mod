#ifndef hybridTransitionHandler_H
#define hybridTransitionHandler_H

#include "polyMeshGen.H"
#include "labelList.H"
#include "scalar.H"

namespace Foam
{

class hybridTransitionHandler
{
    // Private data
    polyMeshGen& mesh_;
    
    // Transition cells
    labelList transitionCells_;
    
    // Configuration
    label transitionLayers_;
    scalar transitionSmoothness_;
    
public:
    // Constructors
    hybridTransitionHandler(polyMeshGen& mesh);
    
    // Transition handling
    void createSmoothTransitions();
    void optimizeTransitionZones();
    
    // Configuration
    void setTransitionLayers(label nLayers) { transitionLayers_ = nLayers; }
    void setTransitionSmoothness(scalar smoothness) { transitionSmoothness_ = smoothness; }
    
    // Access
    const labelList& transitionCells() const { return transitionCells_; }

private:
    // Transition creation methods
    void identifyTransitionCells();
    void createPyramidTransitionElements();
    void createPrismTransitionElements();
    void optimizeTransitionGeometry();
    
    // Quality control
    void checkTransitionQuality();
    void fixTransitionProblems();
    
    // Helper functions
    label findTransitionBoundary() const;
    scalar calculateTransitionGrading(label cellI) const;
    bool validateTransitionTopology() const;
};

} // End namespace Foam

#endif