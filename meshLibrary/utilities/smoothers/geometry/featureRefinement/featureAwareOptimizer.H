#ifndef featureAwareOptimizer_H
#define featureAwareOptimizer_H

#include "meshOptimizer.H"
#include "edgeLongList.H"
#include "labelList.H"

namespace Foam
{

class featureAwareOptimizer : public meshOptimizer
{
    // Private data
    edgeLongList featureEdges_;
    labelList featureCells_;
    
    // Configuration
    scalar maxFeatureDeviation_;
    scalar featureSmoothingFactor_;
    
public:
    // Constructors
    featureAwareOptimizer(polyMeshGen& mesh);
    
    // Feature constraint interface
    void constrainFeatures(const edgeLongList& featureEdges);
    void constrainFeatureCells(const labelList& featureCells);
    
    // Enhanced optimization methods
    void optimizeWithFeatureConstraints();
    void optimizeFeatureBoundaryLayer();
    
    // Configuration
    void setFeatureDeviationLimit(scalar maxDeviation) { maxFeatureDeviation_ = maxDeviation; }
    void setFeatureSmoothingFactor(scalar factor) { featureSmoothingFactor_ = factor; }

protected:
    // Override base class methods with feature awareness
    virtual void applyVertexMotionConstraints();
    virtual void calculateFeatureAwareVertexMovement();
    
    // Feature preservation methods
    void enforceFeatureAlignment();
    void preserveFeatureGeometry();
    void smoothFeatureTransitions();

private:
    // Constraint management
    void setupFeatureConstraints();
    void updateFeatureConstraints();
    void verifyFeatureConstraints();
};

} // End namespace Foam

#endif