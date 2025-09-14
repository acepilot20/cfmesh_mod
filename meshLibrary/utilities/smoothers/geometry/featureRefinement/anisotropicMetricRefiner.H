#ifndef anisotropicMetricRefiner_H
#define anisotropicMetricRefiner_H

#include "polyMeshGen.H"
#include "meshOctree.H"
#include "tensorField.H"
#include "edgeLongList.H"
#include "vectorField.H"
#include "dictionary.H"

namespace Foam
{

class anisotropicMetricRefiner
{
    // Private data
    polyMeshGen& mesh_;
    const meshOctree& octree_;
    
    // Metric field
    tensorField metricField_;
    
    // Configuration
    scalar maxAnisotropyRatio_;
    scalar featureAlignmentWeight_;
    
public:
    // Constructors
    anisotropicMetricRefiner(polyMeshGen& mesh, const meshOctree& octree);
    
    // Metric operations
    void calculateFeatureMetrics(const edgeLongList& featureEdges, const vectorField& featureDirections);
    void applyMetricBasedRefinement();
    
    // Access
    const tensorField& getMetricField() const { return metricField_; }
    void updateMetricField();

private:
    // Metric calculation methods
    void computeFeatureSizeField();
    void calculateAnisotropyDirections(const vectorField& featureDirections);
    void generateMetricTensorField();
    
    // Refinement based on metric
    void refineBasedOnMetric();
    void adaptCellSizesToMetric();
    void enforceMetricConsistency();
    
    // Helper functions
    tensor calculateCellMetric(label cellI, const vector& featureDir) const;
    scalar calculateMetricError(label cellI) const;
    bool needsMetricRefinement(label cellI) const;
};

} // End namespace Foam

#endif