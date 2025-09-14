#ifndef featureRefinementQuality_H
#define featureRefinementQuality_H

#include "polyMeshGen.H"
#include "scalar.H"
#include "label.H"
#include "bool.H"
#include "word.H"
#include "labelList.H"

namespace Foam
{

class featureRefinementQuality
{
    // Private data
    const polyMeshGen& mesh_;
    labelList featureCells_;
    labelList transitionCells_;
    
    // Quality metrics
    mutable scalar featureAlignmentScore_;
    mutable scalar transitionSmoothness_;
    mutable scalar geometricAccuracy_;
    mutable bool metricsCalculated_;
    
public:
    // Constructors
    featureRefinementQuality(const polyMeshGen& mesh);
    
    //- Construct with feature cell information
    featureRefinementQuality
    (
        const polyMeshGen& mesh,
        const labelList& featureCells,
        const labelList& transitionCells
    );
    
    // Quality metrics
    scalar calculateFeatureAlignmentScore() const;
    scalar calculateTransitionSmoothness() const;
    scalar calculateGeometricAccuracy() const;
    
    // Validation checks
    bool checkFeaturePreservation() const;
    bool checkTransitionQuality() const;
    bool checkMeshValidity() const;
    
    // Reporting
    void generateQualityReport() const;
    void identifyProblemAreas() const;
    
    // Access
    const labelList& featureCells() const { return featureCells_; }
    const labelList& transitionCells() const { return transitionCells_; }
    
    // Set feature information
    void setFeatureCells(const labelList& cells) { featureCells_ = cells; }
    void setTransitionCells(const labelList& cells) { transitionCells_ = cells; }
    
private:
    // Quality calculation methods
    void calculateCellAlignmentMetrics() const;
    void analyzeTransitionZones() const;
    void verifyFeatureGeometry() const;
    
    // Helper functions
    scalar calculateCellAlignment(label cellI) const;
    scalar calculateTransitionGrading(label cellI) const;
    bool isFeatureCellWellAligned(label cellI) const;
};

} // End namespace Foam

#endif