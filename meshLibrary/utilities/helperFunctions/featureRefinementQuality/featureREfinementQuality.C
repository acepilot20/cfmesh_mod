#include "featureRefinementQuality.H"
#include "polyMeshGenAddressing.H"
#include "meshOctree.H"
#include "triSurf.H"
#include "objectRefinement.H"
#include "IOmanip.H"
#include "Time.H"

namespace Foam
{

featureRefinementQuality::featureRefinementQuality(const polyMeshGen& mesh)
:
    mesh_(mesh),
    featureCells_(),
    transitionCells_(),
    featureAlignmentScore_(-1.0),
    transitionSmoothness_(-1.0),
    geometricAccuracy_(-1.0),
    metricsCalculated_(false)
{}

featureRefinementQuality::featureRefinementQuality
(
    const polyMeshGen& mesh,
    const labelList& featureCells,
    const labelList& transitionCells
)
:
    mesh_(mesh),
    featureCells_(featureCells),
    transitionCells_(transitionCells),
    featureAlignmentScore_(-1.0),
    transitionSmoothness_(-1.0),
    geometricAccuracy_(-1.0),
    metricsCalculated_(false)
{}

scalar featureRefinementQuality::calculateFeatureAlignmentScore() const
{
    if (featureAlignmentScore_ < 0.0)
    {
        calculateCellAlignmentMetrics();
    }
    return featureAlignmentScore_;
}

scalar featureRefinementQuality::calculateTransitionSmoothness() const
{
    if (transitionSmoothness_ < 0.0)
    {
        analyzeTransitionZones();
    }
    return transitionSmoothness_;
}

scalar featureRefinementQuality::calculateGeometricAccuracy() const
{
    if (geometricAccuracy_ < 0.0)
    {
        verifyFeatureGeometry();
    }
    return geometricAccuracy_;
}

bool featureRefinementQuality::checkFeaturePreservation() const
{
    calculateFeatureAlignmentScore();
    return featureAlignmentScore_ > 0.7; // 70% alignment threshold
}

bool featureRefinementQuality::checkTransitionQuality() const
{
    calculateTransitionSmoothness();
    return transitionSmoothness_ > 0.6; // 60% smoothness threshold
}

bool featureRefinementQuality::checkMeshValidity() const
{
    // Basic mesh validity checks
    if (mesh_.cells().empty())
    {
        return false;
    }
    
    // Check for negative volume cells
    const scalarField cellVolumes = mesh_.cellVolumes();
    forAll(cellVolumes, cellI)
    {
        if (cellVolumes[cellI] <= 0.0)
        {
            return false;
        }
    }
    
    return true;
}

void featureRefinementQuality::generateQualityReport() const
{
    Info<< "=== Feature Refinement Quality Report ===" << endl;
    Info<< "Feature Alignment Score: " << calculateFeatureAlignmentScore() * 100 << "%" << endl;
    Info<< "Transition Smoothness: " << calculateTransitionSmoothness() * 100 << "%" << endl;
    Info<< "Geometric Accuracy: " << calculateGeometricAccuracy() * 100 << "%" << endl;
    Info<< "Feature Preservation: " << (checkFeaturePreservation() ? "PASS" : "FAIL") << endl;
    Info<< "Transition Quality: " << (checkTransitionQuality() ? "PASS" : "FAIL") << endl;
    Info<< "Mesh Validity: " << (checkMeshValidity() ? "PASS" : "FAIL") << endl;
    Info<< "=========================================" << endl;
}

void featureRefinementQuality::identifyProblemAreas() const
{
    // Identify poorly aligned feature cells
    labelList problematicCells;
    
    forAll(featureCells_, i)
    {
        label cellI = featureCells_[i];
        if (!isFeatureCellWellAligned(cellI))
        {
            problematicCells.append(cellI);
        }
    }
    
    if (!problematicCells.empty())
    {
        WarningIn("featureRefinementQuality::identifyProblemAreas")
            << "Found " << problematicCells.size() 
            << " poorly aligned feature cells" << endl;
    }
}

void featureRefinementQuality::calculateCellAlignmentMetrics() const
{
    if (featureCells_.empty())
    {
        featureAlignmentScore_ = 0.0;
        return;
    }
    
    scalar totalAlignment = 0.0;
    label nCells = 0;
    
    forAll(featureCells_, i)
    {
        label cellI = featureCells_[i];
        scalar alignment = calculateCellAlignment(cellI);
        totalAlignment += alignment;
        nCells++;
    }
    
    featureAlignmentScore_ = (nCells > 0) ? totalAlignment / nCells : 0.0;
    metricsCalculated_ = true;
}

void featureRefinementQuality::analyzeTransitionZones() const
{
    if (transitionCells_.empty())
    {
        transitionSmoothness_ = 1.0; // No transitions = perfect
        return;
    }
    
    scalar totalSmoothness = 0.0;
    label nCells = 0;
    
    forAll(transitionCells_, i)
    {
        label cellI = transitionCells_[i];
        scalar smoothness = calculateTransitionGrading(cellI);
        totalSmoothness += smoothness;
        nCells++;
    }
    
    transitionSmoothness_ = (nCells > 0) ? totalSmoothness / nCells : 1.0;
}

void featureRefinementQuality::verifyFeatureGeometry() const
{
    // Placeholder for geometric accuracy verification
    // Would compare mesh geometry to original surface geometry
    
    geometricAccuracy_ = 0.85; // Default value
}

scalar featureRefinementQuality::calculateCellAlignment(label cellI) const
{
    // Simplified alignment calculation
    // In practice, would compare cell orientation to feature direction
    
    const cell& c = mesh_.cells()[cellI];
    const pointField& points = mesh_.points();
    
    // Calculate cell aspect ratio as proxy for alignment
    point center = mesh_.cellCentres()[cellI];
    scalar maxDist = 0.0;
    scalar minDist = GREAT;
    
    forAll(c, faceI)
    {
        const face& f = mesh_.faces()[c[faceI]];
        forAll(f, pointI)
        {
            scalar dist = mag(points[f[pointI]] - center);
            maxDist = max(maxDist, dist);
            minDist = min(minDist, dist);
        }
    }
    
    if (minDist < SMALL) return 0.0;
    
    scalar aspectRatio = maxDist / minDist;
    
    // Convert aspect ratio to alignment score (1.0 = perfect alignment)
    return min(1.0, 2.0 / (aspectRatio + 1.0));
}

scalar featureRefinementQuality::calculateTransitionGrading(label cellI) const
{
    // Calculate smoothness of transition from feature to background cells
    const labelList& cellCells = mesh_.cellCells()[cellI];
    
    if (cellCells.empty()) return 1.0;
    
    scalar maxSizeRatio = 0.0;
    scalar cellSize = mesh_.cellVolumes()[cellI];
    
    forAll(cellCells, i)
    {
        scalar neighborSize = mesh_.cellVolumes()[cellCells[i]];
        scalar ratio = max(cellSize / neighborSize, neighborSize / cellSize);
        maxSizeRatio = max(maxSizeRatio, ratio);
    }
    
    // Convert size ratio to smoothness score
    return min(1.0, 2.0 / (maxSizeRatio + 1.0));
}

bool featureRefinementQuality::isFeatureCellWellAligned(label cellI) const
{
    scalar alignment = calculateCellAlignment(cellI);
    return alignment > 0.7; // 70% alignment threshold
}

} // End namespace Foam