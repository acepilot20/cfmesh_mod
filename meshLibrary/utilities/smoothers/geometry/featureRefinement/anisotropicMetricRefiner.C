#include "anisotropicMetricRefiner.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "meshOctreeCreator.H"
#include "Time.H"
#include "meshSurfaceEngine.H"
#include "triSurf.H"
#include "triSurfacePartition.H"
#include "helperFunctions.H"
#include "meshSurfaceEngineModifier.H"
#include "meshSurfaceMapper.H"
#include "refinementHistory.H"

namespace Foam
{

anisotropicMetricRefiner::anisotropicMetricRefiner(polyMeshGen& mesh, const meshOctree& octree)
:
    mesh_(mesh),
    octree_(octree),
    maxAnisotropyRatio_(4.0),
    featureAlignmentWeight_(0.8)
{
    metricField_.setSize(mesh_.cells().size(), tensor::I);
    featureSizeField_.setSize(mesh_.cells().size(), 0.0);
    anisotropyDirections_.setSize(mesh_.cells().size(), vector::zero);
}

void anisotropicMetricRefiner::calculateFeatureMetrics
(
    const edgeLongList& featureEdges,
    const vectorField& featureDirections
)
{
    computeFeatureSizeField();
    calculateAnisotropyDirections(featureDirections);
    generateMetricTensorField();
}

void anisotropicMetricRefiner::applyMetricBasedRefinement()
{
    refineBasedOnMetric();
    adaptCellSizesToMetric();
    enforceMetricConsistency();
}

void anisotropicMetricRefiner::updateMetricField()
{
    generateMetricTensorField();
}

void anisotropicMetricRefiner::computeFeatureSizeField()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    const boundBox& bb = mesh_.boundingBox();
    const scalar maxSize = bb.mag();
    
    featureSizeField_.setSize(mesh_.cells().size());
    
    // Use octree to find distance to features
    forAll(cellCentres, cellI)
    {
        const point& cc = cellCentres[cellI];
        
        // Find closest feature point using octree
        pointIndexPair closest = octree_.findClosestSurfacePoint(cc);
        scalar dist = mag(cc - closest.first());
        
        // Calculate feature-based size: smaller near features, larger away
        // Use exponential decay function for smooth transition
        const scalar baseSize = 0.1 * maxSize;
        const scalar minSize = 0.01 * maxSize;
        const scalar decayFactor = 5.0;
        
        scalar featureSize = baseSize + (maxSize - baseSize) * (1.0 - exp(-dist/(decayFactor * baseSize)));
        featureSize = max(minSize, min(maxSize, featureSize));
        
        featureSizeField_[cellI] = featureSize;
    }
}

void anisotropicMetricRefiner::calculateAnisotropyDirections(const vectorField& featureDirections)
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    anisotropyDirections_.setSize(mesh_.cells().size(), vector::zero);
    
    forAll(cellCentres, cellI)
    {
        const point& cc = cellCentres[cellI];
        
        // Find closest feature and its direction
        pointIndexPair closest = octree_.findClosestSurfacePoint(cc);
        
        if (closest.index() >= 0 && closest.index() < featureDirections.size())
        {
            // Use the feature direction at the closest point
            anisotropyDirections_[cellI] = featureDirections[closest.index()];
            
            // Normalize the direction
            scalar magDir = mag(anisotropyDirections_[cellI]);
            if (magDir > VSMALL)
            {
                anisotropyDirections_[cellI] /= magDir;
            }
        }
        else
        {
            // Fallback: use gradient of distance field or other heuristic
            anisotropyDirections_[cellI] = vector(1, 0, 0); // Default direction
        }
    }
}

void anisotropicMetricRefiner::generateMetricTensorField()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    metricField_.setSize(mesh_.cells().size(), tensor::I);
    
    forAll(cellCentres, cellI)
    {
        metricField_[cellI] = calculateCellMetric(cellI, anisotropyDirections_[cellI]);
    }
}

void anisotropicMetricRefiner::refineBasedOnMetric()
{
    polyMeshGenModifier modifier(mesh_);
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    
    // Create list of cells to refine
    DynamicList<label> cellsToRefine;
    
    forAll(mesh_.cells(), cellI)
    {
        if (needsMetricRefinement(cellI))
        {
            cellsToRefine.append(cellI);
        }
    }
    
    if (cellsToRefine.size() > 0)
    {
        // Refine selected cells
        modifier.hexRefine(cellsToRefine);
        
        // Update metric field for new cells
        updateMetricField();
    }
}

void anisotropicMetricRefiner::adaptCellSizesToMetric()
{
    polyMeshGenModifier modifier(mesh_);
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    const scalarField& cellVolumes = mesh_.addressingData().cellVolumes();
    
    // Adjust cell sizes based on metric requirements
    forAll(mesh_.cells(), cellI)
    {
        tensor cellMetric = metricField_[cellI];
        scalar currentSize = pow(cellVolumes[cellI], 1.0/3.0);
        scalar targetSize = featureSizeField_[cellI];
        
        // Simple size adaptation - could be more sophisticated
        if (currentSize > 1.5 * targetSize)
        {
            // Cell is too large, mark for refinement
            // In practice, you'd use a more sophisticated method
        }
        else if (currentSize < 0.5 * targetSize)
        {
            // Cell is too small, but refinement typically only makes smaller
            // This would require coarsening, which is more complex
        }
    }
}

void anisotropicMetricRefiner::enforceMetricConsistency()
{
    // Smooth the metric field to ensure consistency across neighboring cells
    const labelListList& cellCells = mesh_.addressingData().cellCells();
    
    tensorField smoothedMetric = metricField_;
    
    forAll(cellCells, cellI)
    {
        const labelList& neighbors = cellCells[cellI];
        
        if (neighbors.size() > 0)
        {
            tensor avgMetric = metricField_[cellI];
            
            forAll(neighbors, nbrI)
            {
                avgMetric += metricField_[neighbors[nbrI]];
            }
            
            avgMetric /= (neighbors.size() + 1);
            
            // Blend with original metric
            smoothedMetric[cellI] = 0.7 * metricField_[cellI] + 0.3 * avgMetric;
        }
    }
    
    metricField_ = smoothedMetric;
}

tensor anisotropicMetricRefiner::calculateCellMetric(label cellI, const vector& featureDir) const
{
    const scalar featureSize = featureSizeField_[cellI];
    const scalar backgroundSize = 0.2 * mesh_.boundingBox().mag();
    
    // Create anisotropic metric tensor
    // Elongate cells along feature direction
    
    vector principalDir = featureDir;
    if (mag(principalDir) < VSMALL)
    {
        principalDir = vector(1, 0, 0);
    }
    principalDir.normalise();
    
    // Orthogonal directions
    vector dir2, dir3;
    if (mag(principalDir & vector(0, 1, 0)) < 0.9)
    {
        dir2 = normalised(principalDir ^ vector(0, 1, 0));
    }
    else
    {
        dir2 = normalised(principalDir ^ vector(1, 0, 0));
    }
    dir3 = normalised(principalDir ^ dir2);
    
    // Anisotropy ratios
    scalar lambda1 = 1.0 / (featureSize * featureSize); // Along feature
    scalar lambda2 = 1.0 / (backgroundSize * backgroundSize); // Perpendicular
    scalar lambda3 = lambda2;
    
    // Limit maximum anisotropy
    scalar maxRatio = maxAnisotropyRatio_ * maxAnisotropyRatio_;
    if (lambda1/lambda2 > maxRatio)
    {
        lambda2 = lambda1 / maxRatio;
        lambda3 = lambda2;
    }
    
    // Construct metric tensor
    tensor R(principalDir, dir2, dir3);
    tensor Lambda
    (
        lambda1, 0, 0,
        0, lambda2, 0,
        0, 0, lambda3
    );
    
    return R & Lambda & R.T();
}

scalar anisotropicMetricRefiner::calculateMetricError(label cellI) const
{
    const scalarField& cellVolumes = mesh_.addressingData().cellVolumes();
    const scalar targetVolume = pow(featureSizeField_[cellI], 3.0);
    
    // Calculate volume error
    scalar volumeError = mag(cellVolumes[cellI] - targetVolume) / targetVolume;
    
    // Calculate anisotropy error (simplified)
    scalar anisotropyError = 0.0;
    
    // For a more complete implementation, you would analyze the cell shape
    // and compare it to the ideal shape defined by the metric tensor
    
    return volumeError + 0.5 * anisotropyError;
}

bool anisotropicMetricRefiner::needsMetricRefinement(label cellI) const
{
    scalar error = calculateMetricError(cellI);
    const scalarField& cellVolumes = mesh_.addressingData().cellVolumes();
    const scalar targetVolume = pow(featureSizeField_[cellI], 3.0);
    
    // Refine if error is significant AND cell is larger than target
    return (error > 0.1) && (cellVolumes[cellI] > 1.2 * targetVolume);
}

} // End namespace Foam