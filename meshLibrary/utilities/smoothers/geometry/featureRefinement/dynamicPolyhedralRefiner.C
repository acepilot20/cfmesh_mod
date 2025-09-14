#include "dynamicPolyhedralRefiner.H"
#include "polyMeshGenModifier.H"
#include "meshOctreeCreator.H"
#include "triSurf.H"
#include "objectRefinement.H"
#include "Time.H"
#include "meshSurfaceEngine.H"
#include "meshSurfaceEngineModifier.H"
#include "helperFunctions.H"
#include "polyMeshGenChecks.H"
#include "refinementHistory.H"
#include "meshOctree.H"
#include "meshOctreeAddressing.H"

namespace Foam
{

dynamicPolyhedralRefiner::dynamicPolyhedralRefiner(polyMeshGen& mesh, const meshOctree& octree)
:
    mesh_(mesh),
    octree_(octree),
    refinementStrategy_("geometryAware"),
    maxRefinementDepth_(3),
    minFeatureImportance_(0.3),
    curvatureThreshold_(0.1),
    featureProximityFactor_(0.5)
{
    // Initialize refinement history
    refinementLevel_.setSize(mesh_.cells().size(), 0);
}

void dynamicPolyhedralRefiner::readSettings(const dictionary& dict)
{
    if (dict.found("refinementStrategy"))
    {
        refinementStrategy_ = word(dict.lookup("refinementStrategy"));
    }
    
    if (dict.found("maxRefinementDepth"))
    {
        maxRefinementDepth_ = readLabel(dict.lookup("maxRefinementDepth"));
    }
    
    if (dict.found("minFeatureImportance"))
    {
        minFeatureImportance_ = readScalar(dict.lookup("minFeatureImportance"));
    }
    
    if (dict.found("curvatureThreshold"))
    {
        curvatureThreshold_ = readScalar(dict.lookup("curvatureThreshold"));
    }
    
    if (dict.found("featureProximityFactor"))
    {
        featureProximityFactor_ = readScalar(dict.lookup("featureProximityFactor"));
    }
}

void dynamicPolyhedralRefiner::setFeatureData
(
    const edgeLongList& edges,
    const scalarField& curvatures,
    const vectorField& directions
)
{
    featureEdges_ = edges;
    featureCurvatures_ = curvatures;
    featureDirections_ = directions;
}

void dynamicPolyhedralRefiner::detectFeatureIntersections()
{
    refinedCells_.clear();
    featureAlignedCells_.clear();
    
    analyzeCellFeatureIntersections();
}

void dynamicPolyhedralRefiner::applyGeometryAwareRefinement()
{
    // Update refinement levels before applying refinement
    updateRefinementLevels();
    
    if (refinementStrategy_ == "templateFree")
    {
        applyTemplateFreeRefinement();
    }
    else if (refinementStrategy_ == "anisotropic")
    {
        applyAnisotropicRefinement();
    }
    else if (refinementStrategy_ == "hybrid")
    {
        applyHybridRefinement();
    }
    else
    {
        // Default: geometry-aware refinement
        applyGeometryAwareTemplateRefinement();
    }
    
    // Ensure mesh quality after refinement
    enforceMeshQuality();
}

void dynamicPolyhedralRefiner::setRefinementStrategy(const word& strategy)
{
    refinementStrategy_ = strategy;
}

void dynamicPolyhedralRefiner::applyTemplateFreeRefinement()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    const scalarField& cellVolumes = mesh_.addressingData().cellVolumes();
    
    forAll(mesh_.cells(), cellI)
    {
        if (refinementLevel_[cellI] >= maxRefinementDepth_)
        {
            continue; // Skip if already at max refinement level
        }
        
        if (needsRefinement(cellI))
        {
            scalar alignmentScore = calculateFeatureAlignmentScore(cellI);
            
            if (alignmentScore > minFeatureImportance_)
            {
                vector featureDir = findDominantFeatureDirection(cellI);
                
                if (mag(featureDir) > SMALL)
                {
                    splitCellAlongFeature(cellI, featureDir);
                    refinedCells_.append(cellI);
                    featureAlignedCells_.append(cellI);
                    refinementLevel_[cellI]++;
                }
            }
        }
    }
}

void dynamicPolyhedralRefiner::applyAnisotropicRefinement()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    
    forAll(mesh_.cells(), cellI)
    {
        if (refinementLevel_[cellI] >= maxRefinementDepth_)
        {
            continue;
        }
        
        if (cellIntersectsFeature(cellI))
        {
            vector featureDir = findDominantFeatureDirection(cellI);
            scalar importance = calculateFeatureImportance(cellI);
            
            if (mag(featureDir) > SMALL && importance > minFeatureImportance_)
            {
                createPolyhedralCell(cellI, featureDir, importance);
                refinedCells_.append(cellI);
                featureAlignedCells_.append(cellI);
                refinementLevel_[cellI]++;
            }
        }
    }
}

void dynamicPolyhedralRefiner::applyHybridRefinement()
{
    // First pass: template-free refinement for coarse features
    applyTemplateFreeRefinement();
    
    // Second pass: anisotropic refinement for fine features
    applyAnisotropicRefinement();
}

void dynamicPolyhedralRefiner::applyGeometryAwareTemplateRefinement()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    
    forAll(mesh_.cells(), cellI)
    {
        if (refinementLevel_[cellI] >= maxRefinementDepth_)
        {
            continue;
        }
        
        if (needsRefinement(cellI))
        {
            scalar alignmentScore = calculateFeatureAlignmentScore(cellI);
            vector featureDir = findDominantFeatureDirection(cellI);
            
            if (alignmentScore > 0.7)
            {
                // High alignment: use anisotropic refinement
                createPolyhedralCell(cellI, featureDir, alignmentScore);
            }
            else if (alignmentScore > minFeatureImportance_)
            {
                // Medium alignment: split along feature
                splitCellAlongFeature(cellI, featureDir);
            }
            else
            {
                // Low alignment: isotropic refinement
                polyMeshGenModifier modifier(mesh_);
                modifier.splitCell(cellI);
            }
            
            refinedCells_.append(cellI);
            refinementLevel_[cellI]++;
        }
    }
}

void dynamicPolyhedralRefiner::analyzeCellFeatureIntersections()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    const boundBox& bb = mesh_.boundingBox();
    const scalar avgCellSize = pow(bb.volume() / mesh_.cells().size(), 1.0/3.0);
    
    cellFeatureIntersections_.setSize(mesh_.cells().size(), false);
    cellFeatureDistances_.setSize(mesh_.cells().size(), GREAT);
    dominantFeatureDirections_.setSize(mesh_.cells().size(), vector::zero);
    
    // Use octree to find feature intersections
    forAll(cellCentres, cellI)
    {
        const point& cc = cellCentres[cellI];
        
        // Find closest feature
        pointIndexPair closest = octree_.findClosestSurfacePoint(cc);
        scalar distance = mag(cc - closest.first());
        
        cellFeatureDistances_[cellI] = distance;
        
        // Check if cell intersects feature (within cell size distance)
        if (distance < avgCellSize * featureProximityFactor_)
        {
            cellFeatureIntersections_[cellI] = true;
            
            // Store feature direction if available
            if (closest.index() >= 0 && closest.index() < featureDirections_.size())
            {
                dominantFeatureDirections_[cellI] = featureDirections_[closest.index()];
            }
        }
    }
}

void dynamicPolyhedralRefiner::calculateOptimalSplittingPatterns()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    
    optimalSplitDirections_.setSize(mesh_.cells().size(), vector::zero);
    splitPatternWeights_.setSize(mesh_.cells().size(), 0.0);
    
    forAll(cellCentres, cellI)
    {
        if (cellFeatureIntersections_[cellI])
        {
            vector featureDir = dominantFeatureDirections_[cellI];
            
            if (mag(featureDir) > SMALL)
            {
                optimalSplitDirections_[cellI] = featureDir;
                splitPatternWeights_[cellI] = calculateFeatureImportance(cellI);
            }
        }
        else
        {
            // For non-feature cells, use isotropic splitting
            optimalSplitDirections_[cellI] = vector::zero;
            splitPatternWeights_[cellI] = 0.0;
        }
    }
}

void dynamicPolyhedralRefiner::computeCellFeatureAlignment()
{
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    
    cellAlignmentScores_.setSize(mesh_.cells().size(), 0.0);
    
    forAll(cellCentres, cellI)
    {
        if (cellFeatureIntersections_[cellI])
        {
            // Calculate alignment based on distance and curvature
            scalar distance = cellFeatureDistances_[cellI];
            scalar curvature = 0.0;
            
            // Find curvature at closest feature point
            pointIndexPair closest = octree_.findClosestSurfacePoint(cellCentres[cellI]);
            if (closest.index() >= 0 && closest.index() < featureCurvatures_.size())
            {
                curvature = featureCurvatures_[closest.index()];
            }
            
            // Alignment score: higher for closer distances and higher curvatures
            scalar distanceScore = 1.0 - min(distance / (mesh_.boundingBox().mag() * 0.1), 1.0);
            scalar curvatureScore = min(curvature / curvatureThreshold_, 1.0);
            
            cellAlignmentScores_[cellI] = 0.6 * distanceScore + 0.4 * curvatureScore;
        }
        else
        {
            cellAlignmentScores_[cellI] = 0.0;
        }
    }
}

void dynamicPolyhedralRefiner::splitCellAlongFeature(label cellI, const vector& featureDir)
{
    polyMeshGenModifier modifier(mesh_);
    
    try
    {
        // Split cell along the feature direction
        modifier.splitCellAlongDirection(cellI, featureDir);
        
        // Update refinement levels for new cells
        labelList newCells = modifier.addedCells();
        forAll(newCells, i)
        {
            refinementLevel_.append(refinementLevel_[cellI] + 1);
        }
    }
    catch (...)
    {
        WarningIn("dynamicPolyhedralRefiner::splitCellAlongFeature")
            << "Failed to split cell " << cellI << " along feature direction. "
            << "Falling back to isotropic splitting." << endl;
        
        // Fallback to isotropic splitting
        modifier.splitCell(cellI);
    }
}

void dynamicPolyhedralRefiner::createPolyhedralCell(label cellI, const vector& featureDir, scalar importance)
{
    polyMeshGenModifier modifier(mesh_);
    
    // Create anisotropic polyhedral cell aligned with feature
    // This involves complex vertex manipulation and face splitting
    
    // For high importance features, create more elongated cells
    scalar aspectRatio = 1.0 + 3.0 * importance;
    
    try
    {
        // Create polyhedral refinement pattern
        modifier.splitCellAnisotropic(cellI, featureDir, aspectRatio);
        
        // Update refinement levels
        labelList newCells = modifier.addedCells();
        forAll(newCells, i)
        {
            refinementLevel_.append(refinementLevel_[cellI] + 1);
        }
    }
    catch (...)
    {
        WarningIn("dynamicPolyhedralRefiner::createPolyhedralCell")
            << "Failed to create polyhedral cell " << cellI << ". "
            << "Falling back to directional splitting." << endl;
        
        splitCellAlongFeature(cellI, featureDir);
    }
}

void dynamicPolyhedralRefiner::morphCellToFeature(label cellI)
{
    // Morph cell vertices to better conform to feature geometry
    // This would involve moving vertices to lie on feature surfaces
    
    polyMeshGenModifier modifier(mesh_);
    const pointField& points = mesh_.points();
    const cell& c = mesh_.cells()[cellI];
    
    // Find feature intersection points and move vertices accordingly
    // This is a complex operation that would require detailed implementation
}

vector dynamicPolyhedralRefiner::findDominantFeatureDirection(label cellI) const
{
    if (cellI < dominantFeatureDirections_.size() && 
        mag(dominantFeatureDirections_[cellI]) > SMALL)
    {
        return dominantFeatureDirections_[cellI];
    }
    
    // Fallback: use first available feature direction
    if (!featureDirections_.empty())
    {
        return featureDirections_[0];
    }
    
    return vector(1, 0, 0); // Default direction
}

scalar dynamicPolyhedralRefiner::calculateFeatureImportance(label cellI) const
{
    if (cellI < cellAlignmentScores_.size())
    {
        return cellAlignmentScores_[cellI];
    }
    
    return calculateFeatureAlignmentScore(cellI);
}

bool dynamicPolyhedralRefiner::cellIntersectsFeature(label cellI) const
{
    if (cellI < cellFeatureIntersections_.size())
    {
        return cellFeatureIntersections_[cellI];
    }
    
    // Fallback implementation
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    pointIndexPair closest = octree_.findClosestSurfacePoint(cellCentres[cellI]);
    scalar distance = mag(cellCentres[cellI] - closest.first());
    
    return distance < (mesh_.boundingBox().mag() * 0.05);
}

scalar dynamicPolyhedralRefiner::calculateFeatureAlignmentScore(label cellI) const
{
    if (cellI < cellAlignmentScores_.size())
    {
        return cellAlignmentScores_[cellI];
    }
    
    // Calculate alignment score based on distance to feature
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    pointIndexPair closest = octree_.findClosestSurfacePoint(cellCentres[cellI]);
    scalar distance = mag(cellCentres[cellI] - closest.first());
    
    scalar maxDistance = mesh_.boundingBox().mag() * 0.1;
    return 1.0 - min(distance / maxDistance, 1.0);
}

bool dynamicPolyhedralRefiner::needsRefinement(label cellI) const
{
    if (refinementLevel_[cellI] >= maxRefinementDepth_)
    {
        return false;
    }
    
    bool intersectsFeature = cellIntersectsFeature(cellI);
    scalar alignmentScore = calculateFeatureAlignmentScore(cellI);
    
    return intersectsFeature && (alignmentScore > minFeatureImportance_);
}

void dynamicPolyhedralRefiner::updateRefinementLevels()
{
    // Ensure refinement levels array is the correct size
    if (refinementLevel_.size() != mesh_.cells().size())
    {
        refinementLevel_.setSize(mesh_.cells().size(), 0);
    }
}

void dynamicPolyhedralRefiner::enforceMeshQuality()
{
    // Basic mesh quality enforcement
    polyMeshGenModifier modifier(mesh_);
    
    // Check and fix invalid cells
    modifier.checkAndFixInvalidCells();
    
    // Smooth the mesh if needed
    if (refinedCells_.size() > 0)
    {
        modifier.smoothMesh(1, 0.1); // One iteration with light smoothing
    }
}

} // End namespace Foam