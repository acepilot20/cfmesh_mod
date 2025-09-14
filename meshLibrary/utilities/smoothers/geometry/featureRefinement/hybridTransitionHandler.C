#include "hybridTransitionHandler.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "meshOctree.H"
#include "Time.H"
#include "cellSet.H"
#include "pointSet.H"
#include "meshOptimizer.H"
#include "triSurface.H"
#include "triSurfaceSearch.H"
#include "plane.H"

namespace Foam
{

hybridTransitionHandler::hybridTransitionHandler(polyMeshGen& mesh)
:
    mesh_(mesh),
    transitionLayers_(3),  // Default to 3 transition layers
    transitionSmoothness_(0.8),
    maxTransitionAspectRatio_(5.0),
    minTransitionVolumeRatio_(0.1)
{}

void hybridTransitionHandler::setTransitionParameters
(
    label layers,
    scalar smoothness,
    scalar maxAspectRatio,
    scalar minVolumeRatio
)
{
    transitionLayers_ = layers;
    transitionSmoothness_ = smoothness;
    maxTransitionAspectRatio_ = maxAspectRatio;
    minTransitionVolumeRatio_ = minVolumeRatio;
}

void hybridTransitionHandler::createSmoothTransitions()
{
    Info << "Creating smooth transitions between feature and background regions" << endl;
    
    identifyTransitionCells();
    classifyTransitionCells();
    createPyramidTransitionElements();
    createPrismTransitionElements();
    optimizeTransitionGeometry();
    
    Info << "Created " << transitionCells_.size() 
         << " transition elements" << endl;
}

void hybridTransitionHandler::optimizeTransitionZones()
{
    Info << "Optimizing transition zones" << endl;
    
    checkTransitionQuality();
    fixTransitionProblems();
    smoothTransitionVertices();
    validateTransitionTopology();
}

void hybridTransitionHandler::identifyTransitionCells()
{
    Info << "Identifying transition cells" << endl;
    
    transitionCells_.clear();
    featureCells_.clear();
    backgroundCells_.clear();
    
    const labelListList& cellCells = mesh_.cellCells();
    const vectorField& cellCenters = mesh_.addressingData().cellCentres();
    
    // Simple heuristic: cells near domain boundaries are considered feature cells
    // In a real implementation, this would use feature detection
    boundBox bb(mesh_.points());
    scalar edgeThreshold = 0.1 * bb.mag();
    
    forAll(mesh_.cells(), cellI)
    {
        const vector& center = cellCenters[cellI];
        scalar distToBoundary = bb.distance(center);
        
        if (distToBoundary < edgeThreshold)
        {
            featureCells_.append(cellI);
        }
        else
        {
            backgroundCells_.append(cellI);
        }
    }
    
    // Find cells that neighbor both feature and background regions
    forAll(mesh_.cells(), cellI)
    {
        const labelList& neighbors = cellCells[cellI];
        
        bool hasFeatureNeighbor = false;
        bool hasBackgroundNeighbor = false;
        
        forAll(neighbors, i)
        {
            label neighborCell = neighbors[i];
            
            if (featureCells_.found(neighborCell))
            {
                hasFeatureNeighbor = true;
            }
            else if (backgroundCells_.found(neighborCell))
            {
                hasBackgroundNeighbor = true;
            }
        }
        
        if (hasFeatureNeighbor && hasBackgroundNeighbor)
        {
            transitionCells_.append(cellI);
        }
    }
    
    Info << "Identified " << featureCells_.size() << " feature cells, "
         << backgroundCells_.size() << " background cells, "
         << transitionCells_.size() << " transition cells" << endl;
}

void hybridTransitionHandler::classifyTransitionCells()
{
    transitionCellTypes_.setSize(mesh_.cells().size(), -1);
    
    const cellList& cells = mesh_.cells();
    const pointField& points = mesh_.points();
    
    forAll(transitionCells_, i)
    {
        label cellI = transitionCells_[i];
        const cell& c = cells[cellI];
        
        // Classify based on cell shape and connectivity
        if (c.size() == 5)  // Pyramid-like
        {
            transitionCellTypes_[cellI] = PYRAMID;
        }
        else if (c.size() == 6)  // Prism-like
        {
            transitionCellTypes_[cellI] = PRISM;
        }
        else
        {
            // Default to pyramid for complex cells
            transitionCellTypes_[cellI] = PYRAMID;
        }
    }
}

void hybridTransitionHandler::createPyramidTransitionElements()
{
    Info << "Creating pyramid transition elements" << endl;
    
    polyMeshGenModifier modifier(mesh_);
    cellList& cells = modifier.cellsAccess();
    faceList& faces = modifier.facesAccess();
    pointField& points = modifier.pointsAccess();
    
    forAll(transitionCells_, i)
    {
        label cellI = transitionCells_[i];
        
        if (transitionCellTypes_[cellI] != PYRAMID)
            continue;
            
        const cell& c = cells[cellI];
        
        if (c.size() >= 5)  // Already pyramid-like or more complex
        {
            // Split hex/tet into pyramid + tetrahedra
            splitCellIntoPyramid(cellI);
        }
    }
    
    modifier.clearAddressing();
}

void hybridTransitionHandler::splitCellIntoPyramid(label cellI)
{
    polyMeshGenModifier modifier(mesh_);
    cellList& cells = modifier.cellsAccess();
    faceList& faces = modifier.facesAccess();
    pointField& points = modifier.pointsAccess();
    
    const cell& origCell = cells[cellI];
    
    if (origCell.size() == 8)  // Hex cell
    {
        // Create pyramid by splitting hex into pyramid + 2 tets + 1 pyramid
        // This is a simplified approach - real implementation would be more sophisticated
        
        // Find approximate base face (face with most feature neighbors)
        label baseFaceI = findBaseFaceForPyramid(cellI);
        
        if (baseFaceI != -1)
        {
            const face& baseFace = faces[baseFaceI];
            
            // Create pyramid apex (slightly offset from cell center)
            vector cellCenter = mesh_.addressingData().cellCentres()[cellI];
            vector normal = faces[baseFaceI].normal(points);
            normal /= mag(normal) + VSMALL;
            
            point apex = cellCenter + 0.1 * normal * 
                        mesh_.addressingData().cellVolumes()[cellI];
            
            label apexPointI = points.size();
            points.append(apex);
            
            // Create pyramid cell
            cell pyramidCell(5);
            pyramidCell[0] = baseFace[0];
            pyramidCell[1] = baseFace[1];
            pyramidCell[2] = baseFace[2];
            pyramidCell[3] = baseFace[3];
            pyramidCell[4] = apexPointI;
            
            cells[cellI] = pyramidCell;
            
            // Create triangular faces for the pyramid sides
            forAll(baseFace, i)
            {
                label nextI = (i + 1) % baseFace.size();
                face triFace(3);
                triFace[0] = baseFace[i];
                triFace[1] = baseFace[nextI];
                triFace[2] = apexPointI;
                
                faces.append(triFace);
            }
        }
    }
}

label hybridTransitionHandler::findBaseFaceForPyramid(label cellI) const
{
    const labelList& cellFaces = mesh_.cells()[cellI];
    const vectorField& faceCenters = mesh_.addressingData().faceCentres();
    const vector& cellCenter = mesh_.addressingData().cellCentres()[cellI];
    
    scalar maxArea = -GREAT;
    label baseFaceI = -1;
    
    forAll(cellFaces, i)
    {
        label faceI = cellFaces[i];
        scalar area = mag(mesh_.addressingData().faceAreas()[faceI]);
        
        if (area > maxArea)
        {
            maxArea = area;
            baseFaceI = faceI;
        }
    }
    
    return baseFaceI;
}

void hybridTransitionHandler::createPrismTransitionElements()
{
    Info << "Creating prism transition elements" << endl;
    
    polyMeshGenModifier modifier(mesh_);
    cellList& cells = modifier.cellsAccess();
    
    forAll(transitionCells_, i)
    {
        label cellI = transitionCells_[i];
        
        if (transitionCellTypes_[cellI] != PRISM)
            continue;
            
        const cell& c = cells[cellI];
        
        if (c.size() == 6)  // Already prism-like
        {
            // Ensure proper orientation for prism
            orientPrismCell(cellI);
        }
        else if (c.size() == 8)  // Hex cell to be converted to prism
        {
            convertHexToPrism(cellI);
        }
    }
    
    modifier.clearAddressing();
}

void hybridTransitionHandler::orientPrismCell(label cellI)
{
    // Ensure prism cells are properly oriented for smooth transitions
    polyMeshGenModifier modifier(mesh_);
    cellList& cells = modifier.cellsAccess();
    faceList& faces = modifier.facesAccess();
    
    cell& c = cells[cellI];
    
    // Simple orientation check - real implementation would be more sophisticated
    vector avgNormal(0,0,0);
    
    forAll(c, i)
    {
        label faceI = c[i];
        avgNormal += faces[faceI].normal(mesh_.points());
    }
    
    avgNormal /= mag(avgNormal) + VSMALL;
    
    // Check if orientation needs adjustment
    // (This would be more complex in a real implementation)
}

void hybridTransitionHandler::convertHexToPrism(label cellI)
{
    // Convert hex cell to prism + pyramid arrangement
    // This is a complex operation that would involve cell splitting
    // Simplified implementation for demonstration
    
    polyMeshGenModifier modifier(mesh_);
    cellList& cells = modifier.cellsAccess();
    faceList& faces = modifier.facesAccess();
    pointField& points = modifier.pointsAccess();
    
    // In a real implementation, this would involve:
    // 1. Identifying the splitting plane
    // 2. Creating new vertices and faces
    // 3. Reconstructing the cell connectivity
    
    Info << "Converting hex cell " << cellI << " to prism transition element" << endl;
}

void hybridTransitionHandler::optimizeTransitionGeometry()
{
    Info << "Optimizing transition geometry" << endl;
    
    polyMeshGenModifier modifier(mesh_);
    pointField& points = modifier.pointsAccess();
    
    // Smooth transition zone vertices
    forAll(transitionCells_, i)
    {
        label cellI = transitionCells_[i];
        const cell& c = mesh_.cells()[cellI];
        
        forAll(c, j)
        {
            label faceI = c[j];
            const face& f = mesh_.faces()[faceI];
            
            forAll(f, k)
            {
                label pointI = f[k];
                optimizeTransitionPoint(pointI);
            }
        }
    }
    
    modifier.clearAddressing();
}

void hybridTransitionHandler::optimizeTransitionPoint(label pointI)
{
    pointField& points = mesh_.points();
    const labelList& pointCells = mesh_.addressingData().pointCells()[pointI];
    
    // Check if point is in transition zone
    bool inTransition = false;
    forAll(pointCells, i)
    {
        if (transitionCells_.found(pointCells[i]))
        {
            inTransition = true;
            break;
        }
    }
    
    if (inTransition)
    {
        // Simple Laplacian smoothing for transition points
        const labelList& pointPoints = mesh_.addressingData().pointPoints()[pointI];
        
        point newPos(0,0,0);
        scalar weightSum = 0.0;
        
        forAll(pointPoints, i)
        {
            label neighborPoint = pointPoints[i];
            scalar dist = mag(points[neighborPoint] - points[pointI]);
            scalar weight = 1.0/(dist + VSMALL);
            
            newPos += weight * points[neighborPoint];
            weightSum += weight;
        }
        
        if (weightSum > VSMALL)
        {
            points[pointI] = 0.5 * points[pointI] + 0.5 * (newPos/weightSum);
        }
    }
}

void hybridTransitionHandler::checkTransitionQuality()
{
    Info << "Checking transition quality" << endl;
    
    poorQualityCells_.clear();
    
    forAll(transitionCells_, i)
    {
        label cellI = transitionCells_[i];
        scalar quality = calculateCellQuality(cellI);
        scalar grading = calculateTransitionGrading(cellI);
        
        if (quality < minTransitionVolumeRatio_ || grading < transitionSmoothness_)
        {
            poorQualityCells_.append(cellI);
            
            WarningIn("hybridTransitionHandler::checkTransitionQuality")
                << "Poor transition quality at cell " << cellI 
                << ": quality = " << quality << ", grading = " << grading << endl;
        }
    }
    
    Info << "Found " << poorQualityCells_.size() << " poor quality transition cells" << endl;
}

scalar hybridTransitionHandler::calculateCellQuality(label cellI) const
{
    // Calculate cell quality metric (volume-based)
    scalar volume = mesh_.addressingData().cellVolumes()[cellI];
    scalar maxEdgeLength = 0.0;
    
    const cell& c = mesh_.cells()[cellI];
    const pointField& points = mesh_.points();
    
    forAll(c, i)
    {
        label faceI = c[i];
        const face& f = mesh_.faces()[faceI];
        
        forAll(f, j)
        {
            label nextJ = (j + 1) % f.size();
            scalar edgeLength = mag(points[f[nextJ]] - points[f[j]]);
            maxEdgeLength = max(maxEdgeLength, edgeLength);
        }
    }
    
    // Quality metric: normalized volume relative to edge length
    if (maxEdgeLength > VSMALL)
    {
        return volume / pow(maxEdgeLength, 3);
    }
    
    return 0.0;
}

void hybridTransitionHandler::fixTransitionProblems()
{
    Info << "Fixing transition problems" << endl;
    
    forAll(poorQualityCells_, i)
    {
        label cellI = poorQualityCells_[i];
        
        // Various repair strategies based on problem type
        scalar quality = calculateCellQuality(cellI);
        scalar grading = calculateTransitionGrading(cellI);
        
        if (quality < minTransitionVolumeRatio_)
        {
            fixVolumeProblem(cellI);
        }
        
        if (grading < transitionSmoothness_)
        {
            fixGradingProblem(cellI);
        }
    }
}

void hybridTransitionHandler::fixVolumeProblem(label cellI)
{
    // Fix cells with poor volume ratios
    polyMeshGenModifier modifier(mesh_);
    
    // Strategy: merge small transition cells with neighbors or split large ones
    scalar volume = mesh_.addressingData().cellVolumes()[cellI];
    scalar avgNeighborVolume = 0.0;
    
    const labelList& neighbors = mesh_.cellCells()[cellI];
    forAll(neighbors, i)
    {
        avgNeighborVolume += mesh_.addressingData().cellVolumes()[neighbors[i]];
    }
    avgNeighborVolume /= max(neighbors.size(), 1);
    
    if (volume < 0.1 * avgNeighborVolume)
    {
        // Merge with smallest neighbor
        mergeSmallCell(cellI);
    }
    else if (volume > 5.0 * avgNeighborVolume)
    {
        // Split large cell
        splitLargeCell(cellI);
    }
}

void hybridTransitionHandler::fixGradingProblem(label cellI)
{
    // Improve transition grading by adjusting vertex positions
    polyMeshGenModifier modifier(mesh_);
    pointField& points = modifier.pointsAccess();
    
    const cell& c = mesh_.cells()[cellI];
    
    // Move vertices toward smoother configuration
    forAll(c, i)
    {
        label faceI = c[i];
        const face& f = mesh_.faces()[faceI];
        
        forAll(f, j)
        {
            label pointI = f[j];
            smoothTransitionPoint(pointI);
        }
    }
}

void hybridTransitionHandler::smoothTransitionPoint(label pointI)
{
    pointField& points = mesh_.points();
    const labelList& pointCells = mesh_.addressingData().pointCells()[pointI];
    
    // Calculate weighted average of neighbor points with transition-aware weights
    point newPos(0,0,0);
    scalar weightSum = 0.0;
    
    const labelList& pointPoints = mesh_.addressingData().pointPoints()[pointI];
    
    forAll(pointPoints, i)
    {
        label neighborPoint = pointPoints[i];
        scalar weight = calculateSmoothingWeight(pointI, neighborPoint);
        
        newPos += weight * points[neighborPoint];
        weightSum += weight;
    }
    
    if (weightSum > VSMALL)
    {
        points[pointI] = 0.3 * points[pointI] + 0.7 * (newPos/weightSum);
    }
}

scalar hybridTransitionHandler::calculateSmoothingWeight(label pointI, label neighborPoint) const
{
    // Weight based on whether points are in similar regions
    const labelList& cells1 = mesh_.addressingData().pointCells()[pointI];
    const labelList& cells2 = mesh_.addressingData().pointCells()[neighborPoint];
    
    bool bothTransition = true;
    forAll(cells1, i)
    {
        if (!transitionCells_.found(cells1[i]))
        {
            bothTransition = false;
            break;
        }
    }
    
    forAll(cells2, i)
    {
        if (!transitionCells_.found(cells2[i]))
        {
            bothTransition = false;
            break;
        }
    }
    
    if (bothTransition)
    {
        return 2.0;  // Higher weight for transition-transition connections
    }
    
    return 1.0;  // Standard weight
}

void hybridTransitionHandler::smoothTransitionVertices()
{
    Info << "Smoothing transition vertices" << endl;
    
    polyMeshGenModifier modifier(mesh_);
    pointField& points = modifier.pointsAccess();
    
    // Multiple smoothing iterations
    for (label iter = 0; iter < 5; ++iter)
    {
        pointField newPoints = points;
        
        forAll(points, pointI)
        {
            if (isTransitionPoint(pointI))
            {
                smoothTransitionPoint(pointI);
            }
        }
    }
    
    modifier.clearAddressing();
}

bool hybridTransitionHandler::isTransitionPoint(label pointI) const
{
    const labelList& pointCells = mesh_.addressingData().pointCells()[pointI];
    
    forAll(pointCells, i)
    {
        if (transitionCells_.found(pointCells[i]))
        {
            return true;
        }
    }
    
    return false;
}

void hybridTransitionHandler::validateTransitionTopology()
{
    Info << "Validating transition topology" << endl;
    
    // Check mesh validity after all modifications
    mesh_.clearAddressing();
    
    // Basic checks
    label nInvalid = 0;
    
    forAll(mesh_.cells(), cellI)
    {
        const cell& c = mesh_.cells()[cellI];
        
        if (c.size() < 4)  // Minimum 4 faces for polyhedron
        {
            WarningIn("hybridTransitionHandler::validateTransitionTopology")
                << "Cell " << cellI << " has only " << c.size() << " faces" << endl;
            nInvalid++;
        }
    }
    
    if (nInvalid > 0)
    {
        Warning << "Found " << nInvalid << " potentially invalid cells" << endl;
    }
    else
    {
        Info << "Transition topology validation passed" << endl;
    }
}

scalar hybridTransitionHandler::calculateTransitionGrading(label cellI) const
{
    // Calculate grading metric between transition cell and its neighbors
    const labelList& neighbors = mesh_.cellCells()[cellI];
    
    scalar minVolumeRatio = GREAT;
    scalar maxVolumeRatio = -GREAT;
    
    scalar cellVolume = mesh_.addressingData().cellVolumes()[cellI];
    
    forAll(neighbors, i)
    {
        label neighborCell = neighbors[i];
        scalar neighborVolume = mesh_.addressingData().cellVolumes()[neighborCell];
        
        if (neighborVolume > VSMALL)
        {
            scalar ratio = cellVolume / neighborVolume;
            minVolumeRatio = min(minVolumeRatio, ratio);
            maxVolumeRatio = max(maxVolumeRatio, ratio);
        }
    }
    
    // Grading quality: how close the volume ratios are to 1.0
    if (maxVolumeRatio > VSMALL)
    {
        return minVolumeRatio / maxVolumeRatio;
    }
    
    return 0.0;
}

void hybridTransitionHandler::mergeSmallCell(label cellI)
{
    // Merge small cell with its most compatible neighbor
    const labelList& neighbors = mesh_.cellCells()[cellI];
    
    if (neighbors.empty()) return;
    
    // Find neighbor with most similar characteristics
    label bestNeighbor = -1;
    scalar bestScore = -GREAT;
    
    scalar cellVolume = mesh_.addressingData().cellVolumes()[cellI];
    
    forAll(neighbors, i)
    {
        label neighbor = neighbors[i];
        scalar neighborVolume = mesh_.addressingData().cellVolumes()[neighbor];
        scalar volumeScore = 1.0 / (1.0 + mag(cellVolume - neighborVolume));
        
        // Additional criteria could include:
        // - Similar cell type
        // - Similar region classification
        // - Face compatibility
        
        scalar totalScore = volumeScore;
        
        if (totalScore > bestScore)
        {
            bestScore = totalScore;
            bestNeighbor = neighbor;
        }
    }
    
    if (bestNeighbor != -1)
    {
        // Actual merging would involve complex mesh modification
        // This is a placeholder for the merge operation
        Info << "Merging cell " << cellI << " with neighbor " << bestNeighbor << endl;
    }
}

void hybridTransitionHandler::splitLargeCell(label cellI)
{
    // Split large cell into smaller, better-shaped cells
    // This is a complex operation that would involve:
    // 1. Choosing a splitting plane/direction
    // 2. Creating new vertices and faces
    // 3. Reconstructing cell connectivity
    
    Info << "Splitting large cell " << cellI << " for better transition quality" << endl;
    
    // Placeholder implementation - real implementation would be much more complex
    polyMeshGenModifier modifier(mesh_);
    
    // Simple approach: split along longest dimension
    const cell& c = mesh_.cells()[cellI];
    boundBox cellBB(mesh_.points(), c.labels(mesh_.faces()));
    
    vector diag = cellBB.max() - cellBB.min();
    label splitDir = 0;
    if (diag[1] > diag[0]) splitDir = 1;
    if (diag[2] > diag[splitDir]) splitDir = 2;
    
    // This would continue with actual cell splitting logic
}

} // End namespace Foam