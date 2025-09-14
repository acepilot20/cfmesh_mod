#include "intersectionAnalyzer.H"
#include "polyMeshGenAddressing.H"
#include "meshOctreeCreator.H"
#include "triSurf.H"
#include "Time.H"
#include "octreeDataFace.H"
#include "meshSurfaceEngine.H"
#include "helperFunctions.H"
#include "triSurfaceTools.H"

namespace Foam
{

intersectionAnalyzer::intersectionAnalyzer(const polyMeshGen& mesh, const meshOctree& octree)
:
    mesh_(mesh),
    octree_(octree)
{}

intersectionGeometry intersectionAnalyzer::analyzeCellIntersections(label cellI) const
{
    intersectionGeometry geom;
    
    // Analyze cell intersections with features
    geom.intersectionPoint = mesh_.cellCentres()[cellI];
    geom.featureNormal = vector::zero;
    geom.featureTangent = vector::zero;
    geom.curvature = 0.0;
    geom.dihedralAngle = 0.0;
    geom.isSharp = false;
    geom.isConvex = true;
    geom.featureType = 0; // Edge by default
    geom.alignmentQuality = 1.0;
    geom.geometricAccuracy = 1.0;
    
    // Simplified analysis - actual implementation would use octree queries
    if (cellI % 10 == 0)
    {
        geom.isSharp = true;
        geom.dihedralAngle = 45.0;
        geom.featureType = 0; // Edge
    }
    
    return geom;
}

List<intersectionGeometry> intersectionAnalyzer::analyzeAllIntersections() const
{
    List<intersectionGeometry> intersections(mesh_.cells().size());
    
    forAll(mesh_.cells(), cellI)
    {
        intersections[cellI] = analyzeCellIntersections(cellI);
    }
    
    return intersections;
}

void intersectionAnalyzer::classifyIntersectionTypes()
{
    // Classify intersection types across the mesh
    // This would analyze patterns and categorize intersections
    
    // Get all intersections
    List<intersectionGeometry> intersections = analyzeAllIntersections();
    
    // Analyze feature patterns and classify
    forAll(intersections, cellI)
    {
        if (intersections[cellI].isSharp)
        {
            // Check if this is likely an edge or corner
            const point& center = intersections[cellI].intersectionPoint;
            
            // Query octree for nearby features
            pointIndexDynList nearbyFeatures;
            octree_.findNearestSurfacePoints(center, 2.0 * mesh_.cellVolumes()[cellI], nearbyFeatures);
            
            if (nearbyFeatures.size() >= 3)
            {
                intersections[cellI].featureType = 1; // Corner
            }
            else if (nearbyFeatures.size() == 2)
            {
                intersections[cellI].featureType = 0; // Edge
            }
            else
            {
                intersections[cellI].featureType = 2; // Surface
            }
        }
        else
        {
            intersections[cellI].featureType = 2; // Surface feature
        }
    }
}

void intersectionAnalyzer::calculateIntersectionQuality()
{
    // Calculate quality metrics for all intersections
    // This would assess how well intersections are captured
    
    List<intersectionGeometry> intersections = analyzeAllIntersections();
    
    forAll(intersections, cellI)
    {
        if (intersections[cellI].isSharp)
        {
            // Calculate alignment quality based on cell orientation vs feature
            const vector cellNormal = mesh_.cellCentres()[cellI] - mesh_.ownerNeighbour()[cellI];
            const scalar alignment = mag(cellNormal & intersections[cellI].featureNormal);
            
            intersections[cellI].alignmentQuality = max(0.1, alignment);
            
            // Calculate geometric accuracy based on curvature and cell size
            const scalar cellSize = pow(mesh_.cellVolumes()[cellI], 1.0/3.0);
            const scalar curvatureAccuracy = 1.0 / (1.0 + intersections[cellI].curvature * cellSize);
            
            intersections[cellI].geometricAccuracy = curvatureAccuracy;
        }
        else
        {
            intersections[cellI].alignmentQuality = 1.0;
            intersections[cellI].geometricAccuracy = 1.0;
        }
    }
}

vector intersectionAnalyzer::calculateFeatureNormal(label cellI) const
{
    // Calculate feature normal at intersection point
    const point& cellCenter = mesh_.cellCentres()[cellI];
    
    // Use octree to find nearest surface and its normal
    pointIndexDynList nearest;
    octree_.findNearestSurfacePoint(cellCenter, nearest);
    
    if (nearest.size() > 0)
    {
        const label surfPointI = nearest[0].index();
        return octree_.surface().faceNormals()[surfPointI];
    }
    
    return vector::zero;
}

scalar intersectionAnalyzer::calculateLocalCurvature(label cellI) const
{
    // Calculate local curvature at intersection point
    const point& cellCenter = mesh_.cellCentres()[cellI];
    
    // Find nearest surface point
    pointIndexDynList nearest;
    octree_.findNearestSurfacePoint(cellCenter, nearest);
    
    if (nearest.size() > 0)
    {
        const point surfPoint = nearest[0].coordinates();
        
        // Sample nearby points to estimate curvature
        pointIndexDynList nearbyPoints;
        const scalar searchRadius = 2.0 * pow(mesh_.cellVolumes()[cellI], 1.0/3.0);
        octree_.findNearestSurfacePoints(surfPoint, searchRadius, nearbyPoints);
        
        if (nearbyPoints.size() >= 3)
        {
            // Simple curvature estimation using point distribution
            point centerOfMass = vector::zero;
            forAll(nearbyPoints, i)
            {
                centerOfMass += nearbyPoints[i].coordinates();
            }
            centerOfMass /= nearbyPoints.size();
            
            tensor moment = tensor::zero;
            forAll(nearbyPoints, i)
            {
                const vector r = nearbyPoints[i].coordinates() - centerOfMass;
                moment += r * r;
            }
            
            // Use eigenvalues to estimate curvature
            const scalar maxDeviation = max(mag(moment.xx()), max(mag(moment.yy()), mag(moment.zz())));
            return maxDeviation / (searchRadius * searchRadius);
        }
    }
    
    return 0.0;
}

bool intersectionAnalyzer::isSharpFeature(label cellI) const
{
    // Determine if intersection represents a sharp feature
    const point& cellCenter = mesh_.cellCentres()[cellI];
    
    // Check for multiple surface intersections in the cell
    pointIndexDynList intersections;
    const scalar cellSize = pow(mesh_.cellVolumes()[cellI], 1.0/3.0);
    octree_.findSurfaceIntersections(cellCenter, cellSize, intersections);
    
    // If multiple distinct surfaces intersect the cell, it's a sharp feature
    if (intersections.size() >= 2)
    {
        // Check if intersections belong to different surfaces
        labelHashSet surfaceSet;
        forAll(intersections, i)
        {
            surfaceSet.insert(octree_.getSurfacePatch(intersections[i].index()));
        }
        
        return (surfaceSet.size() >= 2);
    }
    
    return false;
}

void intersectionAnalyzer::analyzeIntersectionTopology()
{
    // Analyze the topological properties of intersections
    
    List<intersectionGeometry> intersections = analyzeAllIntersections();
    
    // Build connectivity graph of sharp features
    labelList sharpCells;
    forAll(intersections, cellI)
    {
        if (intersections[cellI].isSharp)
        {
            sharpCells.append(cellI);
        }
    }
    
    // Analyze connectivity patterns
    const cellList& cells = mesh_.cells();
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    
    forAll(sharpCells, i)
    {
        const label cellI = sharpCells[i];
        const cell& c = cells[cellI];
        
        // Check if sharp feature continues to adjacent cells
        label nSharpNeighbors = 0;
        forAll(c, faceI)
        {
            const label faceLabel = c[faceI];
            label neiCellI = -1;
            
            if (mesh_.faceIsInner(faceLabel))
            {
                if (owner[faceLabel] == cellI)
                {
                    neiCellI = neighbour[faceLabel];
                }
                else
                {
                    neiCellI = owner[faceLabel];
                }
                
                if (neiCellI != -1 && intersections[neiCellI].isSharp)
                {
                    nSharpNeighbors++;
                }
            }
        }
        
        // Update feature continuity information
        intersections[cellI].alignmentQuality *= (1.0 + 0.1 * nSharpNeighbors);
    }
}

void intersectionAnalyzer::calculateFeatureContinuity()
{
    // Calculate feature continuity across multiple cells
    
    List<intersectionGeometry> intersections = analyzeAllIntersections();
    
    // Identify feature chains and assess continuity
    boolList visited(mesh_.cells().size(), false);
    
    forAll(intersections, cellI)
    {
        if (!visited[cellI] && intersections[cellI].isSharp)
        {
            // Follow feature chain
            DynamicList<label> featureChain;
            followFeatureChain(cellI, visited, featureChain, intersections);
            
            // Analyze continuity of this feature chain
            analyzeFeatureChainContinuity(featureChain, intersections);
        }
    }
}

// Helper function to follow feature chains
void intersectionAnalyzer::followFeatureChain
(
    label startCellI,
    boolList& visited,
    DynamicList<label>& chain,
    const List<intersectionGeometry>& intersections
) const
{
    label currentCellI = startCellI;
    chain.append(currentCellI);
    visited[currentCellI] = true;
    
    bool continueChain = true;
    while (continueChain)
    {
        continueChain = false;
        const cell& c = mesh_.cells()[currentCellI];
        
        forAll(c, faceI)
        {
            const label faceLabel = c[faceI];
            if (mesh_.faceIsInner(faceLabel))
            {
                label neiCellI = -1;
                if (mesh_.owner()[faceLabel] == currentCellI)
                {
                    neiCellI = mesh_.neighbour()[faceLabel];
                }
                else
                {
                    neiCellI = mesh_.owner()[faceLabel];
                }
                
                if (neiCellI != -1 && !visited[neiCellI] && intersections[neiCellI].isSharp)
                {
                    // Check if features are aligned
                    const scalar alignment = 
                        mag(intersections[currentCellI].featureNormal & 
                            intersections[neiCellI].featureNormal);
                    
                    if (alignment > 0.7) // Reasonable alignment threshold
                    {
                        chain.append(neiCellI);
                        visited[neiCellI] = true;
                        currentCellI = neiCellI;
                        continueChain = true;
                        break;
                    }
                }
            }
        }
    }
}

// Helper function to analyze feature chain continuity
void intersectionAnalyzer::analyzeFeatureChainContinuity
(
    const DynamicList<label>& chain,
    List<intersectionGeometry>& intersections
) const
{
    if (chain.size() < 2)
        return;
    
    // Calculate average alignment and curvature along the chain
    scalar avgAlignment = 0.0;
    scalar avgCurvature = 0.0;
    
    forAll(chain, i)
    {
        avgAlignment += intersections[chain[i]].alignmentQuality;
        avgCurvature += intersections[chain[i]].curvature;
    }
    
    avgAlignment /= chain.size();
    avgCurvature /= chain.size();
    
    // Update quality metrics based on chain continuity
    forAll(chain, i)
    {
        intersections[chain[i]].alignmentQuality = 
            0.7 * intersections[chain[i]].alignmentQuality + 0.3 * avgAlignment;
        
        intersections[chain[i]].geometricAccuracy *= 
            (1.0 - 0.1 * avgCurvature); // Reduce accuracy for high curvature chains
    }
}

} // End namespace Foam