#include "featureAwareOptimizer.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "meshOctree.H"
#include "Time.H"
#include "meshSurfaceEngine.H"
#include "meshSurfaceEngineModifier.H"
#include "helperFunctions.H"
#include "polyMeshGenChecks.H"
#include "refinementHistory.H"

namespace Foam
{

featureAwareOptimizer::featureAwareOptimizer(polyMeshGen& mesh)
:
    meshOptimizer(mesh),
    maxFeatureDeviation_(15.0),
    featureSmoothingFactor_(0.6),
    featurePreservationWeight_(0.8),
    boundaryLayerPreservation_(true)
{
    // Initialize feature constraints
    featureEdgeConstraints_.setSize(mesh_.points().size(), false);
    featurePointConstraints_.setSize(mesh_.points().size(), vector::zero);
}

void featureAwareOptimizer::constrainFeatures(const edgeLongList& featureEdges)
{
    featureEdges_ = featureEdges;
    setupFeatureConstraints();
}

void featureAwareOptimizer::constrainFeatureCells(const labelList& featureCells)
{
    featureCells_ = featureCells;
    setupFeatureConstraints();
}

void featureAwareOptimizer::optimizeWithFeatureConstraints()
{
    // Perform optimization with feature constraints
    setupFeatureConstraints();
    
    // Multiple optimization passes with feature preservation
    for (int pass = 0; pass < 3; ++pass)
    {
        optimizeMeshFV();
        enforceFeatureAlignment();
        smoothFeatureTransitions();
    }
    
    verifyFeatureConstraints();
}

void featureAwareOptimizer::optimizeFeatureBoundaryLayer()
{
    // Specialized optimization for boundary layers with features
    setupFeatureConstraints();
    
    // Optimize boundary layer with feature preservation
    optimizeBoundaryLayer(true);
    
    // Additional smoothing for feature transitions
    for (int i = 0; i < 2; ++i)
    {
        smoothFeatureBoundaryLayer();
        enforceFeatureAlignment();
    }
    
    verifyFeatureConstraints();
}

void featureAwareOptimizer::applyVertexMotionConstraints()
{
    // Apply constraints to vertex motion to preserve features
    if (!featureEdges_.empty() || !featureCells_.empty())
    {
        calculateFeatureAwareVertexMovement();
        enforceFeatureAlignment();
        preserveFeatureGeometry();
    }
    else
    {
        // Fall back to base class implementation
        meshOptimizer::applyVertexMotionConstraints();
    }
}

void featureAwareOptimizer::calculateFeatureAwareVertexMovement()
{
    const pointField& points = mesh_.points();
    const vectorField& pointNormals = mesh_.addressingData().pointNormals();
    pointField newPoints = points;
    
    // Calculate feature-aware movement
    forAll(points, pointI)
    {
        if (featureEdgeConstraints_[pointI])
        {
            // This point is on a feature edge - constrained movement
            vector constrainedMovement = calculateConstrainedMovement(pointI);
            newPoints[pointI] = points[pointI] + constrainedMovement;
        }
        else
        {
            // Regular optimization with feature influence
            vector movement = calculateStandardMovement(pointI);
            
            // Apply feature influence if near features
            scalar featureInfluence = calculateFeatureInfluence(pointI);
            if (featureInfluence > 0.0)
            {
                vector featureConstrainedMovement = 
                    (1.0 - featureInfluence) * movement +
                    featureInfluence * calculateFeatureConstrainedMovement(pointI);
                
                newPoints[pointI] = points[pointI] + featureConstrainedMovement;
            }
            else
            {
                newPoints[pointI] = points[pointI] + movement;
            }
        }
    }
    
    // Update points
    polyMeshGenModifier modifier(mesh_);
    modifier.setPoints(newPoints);
}

void featureAwareOptimizer::enforceFeatureAlignment()
{
    if (featureEdges_.empty()) return;
    
    const pointField& points = mesh_.points();
    pointField newPoints = points;
    
    // Enforce feature edge alignment
    forAll(featureEdges_, i)
    {
        const edge& e = featureEdges_[i];
        point& p0 = newPoints[e.start()];
        point& p1 = newPoints[e.end()];
        
        // Calculate ideal feature direction
        vector featureDir = p1 - p0;
        scalar edgeLength = mag(featureDir);
        
        if (edgeLength > SMALL)
        {
            featureDir /= edgeLength;
            
            // Project vertices onto feature line to maintain alignment
            point midPoint = 0.5 * (p0 + p1);
            p0 = midPoint - 0.5 * edgeLength * featureDir;
            p1 = midPoint + 0.5 * edgeLength * featureDir;
        }
    }
    
    // Update points
    polyMeshGenModifier modifier(mesh_);
    modifier.setPoints(newPoints);
}

void featureAwareOptimizer::preserveFeatureGeometry()
{
    if (featureEdges_.empty()) return;
    
    const pointField& points = mesh_.points();
    const vectorField& pointNormals = mesh_.addressingData().pointNormals();
    
    // Preserve sharp features by preventing excessive smoothing
    forAll(featureEdges_, i)
    {
        const edge& e = featureEdges_[i];
        
        // Calculate feature edge direction
        vector edgeDir = points[e.end()] - points[e.start()];
        scalar edgeLength = mag(edgeDir);
        
        if (edgeLength > SMALL)
        {
            edgeDir /= edgeLength;
            
            // For feature edges, maintain sharpness by limiting normal smoothing
            limitFeatureSmoothing(e.start(), edgeDir);
            limitFeatureSmoothing(e.end(), edgeDir);
        }
    }
}

void featureAwareOptimizer::smoothFeatureTransitions()
{
    // Smooth transitions between feature and non-feature regions
    const pointField& points = mesh_.points();
    pointField newPoints = points;
    
    // Identify transition zones
    labelList transitionPoints = findTransitionPoints();
    
    forAll(transitionPoints, i)
    {
        label pointI = transitionPoints[i];
        
        // Apply special smoothing for transition points
        vector smoothedPosition = smoothTransitionPoint(pointI);
        newPoints[pointI] = smoothedPosition;
    }
    
    // Update points
    polyMeshGenModifier modifier(mesh_);
    modifier.setPoints(newPoints);
}

void featureAwareOptimizer::smoothFeatureBoundaryLayer()
{
    // Special smoothing for boundary layer near features
    const pointField& points = mesh_.points();
    pointField newPoints = points;
    
    // Find boundary layer points near features
    labelList boundaryFeaturePoints = findBoundaryFeaturePoints();
    
    forAll(boundaryFeaturePoints, i)
    {
        label pointI = boundaryFeaturePoints[i];
        
        // Apply boundary layer-aware smoothing
        vector smoothedPosition = smoothBoundaryFeaturePoint(pointI);
        newPoints[pointI] = smoothedPosition;
    }
    
    // Update points
    polyMeshGenModifier modifier(mesh_);
    modifier.setPoints(newPoints);
}

void featureAwareOptimizer::setupFeatureConstraints()
{
    const pointField& points = mesh_.points();
    
    // Reset constraints
    featureEdgeConstraints_.setSize(points.size(), false);
    featurePointConstraints_.setSize(points.size(), vector::zero);
    
    // Set up edge-based constraints
    if (!featureEdges_.empty())
    {
        forAll(featureEdges_, i)
        {
            const edge& e = featureEdges_[i];
            featureEdgeConstraints_[e.start()] = true;
            featureEdgeConstraints_[e.end()] = true;
            
            // Store feature direction constraints
            vector featureDir = points[e.end()] - points[e.start()];
            if (mag(featureDir) > SMALL)
            {
                featureDir.normalise();
                featurePointConstraints_[e.start()] = featureDir;
                featurePointConstraints_[e.end()] = featureDir;
            }
        }
    }
    
    // Set up cell-based constraints
    if (!featureCells_.empty())
    {
        const cellList& cells = mesh_.cells();
        const labelListList& pointCells = mesh_.addressingData().pointCells();
        
        forAll(featureCells_, i)
        {
            label cellI = featureCells_[i];
            const cell& c = cells[cellI];
            
            // Mark points of feature cells
            forAll(c, pointI)
            {
                label pointId = c[pointI];
                featureEdgeConstraints_[pointId] = true;
            }
        }
    }
}

void featureAwareOptimizer::updateFeatureConstraints()
{
    // Update constraints during optimization iterations
    // This could involve dynamic constraint adjustment based on current mesh quality
}

void featureAwareOptimizer::verifyFeatureConstraints()
{
    scalar maxDeviation = 0.0;
    int violatedConstraints = 0;
    
    // Check feature edge alignment
    forAll(featureEdges_, i)
    {
        const edge& e = featureEdges_[i];
        const pointField& points = mesh_.points();
        
        vector currentDir = points[e.end()] - points[e.start()];
        scalar currentLength = mag(currentDir);
        
        if (currentLength > SMALL)
        {
            currentDir /= currentLength;
            
            // Compare with original feature direction if available
            vector originalDir = featurePointConstraints_[e.start()];
            if (mag(originalDir) > SMALL)
            {
                scalar deviation = acos(min(max(currentDir & originalDir, -1.0), 1.0)) * 180.0 / M_PI;
                maxDeviation = max(maxDeviation, deviation);
                
                if (deviation > maxFeatureDeviation_)
                {
                    violatedConstraints++;
                }
            }
        }
    }
    
    if (violatedConstraints > 0)
    {
        WarningIn("featureAwareOptimizer::verifyFeatureConstraints")
            << violatedConstraints << " feature constraints violated. "
            << "Max deviation: " << maxDeviation << " degrees (limit: " 
            << maxFeatureDeviation_ << ")" << endl;
    }
}

vector featureAwareOptimizer::calculateConstrainedMovement(label pointI) const
{
    const pointField& points = mesh_.points();
    const vectorField& pointNormals = mesh_.addressingData().pointNormals();
    
    vector movement = calculateStandardMovement(pointI);
    
    // Apply feature constraint
    if (mag(featurePointConstraints_[pointI]) > SMALL)
    {
        // Only allow movement along feature direction
        vector featureDir = featurePointConstraints_[pointI];
        movement = (movement & featureDir) * featureDir;
    }
    
    return movement * featureSmoothingFactor_;
}

vector featureAwareOptimizer::calculateFeatureConstrainedMovement(label pointI) const
{
    // Movement that respects feature constraints
    vector movement = calculateStandardMovement(pointI);
    
    // Reduce movement magnitude near features
    scalar influence = calculateFeatureInfluence(pointI);
    return movement * (1.0 - influence * featurePreservationWeight_);
}

scalar featureAwareOptimizer::calculateFeatureInfluence(label pointI) const
{
    const pointField& points = mesh_.points();
    
    // Calculate how much this point is influenced by features
    scalar influence = 0.0;
    
    if (featureEdgeConstraints_[pointI])
    {
        influence = 1.0; // Directly on feature
    }
    else
    {
        // Check proximity to features
        scalar minDistance = GREAT;
        forAll(featureEdges_, i)
        {
            const edge& e = featureEdges_[i];
            scalar distance = distanceToEdge(points[pointI], points[e.start()], points[e.end()]);
            minDistance = min(minDistance, distance);
        }
        
        // Influence decays with distance
        scalar avgEdgeLength = calculateAverageFeatureEdgeLength();
        influence = exp(-minDistance / (0.5 * avgEdgeLength));
    }
    
    return min(max(influence, 0.0), 1.0);
}

void featureAwareOptimizer::limitFeatureSmoothing(label pointI, const vector& featureDir)
{
    const pointField& points = mesh_.points();
    const vectorField& pointNormals = mesh_.addressingData().pointNormals();
    
    // For feature points, limit smoothing that would blur the feature
    // This would involve modifying the smoothing kernel for feature points
}

labelList featureAwareOptimizer::findTransitionPoints() const
{
    // Find points that are near feature boundaries (transition zones)
    const pointField& points = mesh_.points();
    DynamicList<label> transitionPoints;
    
    forAll(points, pointI)
    {
        scalar influence = calculateFeatureInfluence(pointI);
        if (influence > 0.2 && influence < 0.8)
        {
            transitionPoints.append(pointI);
        }
    }
    
    return transitionPoints;
}

labelList featureAwareOptimizer::findBoundaryFeaturePoints() const
{
    // Find boundary points that are also feature points
    const pointField& points = mesh_.points();
    const boolList& boundaryPoints = mesh_.addressingData().boundaryPoints();
    
    DynamicList<label> boundaryFeaturePoints;
    
    forAll(points, pointI)
    {
        if (boundaryPoints[pointI] && featureEdgeConstraints_[pointI])
        {
            boundaryFeaturePoints.append(pointI);
        }
    }
    
    return boundaryFeaturePoints;
}

vector featureAwareOptimizer::smoothTransitionPoint(label pointI) const
{
    const pointField& points = mesh_.points();
    const labelListList& pointPoints = mesh_.addressingData().pointPoints();
    
    // Special smoothing for transition points - blend feature and non-feature smoothing
    vector featureSmoothed = smoothFeaturePoint(pointI);
    vector regularSmoothed = smoothRegularPoint(pointI);
    
    scalar influence = calculateFeatureInfluence(pointI);
    return influence * featureSmoothed + (1.0 - influence) * regularSmoothed;
}

vector featureAwareOptimizer::smoothBoundaryFeaturePoint(label pointI) const
{
    // Special smoothing for boundary feature points
    // This considers both boundary layer constraints and feature preservation
    const pointField& points = mesh_.points();
    
    // Would implement boundary layer aware smoothing here
    return smoothFeaturePoint(pointI); // Simplified
}

scalar featureAwareOptimizer::calculateAverageFeatureEdgeLength() const
{
    const pointField& points = mesh_.points();
    scalar totalLength = 0.0;
    
    forAll(featureEdges_, i)
    {
        const edge& e = featureEdges_[i];
        totalLength += mag(points[e.end()] - points[e.start()]);
    }
    
    return featureEdges_.empty() ? 1.0 : totalLength / featureEdges_.size();
}

scalar featureAwareOptimizer::distanceToEdge
(
    const point& p,
    const point& edgeStart,
    const point& edgeEnd
) const
{
    vector edgeVec = edgeEnd - edgeStart;
    scalar edgeLength = mag(edgeVec);
    
    if (edgeLength < SMALL)
    {
        return mag(p - edgeStart);
    }
    
    vector edgeDir = edgeVec / edgeLength;
    vector toPoint = p - edgeStart;
    
    scalar t = toPoint & edgeDir;
    t = max(0.0, min(edgeLength, t));
    
    point closestPoint = edgeStart + t * edgeDir;
    return mag(p - closestPoint);
}

} // End namespace Foam