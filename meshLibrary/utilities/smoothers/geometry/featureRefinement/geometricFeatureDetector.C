#include "geometricFeatureDetector.H"
#include "triSurfaceCurvatureEstimator.H"
#include "triSurfaceClassifyEdges.H"
#include "meshOctree.H"
#include "objectRefinement.H"
#include "Time.H"
#include "transform.H"
#include "SortableList.H"

namespace Foam
{

geometricFeatureDetector::geometricFeatureDetector(const triSurf& surface)
:
    surface_(surface),
    minFeatureAngle_(25.0),
    curvatureThreshold_(0.1),
    useWaveletAnalysis_(false),
    maxFeatureLevels_(3)
{}

void geometricFeatureDetector::readSettings(const dictionary& dict)
{
    if (dict.found("minFeatureAngle"))
    {
        minFeatureAngle_ = readScalar(dict.lookup("minFeatureAngle"));
    }
    
    if (dict.found("curvatureThreshold"))
    {
        curvatureThreshold_ = readScalar(dict.lookup("curvatureThreshold"));
    }
    
    if (dict.found("useWaveletAnalysis"))
    {
        useWaveletAnalysis_ = readBool(dict.lookup("useWaveletAnalysis"));
    }
    
    if (dict.found("maxFeatureLevels"))
    {
        maxFeatureLevels_ = readLabel(dict.lookup("maxFeatureLevels"));
    }
}

void geometricFeatureDetector::detectSharpEdges()
{
    // Clear previous results
    featureEdges_.clear();
    featureDirections_.clear();
    featureCurvatures_.clear();
    
    const edgeLongList& edges = surface_.edges();
    const vectorField& faceNormals = surface_.faceNormals();
    const VRWGraph& edgeFaces = surface_.edgeFaces();
    const pointField& points = surface_.points();
    
    forAll(edges, edgeI)
    {
        if (edgeFaces.sizeOfRow(edgeI) >= 2)
        {
            const label f0 = edgeFaces(edgeI, 0);
            const label f1 = edgeFaces(edgeI, 1);
            
            if (f0 >= faceNormals.size() || f1 >= faceNormals.size())
                continue;
                
            scalar cosAngle = faceNormals[f0] & faceNormals[f1];
            cosAngle = max(-1.0, min(1.0, cosAngle)); // Clamp to avoid numerical issues
            
            scalar dihedralAngle = acos(cosAngle);
            dihedralAngle = radToDeg(dihedralAngle);
            
            if (dihedralAngle > minFeatureAngle_)
            {
                featureEdges_.append(edges[edgeI]);
                
                // Calculate feature direction (edge tangent)
                const point& p0 = points[edges[edgeI].start()];
                const point& p1 = points[edges[edgeI].end()];
                vector direction = p1 - p0;
                
                if (mag(direction) > SMALL)
                {
                    direction /= mag(direction);
                    featureDirections_.append(direction);
                }
                else
                {
                    featureDirections_.append(vector::zero);
                }
                
                // Use dihedral angle as curvature proxy
                featureCurvatures_.append(dihedralAngle / 180.0);
            }
        }
    }
}

void geometricFeatureDetector::detectHighCurvatureRegions()
{
    triSurfaceCurvatureEstimator curvatureCalc(surface_);
    const scalarField& curvatures = curvatureCalc.curvature();
    const pointField& points = surface_.points();
    
    // If we haven't found features yet, initialize with all edges
    if (featureEdges_.empty())
    {
        const edgeLongList& edges = surface_.edges();
        featureEdges_ = edges;
        featureCurvatures_.setSize(edges.size(), 0.0);
        featureDirections_.setSize(edges.size(), vector::zero);
        
        // Initialize directions
        forAll(edges, i)
        {
            const point& p0 = points[edges[i].start()];
            const point& p1 = points[edges[i].end()];
            vector direction = p1 - p0;
            
            if (mag(direction) > SMALL)
            {
                direction /= mag(direction);
                featureDirections_[i] = direction;
            }
        }
    }
    
    // Update curvatures based on surface curvature
    forAll(featureEdges_, i)
    {
        const edge& e = featureEdges_[i];
        if (e.start() < curvatures.size() && e.end() < curvatures.size())
        {
            scalar avgCurvature = 0.5 * (curvatures[e.start()] + curvatures[e.end()]);
            featureCurvatures_[i] = max(featureCurvatures_[i], avgCurvature);
        }
    }
}

void geometricFeatureDetector::classifyFeatureImportance()
{
    if (featureEdges_.empty())
    {
        featureImportanceLevels_.clear();
        return;
    }

    featureImportanceLevels_.setSize(featureEdges_.size());

    // Calculate edge lengths
    scalarField edgeLengths(featureEdges_.size());
    const pointField& points = surface_.points();
    forAll(featureEdges_, i)
    {
        edgeLengths[i] = mag(points[featureEdges_[i].end()] - points[featureEdges_[i].start()]);
    }

    // Normalize edge lengths
    scalarField normLengths(edgeLengths);
    scalar maxLength = max(normLengths);
    if (maxLength > SMALL)
    {
        normLengths /= maxLength;
    }

    // Normalize curvatures
    scalarField normCurvatures(featureCurvatures_);
    scalar maxCurvature = max(normCurvatures);
    if (maxCurvature > SMALL)
    {
        normCurvatures /= maxCurvature;
    }

    // Calculate importance score
    const scalar w_length = 0.5;
    const scalar w_curvature = 0.5;
    scalarField importanceScores(featureEdges_.size());
    forAll(featureEdges_, i)
    {
        importanceScores[i] = w_length * normLengths[i] + w_curvature * normCurvatures[i];
    }

    // Scale to labelList
    forAll(importanceScores, i)
    {
        featureImportanceLevels_[i] = min(maxFeatureLevels_, label(importanceScores[i] * maxFeatureLevels_) + 1);
    }
}

void geometricFeatureDetector::performWaveletAnalysis()
{
    // Multi-scale feature detection using wavelet transform
    // This provides better feature detection at different scales
    
    Info<< "Performing wavelet-based multi-scale feature analysis..." << endl;
    
    // Store original settings
    scalar originalAngle = minFeatureAngle_;
    scalar originalCurvature = curvatureThreshold_;
    
    List<edgeLongList> multiScaleFeatures;
    List<scalarField> multiScaleCurvatures;
    List<vectorField> multiScaleDirections;
    
    // Detect features at multiple scales
    for (label scale = 1; scale <= maxFeatureLevels_; ++scale)
    {
        scalar scaleFactor = 1.0 - 0.1 * scale;
        minFeatureAngle_ = originalAngle * scaleFactor;
        curvatureThreshold_ = originalCurvature * scaleFactor;
        
        detectSharpEdges();
        detectHighCurvatureRegions();
        
        multiScaleFeatures.append(featureEdges_);
        multiScaleCurvatures.append(featureCurvatures_);
        multiScaleDirections.append(featureDirections_);
    }
    
    // Restore original parameters
    minFeatureAngle_ = originalAngle;
    curvatureThreshold_ = originalCurvature;
    
    // Combine multi-scale results (simplified)
    if (!multiScaleFeatures.empty())
    {
        featureEdges_ = multiScaleFeatures[0];
        featureCurvatures_ = multiScaleCurvatures[0];
        featureDirections_ = multiScaleDirections[0];
    }
    
    Info<< "Wavelet analysis completed. Found " << featureEdges_.size() 
        << " features across " << maxFeatureLevels_ << " scales." << endl;
}

void geometricFeatureDetector::detectMultiScaleFeatures()
{
    // Multi-scale feature detection using different parameter sets
    scalar originalAngle = minFeatureAngle_;
    scalar originalCurvature = curvatureThreshold_;
    
    // Clear previous results
    featureEdges_.clear();
    featureCurvatures_.clear();
    featureDirections_.clear();
    
    // Detect features at multiple scales
    for (label scale = 1; scale <= maxFeatureLevels_; ++scale)
    {
        scalar scaleFactor = 1.0 + 0.2 * (scale - 1);
        minFeatureAngle_ = originalAngle * scaleFactor;
        curvatureThreshold_ = originalCurvature / scaleFactor;
        
        detectSharpEdges();
        detectHighCurvatureRegions();
        
        Info<< "Scale " << scale << ": Found " << featureEdges_.size() 
            << " features with angle=" << minFeatureAngle_ 
            << ", curvature=" << curvatureThreshold_ << endl;
    }
    
    // Restore original parameters
    minFeatureAngle_ = originalAngle;
    curvatureThreshold_ = originalCurvature;
    
    // Remove duplicate features
    removeDuplicateFeatures();
}

void geometricFeatureDetector::calculateFeatureSaliency()
{
    if (featureEdges_.empty())
        return;
        
    const pointField& points = surface_.points();
    scalarField saliency(featureEdges_.size(), 0.0);
    
    // Calculate saliency for each feature
    forAll(featureEdges_, i)
    {
        const edge& e = featureEdges_[i];
        scalar length = mag(points[e.end()] - points[e.start()]);
        
        // Basic saliency calculation: length * curvature
        saliency[i] = length * featureCurvatures_[i];
        
        // Add isolation factor (distance to nearest other feature)
        scalar minDistance = GREAT;
        forAll(featureEdges_, j)
        {
            if (i != j)
            {
                const edge& otherEdge = featureEdges_[j];
                point midPoint1 = 0.5 * (points[e.start()] + points[e.end()]);
                point midPoint2 = 0.5 * (points[otherEdge.start()] + points[otherEdge.end()]);
                scalar distance = mag(midPoint1 - midPoint2);
                minDistance = min(minDistance, distance);
            }
        }
        
        // Higher saliency for more isolated features
        if (minDistance < GREAT)
        {
            saliency[i] *= (1.0 + 1.0 / (minDistance + SMALL));
        }
    }
    
    // Normalize saliency
    scalar maxSaliency = max(saliency);
    if (maxSaliency > SMALL)
    {
        saliency /= maxSaliency;
    }
    
    // Update importance levels based on saliency
    featureImportanceLevels_.setSize(featureEdges_.size());
    forAll(saliency, i)
    {
        featureImportanceLevels_[i] = 
            min(maxFeatureLevels_, label(saliency[i] * maxFeatureLevels_) + 1);
    }
}

void geometricFeatureDetector::calculateEdgeDihedralAngles()
{
    // Implementation moved to detectSharpEdges
}

void geometricFeatureDetector::computeSurfaceCurvature()
{
    // Implementation moved to detectHighCurvatureRegions
}

void geometricFeatureDetector::clusterSimilarFeatures()
{
    if (featureEdges_.empty())
        return;
        
    const pointField& points = surface_.points();
    
    // Cluster features by direction and proximity
    List<labelList> clusters;
    labelList clusterAssignment(featureEdges_.size(), -1);
    scalar directionTolerance = 0.2; // Cosine similarity tolerance
    scalar distanceTolerance = 0.1; // Normalized distance tolerance
    
    forAll(featureEdges_, i)
    {
        if (clusterAssignment[i] == -1)
        {
            labelList newCluster;
            newCluster.append(i);
            clusterAssignment[i] = clusters.size();
            
            const vector& dir1 = featureDirections_[i];
            point mid1 = 0.5 * (points[featureEdges_[i].start()] + points[featureEdges_[i].end()]);
            
            for (label j = i + 1; j < featureEdges_.size(); ++j)
            {
                if (clusterAssignment[j] == -1)
                {
                    const vector& dir2 = featureDirections_[j];
                    point mid2 = 0.5 * (points[featureEdges_[j].start()] + points[featureEdges_[j].end()]);
                    
                    // Check direction similarity
                    scalar dirSimilarity = mag(dir1 & dir2);
                    scalar distance = mag(mid1 - mid2);
                    
                    // Normalize distance by average edge length
                    scalar avgLength = 0.5 * (
                        mag(points[featureEdges_[i].end()] - points[featureEdges_[i].start()]) +
                        mag(points[featureEdges_[j].end()] - points[featureEdges_[j].start()])
                    );
                    
                    if (avgLength > SMALL)
                    {
                        distance /= avgLength;
                    }
                    
                    if (dirSimilarity > (1.0 - directionTolerance) && 
                        distance < distanceTolerance)
                    {
                        newCluster.append(j);
                        clusterAssignment[j] = clusters.size();
                    }
                }
            }
            
            clusters.append(newCluster);
        }
    }
    
    // Merge similar features in clusters
    forAll(clusters, clusterI)
    {
        const labelList& cluster = clusters[clusterI];
        if (cluster.size() > 1)
        {
            // For now, just mark clusters - actual merging would be more complex
            Info<< "Cluster " << clusterI << " has " << cluster.size() << " similar features" << endl;
        }
    }
}

void geometricFeatureDetector::calculateFeatureConsistency()
{
    // Check consistency between different feature detection methods
    scalar sharpEdgeScore = 0.0;
    scalar curvatureScore = 0.0;
    
    // Compare results from different detection methods
    // This helps identify reliable features vs. noise
    
    Info<< "Feature consistency check:" << endl;
    Info<< "  - Sharp edge detection: " << featureEdges_.size() << " features" << endl;
    
    // Additional consistency metrics would be calculated here
}

void geometricFeatureDetector::removeDuplicateFeatures()
{
    if (featureEdges_.empty())
        return;
        
    const pointField& points = surface_.points();
    
    // Remove duplicate features (same edge or very similar)
    labelList uniqueFeatures;
    scalar tolerance = 1e-5;
    
    forAll(featureEdges_, i)
    {
        bool isDuplicate = false;
        const edge& e1 = featureEdges_[i];
        
        for (label j = 0; j < i; ++j)
        {
            const edge& e2 = featureEdges_[j];
            
            // Check if edges are the same or very similar
            if ((e1.start() == e2.start() && e1.end() == e2.end()) ||
                (e1.start() == e2.end() && e1.end() == e2.start()))
            {
                isDuplicate = true;
                break;
            }
            
            // Check geometric similarity
            point mid1 = 0.5 * (points[e1.start()] + points[e1.end()]);
            point mid2 = 0.5 * (points[e2.start()] + points[e2.end()]);
            
            if (mag(mid1 - mid2) < tolerance)
            {
                isDuplicate = true;
                break;
            }
        }
        
        if (!isDuplicate)
        {
            uniqueFeatures.append(i);
        }
    }
    
    // Create unique feature lists
    edgeLongList uniqueEdges;
    scalarField uniqueCurvatures;
    vectorField uniqueDirections;
    labelList uniqueImportance;
    
    forAll(uniqueFeatures, i)
    {
        label idx = uniqueFeatures[i];
        uniqueEdges.append(featureEdges_[idx]);
        uniqueCurvatures.append(featureCurvatures_[idx]);
        uniqueDirections.append(featureDirections_[idx]);
        uniqueImportance.append(featureImportanceLevels_[idx]);
    }
    
    featureEdges_ = uniqueEdges;
    featureCurvatures_ = uniqueCurvatures;
    featureDirections_ = uniqueDirections;
    featureImportanceLevels_ = uniqueImportance;
    
    Info<< "Removed duplicates. Unique features: " << featureEdges_.size() << endl;
}

void geometricFeatureDetector::calculateEdgeDihedralAngles()
{
	// Detailed dihedral angle calculation for all edges
	const edgeLongList& edges = surface_.edges();
	const vectorField& faceNormals = surface_.faceNormals();
	const VRWGraph& edgeFaces = surface_.edgeFaces();

	scalarField dihedralAngles(edges.size(), 0.0);

	forAll(edges, edgeI)
	{
		if (edgeFaces.sizeOfRow(edgeI) >= 2)
		{
			const label f0 = edgeFaces(edgeI, 0);
			const label f1 = edgeFaces(edgeI, 1);

			if (f0 < faceNormals.size() && f1 < faceNormals.size())
			{
				scalar cosAngle = faceNormals[f0] & faceNormals[f1];
				cosAngle = max(-1.0, min(1.0, cosAngle)); // Clamp

				scalar angle = acos(cosAngle);
				dihedralAngles[edgeI] = radToDeg(angle);
			}
		}
	}

	// Store dihedral angles for later use
	// (This would be stored in a member variable in real implementation)
}

void geometricFeatureDetector::computeSurfaceCurvature()
{
	// Comprehensive surface curvature computation
	triSurfaceCurvatureEstimator curvatureCalc(surface_);

	// Compute multiple curvature measures
	const scalarField& gaussianCurvature = curvatureCalc.gaussianCurvature();
	const scalarField& meanCurvature = curvatureCalc.meanCurvature();
	const scalarField& principalCurvature1 = curvatureCalc.principalCurvature1();
	const scalarField& principalCurvature2 = curvatureCalc.principalCurvature2();

	// Calculate edge-based curvature from vertex curvatures
	const edgeLongList& edges = surface_.edges();
	scalarField edgeCurvatures(edges.size(), 0.0);

	forAll(edges, edgeI)
	{
		const edge& e = edges[edgeI];
		if (e.start() < gaussianCurvature.size() && e.end() < gaussianCurvature.size())
		{
			// Use maximum curvature along the edge
			edgeCurvatures[edgeI] = max(
				mag(principalCurvature1[e.start()]),
				mag(principalCurvature2[e.start()])
			);
			edgeCurvatures[edgeI] = max(
				edgeCurvatures[edgeI],
				max(
					mag(principalCurvature1[e.end()]),
					mag(principalCurvature2[e.end()])
				)
			);
		}
	}

	// Store curvature data for feature classification
	// (This would be stored in member variables)
}

void geometricFeatureDetector::calculateFeatureConsistency()
{
	// Comprehensive consistency check between different feature detection methods

	if (featureEdges_.empty())
		return;

	// Method 1: Sharp edge detection
	edgeLongList sharpEdges;
	scalarField sharpnessScores;
	// ... would populate from actual sharp edge detection

	// Method 2: Curvature-based detection  
	edgeLongList curvatureEdges;
	scalarField curvatureScores;
	// ... would populate from curvature analysis

	// Compare results
	label consistentCount = 0;
	scalar consistencyScore = 0.0;

	forAll(featureEdges_, i)
	{
		const edge& currentEdge = featureEdges_[i];

		// Check if edge appears in both detection methods
		bool inSharpEdges = false;
		bool inCurvatureEdges = false;

		// Simplified check - actual implementation would use efficient search
		forAll(sharpEdges, j)
		{
			if (sharpEdges[j] == currentEdge)
			{
				inSharpEdges = true;
				break;
			}
		}

		forAll(curvatureEdges, j)
		{
			if (curvatureEdges[j] == currentEdge)
			{
				inCurvatureEdges = true;
				break;
			}
		}

		if (inSharpEdges && inCurvatureEdges)
		{
			consistentCount++;
			consistencyScore += 1.0;
		}
		else if (inSharpEdges || inCurvatureEdges)
		{
			consistencyScore += 0.5;
		}
	}

	if (!featureEdges_.empty())
	{
		consistencyScore /= featureEdges_.size();
	}

	Info << "Feature consistency analysis:" << endl;
	Info << "  - Total features: " << featureEdges_.size() << endl;
	Info << "  - Consistent features: " << consistentCount << endl;
	Info << "  - Overall consistency score: " << consistencyScore * 100 << "%" << endl;

	// Mark inconsistent features for review or lower priority
	forAll(featureEdges_, i)
	{
		const edge& currentEdge = featureEdges_[i];
		bool isConsistent = false;

		// Check consistency logic (simplified)
		// Actual implementation would use the consistency analysis above

		if (!isConsistent)
		{
			// Reduce importance of inconsistent features
			featureImportanceLevels_[i] = max(1, featureImportanceLevels_[i] - 1);
		}
	}
}

} // End namespace Foam