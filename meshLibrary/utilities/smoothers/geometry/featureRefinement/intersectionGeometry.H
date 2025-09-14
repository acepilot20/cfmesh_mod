#ifndef intersectionAnalyzer_H
#define intersectionAnalyzer_H

#include "polyMeshGen.H"
#include "meshOctree.H"
#include "point.H"
#include "vector.H"
#include "scalar.H"
#include "label.H"
#include "bool.H"

namespace Foam
{

struct intersectionGeometry
{
    point intersectionPoint;
    vector featureNormal;
    vector featureTangent;
    scalar curvature;
    scalar dihedralAngle;
    bool isSharp;
    bool isConvex;
    label featureType; // 0=edge, 1=corner, 2=curve
    
    // Quality metrics
    scalar alignmentQuality;
    scalar geometricAccuracy;
};

class intersectionAnalyzer
{
    // Private data
    const polyMeshGen& mesh_;
    const meshOctree& octree_;
    
public:
    // Constructors
    intersectionAnalyzer(const polyMeshGen& mesh, const meshOctree& octree);
    
    // Intersection analysis
    intersectionGeometry analyzeCellIntersections(label cellI) const;
    List<intersectionGeometry> analyzeAllIntersections() const;
    
    // Feature classification
    void classifyIntersectionTypes();
    void calculateIntersectionQuality();

private:
    // Geometric analysis methods
    vector calculateFeatureNormal(label cellI) const;
    scalar calculateLocalCurvature(label cellI) const;
    bool isSharpFeature(label cellI) const;
    
    // Topology analysis
    void analyzeIntersectionTopology();
    void calculateFeatureContinuity();
};

} // End namespace Foam

#endif