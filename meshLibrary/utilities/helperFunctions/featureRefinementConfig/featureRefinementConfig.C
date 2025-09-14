#include "featureRefinementConfig.H"
#include "triSurfaceChecks.H"
#include "triSurfaceCurvatureEstimator.H"
#include "meshOctreeCreator.H"
#include "objectRefinement.H"
#include "patchRefinement.H"

namespace Foam
{

namespace featureRefinementConfig
{

word readRefinementStrategy(const dictionary& dict)
{
    const word defaultStrategy = "geometryAware";
    
    if (!dict.found("refinementStrategy"))
    {
        return defaultStrategy;
    }
    
    const word strategy = dict.lookup("refinementStrategy");
    
    // Validate strategy
    if
    (
        strategy != "geometryAware" &&
        strategy != "templateFree" &&
        strategy != "anisotropic" && 
        strategy != "hybrid"
    )
    {
        WarningIn("featureRefinementConfig::readRefinementStrategy")
            << "Unknown refinement strategy: " << strategy
            << ". Using default: " << defaultStrategy << endl;
            
        return defaultStrategy;
    }
    
    return strategy;
}

bool validateFeatureParameters(dictionary& dict)
{
    bool valid = true;
    
    // Check feature angle
    if (dict.found("minFeatureAngle"))
    {
        const scalar angle = readScalar(dict.lookup("minFeatureAngle"));
        if (angle < 0.0 || angle > 180.0)
        {
            WarningIn("featureRefinementConfig::validateFeatureParameters")
                << "minFeatureAngle must be between 0 and 180 degrees. "
                << "Using default value 25.0" << endl;
                
            dict.set("minFeatureAngle", 25.0);
            valid = false;
        }
    }
    
    // Check refinement depth
    if (dict.found("maxRefinementDepth"))
    {
        const label depth = readLabel(dict.lookup("maxRefinementDepth"));
        if (depth < 0 || depth > 10)
        {
            WarningIn("featureRefinementConfig::validateFeatureParameters")
                << "maxRefinementDepth must be between 0 and 10. "
                << "Using default value 3" << endl;
                
            dict.set("maxRefinementDepth", 3);
            valid = false;
        }
    }
    
    // Check curvature threshold
    if (dict.found("curvatureThreshold"))
    {
        const scalar curvature = readScalar(dict.lookup("curvatureThreshold"));
        if (curvature < 0.0 || curvature > 1.0)
        {
            WarningIn("featureRefinementConfig::validateFeatureParameters")
                << "curvatureThreshold must be between 0.0 and 1.0. "
                << "Using default value 0.1" << endl;
                
            dict.set("curvatureThreshold", 0.1);
            valid = false;
        }
    }
    
    return valid;
}

void setDefaultFeatureSettings(dictionary& dict)
{
    // Set defaults if not specified
    if (!dict.found("minFeatureAngle"))
    {
        dict.add("minFeatureAngle", 25.0);
    }
    
    if (!dict.found("curvatureThreshold"))
    {
        dict.add("curvatureThreshold", 0.1);
    }
    
    if (!dict.found("maxRefinementDepth"))
    {
        dict.add("maxRefinementDepth", 3);
    }
    
    if (!dict.found("transitionLayers"))
    {
        dict.add("transitionLayers", 2);
    }
    
    if (!dict.found("refinementStrategy"))
    {
        dict.add("refinementStrategy", "geometryAware");
    }
    
    if (!dict.found("maxAnisotropyRatio"))
    {
        dict.add("maxAnisotropyRatio", 4.0);
    }
    
    if (!dict.found("featureAlignmentWeight"))
    {
        dict.add("featureAlignmentWeight", 0.8);
    }
}

bool checkMeshCompatibility(const polyMeshGen& mesh)
{
    // Basic compatibility checks
    if (mesh.cells().empty())
    {
        WarningIn("featureRefinementConfig::checkMeshCompatibility")
            << "Mesh has no cells" << endl;
        return false;
    }
    
    // Check if mesh has proper connectivity data
    if (!mesh.hasCellCells())
    {
        WarningIn("featureRefinementConfig::checkMeshCompatibility")
            << "Mesh lacks cell-cell connectivity" << endl;
        return false;
    }
    
    // Check if mesh is mostly hex-dominant (for feature refinement)
    label nHex = 0;
    label nTotal = mesh.cells().size();
    
    forAll(mesh.cells(), cellI)
    {
        if (mesh.cells()[cellI].size() == 8) // Hex cell
        {
            nHex++;
        }
    }
    
    scalar hexRatio = scalar(nHex) / scalar(nTotal);
    if (hexRatio < 0.6)
    {
        WarningIn("featureRefinementConfig::checkMeshCompatibility")
            << "Mesh is not sufficiently hex-dominant (" << hexRatio * 100 
            << "% hex). Feature refinement may not be effective." << endl;
    }
    
    return true;
}

void calculateOptimalRefinementSettings
(
    const triSurf& surface,
    const meshOctree& octree,
    dictionary& refDict
)
{
    // Analyze surface curvature to determine optimal settings
    triSurfaceCurvatureEstimator curvatureCalc(surface);
    const scalar avgCurvature = curvatureCalc.averageCurvature();
    const scalar maxCurvature = curvatureCalc.maxCurvature();
    
    // Analyze feature density
    label nSharpEdges = 0;
    const edgeLongList& edges = surface.edges();
    const vectorField& faceNormals = surface.faceNormals();
    
    forAll(edges, edgeI)
    {
        const edge& e = edges[edgeI];
        const label f0 = surface.edgeFaces()[edgeI][0];
        const label f1 = surface.edgeFaces()[edgeI][1];
        
        scalar dihedralAngle = acos(faceNormals[f0] & faceNormals[f1]);
        dihedralAngle = radToDeg(dihedralAngle);
        
        if (dihedralAngle > 30.0) // Sharp edge
        {
            nSharpEdges++;
        }
    }
    
    scalar featureDensity = scalar(nSharpEdges) / surface.nEdges();
    
    // Adjust settings based on geometry analysis
    if (maxCurvature > 0.2 || featureDensity > 0.3)
    {
        refDict.set("maxRefinementDepth", 4);
        refDict.set("curvatureThreshold", max(0.05, avgCurvature * 0.5));
        
        if (featureDensity > 0.5)
        {
            refDict.set("transitionLayers", 3);
        }
    }
    else if (maxCurvature < 0.05 && featureDensity < 0.1)
    {
        refDict.set("maxRefinementDepth", 2);
        refDict.set("curvatureThreshold", 0.05);
    }
}

dictionary getFeatureRefinementSettings(const dictionary& meshDict)
{
    dictionary featureDict;
    
    if (meshDict.found("featureRefinement"))
    {
        featureDict = meshDict.subDict("featureRefinement");
    }
    else
    {
        // Create default feature refinement sub-dictionary
        featureDict = dictionary();
    }
    
    // Apply defaults and validate
    setDefaultFeatureSettings(featureDict);
    validateFeatureParameters(featureDict);
    
    return featureDict;
}

bool isFeatureRefinementEnabled(const dictionary& meshDict)
{
    if (!meshDict.found("featureRefinement"))
    {
        return false;
    }
    
    const dictionary& featureDict = meshDict.subDict("featureRefinement");
    
    if (!featureDict.found("enabled"))
    {
        return false;
    }
    
    return readBool(featureDict.lookup("enabled"));
}

scalar parseFeatureAngleThreshold(const dictionary& dict)
{
    if (dict.found("minFeatureAngle"))
    {
        return readScalar(dict.lookup("minFeatureAngle"));
    }
    return 25.0;
}

scalar parseCurvatureThreshold(const dictionary& dict)
{
    if (dict.found("curvatureThreshold"))
    {
        return readScalar(dict.lookup("curvatureThreshold"));
    }
    return 0.1;
}

label parseMaxRefinementDepth(const dictionary& dict)
{
    if (dict.found("maxRefinementDepth"))
    {
        return readLabel(dict.lookup("maxRefinementDepth"));
    }
    return 3;
}

scalar parseMaxAnisotropyRatio(const dictionary& dict)
{
    if (dict.found("maxAnisotropyRatio"))
    {
        return readScalar(dict.lookup("maxAnisotropyRatio"));
    }
    return 4.0;
}

label parseTransitionLayers(const dictionary& dict)
{
    if (dict.found("transitionLayers"))
    {
        return readLabel(dict.lookup("transitionLayers"));
    }
    return 2;
}

bool validateConfiguration(dictionary& configDict)
{
    bool valid = validateFeatureParameters(configDict);
    
    // Additional validation checks
    if (configDict.found("featureAlignmentWeight"))
    {
        scalar weight = readScalar(configDict.lookup("featureAlignmentWeight"));
        if (weight < 0.0 || weight > 1.0)
        {
            WarningIn("featureRefinementConfig::validateConfiguration")
                << "featureAlignmentWeight must be between 0.0 and 1.0. "
                << "Using default value 0.8" << endl;
                
            configDict.set("featureAlignmentWeight", 0.8);
            valid = false;
        }
    }
    
    return valid;
}

bool surfaceHasRefinableFeatures(const triSurf& surface)
{
    // Quick check if surface has features worth refining
    triSurfaceCurvatureEstimator curvatureCalc(surface);
    scalar maxCurvature = curvatureCalc.maxCurvature();
    
    if (maxCurvature > 0.1)
    {
        return true;
    }
    
    // Check for sharp edges
    const vectorField& faceNormals = surface.faceNormals();
    const edgeLongList& edges = surface.edges();
    
    forAll(edges, edgeI)
    {
        const labelList& edgeFaces = surface.edgeFaces()[edgeI];
        if (edgeFaces.size() >= 2)
        {
            scalar dihedralAngle = acos(faceNormals[edgeFaces[0]] & faceNormals[edgeFaces[1]]);
            dihedralAngle = radToDeg(dihedralAngle);
            
            if (dihedralAngle > 30.0)
            {
                return true;
            }
        }
    }
    
    return false;
}

label estimateOptimalRefinementLevel(const triSurf& surface)
{
    // Estimate based on curvature and complexity
    triSurfaceCurvatureEstimator curvatureCalc(surface);
    scalar maxCurvature = curvatureCalc.maxCurvature();
    
    if (maxCurvature > 0.3) return 4;
    if (maxCurvature > 0.15) return 3;
    if (maxCurvature > 0.05) return 2;
    return 1;
}

} // End namespace featureRefinementConfig

} // End namespace Foam