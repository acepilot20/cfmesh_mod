#ifndef featureRefinementConfig_H
#define featureRefinementConfig_H

#include "dictionary.H"
#include "polyMeshGen.H"
#include "triSurf.H"
#include "meshOctree.H"
#include "word.H"
#include "scalar.H"
#include "label.H"
#include "bool.H"

namespace Foam
{

namespace featureRefinementConfig
{

//- Read refinement strategy from dictionary with validation
word readRefinementStrategy(const dictionary& dict);

//- Validate feature detection parameters and set defaults
bool validateFeatureParameters(dictionary& dict);

//- Set default values for feature refinement if not specified
void setDefaultFeatureSettings(dictionary& dict);

//- Check if mesh is compatible with feature refinement
bool checkMeshCompatibility(const polyMeshGen& mesh);

//- Calculate optimal refinement parameters based on geometry analysis
void calculateOptimalRefinementSettings
(
    const triSurf& surface,
    const meshOctree& octree,
    dictionary& refDict
);

//- Get feature refinement settings with defaults applied
dictionary getFeatureRefinementSettings(const dictionary& meshDict);

//- Check if feature refinement is enabled in the dictionary
bool isFeatureRefinementEnabled(const dictionary& meshDict);

//- Parse feature angle threshold with sensible defaults
scalar parseFeatureAngleThreshold(const dictionary& dict);

//- Parse curvature threshold for feature detection  
scalar parseCurvatureThreshold(const dictionary& dict);

//- Get maximum refinement depth with validation
label parseMaxRefinementDepth(const dictionary& dict);

//- Parse anisotropy ratio limits
scalar parseMaxAnisotropyRatio(const dictionary& dict);

//- Get transition layer settings
label parseTransitionLayers(const dictionary& dict);

//- Validate and repair feature refinement configuration
bool validateConfiguration(dictionary& configDict);

//- Check if surface has features worth refining
bool surfaceHasRefinableFeatures(const triSurf& surface);

//- Estimate optimal feature refinement level based on geometry complexity
label estimateOptimalRefinementLevel(const triSurf& surface);

} // End namespace featureRefinementConfig

} // End namespace Foam

#endif