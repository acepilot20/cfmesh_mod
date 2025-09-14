/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Description
    Implementation of configuration helper functions for feature-based refinement

\*---------------------------------------------------------------------------*/

#include "featureRefinementConfig.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace featureRefinementConfig
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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
        strategy != "geometryAware"
     && strategy != "templateFree"
     && strategy != "anisotropic"
     && strategy != "hybrid"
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
}

bool checkMeshCompatibility(const polyMeshGen& mesh)
{
    // Basic compatibility checks
    if (mesh.cells().size() == 0)
    {
        return false;
    }
    
    // Check if mesh has proper connectivity data
    if (!mesh.hasCellCells())
    {
        return false;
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
    // Analyze surface geometry to determine optimal settings
    // This is a placeholder - actual implementation would analyze
    // curvature, feature density, etc.
    
    const scalar avgCurvature = 0.05; // Would be calculated from surface
    const scalar featureDensity = 0.1; // Would be calculated
    
    // Adjust settings based on geometry analysis
    if (avgCurvature > 0.1)
    {
        refDict.set("maxRefinementDepth", 4);
        refDict.set("curvatureThreshold", avgCurvature * 0.5);
    }
}

dictionary getFeatureRefinementSettings(const dictionary& meshDict)
{
    dictionary featureDict;
    
    if (meshDict.found("featureRefinement"))
    {
        featureDict = meshDict.subDict("featureRefinement");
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

// Additional helper implementations would follow here...

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace featureRefinementConfig

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //