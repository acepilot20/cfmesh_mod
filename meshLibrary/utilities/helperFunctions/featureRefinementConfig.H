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
    Configuration helper functions for feature-based refinement

\*---------------------------------------------------------------------------*/

#ifndef featureRefinementConfig_H
#define featureRefinementConfig_H

#include "dictionary.H"
#include "polyMeshGen.H"
#include "triSurf.H"
#include "meshOctree.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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

} // End namespace featureRefinementConfig

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //